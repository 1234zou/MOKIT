"""Functional orbital optimization drivers (``aughess`` and ``lbfgs``) for GVB-SCF."""

from __future__ import annotations

import numpy as np
import scipy.linalg

from pyscf.lib import logger


def expmat(kappa: np.ndarray) -> np.ndarray:
    """Matrix exponential of an antisymmetric orbital-rotation generator."""
    return scipy.linalg.expm(kappa)


def lowdin_orth(mo_coeff: np.ndarray, ovlp: np.ndarray) -> np.ndarray:
    """Re-orthonormalize square or rectangular MOs with respect to AO overlap ``ovlp``."""
    m = mo_coeff.T @ ovlp @ mo_coeff
    err = np.max(np.abs(m - np.eye(m.shape[0])))
    if err < 1e-13:
        return mo_coeff
    e, v = scipy.linalg.eigh(m)
    inv_sqrt = (v / np.sqrt(np.maximum(e, 1e-14))) @ v.T
    return mo_coeff @ inv_sqrt


_expmat = expmat
_lowdin_orth = lowdin_orth


def solve_augmented_hessian(
    g_orb: np.ndarray,
    h_op,
    h_diag: np.ndarray,
    trust_radius: float,
    max_cycle: int = 30,
    level_shift: float = 0.0,
) -> tuple[np.ndarray, np.ndarray | None, int, bool]:
    """Solve the Augmented Hessian eigenproblem with twice-MGS orthonormal Davidson.

    Twice Modified Gram-Schmidt orthogonalization keeps the subspace overlap
    identically ``I`` (preventing overlap ill-conditioning when ``||g||`` falls
    below ``1e-7``), and explicitly handles symmetry-protected saddle points
    (``v[0] <= 1e-3``, ``w_0 < 0``) by stepping along the negative-curvature
    eigenvector.

    Returns ``(dxi, hdxi, n_hop, is_neg_curv)``.
    """
    nvar = g_orb.size
    g_norm = float(np.linalg.norm(g_orb))
    if nvar == 0 or g_norm == 0.0:
        return np.zeros_like(g_orb), np.zeros_like(g_orb), 0, False

    max_sub = min(max_cycle, nvar)
    qs: list[np.ndarray] = []
    hqs: list[np.ndarray] = []
    heff = np.zeros((max_sub + 2, max_sub + 2), dtype=float)

    def _add_basis(vec: np.ndarray) -> bool:
        v = np.asarray(vec, dtype=float).copy()
        for _ in range(2):
            for q in qs:
                v -= float(np.dot(q, v)) * q
        vn = float(np.linalg.norm(v))
        if vn < 1e-12:
            return False
        q_new = v / vn
        hq_new = h_op(q_new)
        m = len(qs)
        g_val = float(np.dot(q_new, g_orb))
        heff[0, m + 1] = g_val
        heff[m + 1, 0] = g_val
        for i in range(m):
            hij = float(np.dot(qs[i], hq_new))
            heff[i + 1, m + 1] = hij
            heff[m + 1, i + 1] = hij
        heff[m + 1, m + 1] = float(np.dot(q_new, hq_new))
        qs.append(q_new)
        hqs.append(hq_new)
        return True

    x0 = g_orb / np.maximum(np.abs(h_diag), 0.1)
    if not _add_basis(x0):
        _add_basis(g_orb)

    min_hd_idx = int(np.argmin(h_diag))
    if h_diag[min_hd_idx] < -1e-4 and len(qs) < max_sub:
        e_neg = np.zeros(nvar, dtype=float)
        e_neg[min_hd_idx] = 1.0
        _add_basis(e_neg)

    if g_norm >= 1e-2:
        rel_tol = 0.15
    elif g_norm >= 1e-4:
        rel_tol = 0.05
    else:
        rel_tol = 0.01

    dxi = None
    hdxi = None
    is_neg_curv = False

    while True:
        m = len(qs)
        evals, evecs = scipy.linalg.eigh(heff[: m + 1, : m + 1])
        w0 = float(evals[0])
        v = evecs[:, 0]
        if v[0] < 0.0:
            v = -v
        v0 = float(v[0])
        c = v[1:]

        qc = np.zeros(nvar, dtype=float)
        hqc = np.zeros(nvar, dtype=float)
        for i in range(m):
            ci = float(c[i])
            qc += ci * qs[i]
            hqc += ci * hqs[i]

        res = g_orb * v0 + hqc - w0 * qc
        norm_r = float(np.linalg.norm(res))

        if v0 > 1e-3:
            dxi = qc / v0
            hdxi = hqc / v0
            is_neg_curv = False
            conv = norm_r < max(1e-14, rel_tol * v0 * g_norm)
            if (
                not conv
                and m >= 4
                and float(np.max(np.abs(dxi))) > 2.0 * trust_radius
                and norm_r < 0.25 * v0 * g_norm
            ):
                conv = True
        else:
            cn = float(np.linalg.norm(qc))
            if cn > 0.0:
                u = qc / cn
                hu = hqc / cn
                sgn = -1.0 if float(np.dot(g_orb, u)) > 0.0 else 1.0
                dxi = sgn * trust_radius * u
                hdxi = sgn * trust_radius * hu
                is_neg_curv = True
            conv = norm_r < max(1e-12, 1e-2 * abs(w0))

        if conv or m >= max_sub:
            break

        hd = h_diag - (w0 - level_shift)
        hd = np.where(np.abs(hd) < 1e-4, np.where(hd >= 0.0, 1e-4, -1e-4), hd)
        if not _add_basis(res / hd):
            break

    return dxi, hdxi, len(qs), is_neg_curv


_solve_augmented_hessian = solve_augmented_hessian


def _backtrack_line_search(
    gvb,
    mo: np.ndarray,
    ci,
    hcore: np.ndarray,
    ovlp: np.ndarray,
    e_nuc: float,
    e_tot: float,
    step: np.ndarray,
    c1_pg: float = 0.0,
    tol: float = 1e-12,
    max_try: int = 12,
):
    """Backtracking line search building and discarding trial ``eris`` per ``mc1step``."""
    nmo = mo.shape[1]
    alpha = 1.0
    for _ in range(max_try):
        kappa = gvb.unpack_uniq_var(alpha * step, nmo)
        mo_try = lowdin_orth(mo @ expmat(kappa), ovlp)
        eri_try = gvb.ao2mo(mo_try, hcore)
        e_elec, ci_try, is_ci_conv, grad_try = gvb.evaluate(
            mo_try, hcore, ci=ci, eris=eri_try, optimize_ci=True
        )
        e_try = float(e_nuc + e_elec)
        if e_try <= e_tot + c1_pg * alpha + tol:
            return True, alpha, mo_try, e_try, ci_try, bool(is_ci_conv), grad_try, eri_try
        eri_try = None
        alpha *= 0.5
    return False, alpha, mo, e_tot, ci, False, None, None


def _clip_step(
    dxi: np.ndarray | None,
    hdxi: np.ndarray | None,
    g_orb: np.ndarray,
    h_diag: np.ndarray,
    is_neg_curv: bool,
    trust_radius: float,
):
    if (
        dxi is None
        or not np.all(np.isfinite(dxi))
        or (not is_neg_curv and float(np.dot(g_orb, dxi)) >= 0.0)
    ):
        dxi = -g_orb / np.maximum(h_diag, 0.2)
        hdxi = None
    step_max = float(np.max(np.abs(dxi)))
    hit_bound = step_max > trust_radius
    scale = trust_radius / step_max if hit_bound else 1.0
    step = dxi * scale
    h_step = None if hdxi is None else hdxi * scale
    return step, h_step, hit_bound


def _steepest_descent_step(
    g_orb: np.ndarray, h_diag: np.ndarray, trust_radius: float
) -> np.ndarray:
    sd = -g_orb / np.maximum(h_diag, 0.5)
    sd_max = float(np.max(np.abs(sd)))
    if sd_max > trust_radius:
        sd *= trust_radius / sd_max
    return sd


def _update_trust_radius(
    trust_radius: float,
    alpha: float,
    hit_bound: bool,
    de: float,
    g_orb: np.ndarray,
    step: np.ndarray,
    h_step: np.ndarray | None,
) -> float:
    if alpha < 1.0:
        return max(0.05, trust_radius * 0.5)
    if h_step is not None and hit_bound:
        pred = float(np.dot(g_orb, step) + 0.5 * np.dot(step, h_step))
        if pred < -1e-14 and (de / pred) > 0.75:
            return min(1.0, trust_radius * 1.5)
    return trust_radius


def aughess(
    gvb,
    mo_coeff: np.ndarray | None = None,
    conv_tol: float = 1e-9,
    conv_tol_grad: float = 1e-5,
    max_cycle: int = 100,
    ci0=None,
    callback=None,
    verbose: int | None = None,
):
    """Trust-region second-order Augmented Hessian driver (PySCF ``mc1step`` style)."""
    log = logger.new_logger(gvb, verbose)
    hcore = gvb.get_hcore()
    ovlp = gvb.get_ovlp()
    e_nuc = gvb.energy_nuc()
    coupled_ci = bool(gvb.coupled_ci)
    ah_max_cycle = int(gvb.ah_max_cycle)
    ah_level_shift = float(gvb.ah_level_shift)
    trust_radius = float(gvb.max_stepsize)
    gvb.history = []
    gvb._jk_calls = 0

    mo, ci_guess = gvb.get_init_guess(mo_coeff)
    ci = ci_guess if ci0 is None else ci0
    nvar = gvb.uniq_var_indices(mo.shape[1])[0].size

    eris = gvb.ao2mo(mo, hcore)
    e_elec, ci, is_ci_conv, grad = gvb.evaluate(
        mo, hcore, ci=ci, eris=eris, optimize_ci=True
    )
    e_tot = float(e_nuc + e_elec)
    g_max = float(np.max(np.abs(grad))) if nvar > 0 else 0.0
    g_norm = float(np.linalg.norm(grad)) if nvar > 0 else 0.0
    log.info("GVB AugHess init E = %.12f  |g|_max = %.3e  |g| = %.3e", e_tot, g_max, g_norm)
    gvb.history.append(
        {"iter": 0, "e_tot": e_tot, "g_max": g_max, "g_norm": g_norm, "jk_calls": gvb._jk_calls}
    )

    if nvar == 0 or g_max < conv_tol_grad:
        eris = None
        if not is_ci_conv:
            log.warn("GVB orbital gradient converged, but pair CI did not converge.")
        mo_opt, ci_opt = gvb.canonicalize_orbs(mo, ci=ci)
        mo_occ = gvb.get_mo_occ(ci=ci_opt, nmo=mo_opt.shape[1])
        return bool(is_ci_conv), e_tot, float(e_tot - e_nuc), mo_opt, ci_opt, mo_occ

    imacro = 0
    is_converged = False
    is_max_cycle = False

    while not is_converged and not is_max_cycle:
        imacro += 1
        g_orb, h_op, h_diag = gvb.gen_g_hop(
            mo, hcore, ci=ci, eris=eris, coupled_ci=coupled_ci
        )
        dxi, hdxi, n_hop, is_neg_curv = solve_augmented_hessian(
            g_orb,
            h_op,
            h_diag,
            trust_radius=trust_radius,
            max_cycle=ah_max_cycle,
            level_shift=ah_level_shift,
        )

        # Release previous MO integrals & caches before line-search trials (halves peak RAM)
        eris = None
        h_op = None

        step, h_step, hit_bound = _clip_step(
            dxi, hdxi, g_orb, h_diag, is_neg_curv, trust_radius
        )
        is_accepted, alpha, mo_new, e_new, ci_new, is_ci_new, grad_new, eri_new = (
            _backtrack_line_search(
                gvb, mo, ci, hcore, ovlp, e_nuc, e_tot, step, tol=1e-12, max_try=12
            )
        )
        used_sd = False
        if not is_accepted:
            sd = _steepest_descent_step(g_orb, h_diag, trust_radius)
            is_accepted, alpha, mo_new, e_new, ci_new, is_ci_new, grad_new, eri_new = (
                _backtrack_line_search(
                    gvb, mo, ci, hcore, ovlp, e_nuc, e_tot, sd, tol=1e-12, max_try=12
                )
            )
            used_sd = True
        if not is_accepted:
            is_grad_conv = g_max < max(conv_tol_grad * 5.0, 1e-6)
            is_converged = is_grad_conv and is_ci_conv
            if not is_converged:
                if not is_ci_conv:
                    log.warn("GVB pair CI did not converge at macro %d.", imacro)
                else:
                    log.warn("GVB AugHess line search could not decrease energy at macro %d.", imacro)
            break

        de = e_new - e_tot
        if used_sd:
            if alpha < 1.0:
                trust_radius = max(0.05, trust_radius * 0.5)
        else:
            trust_radius = _update_trust_radius(
                trust_radius, alpha, hit_bound, de, g_orb, step, h_step
            )

        dx_step = sd if used_sd else step
        mo, e_tot, ci, is_ci_conv, grad, eris = mo_new, e_new, ci_new, is_ci_new, grad_new, eri_new
        eri_new = None
        g_max = float(np.max(np.abs(grad)))
        g_norm = float(np.linalg.norm(grad))
        gvb.history.append(
            {"iter": imacro, "e_tot": e_tot, "g_max": g_max, "g_norm": g_norm, "jk_calls": gvb._jk_calls}
        )
        log.info(
            "macro %3d (ah %2d)  E = %.12f  dE = %+.3e  |g|_max = %.3e  |dx|_max = %.2e",
            imacro,
            n_hop,
            e_tot,
            de,
            g_max,
            float(np.max(np.abs(alpha * dx_step))),
        )
        if callable(callback):
            callback(locals())

        is_orb_conv = abs(de) < conv_tol and g_max < conv_tol_grad
        is_converged = is_orb_conv and is_ci_conv
        if is_orb_conv and not is_ci_conv:
            log.warn("GVB orbital criteria met at macro %d, but pair CI did not converge.", imacro)
            break
        is_max_cycle = imacro >= max_cycle

    eris = None
    mo_opt, ci_opt = gvb.canonicalize_orbs(mo, ci=ci)
    mo_occ = gvb.get_mo_occ(ci=ci_opt, nmo=mo_opt.shape[1])
    return is_converged, e_tot, float(e_tot - e_nuc), mo_opt, ci_opt, mo_occ


def lbfgs(
    gvb,
    mo_coeff: np.ndarray | None = None,
    conv_tol: float = 1e-9,
    conv_tol_grad: float = 1e-5,
    max_cycle: int = 100,
    ci0=None,
    callback=None,
    verbose: int | None = None,
):
    """Diagonally preconditioned L-BFGS optimization driver with Armijo line search."""
    log = logger.new_logger(gvb, verbose)
    hcore = gvb.get_hcore()
    ovlp = gvb.get_ovlp()
    e_nuc = gvb.energy_nuc()
    max_stepsize = float(gvb.max_stepsize)
    m_hist = int(gvb.lbfgs_history)
    gvb.history = []
    gvb._jk_calls = 0

    mo, ci_guess = gvb.get_init_guess(mo_coeff)
    ci = ci_guess if ci0 is None else ci0
    nvar = gvb.uniq_var_indices(mo.shape[1])[0].size

    eris = gvb.ao2mo(mo, hcore)
    e_elec, ci, is_ci_conv, grad = gvb.evaluate(
        mo, hcore, ci=ci, eris=eris, optimize_ci=True
    )
    e_tot = float(e_nuc + e_elec)
    g_max = float(np.max(np.abs(grad))) if nvar > 0 else 0.0
    g_norm = float(np.linalg.norm(grad)) if nvar > 0 else 0.0
    log.info("GVB L-BFGS init E = %.12f  |g|_max = %.3e  |g| = %.3e", e_tot, g_max, g_norm)
    gvb.history.append(
        {"iter": 0, "e_tot": e_tot, "g_max": g_max, "g_norm": g_norm, "jk_calls": gvb._jk_calls}
    )

    if nvar == 0 or g_max < conv_tol_grad:
        eris = None
        if not is_ci_conv:
            log.warn("GVB orbital gradient converged, but pair CI did not converge.")
        mo_opt, ci_opt = gvb.canonicalize_orbs(mo, ci=ci)
        mo_occ = gvb.get_mo_occ(ci=ci_opt, nmo=mo_opt.shape[1])
        return bool(is_ci_conv), e_tot, float(e_tot - e_nuc), mo_opt, ci_opt, mo_occ

    h_diag = gvb.get_diag_hess(mo, ci, eris=eris)
    eris = None

    s_hist: list[np.ndarray] = []
    y_hist: list[np.ndarray] = []
    rho_hist: list[float] = []
    imacro = 0
    is_converged = False
    is_max_cycle = False

    while not is_converged and not is_max_cycle:
        imacro += 1
        inv_h0 = 1.0 / np.maximum(h_diag, 0.2)

        q = grad.copy()
        k_len = len(s_hist)
        alphas = np.empty(k_len, dtype=float)
        for j in range(k_len - 1, -1, -1):
            alphas[j] = rho_hist[j] * float(np.dot(s_hist[j], q))
            q -= alphas[j] * y_hist[j]

        if k_len > 0:
            yy = float(np.dot(y_hist[-1], y_hist[-1]))
            sy = float(np.dot(s_hist[-1], y_hist[-1]))
            gamma = sy / yy if yy > 1e-30 else 1.0
            r = (gamma * q) if gamma > 0 else (inv_h0 * q)
        else:
            r = inv_h0 * q

        for j in range(k_len):
            beta = rho_hist[j] * float(np.dot(y_hist[j], r))
            r += s_hist[j] * (alphas[j] - beta)

        p = -r
        pg = float(np.dot(p, grad))
        if not np.isfinite(pg) or pg >= 0.0:
            s_hist.clear()
            y_hist.clear()
            rho_hist.clear()
            p = -(inv_h0 * grad)
            pg = float(np.dot(p, grad))

        p_max = float(np.max(np.abs(p)))
        if p_max > max_stepsize:
            p = p * (max_stepsize / p_max)
            pg = float(np.dot(p, grad))

        is_accepted, alpha, mo_new, e_new, ci_new, is_ci_new, grad_new, eri_new = (
            _backtrack_line_search(
                gvb, mo, ci, hcore, ovlp, e_nuc, e_tot, p,
                c1_pg=1e-4 * pg, tol=1e-13, max_try=14,
            )
        )
        if not is_accepted and s_hist:
            s_hist.clear()
            y_hist.clear()
            rho_hist.clear()
            p = -(inv_h0 * grad)
            p_max = float(np.max(np.abs(p)))
            if p_max > max_stepsize:
                p = p * (max_stepsize / p_max)
            pg = float(np.dot(p, grad))
            is_accepted, alpha, mo_new, e_new, ci_new, is_ci_new, grad_new, eri_new = (
                _backtrack_line_search(
                    gvb, mo, ci, hcore, ovlp, e_nuc, e_tot, p,
                    c1_pg=1e-4 * pg, tol=1e-13, max_try=14,
                )
            )
        if not is_accepted:
            log.warn("GVB L-BFGS line search failed at iteration %d.", imacro)
            break

        s_vec = alpha * p
        y_vec = grad_new - grad
        sy = float(np.dot(s_vec, y_vec))
        if sy > 1e-14 * float(np.linalg.norm(s_vec) * np.linalg.norm(y_vec)):
            if len(s_hist) == m_hist:
                s_hist.pop(0)
                y_hist.pop(0)
                rho_hist.pop(0)
            s_hist.append(s_vec)
            y_hist.append(y_vec)
            rho_hist.append(1.0 / sy)

        de = e_new - e_tot
        mo, e_tot, ci, is_ci_conv, grad = mo_new, e_new, ci_new, is_ci_new, grad_new
        h_diag = gvb.get_diag_hess(mo, ci, eris=eri_new)
        eri_new = None
        g_max = float(np.max(np.abs(grad)))
        g_norm = float(np.linalg.norm(grad))
        gvb.history.append(
            {"iter": imacro, "e_tot": e_tot, "g_max": g_max, "g_norm": g_norm, "jk_calls": gvb._jk_calls}
        )
        log.info(
            "iter %3d  E = %.12f  dE = %+.3e  |g|_max = %.3e  alpha = %.2g",
            imacro,
            e_tot,
            de,
            g_max,
            alpha,
        )
        if callable(callback):
            callback(locals())

        is_orb_conv = abs(de) < conv_tol and g_max < conv_tol_grad
        is_converged = is_orb_conv and is_ci_conv
        if is_orb_conv and not is_ci_conv:
            log.warn("GVB orbital criteria met at iter %d, but pair CI did not converge.", imacro)
            break
        is_max_cycle = imacro >= max_cycle

    mo_opt, ci_opt = gvb.canonicalize_orbs(mo, ci=ci)
    mo_occ = gvb.get_mo_occ(ci=ci_opt, nmo=mo_opt.shape[1])
    return is_converged, e_tot, float(e_tot - e_nuc), mo_opt, ci_opt, mo_occ


def newton(gvb):
    """Return a copy of ``gvb`` configured for second-order Augmented Hessian (SOSCF)."""
    return gvb.copy()


__all__ = [
    "expmat",
    "lowdin_orth",
    "solve_augmented_hessian",
    "aughess",
    "lbfgs",
    "newton",
    "_expmat",
    "_lowdin_orth",
    "_solve_augmented_hessian",
]
