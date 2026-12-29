"""Initial orbital guesses for GVB-PP / ROGVB-PP (canonical, UNO, and localized LMO)."""

from __future__ import annotations

import numpy as np
import scipy.linalg
import scipy.optimize

from pyscf import data, gto, lib, lo
from pyscf.scf import hf as scf_hf


def canonical_init_guess(
    mf, npair: int, nopen: int | None = None
) -> np.ndarray:
    """Pair top ``npair`` doubly occupied canonical MOs with lowest ``npair`` virtuals."""
    mol = mf.mol
    if nopen is None:
        nopen = mol.spin
    mo = np.asarray(mf.mo_coeff, dtype=float)
    if mo.ndim == 3:
        return uno_init_guess(mf, npair, nopen=nopen)
    nmo = mo.shape[1]
    _, nelec_b = mol.nelec
    ncore = nelec_b - npair
    if ncore < 0 or ncore + nopen + 2 * npair > nmo:
        raise ValueError(
            f"Invalid GVB partition: ncore={ncore}, nopen={nopen}, npair={npair}, nmo={nmo}"
        )
    if npair == 0:
        return mo.copy()

    occ_pair = list(range(ncore, ncore + npair))
    open_idx = list(range(ncore + npair, ncore + npair + nopen))
    vir_start = ncore + npair + nopen
    vir_pair = list(range(vir_start, vir_start + npair))
    vir_rest = list(range(vir_start + npair, nmo))

    order = list(range(ncore)) + open_idx
    for k in range(npair):
        order.append(occ_pair[npair - 1 - k])
        order.append(vir_pair[k])
    order.extend(vir_rest)
    return mo[:, order].copy()


def uno_init_guess(mf, npair: int, nopen: int | None = None) -> np.ndarray:
    """Construct GAMESS-ordered GVB-PP initial guess from UHF Natural Orbitals (UNO).

    Compatible with linearly dependent basis sets (``nmo < nao``) by working in
    the canonical orthonormal subspace of ``s1e``.
    """
    mol = mf.mol
    if nopen is None:
        nopen = mol.spin
    s1e = mf.get_ovlp()
    dm = mf.make_rdm1()
    if dm.ndim == 2:
        return canonical_init_guess(mf, npair, nopen=nopen)

    dm_a, dm_b = dm[0], dm[1]
    dm_tot = dm_a + dm_b
    dm_spin = dm_a - dm_b

    mf_mo = np.asarray(mf.mo_coeff, dtype=float)
    nmo_ref = mf_mo.shape[2] if mf_mo.ndim == 3 else mf_mo.shape[1]
    e_s, v_s = scipy.linalg.eigh(s1e)
    idx_s = np.argsort(e_s)[::-1][:nmo_ref]
    v_keep = v_s[:, idx_s]
    sqrt_e = np.sqrt(np.maximum(e_s[idx_s], 1e-14))
    x_can = v_keep / sqrt_e
    s_x = v_keep * sqrt_e
    dm_orth = s_x.T @ dm_tot @ s_x
    occ, u_mat = scipy.linalg.eigh(dm_orth)
    idx = np.argsort(occ)[::-1]
    c_uno = x_can @ u_mat[:, idx]

    nmo = c_uno.shape[1]
    _, nelec_b = mol.nelec
    ncore = nelec_b - npair
    if ncore < 0 or ncore + nopen + 2 * npair > nmo:
        raise ValueError(
            f"Invalid GVB partition for UNO: ncore={ncore}, nopen={nopen}, npair={npair}, nmo={nmo}"
        )
    if npair == 0:
        return c_uno.copy()

    c_core = c_uno[:, :ncore]
    c_a = c_uno[:, ncore : ncore + npair]
    c_open = c_uno[:, ncore + npair : ncore + npair + nopen]
    c_b = c_uno[:, ncore + npair + nopen : ncore + 2 * npair + nopen]
    c_vir = c_uno[:, ncore + 2 * npair + nopen :]

    m_spin = c_a.T @ s1e @ dm_spin @ s1e @ c_b
    u_sv, sigma, vt_sv = scipy.linalg.svd(m_spin)
    if np.max(sigma) > 1e-4:
        c_a_aligned = c_a @ u_sv
        c_b_aligned = c_b @ vt_sv.T
    else:
        c_a_aligned = c_a[:, ::-1]
        c_b_aligned = c_b

    cols = [c_core, c_open]
    for k in range(npair):
        cols.append(c_a_aligned[:, k : k + 1])
        cols.append(c_b_aligned[:, k : k + 1])
    cols.append(c_vir)
    return np.hstack(cols)


def lmo_init_guess(
    mf,
    npair: int,
    nopen: int | None = None,
    local_method: str = "pm",
    with_df=None,
) -> np.ndarray:
    """Construct localized bonding/antibonding paired initial guess (MOKIT ist=3 style).

    Pass ``with_df`` explicitly to build the exchange-pairing matrices with
    density fitting; when ``with_df is None``, exact two-electron integrals
    are used even if ``mf`` carries its own ``with_df``.
    """
    mol = mf.mol
    if nopen is None:
        nopen = mol.spin
    mo = np.asarray(mf.mo_coeff, dtype=float)
    if mo.ndim == 3:
        return uno_init_guess(mf, npair, nopen=nopen)
    nmo = mo.shape[1]
    _, nelec_b = mol.nelec
    ncore = nelec_b - npair
    if ncore < 0 or ncore + nopen + 2 * npair > nmo:
        raise ValueError(
            f"Invalid GVB partition: ncore={ncore}, nopen={nopen}, npair={npair}, nmo={nmo}"
        )
    if npair == 0:
        return mo.copy()

    n_inner = min(int(data.elements.chemcore(mol)), ncore)
    c_inner = mo[:, :n_inner]
    c_occ_val = mo[:, n_inner:nelec_b]
    c_open = mo[:, nelec_b : nelec_b + nopen]
    c_vir = mo[:, nelec_b + nopen :]

    def _localize(c_sub: np.ndarray, seed: int = 42) -> np.ndarray:
        if c_sub.shape[1] <= 1:
            return c_sub.copy()
        rng = np.random.default_rng(seed)
        rand_mat = rng.standard_normal((c_sub.shape[1], c_sub.shape[1]))
        u0 = scipy.linalg.expm(0.05 * (rand_mat - rand_mat.T))
        c_seed = c_sub @ u0
        method = local_method.lower()
        if method == "pm":
            loc = lo.PM(mol, c_seed)
            loc.init_guess = None
            loc.verbose = 0
            return loc.kernel()
        if method == "boys":
            loc = lo.Boys(mol, c_seed)
            loc.init_guess = None
            loc.verbose = 0
            return loc.kernel()
        raise ValueError(f"Unknown localization method: {local_method!r}")

    c_occ_loc = _localize(c_occ_val, seed=42)

    c_vir_cand = c_vir
    c_vir_extra = np.zeros((mo.shape[0], 0))
    try:
        pmol = lo.iao.reference_mol(mol)
        s12 = gto.intor_cross("int1e_ovlp", mol, pmol)
        s22 = pmol.intor_symmetric("int1e_ovlp")
        e2, v2 = scipy.linalg.eigh(s22)
        s22_inv_half = (v2 / np.sqrt(np.maximum(e2, 1e-12))) @ v2.T
        proj = c_vir.T @ s12 @ s22_inv_half
        u_v, sv, _ = scipy.linalg.svd(proj, full_matrices=True)
        n_val_vir = int(np.sum(sv > 0.3))
        if n_val_vir < npair:
            n_val_vir = int(np.sum(sv > 0.1))
        if n_val_vir >= npair:
            c_vir_cand = c_vir @ u_v[:, :n_val_vir]
            c_vir_extra = c_vir @ u_v[:, n_val_vir:]
    except Exception:
        c_vir_cand = c_vir
        c_vir_extra = np.zeros((mo.shape[0], 0))

    n_occ_l = c_occ_loc.shape[1]
    n_vir_c = c_vir_cand.shape[1]
    nao = mo.shape[0]
    use_df = with_df is not None
    if use_df and getattr(with_df, "_cderi", None) is None:
        with_df.build()

    def _exact_jk(dm, with_k: bool = True):
        if getattr(mf, "with_df", None) is not None:
            return scf_hf.get_jk(mol, dm, hermi=1, with_k=with_k)
        return mf.get_jk(mol, dm, hermi=1, with_k=with_k)

    if n_vir_c <= 80:
        if use_df:
            k_iab = np.zeros((n_occ_l, n_vir_c, n_vir_c), dtype=float)
            v_occ_q = []
            for eri1 in with_df.loop():
                chol_ao = lib.unpack_tril(eri1)
                naux_blk = chol_ao.shape[0]
                half_o = np.dot(chol_ao.reshape(-1, nao), c_occ_loc).reshape(
                    naux_blk, nao, n_occ_l
                )
                m_ov = np.einsum("qui,ua->qia", half_o, c_vir_cand)
                k_iab += np.einsum("qia,qib->iab", m_ov, m_ov)
                v_occ_q.append(np.einsum("ui,qui->qi", c_occ_loc, half_o))
            v_occ_all = np.vstack(v_occ_q)
        else:
            dm_occ = np.einsum("ui,vi->iuv", c_occ_loc, c_occ_loc)
            vj_occ, vk_occ = _exact_jk(dm_occ, with_k=True)
            k_iab = np.einsum("ua,iuv,vb->iab", c_vir_cand, vk_occ, c_vir_cand)

        npairs_m = min(n_occ_l, n_vir_c)
        if n_occ_l > n_vir_c:
            tr_k = np.einsum("iaa->i", k_iab)
            cand_o = np.argsort(-tr_k)[:npairs_m].tolist()
        else:
            cand_o = list(range(n_occ_l))

        k_sub = k_iab[cand_o]
        k_diag = np.diagonal(k_sub, axis1=1, axis2=2)
        r_idx, c_idx = scipy.optimize.linear_sum_assignment(-k_diag)
        matched_o = [cand_o[r] for r in r_idx]
        matched_v = c_idx.tolist()
        unmatched_v = [a for a in range(n_vir_c) if a not in set(matched_v)]
        v_order = matched_v + unmatched_v
        k_rot = k_iab[matched_o][:, v_order, :][:, :, v_order].copy()
        u_vir = np.eye(n_vir_c, dtype=float)

        for _ in range(40):
            max_ang = 0.0
            for p in range(npairs_m):
                for q in range(p + 1, n_vir_c):
                    a_pp = k_rot[p, p, p] - k_rot[p, q, q]
                    a_pq = k_rot[p, p, q]
                    if q < npairs_m:
                        a_pp -= k_rot[q, p, p] - k_rot[q, q, q]
                        a_pq -= k_rot[q, p, q]
                    th = 0.5 * float(np.arctan2(2.0 * a_pq, a_pp))
                    if abs(th) < 1e-10:
                        continue
                    if abs(th) > max_ang:
                        max_ang = abs(th)
                    cs, sn = np.cos(th), np.sin(th)
                    kp = k_rot[:, :, p].copy()
                    kq = k_rot[:, :, q].copy()
                    k_rot[:, :, p] = cs * kp + sn * kq
                    k_rot[:, :, q] = -sn * kp + cs * kq
                    kp = k_rot[:, p, :].copy()
                    kq = k_rot[:, q, :].copy()
                    k_rot[:, p, :] = cs * kp + sn * kq
                    k_rot[:, q, :] = -sn * kp + cs * kq
                    up = u_vir[:, p].copy()
                    uq = u_vir[:, q].copy()
                    u_vir[:, p] = cs * up + sn * uq
                    u_vir[:, q] = -sn * up + cs * uq
            if max_ang < 1e-8:
                break

        c_vir_cand = c_vir_cand[:, v_order] @ u_vir
        k_pair = np.array([k_rot[p, p, p] for p in range(npairs_m)], dtype=float)

        c_om = c_occ_loc[:, matched_o]
        c_vm = c_vir_cand[:, :npairs_m]
        if use_df:
            v_vm_q = []
            for eri1 in with_df.loop():
                chol_ao = lib.unpack_tril(eri1)
                naux_blk = chol_ao.shape[0]
                half_v = np.dot(chol_ao.reshape(-1, nao), c_vm).reshape(
                    naux_blk, nao, npairs_m
                )
                v_vm_q.append(np.einsum("ua,qua->qa", c_vm, half_v))
            v_vm = np.vstack(v_vm_q)
            v_om = v_occ_all[:, matched_o]
            j_ii = np.einsum("qi,qi->i", v_om, v_om)
            j_aa = np.einsum("qa,qa->a", v_vm, v_vm)
            j_ia = np.einsum("qi,qi->i", v_om, v_vm)
        else:
            vj_om = vj_occ[matched_o]
            j_ii = np.einsum("ui,iuv,vi->i", c_om, vj_om, c_om)
            j_ia = np.einsum("ua,auv,va->a", c_vm, vj_om, c_vm)
            dm_vm = np.einsum("ua,va->auv", c_vm, c_vm)
            vj_vm, _ = _exact_jk(dm_vm, with_k=False)
            j_aa = np.einsum("ua,auv,va->a", c_vm, vj_vm, c_vm)

        fock_ref = mf.get_fock()
        if fock_ref.ndim == 3:
            fock_ref = 0.5 * (fock_ref[0] + fock_ref[1])
        eps_i = np.einsum("ui,uv,vi->i", c_om, fock_ref, c_om)
        eps_a = np.einsum("ua,uv,va->a", c_vm, fock_ref, c_vm)
        gap = np.maximum(
            2.0 * (eps_a - eps_i) + j_aa + j_ii - 4.0 * j_ia + 2.0 * k_pair, 1e-4
        )
        cb_weight = np.sin(0.5 * np.arctan2(2.0 * k_pair, gap))
        top_order = np.argsort(-cb_weight)[:npair]
        sel_rows = np.array([matched_o[p] for p in top_order], dtype=int)
        sel_cols = np.array([int(p) for p in top_order], dtype=int)
    else:
        c_vir_cand = _localize(c_vir_cand, seed=137)
        if use_df:
            k_mat = np.zeros((n_occ_l, n_vir_c), dtype=float)
            for eri1 in with_df.loop():
                chol_ao = lib.unpack_tril(eri1)
                naux_blk = chol_ao.shape[0]
                half_o = np.dot(chol_ao.reshape(-1, nao), c_occ_loc).reshape(
                    naux_blk, nao, n_occ_l
                )
                m_ov = np.einsum("qui,ua->qia", half_o, c_vir_cand)
                k_mat += np.einsum("qia,qia->ia", m_ov, m_ov)
        else:
            dm_occ = np.einsum("ui,vi->iuv", c_occ_loc, c_occ_loc)
            _, vk_occ = _exact_jk(dm_occ, with_k=True)
            k_mat = np.einsum("ua,iuv,va->ia", c_vir_cand, vk_occ, c_vir_cand)

        fock_ref = mf.get_fock()
        if fock_ref.ndim == 3:
            fock_ref = 0.5 * (fock_ref[0] + fock_ref[1])
        eps_occ = np.einsum("ui,uv,vi->i", c_occ_loc, fock_ref, c_occ_loc)
        eps_vir = np.einsum("ua,uv,va->a", c_vir_cand, fock_ref, c_vir_cand)
        delta = np.maximum(eps_vir[None, :] - eps_occ[:, None], 0.05)
        score = np.sin(0.5 * np.arctan2(2.0 * k_mat, 2.0 * delta))
        row_ind, col_ind = scipy.optimize.linear_sum_assignment(-score)
        pair_scores = score[row_ind, col_ind]
        top_order = np.argsort(-pair_scores)[:npair]
        sel_rows = row_ind[top_order]
        sel_cols = col_ind[top_order]

    chosen_occ = set(sel_rows.tolist())
    chosen_vir = set(sel_cols.tolist())
    rem_occ = [i for i in range(n_occ_l) if i not in chosen_occ]
    rem_vir = [j for j in range(n_vir_c) if j not in chosen_vir]

    cols = [c_inner]
    if rem_occ:
        cols.append(c_occ_loc[:, rem_occ])
    cols.append(c_open)
    for r, c in zip(sel_rows, sel_cols):
        cols.append(c_occ_loc[:, r : r + 1])
        cols.append(c_vir_cand[:, c : c + 1])
    if rem_vir:
        cols.append(c_vir_cand[:, rem_vir])
    if c_vir_extra.shape[1] > 0:
        cols.append(c_vir_extra)
    return np.hstack(cols)


__all__ = [
    "canonical_init_guess",
    "uno_init_guess",
    "lmo_init_guess",
]
