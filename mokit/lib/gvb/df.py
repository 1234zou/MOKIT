"""Density-fitted (RI-JK) two-electron integral engine for GVB / GVB-PP.

Provides :class:`DensityFitting` (single-inheritance subclass of
:class:`~gvb.eris.ElectronRepulsionIntegrals`) and :func:`density_fit`:
- DF ``get_jk`` and DF 2e nuclear gradient contractions ``get_jk_deriv``
  (including auxiliary basis response).
- Automatic incore / outcore dispatch controlled by :func:`~gvb.eris.fits_incore`
  (or explicit ``incore=True/False``):
  - **Incore** (MO-ERI): overrides only ``_build_mo_eri`` to construct MO
    integrals from 3-center DF tensors and reuses 100% of the parent BLAS kernels.
  - **Outcore** (streaming rank-1/rank-2 DF): strictly bounded memory (zero
    ``(nshell, nao, nao)`` shell-matrix storage).
"""

from __future__ import annotations

import numpy as np
import scipy.linalg

from pyscf import df as pyscf_df
from pyscf import lib
from pyscf.ao2mo import _ao2mo
from pyscf.df.addons import predefined_auxbasis
from pyscf.df.grad import rhf as df_grhf

from . import eris


def df_blksize(nao: int, nocc_act: int, max_memory_mb: float) -> int:
    """Choose auxiliary-basis block size respecting ``max_memory``."""
    bytes_per_aux = 8.0 * (nao * nao + 2 * nao * max(nocc_act, 1))
    budget_bytes = max(32e6, 0.35 * max_memory_mb * 1e6)
    return max(16, int(budget_bytes // max(bytes_per_aux, 1.0)))


def _resolve_with_df(
    mf,
    mol,
    max_memory: float,
    stdout,
    verbose: int,
    auxbasis=None,
    with_df=None,
):
    """Resolve or construct a :class:`pyscf.df.DF` object without modifying ``mf``."""
    if getattr(mf, "only_dfj", False):
        raise NotImplementedError(
            "GVB does not support only_dfj=True (DF-J with exact-K). "
            "Use full density fitting (mf.density_fit()) or exact ERIs."
        )
    if with_df is not None:
        return with_df

    scf_df = getattr(mf, "with_df", None)
    if scf_df is not None and (auxbasis is None or auxbasis == scf_df.auxbasis):
        return scf_df

    if auxbasis is None and isinstance(mol.basis, str):
        auxbasis = predefined_auxbasis(mol, mol.basis, xc="HF")
    df_obj = pyscf_df.DF(mol, auxbasis)
    df_obj.max_memory = max_memory
    df_obj.stdout = stdout
    df_obj.verbose = verbose
    return df_obj


class DensityFitting(eris.ElectronRepulsionIntegrals):
    """Density-fitted (RI-JK) integral engine with automatic incore / outcore dispatch."""

    def __init__(
        self,
        gvb=None,
        with_df=None,
        mo_coeff: np.ndarray | None = None,
        h1e: np.ndarray | None = None,
        mf=None,
        mol=None,
        incore: bool | None = None,
    ):
        if with_df is not None:
            df_obj = with_df
        elif gvb is not None:
            df_obj = getattr(gvb, "with_df", None)
        elif mf is not None:
            df_obj = getattr(mf, "with_df", None)
        else:
            df_obj = None
        if df_obj is None:
            raise ValueError(
                "DensityFitting requires a DF object (pass with_df or call gvb.density_fit())."
            )
        self.with_df = df_obj
        super().__init__(
            gvb=gvb, mo_coeff=mo_coeff, h1e=h1e, mf=mf, mol=mol, incore=incore
        )

    def _init_empty_buffers(self) -> None:
        super()._init_empty_buffers()
        self.k_open: np.ndarray | None = None
        self.v_orb: np.ndarray | None = None
        self.m_pair_cross: np.ndarray | None = None
        self.half_cache: np.ndarray | None = None

    def _resolve_incore(self, nmo: int, incore: bool | None) -> bool:
        if not eris._has_dynamic_orbs(self.gvb):
            return False
        if incore is not None:
            return bool(incore)
        return eris.fits_incore(self.gvb, nmo)

    def get_jk(self, dm_shells: np.ndarray, hermi: int = 1):
        """Compute density-fitted J and K matrices for each shell density."""
        nshell = dm_shells.shape[0]
        nao = dm_shells.shape[1]
        if nshell == 0:
            empty = np.zeros((0, nao, nao), dtype=float)
            return empty, empty

        if self.gvb is not None:
            self.gvb._jk_calls += 1
            max_memory = self.gvb.max_memory
        else:
            max_memory = getattr(
                self._scf, "max_memory", getattr(self.mol, "max_memory", 4000.0)
            )
        with_df = self.with_df
        bytes_per_dm = 3 * 8 * nao * nao
        max_batch = max(1, int((0.4 * max_memory * 1e6) // max(bytes_per_dm, 1)))
        if nshell <= max_batch:
            vj, vk = with_df.get_jk(dm_shells, hermi=hermi)
            return np.asarray(vj, dtype=float), np.asarray(vk, dtype=float)

        vj = np.empty((nshell, nao, nao), dtype=float)
        vk = np.empty((nshell, nao, nao), dtype=float)
        for p0 in range(0, nshell, max_batch):
            p1 = min(nshell, p0 + max_batch)
            vj_blk, vk_blk = with_df.get_jk(dm_shells[p0:p1], hermi=hermi)
            vj[p0:p1] = vj_blk
            vk[p0:p1] = vk_blk
        return vj, vk

    def get_jk_deriv(
        self,
        grad_obj,
        dm_shells: np.ndarray,
        mo_coeff: np.ndarray,
        a_mat: np.ndarray,
        b_mat: np.ndarray,
    ):
        """Compute DF 2-electron integral derivative contractions and auxiliary response."""
        mol = grad_obj.mol
        nshell = dm_shells.shape[0]
        nao = dm_shells.shape[1]
        if nshell == 0:
            empty = np.zeros((0, 3, nao, nao), dtype=float)
            return empty, empty, None

        if getattr(self.with_df, "auxmol", None) is None:
            self.with_df.build()

        slices = self.gvb.get_shell_slices()
        nmo = mo_coeff.shape[1]
        mo_occ_list = []
        for sl in slices:
            occ_s = np.zeros(nmo, dtype=float)
            occ_s[sl] = 1.0
            mo_occ_list.append(occ_s)
        dm_tagged = lib.tag_array(
            dm_shells,
            mo_coeff=np.broadcast_to(mo_coeff, (nshell, nao, nmo)),
            mo_occ=np.asarray(mo_occ_list),
        )
        vj1, vk1 = df_grhf.get_jk(grad_obj, mol, dm_tagged)
        aux_resp = getattr(grad_obj, "auxbasis_response", True)
        if aux_resp and hasattr(vj1, "aux") and hasattr(vk1, "aux"):
            de_aux = 2.0 * (
                np.einsum("st,stax->ax", a_mat, vj1.aux)
                + np.einsum("st,stax->ax", b_mat, vk1.aux)
            )
        else:
            de_aux = None
        return vj1, vk1, de_aux

    def _build_mo_eri(self, mo_coeff: np.ndarray, h1e: np.ndarray) -> None:
        gvb = self.gvb
        gvb._jk_calls += 1
        nao, nmo = mo_coeff.shape
        p_off, nc_dyn, o0_dyn, p0_dyn, n_dyn, n_act, h_eff, e_core_const = (
            eris._prepare_dynamic_space(gvb, mo_coeff, h1e, eri_obj=self)
        )
        c_all = np.ascontiguousarray(mo_coeff)
        c_fortran = np.asarray(c_all, order="F")

        nao_pair = nao * (nao + 1) // 2
        nmo_pair = nmo * (nmo + 1) // 2
        n_dyn_pair = n_dyn * (n_dyn + 1) // 2
        tri_i, tri_j = np.tril_indices(n_dyn)

        with_df = self.with_df
        if getattr(with_df, "_cderi", None) is None:
            with_df.build()
        blksize = df_blksize(nao, nmo, gvb.max_memory)
        e1_tril = np.zeros((n_dyn_pair, nmo_pair), dtype=float)
        eri_prqs_2d = np.zeros((n_dyn * nmo, n_dyn * nmo), dtype=float)
        for eri1 in with_df.loop(blksize):
            eri1 = np.ascontiguousarray(eri1)
            naux_blk = eri1.shape[0]
            aosym = "s2" if (eri1.ndim == 2 and eri1.shape[1] == nao_pair) else "s1"
            chol_mo_tril = _ao2mo.nr_e2(
                eri1, c_fortran, (0, nmo, 0, nmo), aosym=aosym, mosym="s2"
            )
            half_mo = _ao2mo.nr_e2(
                eri1, c_fortran, (p_off, n_act, 0, nmo), aosym=aosym, mosym="s1"
            )
            half_pq_tril = np.ascontiguousarray(
                half_mo.reshape(naux_blk, n_dyn, nmo)[:, tri_i, p_off + tri_j]
            )
            e1_tril += half_pq_tril.T @ chol_mo_tril
            eri_prqs_2d += half_mo.T @ half_mo
        eri_prqs = eri_prqs_2d.reshape(n_dyn, nmo, n_dyn, nmo)

        self._pack_mo_eri(
            p_off,
            nc_dyn,
            o0_dyn,
            p0_dyn,
            n_dyn,
            e_core_const,
            c_all,
            h_eff,
            e1_tril,
            eri_prqs,
            mo_coeff,
            h1e,
        )

    def evaluate(
        self,
        gvb,
        mo_coeff: np.ndarray,
        h1e: np.ndarray,
        ci: np.ndarray | None = None,
        optimize_ci: bool = True,
    ) -> tuple[float, np.ndarray, bool, np.ndarray]:
        if self.gvb is None:
            self.gvb = gvb
            self._scf = gvb._scf
            self.mol = gvb.mol
        if self.incore is None:
            self.incore = self._resolve_incore(mo_coeff.shape[1], None)
        if self.incore:
            return super().evaluate(gvb, mo_coeff, h1e, ci=ci, optimize_ci=optimize_ci)
        return outcore_evaluate(
            gvb, mo_coeff, h1e, eris_obj=self, ci=ci, optimize_ci=optimize_ci
        )

    def diag_hess(self, gvb, mo_coeff: np.ndarray, ci: np.ndarray) -> np.ndarray:
        if self.incore:
            return super().diag_hess(gvb, mo_coeff, ci)
        return outcore_diag_hess(gvb, mo_coeff, ci, eris_obj=self)

    def gen_g_hop(
        self,
        gvb,
        mo_coeff: np.ndarray,
        h1e: np.ndarray,
        ci: np.ndarray,
        coupled_ci: bool = True,
    ):
        if self.incore:
            return super().gen_g_hop(gvb, mo_coeff, h1e, ci, coupled_ci=coupled_ci)
        return outcore_gen_g_hop(
            gvb, mo_coeff, h1e, ci, eris_obj=self, coupled_ci=coupled_ci
        )


def outcore_evaluate(
    gvb,
    mo_coeff: np.ndarray,
    h1e: np.ndarray,
    eris_obj: DensityFitting,
    ci: np.ndarray | None = None,
    optimize_ci: bool = True,
) -> tuple[float, np.ndarray, bool, np.ndarray]:
    """Rank-1 streaming DF evaluation: never forms pair-shell AO J/K arrays."""
    gvb._jk_calls += 1
    df_obj = eris_obj.with_df
    if getattr(df_obj, "_cderi", None) is None:
        df_obj.build()

    nao, nmo = mo_coeff.shape
    ncore = gvb.ncore
    nopen = gvb.nopen
    npair = gvb.npair
    pair_start = ncore + nopen
    n_act = pair_start + 2 * npair
    c_act = np.ascontiguousarray(mo_coeff[:, :n_act])
    c_pair = c_act[:, pair_start:]

    blksize = df_blksize(nao, n_act, gvb.max_memory)
    naux = df_obj.get_naoaux()
    half_bytes = 8 * naux * nao * n_act
    cache_half = half_bytes < 0.35 * gvb.max_memory * 1e6

    h_fixed_pp = (
        np.einsum("up,uv,vp->p", c_pair, h1e, c_pair) if npair > 0 else np.zeros(0)
    )
    j_pq = np.zeros((2 * npair, 2 * npair), dtype=float)
    k_pq = np.zeros((2 * npair, 2 * npair), dtype=float)
    v_orb = np.empty((naux, n_act), dtype=float)
    m_pair_cross = np.empty((naux, npair), dtype=float)
    half_cache = np.empty((naux, nao, n_act), dtype=float) if cache_half else None

    q0 = 0
    for eri1 in df_obj.loop(blksize):
        chol_ao = lib.unpack_tril(eri1)
        naux_blk = chol_ao.shape[0]
        q1 = q0 + naux_blk
        half_act = np.dot(chol_ao.reshape(-1, nao), c_act).reshape(naux_blk, nao, n_act)
        if cache_half:
            half_cache[q0:q1] = half_act

        v_blk = np.einsum("up,qup->qp", c_act, half_act)
        v_orb[q0:q1] = v_blk

        if npair > 0:
            half_pair = half_act[:, :, pair_start:]
            v_pair = v_blk[:, pair_start:]
            j_pq += v_pair.T @ v_pair
            mo_pair_chol = np.einsum("ui,quj->qij", c_pair, half_pair)
            k_pq += np.einsum("qij,qij->ij", mo_pair_chol, mo_pair_chol)
            for k in range(npair):
                m_pair_cross[q0:q1, k] = mo_pair_chol[:, 2 * k, 2 * k + 1]

            if ncore > 0:
                v_core = np.sum(v_blk[:, :ncore], axis=1)
                j_cp = v_core @ v_pair
                mo_core_pair = np.einsum("ui,qup->qip", c_act[:, :ncore], half_pair)
                k_cp = np.einsum("qip,qip->p", mo_core_pair, mo_core_pair)
                h_fixed_pp += 2.0 * j_cp - k_cp
            if nopen > 0:
                v_open = np.sum(v_blk[:, ncore:pair_start], axis=1)
                j_op = v_open @ v_pair
                mo_open_pair = np.einsum(
                    "ui,qup->qip", c_act[:, ncore:pair_start], half_pair
                )
                k_op = np.einsum("qip,qip->p", mo_open_pair, mo_open_pair)
                h_fixed_pp += 0.5 * (2.0 * j_op - k_op)
        q0 = q1

    if optimize_ci:
        ci, ci_conv = gvb._solve_pair_ci_from_mo(h_fixed_pp, j_pq, k_pq, ci=ci)
    else:
        ci = np.zeros((0, 2), dtype=float) if npair == 0 else np.asarray(ci, dtype=float)
        ci_conv = True

    f_occ, a_mat, b_mat = gvb.get_couplings(ci)
    f_orb = np.empty(n_act, dtype=float)
    if ncore > 0:
        f_orb[:ncore] = 1.0
    if nopen > 0:
        f_orb[ncore:pair_start] = 0.5
    if npair > 0:
        f_orb[pair_start::2] = ci[:, 0] ** 2
        f_orb[pair_start + 1 :: 2] = ci[:, 1] ** 2

    v_tot_q = v_orb @ f_orb

    nao_pair = nao * (nao + 1) // 2
    j_tot_tril = np.zeros(nao_pair, dtype=float)
    j_tot_full = None
    k_tot = np.zeros((nao, nao), dtype=float)
    k_open = np.zeros((nao, nao), dtype=float) if nopen > 0 else None
    pair_corr_fc = np.zeros((nao, 2 * npair), dtype=float)

    if npair > 0:
        fa_arr = ci[:, 0] ** 2
        fb_arr = ci[:, 1] ** 2
        cab_arr = ci[:, 0] * ci[:, 1]
        c_a1 = fa_arr * (1.0 - fa_arr)
        c_b1 = fb_arr * (1.0 - fb_arr)
        c_ab_j = -2.0 * fa_arr * fb_arr
        c_ab_k = fa_arr * fb_arr + cab_arr

    sqrt_f = np.sqrt(np.maximum(f_orb, 0.0))
    q0 = 0
    for eri1 in df_obj.loop(blksize):
        naux_blk = eri1.shape[0]
        q1 = q0 + naux_blk
        is_tril = eri1.ndim == 2 and eri1.shape[1] == nao_pair
        if is_tril:
            j_tot_tril += v_tot_q[q0:q1] @ eri1
            if cache_half:
                half_act = half_cache[q0:q1]
            else:
                chol_ao = lib.unpack_tril(eri1)
                half_act = np.dot(chol_ao.reshape(-1, nao), c_act).reshape(
                    naux_blk, nao, n_act
                )
        else:
            chol_ao = eri1.reshape(naux_blk, nao, nao)
            if j_tot_full is None:
                j_tot_full = np.zeros((nao, nao), dtype=float)
            j_tot_full += np.tensordot(v_tot_q[q0:q1], chol_ao, axes=([0], [0]))
            half_act = (
                half_cache[q0:q1]
                if cache_half
                else np.dot(chol_ao.reshape(-1, nao), c_act).reshape(
                    naux_blk, nao, n_act
                )
            )

        half_weighted = half_act * sqrt_f[None, None, :]
        half_weighted_2d = half_weighted.transpose(1, 0, 2).reshape(nao, -1)
        k_tot += half_weighted_2d @ half_weighted_2d.T

        if nopen > 0:
            half_open_2d = (
                half_act[:, :, ncore:pair_start].transpose(1, 0, 2).reshape(nao, -1)
            )
            k_open += half_open_2d @ half_open_2d.T

        if npair > 0:
            v_a = v_orb[q0:q1, pair_start::2]
            v_b = v_orb[q0:q1, pair_start + 1 :: 2]
            m_ab = m_pair_cross[q0:q1]
            half_a = half_act[:, :, pair_start::2]
            half_b = half_act[:, :, pair_start + 1 :: 2]

            wa1 = v_a * c_a1[None, :] + v_b * c_ab_j[None, :]
            wa2 = m_ab * c_ab_k[None, :]
            wb1 = v_b * c_b1[None, :] + v_a * c_ab_j[None, :]
            pair_corr_fc[:, 0::2] += np.einsum("qk,quk->uk", wa1, half_a) + np.einsum(
                "qk,quk->uk", wa2, half_b
            )
            pair_corr_fc[:, 1::2] += np.einsum("qk,quk->uk", wb1, half_b) + np.einsum(
                "qk,quk->uk", wa2, half_a
            )
        q0 = q1

    j_tot = lib.unpack_tril(j_tot_tril) if j_tot_full is None else j_tot_full

    f_tot = h1e + 2.0 * j_tot - k_tot
    fc_tot = f_tot @ c_act

    w_mat = np.zeros((nmo, nmo), dtype=float)
    if ncore > 0:
        w_mat[:, :ncore] = mo_coeff.T @ fc_tot[:, :ncore]
    if nopen > 0:
        w_mat[:, ncore:pair_start] = mo_coeff.T @ (
            0.5 * fc_tot[:, ncore:pair_start]
            - 0.25 * (k_open @ c_act[:, ncore:pair_start])
        )
    if npair > 0:
        fp_c = fc_tot[:, pair_start:] * f_orb[None, pair_start:] + pair_corr_fc
        w_mat[:, pair_start:n_act] = mo_coeff.T @ fp_c

    h_diag_act = np.einsum("up,uv,vp->p", c_act, h1e, c_act)
    e_elec = float(np.dot(f_orb, h_diag_act) + np.sum(np.diag(w_mat)[:n_act]))
    g_orb = gvb.get_grad(mo_coeff, w_mat=w_mat)

    eris_obj.f_tot = f_tot
    eris_obj.k_open = k_open
    eris_obj.h_fixed_pp = h_fixed_pp
    eris_obj.j_pq = j_pq
    eris_obj.k_pq = k_pq
    eris_obj.v_orb = v_orb
    eris_obj.m_pair_cross = m_pair_cross
    eris_obj.half_cache = half_cache
    eris_obj.w_mat = w_mat
    return e_elec, ci, bool(ci_conv), g_orb


def outcore_diag_hess(
    gvb, mo_coeff: np.ndarray, ci: np.ndarray, eris_obj: DensityFitting
) -> np.ndarray:
    """Exact orbital Hessian diagonal (Fock + 2e response) from DF 3-center tensors."""
    df_obj = eris_obj.with_df
    nao, nmo = mo_coeff.shape
    ncore, nopen, npair = gvb.ncore, gvb.nopen, gvb.npair
    pair_start = ncore + nopen
    n_act = pair_start + 2 * npair
    s_core, s_open, s_pair0 = gvb._shell_layout()
    f_occ, a_mat, b_mat = gvb.get_couplings(ci)
    nshell = len(f_occ)

    d_tot = np.einsum("ur,ur->r", mo_coeff, eris_obj.f_tot @ mo_coeff)
    diag_f = np.zeros((nshell + 1, nmo), dtype=float)
    if s_core is not None:
        diag_f[s_core] = d_tot
    if s_open is not None:
        d_ko = np.einsum("ur,ur->r", mo_coeff, eris_obj.k_open @ mo_coeff)
        diag_f[s_open] = 0.5 * d_tot - 0.25 * d_ko

    frz = min(int(gvb.frozen), ncore)
    if npair > 0:
        blksize = df_blksize(nao, nmo, gvb.max_memory)
        half_cache = eris_obj.half_cache
        v_orb = eris_obj.v_orb
        n_free = n_act - frz
        j_pr = np.zeros((n_free, nmo), dtype=float)
        k_pr = np.zeros((n_free, nmo), dtype=float)
        q0 = 0
        for eri1 in df_obj.loop(blksize):
            chol_ao = lib.unpack_tril(eri1)
            naux_blk = chol_ao.shape[0]
            q1 = q0 + naux_blk
            half_mo = np.dot(chol_ao.reshape(-1, nao), mo_coeff).reshape(
                naux_blk, nao, nmo
            )
            d_r = np.einsum("ur,qur->qr", mo_coeff, half_mo)
            j_pr += v_orb[q0:q1, frz:n_act].T @ d_r

            half_free = (
                half_cache[q0:q1, :, frz:n_act]
                if half_cache is not None
                else half_mo[:, :, frz:n_act]
            )
            half_free_t = half_free.transpose(0, 2, 1).reshape(-1, nao)
            mo_free_chol = (half_free_t @ mo_coeff).reshape(naux_blk, n_free, nmo)
            k_pr += np.einsum("qpr,qpr->pr", mo_free_chol, mo_free_chol)
            q0 = q1

        pf = pair_start - frz
        for k in range(npair):
            sa = s_pair0 + 2 * k
            sb = sa + 1
            ia, ib = pf + 2 * k, pf + 2 * k + 1
            fa, fb = f_occ[sa], f_occ[sb]
            cab = ci[k, 0] * ci[k, 1]
            diag_f[sa] = (
                fa * d_tot
                + fa * (1.0 - 2.0 * fa) * j_pr[ia]
                + (fa * fa) * k_pr[ia]
                - (2.0 * fa * fb) * j_pr[ib]
                + (fa * fb + cab) * k_pr[ib]
            )
            diag_f[sb] = (
                fb * d_tot
                + fb * (1.0 - 2.0 * fb) * j_pr[ib]
                + (fb * fb) * k_pr[ib]
                - (2.0 * fa * fb) * j_pr[ia]
                + (fa * fb + cab) * k_pr[ia]
            )
    else:
        j_pr = None
        k_pr = None

    ids = gvb.shell_ids(nmo)
    rows, cols = gvb.uniq_var_indices(nmo)
    sp = ids[cols]
    sr = ids[rows]
    h_diag = 4.0 * (
        diag_f[sp, rows] - diag_f[sp, cols] + diag_f[sr, cols] - diag_f[sr, rows]
    )
    if j_pr is not None:
        a_pad = np.zeros((nshell + 1, nshell + 1), dtype=float)
        b_pad = np.zeros((nshell + 1, nshell + 1), dtype=float)
        a_pad[:nshell, :nshell] = a_mat
        b_pad[:nshell, :nshell] = b_mat
        alpha = a_pad[sp, sp] - 2.0 * a_pad[sp, sr] + a_pad[sr, sr]
        beta = b_pad[sp, sp] - 2.0 * b_pad[sp, sr] + b_pad[sr, sr]
        p_idx = cols - frz
        h_diag += 4.0 * (
            (2.0 * alpha + beta) * k_pr[p_idx, rows] + beta * j_pr[p_idx, rows]
        )
    return h_diag


def outcore_gen_g_hop(
    gvb,
    mo_coeff: np.ndarray,
    h1e: np.ndarray,
    ci: np.ndarray,
    eris_obj: DensityFitting,
    coupled_ci: bool = True,
):
    """Exact coupled orbital-CI Hessian-vector product via rank-2 DF streaming."""
    df_obj = eris_obj.with_df
    nao, nmo = mo_coeff.shape
    ncore, nopen, npair = gvb.ncore, gvb.nopen, gvb.npair
    pair_start = ncore + nopen
    n_act = pair_start + 2 * npair
    c_act = np.ascontiguousarray(mo_coeff[:, :n_act])

    f_orb = np.empty(n_act, dtype=float)
    if ncore > 0:
        f_orb[:ncore] = 1.0
    if nopen > 0:
        f_orb[ncore:pair_start] = 0.5
    if npair > 0:
        f_orb[pair_start::2] = ci[:, 0] ** 2
        f_orb[pair_start + 1 :: 2] = ci[:, 1] ** 2

    f_tot = eris_obj.f_tot
    k_open = eris_obj.k_open
    w_mat = eris_obj.w_mat
    w_sym = w_mat + w_mat.T
    g_orb = gvb.get_grad(mo_coeff, w_mat=w_mat)
    v_orb = eris_obj.v_orb
    m_pair_cross = eris_obj.m_pair_cross
    half_cache = eris_obj.half_cache
    blksize = df_blksize(nao, n_act, gvb.max_memory)
    rows, cols = gvb.uniq_var_indices(nmo)
    h_diag = outcore_diag_hess(gvb, mo_coeff, ci, eris_obj=eris_obj)

    h_tt_inv = None
    if npair > 0:
        fa_arr = ci[:, 0] ** 2
        fb_arr = ci[:, 1] ** 2
        cab_arr = ci[:, 0] * ci[:, 1]
        c_a_1m2f = fa_arr * (1.0 - 2.0 * fa_arr)
        c_b_1m2f = fb_arr * (1.0 - 2.0 * fb_arr)
        c_fa2 = fa_arr * fa_arr
        c_fb2 = fb_arr * fb_arr
        c_2fafb = 2.0 * fa_arr * fb_arr
        c_ab_k = fa_arr * fb_arr + cab_arr
        fc_tot_p = f_tot @ c_act[:, pair_start:]
        if coupled_ci:
            h_tt = gvb._build_h_tt(
                eris_obj.h_fixed_pp, eris_obj.j_pq, eris_obj.k_pq, ci
            )
            eig_t, vec_t = scipy.linalg.eigh(h_tt)
            inv_e = np.where(eig_t > 1e-8, 1.0 / np.where(eig_t > 1e-8, eig_t, 1.0), 0.0)
            h_tt_inv = (vec_t * inv_e) @ vec_t.T

    frz = min(int(gvb.frozen), ncore)
    n_free = n_act - frz
    nao_pair = nao * (nao + 1) // 2

    def hop(x_vec: np.ndarray) -> np.ndarray:
        gvb._jk_calls += 1
        kappa = np.zeros((nmo, nmo), dtype=float)
        kappa[rows, cols] = x_vec
        kappa[cols, rows] = -x_vec
        u_free = np.ascontiguousarray(mo_coeff @ kappa[:, frz:n_act])
        u_act = np.zeros((nao, n_act), dtype=float)
        u_act[:, frz:] = u_free

        dj_tot_tril = np.zeros(nao_pair, dtype=float)
        dj_tot_full = None
        dk_tot = np.zeros((nao, nao), dtype=float)
        dk_open = np.zeros((nao, nao), dtype=float) if nopen > 0 else None
        pair_y_corr = np.zeros((nao, 2 * npair), dtype=float)
        pair_wdot_corr = np.zeros((nao, 2 * npair), dtype=float)
        u_j_c = np.zeros(2 * npair, dtype=float)
        u_gself_c = np.zeros(2 * npair, dtype=float)
        c_dgself_c = np.zeros(2 * npair, dtype=float)
        dk_ab_arr = np.zeros(npair, dtype=float)

        q0 = 0
        for eri1 in df_obj.loop(blksize):
            naux_blk = eri1.shape[0]
            q1 = q0 + naux_blk
            is_tril = eri1.ndim == 2 and eri1.shape[1] == nao_pair
            chol_ao = (
                lib.unpack_tril(eri1)
                if is_tril
                else eri1.reshape(naux_blk, nao, nao)
            )
            half_act = (
                half_cache[q0:q1]
                if half_cache is not None
                else np.dot(chol_ao.reshape(-1, nao), c_act).reshape(
                    naux_blk, nao, n_act
                )
            )
            half_u_free = np.dot(chol_ao.reshape(-1, nao), u_free).reshape(
                naux_blk, nao, n_free
            )

            dv_free = 2.0 * np.einsum("up,qup->qp", u_free, half_act[:, :, frz:])
            dv_tot_q = dv_free @ f_orb[frz:]
            if is_tril:
                dj_tot_tril += dv_tot_q @ eri1
            else:
                if dj_tot_full is None:
                    dj_tot_full = np.zeros((nao, nao), dtype=float)
                dj_tot_full += np.tensordot(dv_tot_q, chol_ao, axes=([0], [0]))

            half_u_weighted = (
                (half_u_free * f_orb[None, None, frz:])
                .transpose(1, 0, 2)
                .reshape(nao, -1)
            )
            half_free_2d = (
                half_act[:, :, frz:].transpose(1, 0, 2).reshape(nao, -1)
            )
            dkt_half = half_u_weighted @ half_free_2d.T
            dk_tot += dkt_half + dkt_half.T

            if nopen > 0:
                o0 = ncore - frz
                o1 = pair_start - frz
                half_u_open = (
                    half_u_free[:, :, o0:o1].transpose(1, 0, 2).reshape(nao, -1)
                )
                half_open = (
                    half_act[:, :, ncore:pair_start]
                    .transpose(1, 0, 2)
                    .reshape(nao, -1)
                )
                dko_half = half_u_open @ half_open.T
                dk_open += dko_half + dko_half.T

            if npair > 0:
                pf = pair_start - frz
                va = v_orb[q0:q1, pair_start::2]
                vb = v_orb[q0:q1, pair_start + 1 :: 2]
                dva = dv_free[:, pf::2]
                dvb = dv_free[:, pf + 1 :: 2]
                mab = m_pair_cross[q0:q1]

                half_a = half_act[:, :, pair_start::2]
                half_b = half_act[:, :, pair_start + 1 :: 2]
                half_ua = half_u_free[:, :, pf::2]
                half_ub = half_u_free[:, :, pf + 1 :: 2]
                ca_v = c_act[:, pair_start::2]
                cb_v = c_act[:, pair_start + 1 :: 2]
                ua_v = u_act[:, pair_start::2]
                ub_v = u_act[:, pair_start + 1 :: 2]

                ua_half_a = 0.5 * dva
                ub_half_b = 0.5 * dvb
                ua_half_b = np.einsum("uk,quk->qk", ua_v, half_b)
                ub_half_a = np.einsum("uk,quk->qk", ub_v, half_a)
                ca_half_ub = np.einsum("uk,quk->qk", ca_v, half_ub)
                cb_half_ua = np.einsum("uk,quk->qk", cb_v, half_ua)

                pair_y_corr[:, 0::2] += (
                    np.einsum(
                        "qk,quk->uk",
                        va * c_a_1m2f[None, :] - vb * c_2fafb[None, :],
                        half_ua,
                    )
                    + np.einsum("qk,quk->uk", ua_half_a * c_fa2[None, :], half_a)
                    + np.einsum("qk,quk->uk", ua_half_b * c_ab_k[None, :], half_b)
                )
                pair_y_corr[:, 1::2] += (
                    np.einsum(
                        "qk,quk->uk",
                        vb * c_b_1m2f[None, :] - va * c_2fafb[None, :],
                        half_ub,
                    )
                    + np.einsum("qk,quk->uk", ub_half_b * c_fb2[None, :], half_b)
                    + np.einsum("qk,quk->uk", ub_half_a * c_ab_k[None, :], half_a)
                )

                pair_wdot_corr[:, 0::2] += (
                    np.einsum(
                        "qk,quk->uk",
                        dva * c_a_1m2f[None, :]
                        + ua_half_a * c_fa2[None, :]
                        - dvb * c_2fafb[None, :],
                        half_a,
                    )
                    + np.einsum("qk,quk->uk", va * c_fa2[None, :], half_ua)
                    + np.einsum("qk,quk->uk", mab * c_ab_k[None, :], half_ub)
                    + np.einsum("qk,quk->uk", ca_half_ub * c_ab_k[None, :], half_b)
                )
                pair_wdot_corr[:, 1::2] += (
                    np.einsum(
                        "qk,quk->uk",
                        dvb * c_b_1m2f[None, :]
                        + ub_half_b * c_fb2[None, :]
                        - dva * c_2fafb[None, :],
                        half_b,
                    )
                    + np.einsum("qk,quk->uk", vb * c_fb2[None, :], half_ub)
                    + np.einsum("qk,quk->uk", mab * c_ab_k[None, :], half_ua)
                    + np.einsum("qk,quk->uk", cb_half_ua * c_ab_k[None, :], half_a)
                )

                if h_tt_inv is not None:
                    va_ua_half_a = np.einsum("qk,qk->k", va, ua_half_a)
                    vb_ub_half_b = np.einsum("qk,qk->k", vb, ub_half_b)
                    vb_ua_half_a = np.einsum("qk,qk->k", vb, ua_half_a)
                    va_ub_half_b = np.einsum("qk,qk->k", va, ub_half_b)
                    mab_ua_half_b = np.einsum("qk,qk->k", mab, ua_half_b)
                    mab_ub_half_a = np.einsum("qk,qk->k", mab, ub_half_a)
                    dvb_va = np.einsum("qk,qk->k", dvb, va)
                    dva_vb = np.einsum("qk,qk->k", dva, vb)
                    mab_ca_half_ub = np.einsum("qk,qk->k", mab, ca_half_ub)
                    mab_cb_half_ua = np.einsum("qk,qk->k", mab, cb_half_ua)

                    u_j_c[0::2] += va_ua_half_a
                    u_j_c[1::2] += vb_ub_half_b
                    u_gself_c[0::2] += fa_arr * va_ua_half_a + fb_arr * (
                        2.0 * vb_ua_half_a - mab_ua_half_b
                    )
                    u_gself_c[1::2] += fb_arr * vb_ub_half_b + fa_arr * (
                        2.0 * va_ub_half_b - mab_ub_half_a
                    )
                    c_dgself_c[0::2] += 2.0 * fa_arr * va_ua_half_a + 2.0 * fb_arr * (
                        dvb_va - mab_ca_half_ub
                    )
                    c_dgself_c[1::2] += 2.0 * fb_arr * vb_ub_half_b + 2.0 * fa_arr * (
                        dva_vb - mab_cb_half_ua
                    )
                    dk_ab_arr += 2.0 * (mab_ua_half_b + mab_ub_half_a)
            q0 = q1

        dj_tot = lib.unpack_tril(dj_tot_tril) if dj_tot_full is None else dj_tot_full
        dg_tot = 2.0 * dj_tot - dk_tot

        fu_tot = f_tot @ u_act
        y_mat = np.zeros((nmo, nmo), dtype=float)
        if ncore > 0:
            y_mat[:, :ncore] = mo_coeff.T @ fu_tot[:, :ncore]
        if nopen > 0:
            y_mat[:, ncore:pair_start] = mo_coeff.T @ (
                0.5 * fu_tot[:, ncore:pair_start]
                - 0.25 * (k_open @ u_act[:, ncore:pair_start])
            )
        if npair > 0:
            y_mat[:, pair_start:n_act] = mo_coeff.T @ (
                fu_tot[:, pair_start:] * f_orb[None, pair_start:] + pair_y_corr
            )

        dgc_tot = dg_tot @ c_act
        w_dot = np.zeros((nmo, nmo), dtype=float)
        if ncore > 0:
            w_dot[:, :ncore] = mo_coeff.T @ dgc_tot[:, :ncore]
        if nopen > 0:
            w_dot[:, ncore:pair_start] = mo_coeff.T @ (
                0.5 * dgc_tot[:, ncore:pair_start]
                - 0.25 * (dk_open @ c_act[:, ncore:pair_start])
            )
        if npair > 0:
            w_dot[:, pair_start:n_act] = mo_coeff.T @ (
                dgc_tot[:, pair_start:] * f_orb[None, pair_start:] + pair_wdot_corr
            )

        if h_tt_inv is not None:
            ua_ftot_ca = np.einsum("up,up->p", u_act[:, pair_start:], fc_tot_p)
            ca_dgtot_ca = np.einsum(
                "up,up->p", c_act[:, pair_start:], dgc_tot[:, pair_start:]
            )
            dh_pp = 4.0 * (ua_ftot_ca - u_gself_c + u_j_c) + 2.0 * (
                ca_dgtot_ca - c_dgself_c
            )
            rhs = 2.0 * cab_arr * (dh_pp[1::2] - dh_pp[0::2]) + 2.0 * (
                fa_arr - fb_arr
            ) * dk_ab_arr

            dtheta = -(h_tt_inv @ rhs)
            delta_f = 2.0 * cab_arr * dtheta
            df_orb = np.zeros(n_act, dtype=float)
            df_orb[pair_start::2] = -delta_f
            df_orb[pair_start + 1 :: 2] = +delta_f
            dcab_arr = (fa_arr - fb_arr) * dtheta
            dfa_arr = -delta_f
            dfb_arr = +delta_f
            d_fafb = dfa_arr * fb_arr + fa_arr * dfb_arr

            dv_ci_q = v_orb @ df_orb
            dj_ci_tril = np.zeros(nao_pair, dtype=float)
            dj_ci_full = None
            dk_ci_tot = np.zeros((nao, nao), dtype=float)
            pair_ci_corr = np.zeros((nao, 2 * npair), dtype=float)
            q0 = 0
            for eri1 in df_obj.loop(blksize):
                naux_blk = eri1.shape[0]
                q1 = q0 + naux_blk
                is_tril = eri1.ndim == 2 and eri1.shape[1] == nao_pair
                if is_tril:
                    dj_ci_tril += dv_ci_q[q0:q1] @ eri1
                    if half_cache is not None:
                        half_pair = half_cache[q0:q1, :, pair_start:]
                    else:
                        chol_ao = lib.unpack_tril(eri1)
                        half_pair = np.dot(
                            chol_ao.reshape(-1, nao), c_act[:, pair_start:]
                        ).reshape(naux_blk, nao, 2 * npair)
                else:
                    chol_ao = eri1.reshape(naux_blk, nao, nao)
                    if dj_ci_full is None:
                        dj_ci_full = np.zeros((nao, nao), dtype=float)
                    dj_ci_full += np.tensordot(dv_ci_q[q0:q1], chol_ao, axes=([0], [0]))
                    half_pair = (
                        half_cache[q0:q1, :, pair_start:]
                        if half_cache is not None
                        else np.dot(
                            chol_ao.reshape(-1, nao), c_act[:, pair_start:]
                        ).reshape(naux_blk, nao, 2 * npair)
                    )

                half_pair_weighted = (
                    (half_pair * df_orb[None, None, pair_start:])
                    .transpose(1, 0, 2)
                    .reshape(nao, -1)
                )
                half_pair_2d = half_pair.transpose(1, 0, 2).reshape(nao, -1)
                dk_ci_tot += half_pair_weighted @ half_pair_2d.T

                va = v_orb[q0:q1, pair_start::2]
                vb = v_orb[q0:q1, pair_start + 1 :: 2]
                mab = m_pair_cross[q0:q1]
                half_a = half_pair[:, :, 0::2]
                half_b = half_pair[:, :, 1::2]
                wa1 = (
                    va * (dfa_arr * (1.0 - 2.0 * fa_arr))[None, :]
                    - vb * (2.0 * d_fafb)[None, :]
                )
                wa2 = mab * (d_fafb + dcab_arr)[None, :]
                wb1 = (
                    vb * (dfb_arr * (1.0 - 2.0 * fb_arr))[None, :]
                    - va * (2.0 * d_fafb)[None, :]
                )
                pair_ci_corr[:, 0::2] += np.einsum("qk,quk->uk", wa1, half_a) + np.einsum(
                    "qk,quk->uk", wa2, half_b
                )
                pair_ci_corr[:, 1::2] += np.einsum("qk,quk->uk", wb1, half_b) + np.einsum(
                    "qk,quk->uk", wa2, half_a
                )
                q0 = q1

            dj_ci = lib.unpack_tril(dj_ci_tril) if dj_ci_full is None else dj_ci_full
            dg_ci_tot = 2.0 * dj_ci - dk_ci_tot

            dgc_ci = dg_ci_tot @ c_act
            if ncore > 0:
                w_dot[:, :ncore] += mo_coeff.T @ dgc_ci[:, :ncore]
            if nopen > 0:
                w_dot[:, ncore:pair_start] += mo_coeff.T @ (
                    0.5 * dgc_ci[:, ncore:pair_start]
                )
            w_dot[:, pair_start:n_act] += mo_coeff.T @ (
                fc_tot_p * df_orb[None, pair_start:]
                + dgc_ci[:, pair_start:] * f_orb[None, pair_start:]
                + pair_ci_corr
            )

        h_mat = (
            4.0 * (y_mat - y_mat.T)
            - 2.0 * (kappa @ w_sym + w_sym @ kappa)
            + 4.0 * (w_dot - w_dot.T)
        )
        return h_mat[rows, cols].copy()

    return g_orb, hop, h_diag


def density_fit(gvb_obj, auxbasis=None, with_df=None):
    """Return a shallow copy of ``gvb_obj`` configured with density fitting (RI-JK)."""
    df_obj = _resolve_with_df(
        gvb_obj._scf,
        gvb_obj.mol,
        gvb_obj.max_memory,
        gvb_obj.stdout,
        gvb_obj.verbose,
        auxbasis=auxbasis,
        with_df=with_df,
    )
    obj = gvb_obj.copy()
    obj.with_df = df_obj
    obj._eris_core_cache = None
    return obj


__all__ = [
    "DensityFitting",
    "df_blksize",
    "outcore_evaluate",
    "outcore_diag_hess",
    "outcore_gen_g_hop",
    "density_fit",
]
