"""Exact two-electron integral engine for GVB / GVB-PP (zero DF dependencies).

Provides :class:`ElectronRepulsionIntegrals`, which handles:
- Exact ``get_jk`` (bypassing ``_scf.with_df`` when present) and exact 2e
  nuclear gradient contractions ``get_jk_deriv``.
- Automatic incore / outcore dispatch controlled by ``_scf._eri`` and
  :func:`fits_incore` (or explicit ``incore=True/False``):
  - **Incore** (MO-basis ERI): PySCF C-accelerated ``ao2mo.incore.half_e1`` /
    ``_ao2mo.nr_e2`` and an idempotent BLAS response kernel
    ``m_tot[(q,r),(p,t)] = 4(qr|pt) - (pq|rt) - (pr|qt)``.
  - **Outcore** (shared-Fock direct AO): avoids ``O(nshell * nao^2)`` shell-Fock
    arrays.
"""

from __future__ import annotations

import numpy as np
import scipy.linalg

from pyscf import ao2mo, lib
from pyscf.ao2mo import _ao2mo
from pyscf.grad import rhf as grhf
from pyscf.scf import hf as scf_hf


def _has_dynamic_orbs(gvb) -> bool:
    nc_fold = gvb.ncore if (int(gvb.frozen) >= gvb.ncore and gvb.ncore > 0) else 0
    return (gvb.ncore - nc_fold) + gvb.nopen + 2 * gvb.npair > 0


def fits_incore(gvb, nmo: int) -> bool:
    """Return True if the compact MO-ERI / ``m_tot`` representation fits in RAM."""
    if not getattr(gvb, "use_mo_eri", True):
        return False
    nc_fold = gvb.ncore if (int(gvb.frozen) >= gvb.ncore and gvb.ncore > 0) else 0
    n_dyn = (gvb.ncore - nc_fold) + gvb.nopen + 2 * gvb.npair
    if n_dyn == 0:
        return False
    need_bytes = 2.0 * 8.0 * (n_dyn**2) * (nmo**2)
    return need_bytes < 0.55 * gvb.max_memory * 1e6


def frozen_core_eff(gvb, mo_coeff: np.ndarray, h1e: np.ndarray, eri_obj=None):
    """Return ``(h_eff, e_core_const)`` when all doubly occupied core MOs are frozen."""
    c_core = mo_coeff[:, : gvb.ncore]
    cache = gvb._eris_core_cache
    if (
        cache is not None
        and cache[0] == id(h1e)
        and cache[1].shape == c_core.shape
        and np.array_equal(cache[1], c_core)
    ):
        return cache[2], cache[3]
    dm_core = c_core @ c_core.T
    if eri_obj is not None:
        vj_c, vk_c = eri_obj.get_jk(dm_core[None], hermi=1)
    else:
        vj_c, vk_c = gvb.get_jk(dm_core[None], hermi=1)
    h_eff = h1e + 2.0 * vj_c[0] - vk_c[0]
    e_core_const = float(np.einsum("uv,uv->", dm_core, h1e + h_eff))
    gvb._eris_core_cache = (id(h1e), c_core.copy(), h_eff, e_core_const)
    return h_eff, e_core_const


def _prepare_dynamic_space(gvb, mo_coeff: np.ndarray, h1e: np.ndarray, eri_obj=None):
    ncore, nopen, npair = gvb.ncore, gvb.nopen, gvb.npair
    n_act = ncore + nopen + 2 * npair
    nc_fold = ncore if (int(gvb.frozen) >= ncore and ncore > 0) else 0
    if nc_fold > 0:
        h_eff, e_core_const = frozen_core_eff(gvb, mo_coeff, h1e, eri_obj=eri_obj)
    else:
        h_eff = h1e
        e_core_const = 0.0
    p_off = nc_fold
    nc_dyn = ncore - nc_fold
    o0_dyn = nc_dyn
    p0_dyn = nc_dyn + nopen
    n_dyn = n_act - p_off
    return p_off, nc_dyn, o0_dyn, p0_dyn, n_dyn, n_act, h_eff, e_core_const


class ElectronRepulsionIntegrals:
    """Exact two-electron integral engine with automatic incore / outcore dispatch."""

    def __init__(
        self,
        gvb=None,
        mo_coeff: np.ndarray | None = None,
        h1e: np.ndarray | None = None,
        mf=None,
        mol=None,
        incore: bool | None = None,
    ):
        self.gvb = gvb
        self._scf = gvb._scf if (mf is None and gvb is not None) else mf
        if mol is not None:
            self.mol = mol
        elif gvb is not None:
            self.mol = gvb.mol
        elif self._scf is not None:
            self.mol = self._scf.mol
        else:
            self.mol = None

        self._init_empty_buffers()
        if mo_coeff is not None and self.gvb is not None:
            self.incore: bool | None = self._resolve_incore(mo_coeff.shape[1], incore)
            if self.incore:
                self._build_mo_eri(
                    mo_coeff, self.gvb.get_hcore() if h1e is None else h1e
                )
        else:
            self.incore = None if incore is None else bool(incore)

    def _resolve_incore(self, nmo: int, incore: bool | None) -> bool:
        if not _has_dynamic_orbs(self.gvb):
            return False
        if incore is not None:
            return bool(incore)
        has_eri = getattr(self._scf, "_eri", None) is not None
        return has_eri and fits_incore(self.gvb, nmo)

    def _init_empty_buffers(self) -> None:
        self.p_off = 0
        self.nc_dyn = 0
        self.o0_dyn = 0
        self.p0_dyn = 0
        self.n_dyn = 0
        self.e_core_const = 0.0
        self.mo_coeff: np.ndarray | None = None
        self.h_mo: np.ndarray | None = None
        self.j_p: np.ndarray | None = None
        self.k_p: np.ndarray | None = None
        self.e1_tril: np.ndarray | None = None
        self.eri_prqs: np.ndarray | None = None
        self.m_tot: np.ndarray | None = None
        self.f_tot_mo: np.ndarray | None = None
        self.k_open_mo: np.ndarray | None = None
        self.h_fixed_pp: np.ndarray | None = None
        self.j_pq: np.ndarray | None = None
        self.k_pq: np.ndarray | None = None
        self.w_mat: np.ndarray | None = None
        self.m_open: np.ndarray | None = None
        self.j_ab: np.ndarray | None = None
        self.k_ab: np.ndarray | None = None
        self.vj: np.ndarray | None = None
        self.vk: np.ndarray | None = None
        self.f_tot: np.ndarray | None = None
        self._built_h1e_id: int | None = None

    def get_jk(self, dm_shells: np.ndarray, hermi: int = 1):
        """Compute exact J and K matrices for each shell density (memory-batched)."""
        nshell = dm_shells.shape[0]
        nao = dm_shells.shape[1]
        if nshell == 0:
            empty = np.zeros((0, nao, nao), dtype=float)
            return empty, empty

        if self.gvb is not None:
            self.gvb._jk_calls += 1
            max_memory = self.gvb.max_memory
        else:
            max_memory = getattr(self._scf, "max_memory", getattr(self.mol, "max_memory", 4000.0))

        if self._scf is None or getattr(self._scf, "with_df", None) is not None:
            jk_fn = lambda dms: scf_hf.get_jk(self.mol, dms, hermi=hermi)
        else:
            jk_fn = lambda dms: self._scf.get_jk(self.mol, dms, hermi=hermi)

        bytes_per_dm = 3 * 8 * nao * nao
        max_batch = max(1, int((0.4 * max_memory * 1e6) // max(bytes_per_dm, 1)))
        if nshell <= max_batch:
            vj, vk = jk_fn(dm_shells)
            return np.asarray(vj, dtype=float), np.asarray(vk, dtype=float)

        vj = np.empty((nshell, nao, nao), dtype=float)
        vk = np.empty((nshell, nao, nao), dtype=float)
        for p0 in range(0, nshell, max_batch):
            p1 = min(nshell, p0 + max_batch)
            vj_blk, vk_blk = jk_fn(dm_shells[p0:p1])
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
        """Compute exact 2-electron AO integral derivative contractions."""
        nao = dm_shells.shape[1]
        if dm_shells.shape[0] == 0:
            empty = np.zeros((0, 3, nao, nao), dtype=float)
            return empty, empty, None
        vj1, vk1 = grhf.get_jk(grad_obj.mol, dm_shells)
        return vj1, vk1, None

    def _pack_mo_eri(
        self,
        p_off: int,
        nc_dyn: int,
        o0_dyn: int,
        p0_dyn: int,
        n_dyn: int,
        e_core_const: float,
        c_all: np.ndarray,
        h_eff: np.ndarray,
        e1_tril: np.ndarray,
        eri_prqs: np.ndarray,
        mo_coeff: np.ndarray,
        h1e: np.ndarray,
    ) -> None:
        idx_dyn = np.arange(n_dyn)
        diag_tril_idx = idx_dyn * (idx_dyn + 1) // 2 + idx_dyn
        self.p_off = p_off
        self.nc_dyn = nc_dyn
        self.o0_dyn = o0_dyn
        self.p0_dyn = p0_dyn
        self.n_dyn = n_dyn
        self.e_core_const = e_core_const
        self.mo_coeff = mo_coeff
        self.h_mo = c_all.T @ (h_eff @ c_all)
        self.j_p = np.ascontiguousarray(lib.unpack_tril(e1_tril[diag_tril_idx]))
        self.k_p = np.ascontiguousarray(eri_prqs[idx_dyn, :, idx_dyn, :])
        self.e1_tril = e1_tril
        self.eri_prqs = eri_prqs
        self.m_tot = None
        self.m_open = None
        self.j_ab = None
        self.k_ab = None
        self._built_h1e_id = id(h1e)

    def _build_mo_eri(self, mo_coeff: np.ndarray, h1e: np.ndarray) -> None:
        gvb = self.gvb
        gvb._jk_calls += 1
        nao, nmo = mo_coeff.shape
        p_off, nc_dyn, o0_dyn, p0_dyn, n_dyn, n_act, h_eff, e_core_const = (
            _prepare_dynamic_space(gvb, mo_coeff, h1e, eri_obj=self)
        )
        c_dyn = np.ascontiguousarray(mo_coeff[:, p_off:n_act])
        c_all = np.ascontiguousarray(mo_coeff)
        c_fortran = np.asarray(c_all, order="F")

        nao_pair = nao * (nao + 1) // 2
        tri_i, tri_j = np.tril_indices(n_dyn)

        eri_in = getattr(self._scf, "_eri", None)
        if eri_in is None:
            eri_in = self.mol.intor("int2e", aosym="s8")
        if eri_in.ndim in (1, 2):
            v_half = ao2mo.incore.half_e1(eri_in, (c_dyn, c_all), compact=False)
            eri_prqs = _ao2mo.nr_e2(
                v_half, c_fortran, (p_off, n_act, 0, nmo), aosym="s2", mosym="s1"
            ).reshape(n_dyn, nmo, n_dyn, nmo)
            v_pq_tril = np.ascontiguousarray(
                v_half.reshape(n_dyn, nmo, nao_pair)[tri_i, p_off + tri_j, :]
            )
            del v_half
            e1_tril = _ao2mo.nr_e2(
                v_pq_tril, c_fortran, (0, nmo, 0, nmo), aosym="s2", mosym="s2"
            )
            del v_pq_tril
        else:
            e1_tril = ao2mo.incore.general(
                eri_in, (c_dyn, c_dyn, c_all, c_all), compact=True
            )
            eri_prqs = ao2mo.incore.general(
                eri_in, (c_dyn, c_all, c_dyn, c_all), compact=False
            ).reshape(n_dyn, nmo, n_dyn, nmo)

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

    def build_response_kernels(self, nopen: int, npair: int) -> None:
        """Idempotently build BLAS response kernels and release raw 4-index buffers."""
        if self.m_tot is not None:
            return
        e1_tril = self.e1_tril
        eri_prqs = self.eri_prqs
        self.e1_tril = None
        self.eri_prqs = None

        n_dyn = self.n_dyn
        o0_dyn = self.o0_dyn
        p0_dyn = self.p0_dyn
        nmo = self.h_mo.shape[0]

        j_ab = None
        k_ab = None
        if npair > 0:
            idx_a_dyn = p0_dyn + 2 * np.arange(npair)
            idx_b_dyn = idx_a_dyn + 1
            ab_tril_idx = idx_b_dyn * (idx_b_dyn + 1) // 2 + idx_a_dyn
            j_ab = np.ascontiguousarray(lib.unpack_tril(e1_tril[ab_tril_idx]))
            k_ab = np.ascontiguousarray(eri_prqs[idx_a_dyn, :, idx_b_dyn, :])

        m_open = None
        if nopen > 0:
            m_open_4d = (
                eri_prqs[o0_dyn:p0_dyn, :, o0_dyn:p0_dyn, :]
                .transpose(2, 1, 0, 3)
                .copy()
            )
            for o1 in range(nopen):
                p = o0_dyn + o1
                row_base = p * (p + 1) // 2 + o0_dyn
                blks = lib.unpack_tril(e1_tril[row_base : row_base + o1 + 1])
                for o2 in range(o1 + 1):
                    m_open_4d[o2, :, o1, :] += blks[o2]
                    if o1 != o2:
                        m_open_4d[o1, :, o2, :] += blks[o2]
            m_open = m_open_4d.reshape(nopen * nmo, nopen * nmo)

        m_tot_4d = 4.0 * eri_prqs - eri_prqs.transpose(2, 1, 0, 3)
        del eri_prqs
        for p in range(n_dyn):
            row_base = p * (p + 1) // 2
            blks = lib.unpack_tril(e1_tril[row_base : row_base + p + 1])
            m_tot_4d[: p + 1, :, p, :] -= blks
            if p > 0:
                m_tot_4d[p, :, :p, :] -= blks[:p].transpose(1, 0, 2)
        del e1_tril

        self.m_tot = m_tot_4d.reshape(n_dyn * nmo, n_dyn * nmo)
        self.m_open = m_open
        self.j_ab = j_ab
        self.k_ab = k_ab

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
            if (
                self.h_mo is None
                or self.mo_coeff is not mo_coeff
                or self._built_h1e_id != id(h1e)
            ):
                self._build_mo_eri(mo_coeff, h1e)
            return incore_evaluate(
                gvb, mo_coeff, h1e, eris_obj=self, ci=ci, optimize_ci=optimize_ci
            )
        return outcore_evaluate(
            gvb, mo_coeff, h1e, eris_obj=self, ci=ci, optimize_ci=optimize_ci
        )

    def diag_hess(self, gvb, mo_coeff: np.ndarray, ci: np.ndarray) -> np.ndarray:
        if self.incore:
            return incore_diag_hess(gvb, mo_coeff, ci, eris_obj=self)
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
            return incore_gen_g_hop(
                gvb, mo_coeff, h1e, ci, eris_obj=self, coupled_ci=coupled_ci
            )
        return outcore_gen_g_hop(
            gvb, mo_coeff, h1e, ci, eris_obj=self, coupled_ci=coupled_ci
        )


def incore_evaluate(
    gvb,
    mo_coeff: np.ndarray,
    h1e: np.ndarray,
    eris_obj: ElectronRepulsionIntegrals,
    ci: np.ndarray | None = None,
    optimize_ci: bool = True,
) -> tuple[float, np.ndarray, bool, np.ndarray]:
    """Evaluate energy, pair CI, generalized Fock, and orbital gradient from in-core MO-ERIs."""
    nmo = mo_coeff.shape[1]
    ncore, nopen, npair = gvb.ncore, gvb.nopen, gvb.npair
    pair_start = ncore + nopen
    n_act = pair_start + 2 * npair

    p_off = eris_obj.p_off
    nc_dyn = eris_obj.nc_dyn
    o0_dyn = eris_obj.o0_dyn
    p0_dyn = eris_obj.p0_dyn
    n_dyn = eris_obj.n_dyn
    h_mo = eris_obj.h_mo
    j_p = eris_obj.j_p
    k_p = eris_obj.k_p

    if npair > 0:
        idx_mp = np.arange(pair_start, n_act)
        j_pq = j_p[p0_dyn:][:, idx_mp, idx_mp].copy()
        k_pq = k_p[p0_dyn:][:, idx_mp, idx_mp].copy()
        h_fixed_pp = np.diag(h_mo)[pair_start:n_act].copy()
        if nc_dyn > 0:
            h_fixed_pp += np.sum(
                2.0 * j_p[:nc_dyn][:, idx_mp, idx_mp]
                - k_p[:nc_dyn][:, idx_mp, idx_mp],
                axis=0,
            )
        if nopen > 0:
            h_fixed_pp += 0.5 * np.sum(
                2.0 * j_p[o0_dyn:p0_dyn][:, idx_mp, idx_mp]
                - k_p[o0_dyn:p0_dyn][:, idx_mp, idx_mp],
                axis=0,
            )
        if optimize_ci:
            ci, ci_conv = gvb._solve_pair_ci_from_mo(h_fixed_pp, j_pq, k_pq, ci=ci)
        else:
            ci = np.asarray(ci, dtype=float)
            ci_conv = True
    else:
        h_fixed_pp = np.zeros(0)
        j_pq = np.zeros((0, 0))
        k_pq = np.zeros((0, 0))
        ci = np.zeros((0, 2), dtype=float)
        ci_conv = True

    f_occ, a_mat, b_mat = gvb.get_couplings(ci)
    f_dyn = np.empty(n_dyn, dtype=float)
    if nc_dyn > 0:
        f_dyn[:nc_dyn] = 1.0
    if nopen > 0:
        f_dyn[o0_dyn:p0_dyn] = 0.5
    if npair > 0:
        f_dyn[p0_dyn::2] = ci[:, 0] ** 2
        f_dyn[p0_dyn + 1 :: 2] = ci[:, 1] ** 2

    f_tot_mo = h_mo + np.einsum("p,prs->rs", f_dyn, 2.0 * j_p - k_p)
    k_open_mo = np.sum(k_p[o0_dyn:p0_dyn], axis=0) if nopen > 0 else None

    w_mat = np.zeros((nmo, nmo), dtype=float)
    if nc_dyn > 0:
        w_mat[:, :ncore] = f_tot_mo[:, :ncore]
    if nopen > 0:
        w_mat[:, ncore:pair_start] = (
            0.5 * f_tot_mo[:, ncore:pair_start] - 0.25 * k_open_mo[:, ncore:pair_start]
        )
    if npair > 0:
        fa_arr = ci[:, 0] ** 2
        fb_arr = ci[:, 1] ** 2
        cab_arr = ci[:, 0] * ci[:, 1]
        idx_k = np.arange(npair)
        idx_a = pair_start + 2 * idx_k
        idx_b = idx_a + 1
        ja = j_p[p0_dyn::2]
        jb = j_p[p0_dyn + 1 :: 2]
        ka = k_p[p0_dyn::2]
        kb = k_p[p0_dyn + 1 :: 2]
        w_mat[:, pair_start:n_act:2] = (
            f_tot_mo[:, pair_start:n_act:2] * fa_arr[None, :]
            + ja[idx_k, :, idx_a].T * (fa_arr * (1.0 - 2.0 * fa_arr))[None, :]
            + ka[idx_k, :, idx_a].T * (fa_arr * fa_arr)[None, :]
            - jb[idx_k, :, idx_a].T * (2.0 * fa_arr * fb_arr)[None, :]
            + kb[idx_k, :, idx_a].T * (fa_arr * fb_arr + cab_arr)[None, :]
        )
        w_mat[:, pair_start + 1 : n_act : 2] = (
            f_tot_mo[:, pair_start + 1 : n_act : 2] * fb_arr[None, :]
            + jb[idx_k, :, idx_b].T * (fb_arr * (1.0 - 2.0 * fb_arr))[None, :]
            + kb[idx_k, :, idx_b].T * (fb_arr * fb_arr)[None, :]
            - ja[idx_k, :, idx_b].T * (2.0 * fa_arr * fb_arr)[None, :]
            + ka[idx_k, :, idx_b].T * (fa_arr * fb_arr + cab_arr)[None, :]
        )

    e_elec = eris_obj.e_core_const + float(
        np.dot(f_dyn, np.diag(h_mo)[p_off:n_act])
        + np.sum(np.diag(w_mat)[p_off:n_act])
    )
    g_orb = gvb.get_grad(mo_coeff, w_mat=w_mat)

    eris_obj.f_tot_mo = f_tot_mo
    eris_obj.k_open_mo = k_open_mo
    eris_obj.h_fixed_pp = h_fixed_pp
    eris_obj.j_pq = j_pq
    eris_obj.k_pq = k_pq
    eris_obj.w_mat = w_mat
    return e_elec, ci, bool(ci_conv), g_orb


def incore_diag_hess(
    gvb, mo_coeff: np.ndarray, ci: np.ndarray, eris_obj: ElectronRepulsionIntegrals
) -> np.ndarray:
    """Exact orbital Hessian diagonal (Fock + 2-electron response) from in-core MO-ERIs."""
    nmo = mo_coeff.shape[1]
    s_core, s_open, s_pair0 = gvb._shell_layout()
    f_occ, a_mat, b_mat = gvb.get_couplings(ci)
    nshell = len(f_occ)
    p_off = eris_obj.p_off
    p0_dyn = eris_obj.p0_dyn

    d_tot = np.diag(eris_obj.f_tot_mo)
    diag_f = np.zeros((nshell + 1, nmo), dtype=float)
    if s_core is not None and eris_obj.nc_dyn > 0:
        diag_f[s_core] = d_tot
    if s_open is not None:
        diag_f[s_open] = 0.5 * d_tot - 0.25 * np.diag(eris_obj.k_open_mo)

    j_diag_all = np.diagonal(eris_obj.j_p, axis1=1, axis2=2)
    k_diag_all = np.diagonal(eris_obj.k_p, axis1=1, axis2=2)
    if gvb.npair > 0:
        j_diag = j_diag_all[p0_dyn:]
        k_diag = k_diag_all[p0_dyn:]
        for k in range(gvb.npair):
            sa = s_pair0 + 2 * k
            sb = sa + 1
            ia, ib = 2 * k, 2 * k + 1
            fa, fb = f_occ[sa], f_occ[sb]
            cab = ci[k, 0] * ci[k, 1]
            diag_f[sa] = (
                fa * d_tot
                + fa * (1.0 - 2.0 * fa) * j_diag[ia]
                + (fa * fa) * k_diag[ia]
                - (2.0 * fa * fb) * j_diag[ib]
                + (fa * fb + cab) * k_diag[ib]
            )
            diag_f[sb] = (
                fb * d_tot
                + fb * (1.0 - 2.0 * fb) * j_diag[ib]
                + (fb * fb) * k_diag[ib]
                - (2.0 * fa * fb) * j_diag[ia]
                + (fa * fb + cab) * k_diag[ia]
            )

    ids = gvb.shell_ids(nmo)
    rows, cols = gvb.uniq_var_indices(nmo)
    sp = ids[cols]
    sr = ids[rows]
    h_diag = 4.0 * (
        diag_f[sp, rows] - diag_f[sp, cols] + diag_f[sr, cols] - diag_f[sr, rows]
    )
    a_pad = np.zeros((nshell + 1, nshell + 1), dtype=float)
    b_pad = np.zeros((nshell + 1, nshell + 1), dtype=float)
    a_pad[:nshell, :nshell] = a_mat
    b_pad[:nshell, :nshell] = b_mat
    alpha = a_pad[sp, sp] - 2.0 * a_pad[sp, sr] + a_pad[sr, sr]
    beta = b_pad[sp, sp] - 2.0 * b_pad[sp, sr] + b_pad[sr, sr]
    p_idx = cols - p_off
    h_diag += 4.0 * (
        (2.0 * alpha + beta) * k_diag_all[p_idx, rows]
        + beta * j_diag_all[p_idx, rows]
    )
    return h_diag


def incore_gen_g_hop(
    gvb,
    mo_coeff: np.ndarray,
    h1e: np.ndarray,
    ci: np.ndarray,
    eris_obj: ElectronRepulsionIntegrals,
    coupled_ci: bool = True,
):
    """Exact coupled orbital-CI Hessian-vector product via MO-ERI BLAS."""
    nmo = mo_coeff.shape[1]
    ncore, nopen, npair = gvb.ncore, gvb.nopen, gvb.npair
    pair_start = ncore + nopen
    n_act = pair_start + 2 * npair

    eris_obj.build_response_kernels(nopen, npair)

    p_off = eris_obj.p_off
    nc_dyn = eris_obj.nc_dyn
    o0_dyn = eris_obj.o0_dyn
    p0_dyn = eris_obj.p0_dyn
    n_dyn = eris_obj.n_dyn
    j_p = eris_obj.j_p
    k_p = eris_obj.k_p
    m_tot = eris_obj.m_tot
    m_open = eris_obj.m_open
    j_ab = eris_obj.j_ab
    k_ab = eris_obj.k_ab

    f_dyn = np.empty(n_dyn, dtype=float)
    if nc_dyn > 0:
        f_dyn[:nc_dyn] = 1.0
    if nopen > 0:
        f_dyn[o0_dyn:p0_dyn] = 0.5
    if npair > 0:
        f_dyn[p0_dyn::2] = ci[:, 0] ** 2
        f_dyn[p0_dyn + 1 :: 2] = ci[:, 1] ** 2

    f_tot_mo = eris_obj.f_tot_mo
    k_open_mo = eris_obj.k_open_mo
    w_mat = eris_obj.w_mat
    w_sym = w_mat + w_mat.T
    g_orb = gvb.get_grad(mo_coeff, w_mat=w_mat)
    h_diag = incore_diag_hess(gvb, mo_coeff, ci, eris_obj=eris_obj)
    rows, cols = gvb.uniq_var_indices(nmo)

    h_tt_inv = None
    if npair > 0:
        idx_k = np.arange(npair)
        idx_a_dyn = p0_dyn + 2 * idx_k
        idx_b_dyn = idx_a_dyn + 1
        idx_a_mo = pair_start + 2 * idx_k
        idx_b_mo = idx_a_mo + 1
        ja = j_p[p0_dyn::2]
        jb = j_p[p0_dyn + 1 :: 2]
        ka = k_p[p0_dyn::2]
        kb = k_p[p0_dyn + 1 :: 2]

        fa_arr = ci[:, 0] ** 2
        fb_arr = ci[:, 1] ** 2
        cab_arr = ci[:, 0] * ci[:, 1]
        c_a_1m2f = fa_arr * (1.0 - 2.0 * fa_arr)
        c_b_1m2f = fb_arr * (1.0 - 2.0 * fb_arr)
        c_fa2 = fa_arr * fa_arr
        c_fb2 = fb_arr * fb_arr
        c_2fafb = 2.0 * fa_arr * fb_arr
        c_ab_k = fa_arr * fb_arr + cab_arr

        if coupled_ci:
            h_tt = gvb._build_h_tt(
                eris_obj.h_fixed_pp, eris_obj.j_pq, eris_obj.k_pq, ci
            )
            eig_t, vec_t = scipy.linalg.eigh(h_tt)
            inv_e = np.where(eig_t > 1e-8, 1.0 / np.where(eig_t > 1e-8, eig_t, 1.0), 0.0)
            h_tt_inv = (vec_t * inv_e) @ vec_t.T

    def hop(x_vec: np.ndarray) -> np.ndarray:
        kappa = np.zeros((nmo, nmo), dtype=float)
        kappa[rows, cols] = x_vec
        kappa[cols, rows] = -x_vec

        k_dyn = kappa[:, p_off:n_act].T
        fk = f_dyn[:, None] * k_dyn

        dgc_tot_t = (m_tot @ fk.ravel()).reshape(n_dyn, nmo)

        fu_tot = f_tot_mo @ kappa[:, p_off:n_act]
        y_mat = np.zeros((nmo, nmo), dtype=float)
        w_dot = np.zeros((nmo, nmo), dtype=float)
        if nc_dyn > 0:
            y_mat[:, :ncore] = fu_tot[:, :nc_dyn]
            w_dot[:, :ncore] = dgc_tot_t[:nc_dyn].T
        if nopen > 0:
            y_mat[:, ncore:pair_start] = 0.5 * fu_tot[:, o0_dyn:p0_dyn] - 0.25 * (
                k_open_mo @ kappa[:, ncore:pair_start]
            )
            dko_t = (m_open @ k_dyn[o0_dyn:p0_dyn].ravel()).reshape(nopen, nmo)
            w_dot[:, ncore:pair_start] = (
                0.5 * dgc_tot_t[o0_dyn:p0_dyn].T - 0.25 * dko_t.T
            )

        if npair > 0:
            ka_kap = k_dyn[p0_dyn::2, :, None]
            kb_kap = k_dyn[p0_dyn + 1 :: 2, :, None]

            ja_ka = np.matmul(ja, ka_kap)[:, :, 0].T
            ka_ka = np.matmul(ka, ka_kap)[:, :, 0].T
            jb_ka = np.matmul(jb, ka_kap)[:, :, 0].T
            kb_ka = np.matmul(kb, ka_kap)[:, :, 0].T
            jb_kb = np.matmul(jb, kb_kap)[:, :, 0].T
            kb_kb = np.matmul(kb, kb_kap)[:, :, 0].T
            ja_kb = np.matmul(ja, kb_kap)[:, :, 0].T
            ka_kb = np.matmul(ka, kb_kap)[:, :, 0].T

            y_mat[:, pair_start:n_act:2] = (
                fu_tot[:, p0_dyn::2] * fa_arr[None, :]
                + ja_ka * c_a_1m2f[None, :]
                + ka_ka * c_fa2[None, :]
                - jb_ka * c_2fafb[None, :]
                + kb_ka * c_ab_k[None, :]
            )
            y_mat[:, pair_start + 1 : n_act : 2] = (
                fu_tot[:, p0_dyn + 1 :: 2] * fb_arr[None, :]
                + jb_kb * c_b_1m2f[None, :]
                + kb_kb * c_fb2[None, :]
                - ja_kb * c_2fafb[None, :]
                + ka_kb * c_ab_k[None, :]
            )

            dja_ca = 2.0 * ka_ka
            dka_ca = ja_ka + ka_ka
            kab_kb = np.matmul(k_ab, kb_kap)[:, :, 0].T
            kab_t_kb = np.matmul(k_ab.transpose(0, 2, 1), kb_kap)[:, :, 0].T
            jab_kb = np.matmul(j_ab, kb_kap)[:, :, 0].T
            djb_ca = 2.0 * kab_kb
            dkb_ca = jab_kb + kab_t_kb

            djb_cb = 2.0 * kb_kb
            dkb_cb = jb_kb + kb_kb
            kab_t_ka = np.matmul(k_ab.transpose(0, 2, 1), ka_kap)[:, :, 0].T
            kab_ka = np.matmul(k_ab, ka_kap)[:, :, 0].T
            jab_ka = np.matmul(j_ab, ka_kap)[:, :, 0].T
            dja_cb = 2.0 * kab_t_ka
            dka_cb = jab_ka + kab_ka

            w_dot[:, pair_start:n_act:2] = (
                dgc_tot_t[p0_dyn::2].T * fa_arr[None, :]
                + dja_ca * c_a_1m2f[None, :]
                + dka_ca * c_fa2[None, :]
                - djb_ca * c_2fafb[None, :]
                + dkb_ca * c_ab_k[None, :]
            )
            w_dot[:, pair_start + 1 : n_act : 2] = (
                dgc_tot_t[p0_dyn + 1 :: 2].T * fb_arr[None, :]
                + djb_cb * c_b_1m2f[None, :]
                + dkb_cb * c_fb2[None, :]
                - dja_cb * c_2fafb[None, :]
                + dka_cb * c_ab_k[None, :]
            )

            if h_tt_inv is not None:
                ua_ftot_ca = np.einsum(
                    "kt,tk->k", k_dyn[p0_dyn::2], f_tot_mo[:, idx_a_mo]
                )
                ub_ftot_cb = np.einsum(
                    "kt,tk->k", k_dyn[p0_dyn + 1 :: 2], f_tot_mo[:, idx_b_mo]
                )
                ua_ja_ca = ja_ka[idx_a_mo, idx_k]
                ub_jb_cb = jb_kb[idx_b_mo, idx_k]
                ua_ka_ca = ka_ka[idx_a_mo, idx_k]
                ub_kb_cb = kb_kb[idx_b_mo, idx_k]
                ua_jb_ca = jb_ka[idx_a_mo, idx_k]
                ub_ja_cb = ja_kb[idx_b_mo, idx_k]
                ua_kb_ca = kb_ka[idx_a_mo, idx_k]
                ub_ka_cb = ka_kb[idx_b_mo, idx_k]

                u_gself_a = fa_arr * (2.0 * ua_ja_ca - ua_ka_ca) + fb_arr * (
                    2.0 * ua_jb_ca - ua_kb_ca
                )
                u_gself_b = fb_arr * (2.0 * ub_jb_cb - ub_kb_cb) + fa_arr * (
                    2.0 * ub_ja_cb - ub_ka_cb
                )

                ca_dgtot_ca = dgc_tot_t[idx_a_dyn, idx_a_mo]
                cb_dgtot_cb = dgc_tot_t[idx_b_dyn, idx_b_mo]
                ca_dgself_ca = fa_arr * (
                    2.0 * dja_ca[idx_a_mo, idx_k] - dka_ca[idx_a_mo, idx_k]
                ) + fb_arr * (2.0 * djb_ca[idx_a_mo, idx_k] - dkb_ca[idx_a_mo, idx_k])
                cb_dgself_cb = fb_arr * (
                    2.0 * djb_cb[idx_b_mo, idx_k] - dkb_cb[idx_b_mo, idx_k]
                ) + fa_arr * (2.0 * dja_cb[idx_b_mo, idx_k] - dka_cb[idx_b_mo, idx_k])

                dh_aa = 4.0 * (ua_ftot_ca - u_gself_a + ua_ja_ca) + 2.0 * (
                    ca_dgtot_ca - ca_dgself_ca
                )
                dh_bb = 4.0 * (ub_ftot_cb - u_gself_b + ub_jb_cb) + 2.0 * (
                    cb_dgtot_cb - cb_dgself_cb
                )
                dk_ab = 2.0 * (ua_kb_ca + ub_ka_cb)
                rhs = 2.0 * cab_arr * (dh_bb - dh_aa) + 2.0 * (fa_arr - fb_arr) * dk_ab

                dtheta = -(h_tt_inv @ rhs)
                delta_f = 2.0 * cab_arr * dtheta
                df_dyn = np.zeros(n_dyn, dtype=float)
                df_dyn[p0_dyn::2] = -delta_f
                df_dyn[p0_dyn + 1 :: 2] = +delta_f
                dcab_arr = (fa_arr - fb_arr) * dtheta
                dfa_arr = -delta_f
                dfb_arr = +delta_f
                d_fafb = dfa_arr * fb_arr + fa_arr * dfb_arr

                dg_ci_tot = np.einsum("p,prs->rs", df_dyn, 2.0 * j_p - k_p)
                if nc_dyn > 0:
                    w_dot[:, :ncore] += dg_ci_tot[:, :ncore]
                if nopen > 0:
                    w_dot[:, ncore:pair_start] += 0.5 * dg_ci_tot[:, ncore:pair_start]
                w_dot[:, pair_start:n_act:2] += (
                    f_tot_mo[:, pair_start:n_act:2] * dfa_arr[None, :]
                    + dg_ci_tot[:, pair_start:n_act:2] * fa_arr[None, :]
                    + ja[idx_k, :, idx_a_mo].T
                    * (dfa_arr * (1.0 - 2.0 * fa_arr))[None, :]
                    - jb[idx_k, :, idx_a_mo].T * (2.0 * d_fafb)[None, :]
                    + kb[idx_k, :, idx_a_mo].T * (d_fafb + dcab_arr)[None, :]
                )
                w_dot[:, pair_start + 1 : n_act : 2] += (
                    f_tot_mo[:, pair_start + 1 : n_act : 2] * dfb_arr[None, :]
                    + dg_ci_tot[:, pair_start + 1 : n_act : 2] * fb_arr[None, :]
                    + jb[idx_k, :, idx_b_mo].T
                    * (dfb_arr * (1.0 - 2.0 * fb_arr))[None, :]
                    - ja[idx_k, :, idx_b_mo].T * (2.0 * d_fafb)[None, :]
                    + ka[idx_k, :, idx_b_mo].T * (d_fafb + dcab_arr)[None, :]
                )

        h_mat = (
            4.0 * (y_mat - y_mat.T)
            - 2.0 * (kappa @ w_sym + w_sym @ kappa)
            + 4.0 * (w_dot - w_dot.T)
        )
        return h_mat[rows, cols].copy()

    return g_orb, hop, h_diag


def apply_fock_shared(
    gvb,
    mo_coeff: np.ndarray,
    vecs: np.ndarray,
    f_tot: np.ndarray,
    vj: np.ndarray,
    vk: np.ndarray,
    f_occ: np.ndarray,
    ci: np.ndarray,
) -> np.ndarray:
    """Apply shell-specific GVB-PP Fock operators to ``vecs`` in AO basis."""
    nmo = mo_coeff.shape[1]
    _, s_open, s_pair0 = gvb._shell_layout()
    n_act = gvb.ncore + gvb.nopen + 2 * gvb.npair

    fv = f_tot @ vecs[:, :n_act]
    out = np.zeros((nmo, nmo), dtype=float)

    if gvb.ncore > 0:
        out[:, : gvb.ncore] = mo_coeff.T @ fv[:, : gvb.ncore]

    if gvb.nopen > 0:
        sl_open = slice(gvb.ncore, gvb.ncore + gvb.nopen)
        fo_v = 0.5 * fv[:, sl_open] - 0.25 * (vk[s_open] @ vecs[:, sl_open])
        out[:, sl_open] = mo_coeff.T @ fo_v

    pair_start = gvb.ncore + gvb.nopen
    if gvb.npair > 0:
        fp_v = np.empty((mo_coeff.shape[0], 2 * gvb.npair), dtype=float)
        for k in range(gvb.npair):
            sa = s_pair0 + 2 * k
            sb = sa + 1
            ia, ib = 2 * k, 2 * k + 1
            fa, fb = f_occ[sa], f_occ[sb]
            cab = ci[k, 0] * ci[k, 1]
            va = vecs[:, pair_start + ia]
            vb = vecs[:, pair_start + ib]

            fp_v[:, ia] = (
                fa * fv[:, pair_start + ia]
                + (fa * (1.0 - 2.0 * fa)) * (vj[sa] @ va)
                + (fa * fa) * (vk[sa] @ va)
                - (2.0 * fa * fb) * (vj[sb] @ va)
                + (fa * fb + cab) * (vk[sb] @ va)
            )
            fp_v[:, ib] = (
                fb * fv[:, pair_start + ib]
                + (fb * (1.0 - 2.0 * fb)) * (vj[sb] @ vb)
                + (fb * fb) * (vk[sb] @ vb)
                - (2.0 * fa * fb) * (vj[sa] @ vb)
                + (fa * fb + cab) * (vk[sa] @ vb)
            )
        out[:, pair_start : pair_start + 2 * gvb.npair] = mo_coeff.T @ fp_v
    return out


def outcore_diag_hess(
    gvb, mo_coeff: np.ndarray, ci: np.ndarray, eris_obj: ElectronRepulsionIntegrals
) -> np.ndarray:
    """Approximate diagonal orbital Hessian using the shared total AO Fock matrix."""
    nmo = mo_coeff.shape[1]
    s_core, s_open, s_pair0 = gvb._shell_layout()
    f_tot = eris_obj.f_tot
    vj = eris_obj.vj
    vk = eris_obj.vk
    f_occ, _, _ = gvb.get_couplings(ci)
    nshell = len(f_occ)

    d_tot = np.einsum("ur,ur->r", mo_coeff, f_tot @ mo_coeff)
    diag_f = np.zeros((nshell + 1, nmo), dtype=float)
    if s_core is not None:
        diag_f[s_core] = d_tot
    if s_open is not None:
        d_ko = np.einsum("ur,ur->r", mo_coeff, vk[s_open] @ mo_coeff)
        diag_f[s_open] = 0.5 * d_tot - 0.25 * d_ko

    for k in range(gvb.npair):
        sa = s_pair0 + 2 * k
        sb = sa + 1
        fa, fb = f_occ[sa], f_occ[sb]
        cab = ci[k, 0] * ci[k, 1]
        d_ja = np.einsum("ur,ur->r", mo_coeff, vj[sa] @ mo_coeff)
        d_ka = np.einsum("ur,ur->r", mo_coeff, vk[sa] @ mo_coeff)
        d_jb = np.einsum("ur,ur->r", mo_coeff, vj[sb] @ mo_coeff)
        d_kb = np.einsum("ur,ur->r", mo_coeff, vk[sb] @ mo_coeff)
        diag_f[sa] = (
            fa * d_tot
            + fa * (1.0 - 2.0 * fa) * d_ja
            + (fa * fa) * d_ka
            - (2.0 * fa * fb) * d_jb
            + (fa * fb + cab) * d_kb
        )
        diag_f[sb] = (
            fb * d_tot
            + fb * (1.0 - 2.0 * fb) * d_jb
            + (fb * fb) * d_kb
            - (2.0 * fa * fb) * d_ja
            + (fa * fb + cab) * d_ka
        )

    ids = gvb.shell_ids(nmo)
    rows, cols = gvb.uniq_var_indices(nmo)
    sp = ids[cols]
    sr = ids[rows]
    return 4.0 * (
        diag_f[sp, rows] - diag_f[sp, cols] + diag_f[sr, cols] - diag_f[sr, rows]
    )


def outcore_evaluate(
    gvb,
    mo_coeff: np.ndarray,
    h1e: np.ndarray,
    eris_obj: ElectronRepulsionIntegrals,
    ci: np.ndarray | None = None,
    optimize_ci: bool = True,
) -> tuple[float, np.ndarray, bool, np.ndarray]:
    """Shared-Fock direct AO evaluation without storing ``(nshell, nao, nao)`` Fock arrays."""
    dm_shells = gvb.make_shell_rdm1(mo_coeff)
    vj, vk = eris_obj.get_jk(dm_shells, hermi=1)
    if optimize_ci:
        ci, ci_conv = gvb.update_ci(mo_coeff, h1e, vj, vk, ci)
    else:
        ci = (
            np.zeros((0, 2), dtype=float)
            if gvb.npair == 0
            else np.asarray(ci, dtype=float)
        )
        ci_conv = True
    f_occ, _, _ = gvb.get_couplings(ci)

    g_tot = (
        np.tensordot(f_occ, 2.0 * vj - vk, axes=([0], [0]))
        if len(f_occ) > 0
        else np.zeros_like(h1e)
    )
    f_tot = h1e + g_tot
    w_mat = apply_fock_shared(gvb, mo_coeff, mo_coeff, f_tot, vj, vk, f_occ, ci)
    n_act = gvb.ncore + gvb.nopen + 2 * gvb.npair
    e1 = float(np.einsum("s,suv,uv->", f_occ, dm_shells, h1e)) if len(f_occ) > 0 else 0.0
    e_elec = e1 + float(np.sum(np.diag(w_mat)[:n_act]))
    g_orb = gvb.get_grad(mo_coeff, w_mat=w_mat)

    eris_obj.vj = vj
    eris_obj.vk = vk
    eris_obj.f_tot = f_tot
    eris_obj.w_mat = w_mat
    return e_elec, ci, bool(ci_conv), g_orb


def outcore_gen_g_hop(
    gvb,
    mo_coeff: np.ndarray,
    h1e: np.ndarray,
    ci: np.ndarray,
    eris_obj: ElectronRepulsionIntegrals,
    coupled_ci: bool = True,
):
    """Exact coupled orbital-CI Hessian-vector product via shared-Fock direct AO JK builds."""
    nmo = mo_coeff.shape[1]
    nao = mo_coeff.shape[0]
    slices = gvb.get_shell_slices()
    nshell = len(slices)
    s_core, _, s_pair0 = gvb._shell_layout()
    pair_start = gvb.ncore + gvb.nopen
    n_act = pair_start + 2 * gvb.npair

    f_occ, _, _ = gvb.get_couplings(ci)
    vj = eris_obj.vj
    vk = eris_obj.vk
    f_tot = eris_obj.f_tot
    w_mat = eris_obj.w_mat
    w_sym = w_mat + w_mat.T
    g_orb = gvb.get_grad(mo_coeff, w_mat=w_mat)
    h_diag = outcore_diag_hess(gvb, mo_coeff, ci, eris_obj=eris_obj)
    rows, cols = gvb.uniq_var_indices(nmo)
    jk_src = eris_obj

    h_tt_inv = None
    fc_tot_act = f_tot @ mo_coeff[:, :n_act]
    if coupled_ci and gvb.npair > 0:
        h_fixed_pp, j_pq, k_pq = gvb._pair_mo_integrals(mo_coeff, h1e, vj, vk)
        h_tt = gvb._build_h_tt(h_fixed_pp, j_pq, k_pq, ci)
        eig_t, vec_t = scipy.linalg.eigh(h_tt)
        inv_e = np.where(eig_t > 1e-8, 1.0 / np.where(eig_t > 1e-8, eig_t, 1.0), 0.0)
        h_tt_inv = (vec_t * inv_e) @ vec_t.T

    skip_core = s_core is not None and int(gvb.frozen) >= gvb.ncore
    active_shells = [s for s in range(nshell) if not (skip_core and s == s_core)]

    def hop(x_vec: np.ndarray) -> np.ndarray:
        kappa = np.zeros((nmo, nmo), dtype=float)
        kappa[rows, cols] = x_vec
        kappa[cols, rows] = -x_vec
        u_mo = mo_coeff @ kappa

        ddm_act = np.empty((len(active_shells), nao, nao), dtype=float)
        for idx_s, s in enumerate(active_shells):
            sl = slices[s]
            c_s = mo_coeff[:, sl]
            u_s = u_mo[:, sl]
            uc = u_s @ c_s.T
            ddm_act[idx_s] = uc + uc.T

        dvj_act, dvk_act = jk_src.get_jk(ddm_act, hermi=1)
        if len(active_shells) == nshell:
            dvj, dvk = dvj_act, dvk_act
        else:
            dvj = np.zeros((nshell, nao, nao), dtype=float)
            dvk = np.zeros((nshell, nao, nao), dtype=float)
            for idx_s, s in enumerate(active_shells):
                dvj[s] = dvj_act[idx_s]
                dvk[s] = dvk_act[idx_s]

        y_mat = apply_fock_shared(gvb, mo_coeff, u_mo, f_tot, vj, vk, f_occ, ci)

        dg_tot = (
            np.tensordot(f_occ, 2.0 * dvj - dvk, axes=([0], [0]))
            if nshell > 0
            else np.zeros_like(h1e)
        )
        w_dot = apply_fock_shared(gvb, mo_coeff, mo_coeff, dg_tot, dvj, dvk, f_occ, ci)

        if h_tt_inv is not None:
            rhs = np.empty(gvb.npair, dtype=float)
            for k in range(gvb.npair):
                sa = s_pair0 + 2 * k
                sb = sa + 1
                pa = pair_start + 2 * k
                pb = pa + 1
                ca_v = mo_coeff[:, pa]
                cb_v = mo_coeff[:, pb]
                ua_v = u_mo[:, pa]
                ub_v = u_mo[:, pb]
                fa, fb = f_occ[sa], f_occ[sb]

                gself_a = fa * (2.0 * vj[sa] - vk[sa]) + fb * (2.0 * vj[sb] - vk[sb])
                dgself_a = fa * (2.0 * dvj[sa] - dvk[sa]) + fb * (
                    2.0 * dvj[sb] - dvk[sb]
                )
                dh_aa = (
                    4.0
                    * float(
                        ua_v @ (fc_tot_act[:, pa] - gself_a @ ca_v + vj[sa] @ ca_v)
                    )
                    + 2.0 * float(ca_v @ ((dg_tot - dgself_a) @ ca_v))
                )
                dh_bb = (
                    4.0
                    * float(
                        ub_v @ (fc_tot_act[:, pb] - gself_a @ cb_v + vj[sb] @ cb_v)
                    )
                    + 2.0 * float(cb_v @ ((dg_tot - dgself_a) @ cb_v))
                )
                dk_ab = 2.0 * float(ua_v @ (vk[sb] @ ca_v) + ub_v @ (vk[sa] @ cb_v))
                ca_c, cb_c = ci[k, 0], ci[k, 1]
                rhs[k] = 2.0 * ca_c * cb_c * (dh_bb - dh_aa) + 2.0 * (
                    ca_c**2 - cb_c**2
                ) * dk_ab

            dtheta = -(h_tt_inv @ rhs)
            df_sh = np.zeros(nshell, dtype=float)
            dcab_arr = np.empty(gvb.npair, dtype=float)
            for k in range(gvb.npair):
                sa = s_pair0 + 2 * k
                sb = sa + 1
                delta_f = 2.0 * ci[k, 0] * ci[k, 1] * dtheta[k]
                df_sh[sa] = -delta_f
                df_sh[sb] = +delta_f
                dcab_arr[k] = (ci[k, 0] ** 2 - ci[k, 1] ** 2) * dtheta[k]

            dg_ci_tot = np.tensordot(df_sh, 2.0 * vj - vk, axes=([0], [0]))
            dgc_ci = dg_ci_tot @ mo_coeff[:, :n_act]
            if gvb.ncore > 0:
                w_dot[:, : gvb.ncore] += mo_coeff.T @ dgc_ci[:, : gvb.ncore]
            if gvb.nopen > 0:
                sl_open = slice(gvb.ncore, pair_start)
                w_dot[:, sl_open] += mo_coeff.T @ (0.5 * dgc_ci[:, sl_open])
            fp_ci = np.empty((nao, 2 * gvb.npair), dtype=float)
            for k in range(gvb.npair):
                sa = s_pair0 + 2 * k
                sb = sa + 1
                ia, ib = 2 * k, 2 * k + 1
                fa, fb = f_occ[sa], f_occ[sb]
                dfa, dfb = df_sh[sa], df_sh[sb]
                dcab = dcab_arr[k]
                ca_v = mo_coeff[:, pair_start + ia]
                cb_v = mo_coeff[:, pair_start + ib]
                fp_ci[:, ia] = (
                    dfa * fc_tot_act[:, pair_start + ia]
                    + fa * dgc_ci[:, pair_start + ia]
                    + (dfa * (1.0 - 2.0 * fa)) * (vj[sa] @ ca_v)
                    - (2.0 * (dfa * fb + fa * dfb)) * (vj[sb] @ ca_v)
                    + (dfa * fb + fa * dfb + dcab) * (vk[sb] @ ca_v)
                )
                fp_ci[:, ib] = (
                    dfb * fc_tot_act[:, pair_start + ib]
                    + fb * dgc_ci[:, pair_start + ib]
                    + (dfb * (1.0 - 2.0 * fb)) * (vj[sb] @ cb_v)
                    - (2.0 * (dfa * fb + fa * dfb)) * (vj[sa] @ cb_v)
                    + (dfa * fb + fa * dfb + dcab) * (vk[sa] @ cb_v)
                )
            w_dot[:, pair_start:n_act] += mo_coeff.T @ fp_ci

        h_mat = (
            4.0 * (y_mat - y_mat.T)
            - 2.0 * (kappa @ w_sym + w_sym @ kappa)
            + 4.0 * (w_dot - w_dot.T)
        )
        return h_mat[rows, cols].copy()

    return g_orb, hop, h_diag


__all__ = [
    "ElectronRepulsionIntegrals",
    "fits_incore",
    "frozen_core_eff",
    "incore_evaluate",
    "incore_diag_hess",
    "incore_gen_g_hop",
    "apply_fock_shared",
    "outcore_evaluate",
    "outcore_diag_hess",
    "outcore_gen_g_hop",
]
