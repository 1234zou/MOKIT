"""Base interface (``GVBBase``) and Perfect Pairing solver (``GVBPP``) in PySCF style."""

from __future__ import annotations

import numpy as np

from pyscf import gto, lib
from pyscf.lib import StreamObject, logger

from . import addons, df, eris, guess
from .solver import aughess, lbfgs, lowdin_orth, newton


def _check_scf_env(mf) -> None:
    """Validate unsupported reference SCF configurations."""
    if getattr(mf, "only_dfj", False):
        raise NotImplementedError(
            "GVB does not support only_dfj=True (DF-J with exact-K). "
            "Use full density fitting (mf.density_fit()) or exact ERIs."
        )
    with_x2c = getattr(mf, "with_x2c", None)
    if with_x2c is not None:
        from pyscf.x2c import sfx2c1e

        if not isinstance(with_x2c, sfx2c1e.SpinFreeX2CHelper):
            raise NotImplementedError(
                "GVB only supports spin-free 1-component X2C (sfx2c1e / mf.x2c1e()), "
                f"not {type(with_x2c).__name__}."
            )


def _solve_2x2_ci(h_aa: float, h_bb: float, h_ab: float) -> tuple[float, float, float, float]:
    """Lowest eigenpair of symmetric 2x2 [[h_aa, h_ab], [h_ab, h_bb]] with c_a >= 0."""
    avg = 0.5 * (h_aa + h_bb)
    delta = 0.5 * (h_bb - h_aa)
    rad = float(np.hypot(delta, h_ab))
    eig_min, eig_max = avg - rad, avg + rad
    if rad == 0.0:
        return 1.0, 0.0, eig_min, eig_max
    if delta >= 0.0:
        rp = rad + delta
        norm = np.sqrt(2.0 * rad * rp)
        c_a, c_b = rp / norm, -h_ab / norm
    else:
        rm = rad - delta
        norm = np.sqrt(2.0 * rad * rm)
        c_a, c_b = (h_ab / norm, -rm / norm) if h_ab >= 0.0 else (-h_ab / norm, rm / norm)
    return float(c_a), float(c_b), float(eig_min), float(eig_max)


class _GVBScanner(lib.SinglePointScanner):
    """PES scanner wrapper for :class:`GVBBase` subclasses."""

    def __init__(self, gvb_obj):
        self.__dict__.update(gvb_obj.__dict__)
        self._scf = gvb_obj._scf.as_scanner()

    def __call__(self, mol_or_geom, mo_coeff: np.ndarray | None = None) -> float:
        mol = (
            mol_or_geom
            if isinstance(mol_or_geom, gto.MoleBase)
            else self.mol.set_geom_(mol_or_geom, inplace=False)
        )
        self.reset(mol)
        self._scf(mol)
        self.mol = mol
        if mo_coeff is None and self.mo_coeff is not None and self.mo_coeff.shape[0] == mol.nao:
            mo_coeff = self.mo_coeff
        return float(self.kernel(mo_coeff=mo_coeff)[0])


class GVBBase(StreamObject):
    r"""Interface and shared lifecycle base class for shell-structured GVB-SCF methods.

    Analogous to :class:`pyscf.mcscf.casci.CASBase`, this base class holds the
    PySCF environment, orbital-rotation indexing, RDM utilities, modifiers
    (``density_fit``, ``undo_df``, ``newton``, ``nuc_grad_method``, ``as_scanner``,
    ``reset``), and the :meth:`kernel` driver. Concrete methods (such as
    :class:`GVBPP`) implement :meth:`get_shell_slices`, :meth:`get_couplings`,
    and :meth:`ao2mo`.
    """

    conv_tol = 1e-9
    conv_tol_grad = 1e-5
    max_cycle = 100
    max_stepsize = 0.5
    coupled_ci = True
    ah_conv_tol = 1e-12
    ah_max_cycle = 30
    ah_level_shift = 0.0
    lbfgs_history = 10
    frozen = 0
    callback = None

    def __init__(self, mf, mo_coeff: np.ndarray | None = None):
        _check_scf_env(mf)
        self._scf = mf
        self.mol = mf.mol
        self.verbose = mf.verbose
        self.stdout = mf.stdout
        self.max_memory = mf.max_memory
        self.with_df = getattr(mf, "with_df", None)

        self.mo_coeff = None if mo_coeff is None else np.asarray(mo_coeff, dtype=float).copy()
        self.mo_occ: np.ndarray | None = None
        self.ci = None
        self.e_tot: float = 0.0
        self.e_elec: float = 0.0
        self.converged: bool = False
        self.history: list[dict] = []
        self._jk_calls: int = 0
        self._eris_core_cache = None
        self._keys = set(self.__dict__.keys())

    def dump_flags(self, verbose: int | None = None):
        log = logger.new_logger(self, verbose)
        log.info("")
        log.info("******** %s ********", self.__class__)
        log.info("coupled_ci = %s  frozen = %d", self.coupled_ci, int(self.frozen))
        log.info("conv_tol = %g  conv_tol_grad = %g  max_cycle = %d", self.conv_tol, self.conv_tol_grad, self.max_cycle)
        log.info("max_stepsize = %g", self.max_stepsize)
        if self.with_df is not None:
            log.info("with_df = %s (auxbasis = %s)", self.with_df, getattr(self.with_df, "auxbasis", None))
        log.info("max_memory %d MB (current use %d MB)", self.max_memory, lib.current_memory()[0])
        return self

    def reset(self, mol=None):
        """Reset molecular geometry, DF state (if present), and cached potentials."""
        if mol is not None:
            self.mol = mol
        if self.with_df is not None:
            self.with_df.reset(mol)
        self._scf.reset(mol)
        self._eris_core_cache = None
        return self

    def as_scanner(self):
        """Return a callable single-point PES scanner."""
        if isinstance(self, lib.SinglePointScanner):
            return self
        logger.info(self, "Create scanner for %s", self.__class__)
        name = self.__class__.__name__ + _GVBScanner.__name_mixin__
        return lib.set_class(_GVBScanner(self), (_GVBScanner, self.__class__), name)

    def _eri_engine(self) -> eris.ElectronRepulsionIntegrals:
        """Return the base exact or DF integral engine for JK / gradient contractions."""
        if self.with_df is not None:
            return df.DensityFitting(self, self.with_df)
        return eris.ElectronRepulsionIntegrals(self)

    def check_sanity(self):
        """Validate reference SCF environment before running optimization."""
        _check_scf_env(self._scf)
        return super().check_sanity()

    def _finalize(self):
        log = logger.new_logger(self)
        status = "converged" if self.converged else "not converged"
        log.note("GVB %s  E(GVB) = %.12f", status, self.e_tot)
        return self

    def get_shell_slices(self) -> list[slice]:
        raise NotImplementedError("Subclasses must implement get_shell_slices().")

    def get_couplings(self, ci=None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        raise NotImplementedError("Subclasses must implement get_couplings().")

    def ao2mo(self, mo_coeff: np.ndarray | None = None, h1e: np.ndarray | None = None):
        raise NotImplementedError("Subclasses must implement ao2mo().")

    def get_init_guess(self, mo_coeff: np.ndarray | None = None):
        if mo_coeff is None:
            mo_coeff = self.mo_coeff
        if mo_coeff is None:
            mf_mo = np.asarray(self._scf.mo_coeff, dtype=float)
            mo_coeff = (mf_mo[0] if mf_mo.ndim == 3 else mf_mo).copy()
        return lowdin_orth(np.asarray(mo_coeff, dtype=float), self.get_ovlp()), self.ci

    def canonicalize_orbs(self, mo_coeff: np.ndarray, ci=None):
        return mo_coeff, ci

    def density_fit(self, auxbasis=None, with_df=None):
        """Return a copy configured with density fitting (RI-JK), without mutating ``_scf``."""
        return df.density_fit(self, auxbasis=auxbasis, with_df=with_df)

    def undo_df(self):
        """Return an exact-ERI copy without modifying ``self._scf``."""
        obj = self.copy()
        obj.with_df = None
        obj._eris_core_cache = None
        return obj

    def newton(self):
        """Return a copy configured with second-order Augmented Hessian (SOSCF)."""
        return newton(self)

    def nuc_grad_method(self):
        """Return analytical nuclear gradient object (:class:`~gvb.grad.Gradients`)."""
        from .grad import Gradients

        return Gradients(self)

    Gradients = nuc_grad_method

    def get_hcore(self, mol=None) -> np.ndarray:
        return self._scf.get_hcore(mol if mol is not None else self.mol)

    def get_ovlp(self, mol=None) -> np.ndarray:
        return self._scf.get_ovlp(mol if mol is not None else self.mol)

    def energy_nuc(self) -> float:
        return float(self._scf.energy_nuc())

    def get_jk(self, dm_shells: np.ndarray, hermi: int = 1):
        """Compute J and K matrices for each shell density via the active ERI engine."""
        return self._eri_engine().get_jk(dm_shells, hermi=hermi)

    def shell_ids(self, nmo: int) -> np.ndarray:
        ids = np.full(nmo, -1, dtype=int)
        for s, sl in enumerate(self.get_shell_slices()):
            ids[sl] = s
        return ids

    def uniq_var_indices(self, nmo: int) -> tuple[np.ndarray, np.ndarray]:
        ids = self.shell_ids(nmo)
        n_frz = int(self.frozen)
        r_idx, p_idx = np.tril_indices(nmo - n_frz, k=-1)
        r_idx = r_idx + n_frz
        p_idx = p_idx + n_frz
        mask = ids[r_idx] != ids[p_idx]
        return r_idx[mask], p_idx[mask]

    def pack_uniq_var(self, mat: np.ndarray) -> np.ndarray:
        rows, cols = self.uniq_var_indices(mat.shape[0])
        return mat[rows, cols].copy()

    def unpack_uniq_var(self, vec: np.ndarray, nmo: int) -> np.ndarray:
        rows, cols = self.uniq_var_indices(nmo)
        mat = np.zeros((nmo, nmo), dtype=float)
        mat[rows, cols] = vec
        mat[cols, rows] = -vec
        return mat

    def make_shell_rdm1(self, mo_coeff: np.ndarray) -> np.ndarray:
        slices = self.get_shell_slices()
        dms = np.empty((len(slices), mo_coeff.shape[0], mo_coeff.shape[0]), dtype=float)
        for s, sl in enumerate(slices):
            c_s = mo_coeff[:, sl]
            dms[s] = c_s @ c_s.T
        return dms

    def get_mo_occ(self, ci=None, nmo: int | None = None) -> np.ndarray:
        if nmo is None:
            if self.mo_coeff is None:
                raise ValueError("mo_coeff is not set; pass nmo explicitly.")
            nmo = self.mo_coeff.shape[1]
        f_occ, _, _ = self.get_couplings(self.ci if ci is None else ci)
        occ = np.zeros(nmo, dtype=float)
        for s, sl in enumerate(self.get_shell_slices()):
            occ[sl] = 2.0 * f_occ[s]
        return occ

    def make_rdm1(self, mo_coeff: np.ndarray | None = None, ci=None) -> np.ndarray:
        mo_coeff = self.mo_coeff if mo_coeff is None else mo_coeff
        f_occ, _, _ = self.get_couplings(self.ci if ci is None else ci)
        return np.einsum("s,suv->uv", 2.0 * f_occ, self.make_shell_rdm1(mo_coeff))

    def get_grad(self, mo_coeff: np.ndarray, w_mat: np.ndarray) -> np.ndarray:
        rows, cols = self.uniq_var_indices(mo_coeff.shape[1])
        return 4.0 * (w_mat[rows, cols] - w_mat[cols, rows])

    def evaluate(
        self, mo_coeff: np.ndarray, h1e: np.ndarray, ci=None, eris=None, optimize_ci: bool = True
    ) -> tuple[float, np.ndarray, bool, np.ndarray]:
        if eris is None:
            eris = self.ao2mo(mo_coeff, h1e)
        return eris.evaluate(self, mo_coeff, h1e, ci=ci, optimize_ci=optimize_ci)

    def get_diag_hess(self, mo_coeff: np.ndarray, ci=None, eris=None) -> np.ndarray:
        if eris is None:
            eris = self.ao2mo(mo_coeff)
        if getattr(eris, "w_mat", None) is None:
            _, ci, _, _ = self.evaluate(
                mo_coeff, self.get_hcore(), ci=self.ci if ci is None else ci, eris=eris, optimize_ci=True
            )
        elif ci is None:
            ci = self.ci
        return eris.diag_hess(self, mo_coeff, ci)

    def gen_g_hop(
        self,
        mo_coeff: np.ndarray,
        h1e: np.ndarray | None = None,
        ci=None,
        eris=None,
        coupled_ci: bool = True,
    ):
        if h1e is None:
            h1e = self.get_hcore()
        if eris is None:
            eris = self.ao2mo(mo_coeff, h1e)
        if getattr(eris, "w_mat", None) is None:
            _, ci, _, _ = self.evaluate(
                mo_coeff, h1e, ci=self.ci if ci is None else ci, eris=eris, optimize_ci=True
            )
        elif ci is None:
            ci = self.ci
        return eris.gen_g_hop(self, mo_coeff, h1e, ci, coupled_ci=coupled_ci)

    def kernel(
        self,
        mo_coeff: np.ndarray | None = None,
        ci0=None,
        callback=None,
        _kern=aughess,
    ):
        """Run GVB-SCF orbital and CI optimization (PySCF ``mc1step.CASSCF.kernel`` style)."""
        if (
            mo_coeff is None
            and self.mo_coeff is None
            and getattr(self._scf, "mo_coeff", None) is None
            and self.mol.nelectron > 0
        ):
            self._scf.run()
        if ci0 is None:
            ci0 = self.ci
        if callback is None:
            callback = self.callback

        self.check_sanity()
        self.dump_flags()

        (
            self.converged,
            self.e_tot,
            self.e_elec,
            self.mo_coeff,
            self.ci,
            self.mo_occ,
        ) = _kern(
            self,
            mo_coeff,
            conv_tol=self.conv_tol,
            conv_tol_grad=self.conv_tol_grad,
            max_cycle=self.max_cycle,
            ci0=ci0,
            callback=callback,
            verbose=self.verbose,
        )
        self._finalize()
        return self.e_tot, self.mo_coeff, self.ci

    def aughess(self, mo_coeff: np.ndarray | None = None, ci0=None, callback=None):
        """Run second-order Augmented Hessian optimization."""
        return self.kernel(mo_coeff, ci0=ci0, callback=callback, _kern=aughess)

    def lbfgs(self, mo_coeff: np.ndarray | None = None, ci0=None, callback=None):
        """Run preconditioned L-BFGS optimization."""
        return self.kernel(mo_coeff, ci0=ci0, callback=callback, _kern=lbfgs)


class GVBPP(GVBBase):
    r"""Strong-orthogonal Generalized Valence Bond Perfect Pairing (GVB-PP / ROGVB-PP).

    Orbital layout (GAMESS convention):
        ``[core (ncore) | open (nopen) | a_0, b_0, ..., a_{npair-1}, b_{npair-1} | vir]``

    Two-electron integral engines dispatched in :meth:`ao2mo`:
    - :class:`~gvb.eris.ElectronRepulsionIntegrals`: exact ERI (auto-switches
      between in-core MO-ERI and out-of-core shared-Fock direct AO based on
      ``_scf._eri`` and ``max_memory``).
    - :class:`~gvb.df.DensityFitting`: DF/RI-JK (auto-switches between in-core
      MO-ERI and out-of-core rank-1/rank-2 streaming based on ``max_memory``).
    """

    ci_conv_tol = 1e-13
    ci_max_cycle = 200
    sort_pairs_after_conv = True
    use_mo_eri = True

    def __init__(
        self,
        mf,
        npair: int,
        nopen: int | None = None,
        mo_coeff: np.ndarray | None = None,
        init_guess: str = "auto",
        local_method: str = "pm",
        frozen: int = 0,
    ):
        super().__init__(mf, mo_coeff=mo_coeff)
        self.npair = int(npair)
        self.nopen = int(self.mol.spin if nopen is None else nopen)
        self.init_guess = init_guess
        self.local_method = local_method
        self.frozen = int(frozen)

        nelec_tot = self.mol.nelectron
        if (nelec_tot - self.nopen) % 2 != 0:
            raise ValueError(f"nopen={self.nopen} incompatible with nelectron={nelec_tot}.")
        self.ncore = (nelec_tot - self.nopen) // 2 - self.npair
        if self.npair < 0 or self.nopen < 0 or self.ncore < 0:
            raise ValueError(
                f"Invalid GVB-PP partition: ncore={self.ncore}, nopen={self.nopen}, npair={self.npair}."
            )
        self._keys = set(self.__dict__.keys())

    def dump_flags(self, verbose: int | None = None):
        super().dump_flags(verbose)
        log = logger.new_logger(self, verbose)
        log.info("npair = %d  nopen = %d  ncore = %d", self.npair, self.nopen, self.ncore)
        log.info("init_guess = %s  local_method = %s", self.init_guess, self.local_method)
        log.info("ci_conv_tol = %g  ci_max_cycle = %d", self.ci_conv_tol, self.ci_max_cycle)
        return self

    def _shell_layout(self) -> tuple[int | None, int | None, int]:
        idx = 0
        s_core = idx if self.ncore > 0 else None
        idx += int(self.ncore > 0)
        s_open = idx if self.nopen > 0 else None
        idx += int(self.nopen > 0)
        return s_core, s_open, idx

    def ao2mo(self, mo_coeff: np.ndarray | None = None, h1e: np.ndarray | None = None):
        """Construct the ERI container for ``mo_coeff`` (exact/DF, incore/outcore)."""
        if mo_coeff is None:
            mo_coeff = self.mo_coeff
        if mo_coeff is None:
            raise RuntimeError("mo_coeff is None; pass mo_coeff explicitly or run kernel() first.")
        if h1e is None:
            h1e = self.get_hcore()

        if self.with_df is not None:
            return df.DensityFitting(
                self, with_df=self.with_df, mo_coeff=mo_coeff, h1e=h1e
            )
        return eris.ElectronRepulsionIntegrals(self, mo_coeff=mo_coeff, h1e=h1e)

    def get_shell_slices(self) -> list[slice]:
        slices: list[slice] = []
        if self.ncore > 0:
            slices.append(slice(0, self.ncore))
        if self.nopen > 0:
            slices.append(slice(self.ncore, self.ncore + self.nopen))
        pair_start = self.ncore + self.nopen
        for k in range(self.npair):
            slices.append(slice(pair_start + 2 * k, pair_start + 2 * k + 1))
            slices.append(slice(pair_start + 2 * k + 1, pair_start + 2 * k + 2))
        return slices

    def get_couplings(self, ci: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        s_core, s_open, s_pair0 = self._shell_layout()
        nshell = s_pair0 + 2 * self.npair

        if self.npair > 0:
            ci = self.ci if ci is None else ci
            if ci is None:
                ci = np.tile(np.array([0.99, -np.sqrt(1.0 - 0.99**2)]), (self.npair, 1))
            ci = np.asarray(ci, dtype=float)

        f_occ = np.zeros(nshell, dtype=float)
        if s_core is not None:
            f_occ[s_core] = 1.0
        if s_open is not None:
            f_occ[s_open] = 0.5
        for k in range(self.npair):
            f_occ[s_pair0 + 2 * k] = ci[k, 0] ** 2
            f_occ[s_pair0 + 2 * k + 1] = ci[k, 1] ** 2

        a_mat = 2.0 * np.outer(f_occ, f_occ)
        b_mat = -np.outer(f_occ, f_occ)
        if s_open is not None:
            b_mat[s_open, s_open] = -0.5

        for k in range(self.npair):
            sa, sb = s_pair0 + 2 * k, s_pair0 + 2 * k + 1
            ca, cb = ci[k, 0], ci[k, 1]
            a_mat[sa, sa], b_mat[sa, sa] = ca * ca, 0.0
            a_mat[sb, sb], b_mat[sb, sb] = cb * cb, 0.0
            a_mat[sa, sb] = a_mat[sb, sa] = 0.0
            b_mat[sa, sb] = b_mat[sb, sa] = ca * cb

        return f_occ, a_mat, b_mat

    def _solve_pair_ci_from_mo(
        self, h_fixed_pp: np.ndarray, j_pq: np.ndarray, k_pq: np.ndarray, ci: np.ndarray | None = None
    ) -> tuple[np.ndarray, bool]:
        if self.npair == 0:
            return np.zeros((0, 2), dtype=float), True

        if ci is None or np.asarray(ci).shape != (self.npair, 2):
            ci_arr = np.tile(np.array([0.99, -np.sqrt(1.0 - 0.99**2)]), (self.npair, 1))
        else:
            ci_arr = np.asarray(ci, dtype=float).copy()

        m_pq = 2.0 * j_pq - k_pq
        f_pair = np.empty(2 * self.npair, dtype=float)
        f_pair[0::2] = ci_arr[:, 0] ** 2
        f_pair[1::2] = ci_arr[:, 1] ** 2

        converged = False
        for _ in range(self.ci_max_cycle):
            max_diff = 0.0
            for k in range(self.npair):
                ia, ib = 2 * k, 2 * k + 1
                fa_old, fb_old = f_pair[ia], f_pair[ib]
                g_ext_a = float(np.dot(m_pq[ia], f_pair)) - m_pq[ia, ia] * fa_old - m_pq[ia, ib] * fb_old
                g_ext_b = float(np.dot(m_pq[ib], f_pair)) - m_pq[ib, ia] * fa_old - m_pq[ib, ib] * fb_old
                h_aa = 2.0 * (h_fixed_pp[ia] + g_ext_a) + j_pq[ia, ia]
                h_bb = 2.0 * (h_fixed_pp[ib] + g_ext_b) + j_pq[ib, ib]

                ca_new, cb_new, _, _ = _solve_2x2_ci(h_aa, h_bb, k_pq[ia, ib])
                max_diff = max(max_diff, abs(ca_new - ci_arr[k, 0]), abs(cb_new - ci_arr[k, 1]))
                ci_arr[k, 0], ci_arr[k, 1] = ca_new, cb_new
                f_pair[ia], f_pair[ib] = ca_new * ca_new, cb_new * cb_new
            if max_diff < self.ci_conv_tol:
                converged = True
                break
        return ci_arr, converged

    def _pair_mo_integrals(self, mo_coeff: np.ndarray, h1e: np.ndarray, vj: np.ndarray, vk: np.ndarray):
        s_core, s_open, s_pair0 = self._shell_layout()
        pair_start = self.ncore + self.nopen
        n_pair_orb = 2 * self.npair
        c_pair = mo_coeff[:, pair_start : pair_start + n_pair_orb]

        g_fixed = np.zeros_like(h1e)
        if s_core is not None:
            g_fixed += 2.0 * vj[s_core] - vk[s_core]
        if s_open is not None:
            g_fixed += 0.5 * (2.0 * vj[s_open] - vk[s_open])

        h_fixed_pp = np.einsum("up,uv,vp->p", c_pair, h1e + g_fixed, c_pair)
        j_pq = np.einsum("up,quv,vp->pq", c_pair, vj[s_pair0 : s_pair0 + n_pair_orb], c_pair)
        k_pq = np.einsum("up,quv,vp->pq", c_pair, vk[s_pair0 : s_pair0 + n_pair_orb], c_pair)
        return h_fixed_pp, j_pq, k_pq

    def update_ci(
        self, mo_coeff: np.ndarray, h1e: np.ndarray, vj: np.ndarray, vk: np.ndarray, ci: np.ndarray | None = None
    ) -> tuple[np.ndarray, bool]:
        if self.npair == 0:
            return np.zeros((0, 2), dtype=float), True
        h_fixed_pp, j_pq, k_pq = self._pair_mo_integrals(mo_coeff, h1e, vj, vk)
        return self._solve_pair_ci_from_mo(h_fixed_pp, j_pq, k_pq, ci=ci)

    def _build_h_tt(
        self, h_fixed_pp: np.ndarray, j_pq: np.ndarray, k_pq: np.ndarray, ci: np.ndarray
    ) -> np.ndarray:
        """Build symmetric npair x npair CI-CI Hessian H_{theta, theta}."""
        m_pq = 2.0 * j_pq - k_pq
        f_pair = np.empty(2 * self.npair, dtype=float)
        f_pair[0::2] = ci[:, 0] ** 2
        f_pair[1::2] = ci[:, 1] ** 2
        g_all_pair = m_pq @ f_pair

        h_tt = np.zeros((self.npair, self.npair), dtype=float)
        for k in range(self.npair):
            ia, ib = 2 * k, 2 * k + 1
            g_ext_a = g_all_pair[ia] - m_pq[ia, ia] * f_pair[ia] - m_pq[ia, ib] * f_pair[ib]
            g_ext_b = g_all_pair[ib] - m_pq[ib, ia] * f_pair[ia] - m_pq[ib, ib] * f_pair[ib]
            h_aa = 2.0 * (h_fixed_pp[ia] + g_ext_a) + j_pq[ia, ia]
            h_bb = 2.0 * (h_fixed_pp[ib] + g_ext_b) + j_pq[ib, ib]
            _, _, emin, emax = _solve_2x2_ci(h_aa, h_bb, k_pq[ia, ib])
            h_tt[k, k] = 2.0 * (emax - emin)

        for k in range(self.npair):
            ia, ib = 2 * k, 2 * k + 1
            ck = ci[k, 0] * ci[k, 1]
            for l_idx in range(k + 1, self.npair):
                ja, jb = 2 * l_idx, 2 * l_idx + 1
                cl = ci[l_idx, 0] * ci[l_idx, 1]
                val = 8.0 * ck * cl * (m_pq[ib, jb] - m_pq[ib, ja] - m_pq[ia, jb] + m_pq[ia, ja])
                h_tt[k, l_idx] = h_tt[l_idx, k] = val
        return h_tt

    def get_init_guess(self, mo_coeff: np.ndarray | None = None):
        if mo_coeff is None:
            mo_coeff = self.mo_coeff
        if mo_coeff is not None:
            return lowdin_orth(np.asarray(mo_coeff, dtype=float), self.get_ovlp()), self.ci

        mode = self.init_guess.lower()
        if mode == "auto":
            mf_mo = np.asarray(self._scf.mo_coeff, dtype=float)
            mode = "canonical" if self.npair == 0 else ("uno" if mf_mo.ndim == 3 else "lmo")

        if mode == "canonical":
            mo = guess.canonical_init_guess(self._scf, self.npair, nopen=self.nopen)
        elif mode == "uno":
            mo = guess.uno_init_guess(self._scf, self.npair, nopen=self.nopen)
        elif mode in ("lmo", "proj"):
            mo = guess.lmo_init_guess(
                self._scf, self.npair, nopen=self.nopen, local_method=self.local_method, with_df=self.with_df
            )
        else:
            raise ValueError(f"Unknown init_guess: {self.init_guess!r} (use 'auto', 'lmo', 'uno', 'canonical')")
        return lowdin_orth(mo, self.get_ovlp()), self.ci

    def sort_pairs(self, mo_coeff: np.ndarray | None = None, ci: np.ndarray | None = None):
        return addons.sort_pairs(
            self.mo_coeff if mo_coeff is None else mo_coeff,
            self.ci if ci is None else ci,
            self.ncore,
            self.nopen,
            self.npair,
        )

    def canonicalize_orbs(self, mo_coeff: np.ndarray, ci=None):
        if self.sort_pairs_after_conv and self.npair > 0:
            return self.sort_pairs(mo_coeff, ci)
        return mo_coeff, ci

    def to_gaussian_order(self, mo_coeff: np.ndarray | None = None) -> np.ndarray:
        return addons.reorder_mo_gms2gau(
            self.mo_coeff if mo_coeff is None else mo_coeff, self.ncore, self.nopen, self.npair
        )

    def from_gaussian_order(self, mo_coeff: np.ndarray) -> np.ndarray:
        return addons.reorder_mo_gau2gms(mo_coeff, self.ncore, self.nopen, self.npair)

    def make_rdm1s(self, mo_coeff: np.ndarray | None = None, ci: np.ndarray | None = None):
        mo_coeff = self.mo_coeff if mo_coeff is None else mo_coeff
        f_occ, _, _ = self.get_couplings(self.ci if ci is None else ci)
        dms = self.make_shell_rdm1(mo_coeff)
        _, s_open, _ = self._shell_layout()
        fa, fb = f_occ.copy(), f_occ.copy()
        if s_open is not None:
            fa[s_open], fb[s_open] = 1.0, 0.0
        return np.einsum("s,suv->uv", fa, dms), np.einsum("s,suv->uv", fb, dms)

    def spin_square(self) -> tuple[float, float]:
        spin_s = 0.5 * self.nopen
        return float(spin_s * (spin_s + 1.0)), float(self.nopen + 1)

    def expand_to_fci(self, ci: np.ndarray | None = None) -> np.ndarray:
        return addons.expand_pp_to_fci(self.ci if ci is None else ci, nopen=self.nopen)

    def n_active_pairs(self, thres: float = 0.1) -> int:
        return addons.n_active_pairs(self.ci, thres=thres)

    def get_mo_occ_gaussian(self, ci: np.ndarray | None = None, nmo: int | None = None) -> np.ndarray:
        nmo = self.mo_coeff.shape[1] if nmo is None else nmo
        return addons.get_mo_occ_gaussian(self.ci if ci is None else ci, self.ncore, self.nopen, self.npair, nmo)

    def analyze(self, verbose: int | None = None):
        addons.analyze(self, verbose=verbose)


__all__ = ["GVBBase", "GVBPP", "_solve_2x2_ci"]
