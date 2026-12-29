"""Analytical nuclear gradients for GVB-SCF (GVBBase) and GVB-PP (GVBPP).

Because GVB-PP (with ``frozen == 0``) is strictly variational with respect to
both molecular orbitals and pair CI coefficients, the analytical nuclear
gradient requires no coupled-perturbed orbital/CI response equations:

    dE/dR_I = dE_nuc/dR_I
            + sum_{uv} P_tot_{uv} dH_core_{uv}/dR_I
            - 2 sum_{uv} W_ao_{uv} dS_{uv}/dR_I
            + 4 sum_{A,B} sum_{u in I, v} P^A_{uv} (a_{AB} vj1^B_{uv} + b_{AB} vk1^B_{uv})
            + [DF auxiliary basis response when with_df is enabled]

Decouples 1-electron derivatives (preserving ECP, spin-free X2C, and
order-independent QM/MM decoration) from 2-electron derivative contractions
delegated to :meth:`~gvb.eris.ElectronRepulsionIntegrals.get_jk_deriv` or
:meth:`~gvb.df.DensityFitting.get_jk_deriv`.
"""

from __future__ import annotations

import numpy as np

from pyscf import gto, lib
from pyscf.grad import rhf as grhf
from pyscf.lib import logger


class _GVBGradScanner(lib.GradScanner):
    """Nuclear-gradient PES scanner (compatible with ``pyscf.geomopt``)."""

    def __init__(self, gvb_grad):
        lib.GradScanner.__init__(self, gvb_grad)

    def __call__(self, mol_or_geom, **kwargs):
        if isinstance(mol_or_geom, gto.MoleBase):
            mol = mol_or_geom
        else:
            mol = self.mol.set_geom_(mol_or_geom, inplace=False)
        self.reset(mol)
        e_tot = self.base(mol)
        de = self.kernel(**kwargs)
        return float(e_tot), de


def grad_elec(gvb_grad, mo_coeff=None, ci=None, atmlst=None):
    """Electronic contribution to analytical GVB / GVB-PP nuclear gradients."""
    gvb = gvb_grad.base
    mol = gvb_grad.mol
    log = logger.new_logger(gvb_grad)

    if int(gvb.frozen) > 0:
        raise NotImplementedError(
            f"Analytical GVB nuclear gradient requires fully variational orbitals "
            f"(frozen=0), but got frozen={gvb.frozen}. "
            f"Disable FcGVB (frozen=0) for gradient calculations."
        )

    if mo_coeff is None:
        mo_coeff = gvb.mo_coeff
    if ci is None:
        ci = gvb.ci
    if mo_coeff is None:
        raise RuntimeError("GVB object has not been converged (mo_coeff is None).")

    mf_grad = gvb_grad._get_1e_grad_obj()
    hcore_deriv = mf_grad.hcore_generator(mol)
    s1 = mf_grad.get_ovlp(mol)

    h1e = gvb.get_hcore()
    eris_obj = gvb.ao2mo(mo_coeff, h1e)
    _, ci, _, _ = gvb.evaluate(mo_coeff, h1e, ci=ci, eris=eris_obj, optimize_ci=False)
    w_mat = eris_obj.w_mat
    eris_obj = None

    f_occ, a_mat, b_mat = gvb.get_couplings(ci)
    w_sym = 0.5 * (w_mat + w_mat.T)
    dm_shells = gvb.make_shell_rdm1(mo_coeff)
    dm_tot = np.einsum("s,suv->uv", 2.0 * f_occ, dm_shells)
    dme0 = 2.0 * (mo_coeff @ w_sym @ mo_coeff.T)

    if mol._pseudo:
        from pyscf.gto.pp_int import vpploc_nuc_grad, vppnl_nuc_grad

        de = vpploc_nuc_grad(mol, dm_tot) + vppnl_nuc_grad(mol, dm_tot)
    else:
        de = np.zeros((mol.natm, 3), dtype=float)

    t0 = (logger.process_clock(), logger.perf_counter())
    vj1, vk1, de_aux = gvb_grad._get_jk_deriv(dm_shells, mo_coeff, a_mat, b_mat)
    log.timer("GVB gradients of 2e part", *t0)

    if atmlst is None:
        atmlst = range(mol.natm)
    else:
        de = de[atmlst]

    dm_j = np.tensordot(a_mat, dm_shells, axes=([0], [0]))
    dm_k = np.tensordot(b_mat, dm_shells, axes=([0], [0]))

    aoslices = mol.aoslice_by_atom()
    for k, ia in enumerate(atmlst):
        p0, p1 = aoslices[ia, 2:]
        h1ao = hcore_deriv(ia)
        de[k] += np.einsum("xij,ij->x", h1ao, dm_tot)
        de[k] += 4.0 * np.einsum("sxij,sij->x", vj1[:, :, p0:p1], dm_j[:, p0:p1])
        de[k] += 4.0 * np.einsum("sxij,sij->x", vk1[:, :, p0:p1], dm_k[:, p0:p1])
        de[k] -= 2.0 * np.einsum("xij,ij->x", s1[:, p0:p1], dme0[p0:p1])
        if de_aux is not None:
            de[k] += de_aux[ia]

    return de


class Gradients(grhf.GradientsBase):
    """Analytical nuclear gradients for exact and density-fitted GVB / GVB-PP."""

    auxbasis_response = True

    def __init__(self, gvb):
        self.base = gvb
        self.mol = gvb.mol
        self.verbose = gvb.verbose
        self.stdout = gvb.stdout
        self.max_memory = gvb.max_memory
        self.atmlst = None
        self.de = None
        self._keys = set(self.__dict__.keys())

    def dump_flags(self, verbose: int | None = None):
        log = logger.new_logger(self, verbose)
        log.info("")
        log.info("******** %s for %s ********", self.__class__, self.base.__class__)
        if getattr(self.base, "with_df", None) is not None:
            log.info("auxbasis_response = %s", self.auxbasis_response)
        log.info(
            "max_memory %d MB (current use %d MB)",
            self.max_memory,
            lib.current_memory()[0],
        )
        return self

    def reset(self, mol=None):
        if mol is not None:
            self.mol = mol
        self.base.reset(mol)
        return self

    def as_scanner(self):
        """Return a callable nuclear-gradient scanner returning ``(e_tot, grad)``."""
        if isinstance(self, lib.GradScanner):
            return self
        logger.info(self, "Create scanner for %s", self.__class__)
        name = self.__class__.__name__ + _GVBGradScanner.__name_mixin__
        return lib.set_class(
            _GVBGradScanner(self), (_GVBGradScanner, self.__class__), name
        )

    def _get_1e_grad_obj(self):
        """Return reference SCF gradient object with QM/MM decoration preserved."""
        mf = self.base._scf
        mf_grad = mf.nuc_grad_method()
        from pyscf import qmmm

        if isinstance(mf, qmmm.QMMM) and not isinstance(mf_grad, qmmm.QMMMGrad):
            mf_grad = qmmm.itrf.qmmm_grad_for_scf(mf_grad)
        return mf_grad

    def _get_jk_deriv(
        self,
        dm_shells: np.ndarray,
        mo_coeff: np.ndarray,
        a_mat: np.ndarray,
        b_mat: np.ndarray,
    ):
        return self.base._eri_engine().get_jk_deriv(
            self, dm_shells, mo_coeff, a_mat, b_mat
        )

    def grad_nuc(self, mol=None, atmlst=None):
        if mol is None:
            mol = self.mol
        mf_grad = self._get_1e_grad_obj()
        return mf_grad.grad_nuc(mol, atmlst=atmlst)

    def grad_elec(self, mo_coeff=None, ci=None, atmlst=None):
        return grad_elec(self, mo_coeff=mo_coeff, ci=ci, atmlst=atmlst)

    def kernel(self, mo_coeff=None, ci=None, atmlst=None):
        cput0 = (logger.process_clock(), logger.perf_counter())
        if self.verbose >= logger.INFO:
            self.dump_flags()
        if atmlst is None:
            atmlst = self.atmlst
        else:
            self.atmlst = atmlst
        if atmlst is None:
            atmlst = range(self.mol.natm)

        de_elec = self.grad_elec(mo_coeff=mo_coeff, ci=ci, atmlst=atmlst)
        de_nuc = self.grad_nuc(self.mol, atmlst=atmlst)
        self.de = de_elec + de_nuc

        if self.verbose >= logger.NOTE:
            log = logger.new_logger(self)
            log.note(
                "--------------- %s gradients ---------------",
                self.base.__class__.__name__,
            )
            grhf._write(log, self.mol, self.de, atmlst)
            log.note("----------------------------------------------")
        logger.timer(self, "GVB nuclear grad", *cput0)
        return self.de


__all__ = ["Gradients", "grad_elec"]
