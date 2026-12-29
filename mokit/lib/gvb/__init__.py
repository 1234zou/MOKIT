"""Generalized Valence Bond (GVB) and Perfect Pairing (GVB-PP) package in PySCF style.

Modules
-------
gvb.py
    Interface base class :class:`~gvb.gvb.GVBBase` (analogous to
    ``pyscf.mcscf.casci.CASBase``, not re-exported at top level) and
    strong-orthogonal Perfect Pairing subclass :class:`GVBPP`.
eris.py
    Exact two-electron integral engine (:class:`~gvb.eris.ElectronRepulsionIntegrals`,
    automatically switching between in-core MO-ERI and out-of-core direct AO).
df.py
    Density-fitted two-electron integral engine (:class:`~gvb.df.DensityFitting`,
    single-inheritance subclass auto-switching between in-core MO-ERI and
    out-of-core streaming DF) and :func:`~gvb.df.density_fit`.
solver.py
    Functional orbital optimization drivers (:func:`~gvb.solver.aughess`
    and :func:`~gvb.solver.lbfgs`).
guess.py
    Canonical, UNO (Amos-Hall SVD), and localized LMO (MINAO + Associated
    Virtual Exchange Jacobi) initial orbital guesses.
addons.py
    GAMESS/Gaussian orbital ordering, pair sorting, analysis, and FCI expansion.
grad.py
    Analytical nuclear gradients (:class:`Gradients`) supporting exact ERI,
    DF/RI-JK, ROGVB-PP, ECP, spin-free X2C, and order-independent QM/MM.
"""

from . import df, eris, solver
from .addons import (
    analyze,
    expand_pp_to_fci,
    get_mo_occ_gaussian,
    n_active_pairs,
    reorder_mo_gau2gms,
    reorder_mo_gms2gau,
    sort_pairs,
)
from .df import DensityFitting, density_fit
from .eris import ElectronRepulsionIntegrals
from .grad import Gradients, grad_elec
from .guess import canonical_init_guess, lmo_init_guess, uno_init_guess
from .gvb import GVBPP
from .solver import (
    _expmat,
    _lowdin_orth,
    _solve_augmented_hessian,
    expmat,
    lowdin_orth,
    newton,
    solve_augmented_hessian,
)

__all__ = [
    "GVBPP",
    "ElectronRepulsionIntegrals",
    "DensityFitting",
    "eris",
    "df",
    "solver",
    "density_fit",
    "newton",
    "Gradients",
    "grad_elec",
    "reorder_mo_gms2gau",
    "reorder_mo_gau2gms",
    "expand_pp_to_fci",
    "sort_pairs",
    "get_mo_occ_gaussian",
    "n_active_pairs",
    "analyze",
    "canonical_init_guess",
    "uno_init_guess",
    "lmo_init_guess",
    "expmat",
    "lowdin_orth",
    "solve_augmented_hessian",
    "_expmat",
    "_lowdin_orth",
    "_solve_augmented_hessian",
]
