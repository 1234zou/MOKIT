"""Orbital ordering, pair sorting, analysis, and FCI expansion helpers for GVB-PP."""

from __future__ import annotations

import numpy as np

from pyscf import fci
from pyscf.lib import logger


def reorder_mo_gms2gau(
    mo_coeff: np.ndarray, ncore: int, nopen: int, npair: int
) -> np.ndarray:
    """Convert GVB MOs from GAMESS order to Gaussian/MOKIT order.

    GAMESS order:   [core | open_1..open_o | a_1, b_1, ..., a_N, b_N | vir]
    Gaussian order: [core | a_1, ..., a_N | open_1..open_o | b_N, ..., b_1 | vir]
    """
    mo = np.asarray(mo_coeff, dtype=float)
    nmo = mo.shape[1]
    p0 = ncore + nopen
    core_idx = list(range(ncore))
    open_idx = list(range(ncore, p0))
    a_idx = [p0 + 2 * k for k in range(npair)]
    b_idx = [p0 + 2 * k + 1 for k in range(npair - 1, -1, -1)]
    vir_idx = list(range(p0 + 2 * npair, nmo))
    order = core_idx + a_idx + open_idx + b_idx + vir_idx
    return mo[:, order].copy()


def reorder_mo_gau2gms(
    mo_coeff: np.ndarray, ncore: int, nopen: int, npair: int
) -> np.ndarray:
    """Convert GVB MOs from Gaussian/MOKIT order to GAMESS order.

    Gaussian order: [core | a_1, ..., a_N | open_1..open_o | b_N, ..., b_1 | vir]
    GAMESS order:   [core | open_1..open_o | a_1, b_1, ..., a_N, b_N | vir]
    """
    mo = np.asarray(mo_coeff, dtype=float)
    nmo = mo.shape[1]
    core_idx = list(range(ncore))
    a_start = ncore
    open_start = ncore + npair
    b_start = ncore + npair + nopen
    vir_start = ncore + 2 * npair + nopen

    open_idx = list(range(open_start, open_start + nopen))
    pair_idx = []
    for k in range(npair):
        pair_idx.append(a_start + k)
        pair_idx.append(b_start + (npair - 1 - k))
    vir_idx = list(range(vir_start, nmo))
    order = core_idx + open_idx + pair_idx + vir_idx
    return mo[:, order].copy()


def expand_pp_to_fci(ci: np.ndarray, nopen: int = 0) -> np.ndarray:
    """Expand GVB-PP pair coefficients into the active CAS FCI vector.

    Active space ordering follows GAMESS convention:
        [open_0, ..., open_{nopen-1}, a_0, b_0, ..., a_{npair-1}, b_{npair-1}]
    with ``norb = nopen + 2 * npair`` and ``nelec = (nopen + npair, npair)``.
    """
    ci = np.asarray(ci, dtype=float)
    npair = ci.shape[0]
    norb = nopen + 2 * npair
    neleca = nopen + npair
    nelecb = npair

    na = fci.cistring.num_strings(norb, neleca)
    nb = fci.cistring.num_strings(norb, nelecb)
    fcivec = np.zeros((na, nb), dtype=float)

    open_mask = (1 << nopen) - 1
    for m in range(1 << npair):
        amp = 1.0
        pair_mask = 0
        for k in range(npair):
            bit = (m >> k) & 1
            amp *= ci[k, bit]
            orb = nopen + 2 * k + bit
            pair_mask |= 1 << orb
        stra = open_mask | pair_mask
        strb = pair_mask
        ia = fci.cistring.str2addr(norb, neleca, stra)
        ib = fci.cistring.str2addr(norb, nelecb, strb)
        fcivec[ia, ib] = amp
    return fcivec


def sort_pairs(
    mo_coeff: np.ndarray,
    ci: np.ndarray,
    ncore: int,
    nopen: int,
    npair: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Canonicalize each pair (``c_a >= |c_b|``, ``c_a > 0``) and sort descending in ``c_a``."""
    mo = np.asarray(mo_coeff, dtype=float).copy()
    if npair == 0:
        return mo, np.zeros((0, 2), dtype=float)

    c = np.asarray(ci, dtype=float).copy()
    p0 = ncore + nopen

    for k in range(npair):
        ia = p0 + 2 * k
        ib = ia + 1
        if abs(c[k, 1]) > abs(c[k, 0]):
            c[k, 0], c[k, 1] = c[k, 1], c[k, 0]
            mo[:, [ia, ib]] = mo[:, [ib, ia]]
        if c[k, 0] < 0.0:
            c[k] = -c[k]

    order = np.argsort(-c[:, 0], kind="mergesort")
    c = c[order]
    pair_cols = mo[:, p0 : p0 + 2 * npair].copy()
    for new_k, old_k in enumerate(order):
        mo[:, p0 + 2 * new_k] = pair_cols[:, 2 * old_k]
        mo[:, p0 + 2 * new_k + 1] = pair_cols[:, 2 * old_k + 1]
    return mo, c


def get_mo_occ_gaussian(
    ci: np.ndarray | None,
    ncore: int,
    nopen: int,
    npair: int,
    nmo: int,
) -> np.ndarray:
    """Natural orbital occupation numbers in Gaussian/MOKIT orbital order."""
    occ = np.zeros(nmo, dtype=float)
    occ[:ncore] = 2.0
    if npair > 0:
        occ[ncore : ncore + npair] = 2.0 * ci[:, 0] ** 2
    if nopen > 0:
        o0 = ncore + npair
        occ[o0 : o0 + nopen] = 1.0
    if npair > 0:
        b0 = ncore + npair + nopen
        occ[b0 : b0 + npair] = 2.0 * ci[::-1, 1] ** 2
    return occ


def n_active_pairs(ci: np.ndarray | None, thres: float = 0.1) -> int:
    """Count strongly correlated pairs with ``|c_b| > thres``."""
    if ci is None or len(ci) == 0:
        return 0
    return int(np.sum(np.abs(np.asarray(ci, dtype=float)[:, 1]) > thres))


def analyze(gvb, verbose: int | None = None):
    """Log pair CI coefficients (MOKIT/GAMESS-parseable) and NOONs."""
    log = logger.new_logger(gvb, verbose)
    s2, mult = gvb.spin_square()
    log.note(
        "GVB-PP(%d)  ncore=%d  nopen=%d  <S^2>=%.4f  2S+1=%.1f  E(GVB) = %.12f",
        gvb.npair,
        gvb.ncore,
        gvb.nopen,
        s2,
        mult,
        gvb.e_tot,
    )
    if gvb.ci is not None and gvb.npair > 0:
        log.note("  pair        c_a          c_b         n_a        n_b")
        for k in range(gvb.npair):
            ca, cb = gvb.ci[k]
            log.note(
                "  %4d  %+11.7f  %+11.7f   %9.6f  %9.6f",
                k + 1,
                ca,
                cb,
                2.0 * ca * ca,
                2.0 * cb * cb,
            )
        log.note("GVB pair coefficients:")
        for k in range(gvb.npair):
            log.note(
                "   CICOEF(%3d)=%18.14f,%18.14f",
                2 * k + 1,
                gvb.ci[k, 0],
                gvb.ci[k, 1],
            )


__all__ = [
    "reorder_mo_gms2gau",
    "reorder_mo_gau2gms",
    "expand_pp_to_fci",
    "sort_pairs",
    "get_mo_occ_gaussian",
    "n_active_pairs",
    "analyze",
]
