"""Validation suite for GVBBase and GVBPP."""

from __future__ import annotations

import io

import numpy as np
import pytest
import scipy.linalg

import pathlib
import sys

pytest.importorskip("pyscf")
from pyscf import ao2mo, fci, gto, mcscf, scf  # noqa: E402

try:
    import mokit.lib.gvb as gvb_pkg
    from mokit.lib.gvb import (
        GVBPP,
        DensityFitting,
        ElectronRepulsionIntegrals,
        Gradients,
        _expmat,
        _lowdin_orth,
        df as gvb_df,
        eris as gvb_eris,
        expand_pp_to_fci,
        reorder_mo_gau2gms,
        reorder_mo_gms2gau,
    )
    from mokit.lib.gvb.gvb import GVBBase
except ImportError:
    _lib_dir = str(pathlib.Path(__file__).resolve().parents[2] / "mokit" / "lib")
    if _lib_dir not in sys.path:
        sys.path.insert(0, _lib_dir)
    import gvb as gvb_pkg
    from gvb import (
        GVBPP,
        DensityFitting,
        ElectronRepulsionIntegrals,
        Gradients,
        _expmat,
        _lowdin_orth,
        df as gvb_df,
        eris as gvb_eris,
        expand_pp_to_fci,
        reorder_mo_gau2gms,
        reorder_mo_gms2gau,
    )
    from gvb.gvb import GVBBase


def _cas_fci_expectation(mol, mo_coeff, ncore, nopen, ci):
    """Evaluate <Psi|H|Psi> independently via PySCF CASCI + direct_spin1 FCI."""
    npair = ci.shape[0]
    ncas = nopen + 2 * npair
    nelecas = (nopen + npair, npair)
    mc = mcscf.CASCI(mol, ncas, nelecas)
    h1eff, ecore = mc.get_h1eff(mo_coeff)
    eri_cas = mc.get_h2eff(mo_coeff)
    fcivec = expand_pp_to_fci(ci, nopen=nopen)
    assert np.isclose(np.linalg.norm(fcivec), 1.0, atol=1e-13)
    e_fci = float(ecore + fci.direct_spin1.energy(h1eff, eri_cas, fcivec, ncas, nelecas))
    s2, mult = fci.spin_op.spin_square(fcivec, ncas, nelecas)
    return e_fci, s2, mult


def test_class_hierarchy_and_aliases():
    assert issubclass(GVBPP, GVBBase)
    # Only GVBPP is exported at top level (mirroring PySCF CASBase / CASSCF)
    assert not hasattr(gvb_pkg, "GVB")
    assert not hasattr(gvb_pkg, "GVBBase")
    assert not hasattr(gvb_pkg, "PerfectPairing")

    # Single-inheritance 2-class ERI hierarchy (exact -> DF)
    assert issubclass(DensityFitting, ElectronRepulsionIntegrals)
    assert not hasattr(gvb_eris, "Incore")
    assert not hasattr(gvb_eris, "Outcore")
    assert not hasattr(gvb_df, "Incore")
    assert not hasattr(gvb_df, "Outcore")

    mol = gto.M(atom="H 0 0 0; H 0 0 0.74", basis="6-31g", verbose=0)
    mf_exact = scf.RHF(mol).run()
    mf_df = scf.RHF(mol).density_fit().run()

    gvb_exact = GVBPP(mf_exact, 1)
    gvb_df_obj = GVBPP(mf_df, 1)
    assert type(gvb_exact) is GVBPP
    assert type(gvb_df_obj) is GVBPP
    assert gvb_exact.with_df is None
    assert gvb_df_obj.with_df is mf_df.with_df

    # ao2mo() dispatches exact vs DF and auto-resolves incore vs outcore
    mo_exact = mf_exact.mo_coeff
    mo_df = mf_df.mo_coeff
    eri_exact = gvb_exact.ao2mo(mo_exact)
    eri_df = gvb_df_obj.ao2mo(mo_df)
    assert type(eri_exact) is ElectronRepulsionIntegrals and eri_exact.incore is True
    assert type(eri_df) is DensityFitting and eri_df.incore is True

    gvb_df_outcore = GVBPP(mf_df, 1)
    gvb_df_outcore.use_mo_eri = False
    eri_df_out = gvb_df_outcore.ao2mo(mo_df)
    assert type(eri_df_out) is DensityFitting and eri_df_out.incore is False

    mf_direct = scf.RHF(mol)
    mf_direct.direct_scf = True
    assert mf_direct._eri is None
    eri_direct = GVBPP(mf_direct, 1).ao2mo(mo_exact)
    assert type(eri_direct) is ElectronRepulsionIntegrals and eri_direct.incore is False
    # Explicit incore=True on direct-SCF mf builds AO integrals cleanly on demand
    eri_forced = ElectronRepulsionIntegrals(GVBPP(mf_direct, 1), mo_exact, incore=True)
    assert eri_forced.incore is True and eri_forced.h_mo is not None

    # undo_df() on DF object built from mf_df runs exact ERIs without mutating mf_df
    gvb_undone = gvb_df_obj.undo_df()
    assert gvb_undone.with_df is None
    assert mf_df.with_df is not None
    eri_undone = gvb_undone.ao2mo(mo_df)
    assert type(eri_undone) is ElectronRepulsionIntegrals and eri_undone.incore is False
    gvb_undone.conv_tol = 1e-11
    gvb_undone.conv_tol_grad = 1e-7
    gvb_undone.kernel()
    gvb_exact.conv_tol = 1e-11
    gvb_exact.conv_tol_grad = 1e-7
    gvb_exact.kernel()
    assert np.isclose(gvb_undone.e_tot, gvb_exact.e_tot, atol=1e-10)

    # Custom ao2mo hook (mcscf style) and auto-running un-converged _scf
    gvb_custom_ao2mo = GVBPP(mf_df, 1, init_guess="canonical")
    gvb_custom_ao2mo.conv_tol = 1e-11
    gvb_custom_ao2mo.conv_tol_grad = 1e-7
    gvb_custom_ao2mo.ao2mo = lambda mo=None, h1e=None: DensityFitting(
        gvb_custom_ao2mo, mo_coeff=mo, h1e=h1e, incore=False
    )
    gvb_custom_ao2mo.kernel()
    gvb_df_obj.conv_tol = 1e-11
    gvb_df_obj.conv_tol_grad = 1e-7
    gvb_df_obj.kernel()
    assert np.isclose(gvb_custom_ao2mo.e_tot, gvb_df_obj.e_tot, atol=1e-10)

    gvb_autorun = GVBPP(scf.RHF(mol), 1, init_guess="canonical").run()
    assert gvb_autorun.converged
    assert np.isclose(gvb_autorun.e_tot, gvb_exact.e_tot, atol=1e-9)


def test_base_class_interface_and_npair_zero_rhf_rohf():
    # GVBBase is an abstract-style interface (mirroring pyscf.mcscf.casci.CASBase)
    mol = gto.M(atom="O 0 0 0; H 0 0.757 0.587; H 0 -0.757 0.587", basis="sto-3g", verbose=0)
    mf = scf.RHF(mol).run()
    base = GVBBase(mf)
    with pytest.raises(NotImplementedError):
        base.get_shell_slices()
    with pytest.raises(NotImplementedError):
        base.get_couplings()
    with pytest.raises(NotImplementedError):
        base.ao2mo(mf.mo_coeff)

    # Closed-shell H2O via GVBPP(npair=0) reproduces RHF from perturbed orbitals
    rng = np.random.default_rng(7)
    nmo = mf.mo_coeff.shape[1]
    k_rand = rng.normal(scale=0.15, size=(nmo, nmo))
    k_rand = 0.5 * (k_rand - k_rand.T)
    mo0 = mf.mo_coeff @ scipy.linalg.expm(k_rand)

    gvb_rhf = GVBPP(mf, npair=0, mo_coeff=mo0)
    gvb_rhf.conv_tol = 1e-11
    gvb_rhf.conv_tol_grad = 1e-7
    gvb_rhf.kernel()
    assert gvb_rhf.converged
    assert np.isclose(gvb_rhf.e_tot, mf.e_tot, atol=1e-9)

    # Open-shell triplet O2 via GVBPP(npair=0) reproduces ROHF from perturbed orbitals
    mol_o2 = gto.M(atom="O 0 0 0; O 0 0 1.21", basis="sto-3g", spin=2, verbose=0)
    mf_o2 = scf.ROHF(mol_o2).run()
    mo_stab = mf_o2.stability()[0]
    mf_o2_stab = scf.ROHF(mol_o2).newton().run(mo_stab)
    nmo2 = mf_o2.mo_coeff.shape[1]
    k2 = rng.normal(scale=0.12, size=(nmo2, nmo2))
    k2 = 0.5 * (k2 - k2.T)
    mo2 = mf_o2_stab.mo_coeff @ scipy.linalg.expm(k2)

    gvb_rohf = GVBPP(mf_o2, npair=0, mo_coeff=mo2)
    gvb_rohf.conv_tol = 1e-11
    gvb_rohf.conv_tol_grad = 1e-7
    gvb_rohf.kernel()
    assert gvb_rohf.converged
    assert np.isclose(gvb_rohf.e_tot, mf_o2_stab.e_tot, atol=1e-9)


@pytest.mark.parametrize("method", ["aughess", "lbfgs"])
def test_npair_zero_matches_hf(method):
    mol = gto.M(atom="O 0 0 0; H 0 0 0.97", basis="6-31g", spin=1, verbose=0)
    mf = scf.ROHF(mol).run()
    gvb = GVBPP(mf, npair=0)
    gvb.conv_tol = 1e-11
    gvb.conv_tol_grad = 1e-7
    getattr(gvb, method)()
    assert gvb.converged
    assert np.isclose(gvb.e_tot, mf.e_tot, atol=1e-9)
    dm_a, dm_b = gvb.make_rdm1s()
    s = mol.intor_symmetric("int1e_ovlp")
    assert np.isclose(np.trace(dm_a @ s), mol.nelec[0], atol=1e-10)
    assert np.isclose(np.trace(dm_b @ s), mol.nelec[1], atol=1e-10)


@pytest.mark.parametrize(
    "atom,basis",
    [
        ("H 0 0 0; H 0 0 0.74", "cc-pVDZ"),
        ("H 0 0 0; H 0 0 2.0", "6-31g"),
        ("Li 0 0 0; H 0 0 2.2", "6-31g"),
        ("C 0 0 0; C 0 0 1.34; H 0 0.92 -0.57; H 0 -0.92 -0.57; H 0 0.92 1.91; H 0 -0.92 1.91", "sto-3g"),
    ],
)
def test_gvb1_equals_casscf22(atom, basis):
    mol = gto.M(atom=atom, basis=basis, verbose=0)
    mf = scf.RHF(mol).run()

    mc = mcscf.CASSCF(mf, 2, 2)
    mc.conv_tol = 1e-11
    mc.conv_tol_grad = 1e-7
    mc.kernel()

    gvb = GVBPP(mf, npair=1, init_guess="canonical")
    gvb.conv_tol = 1e-11
    gvb.conv_tol_grad = 1e-7
    gvb.kernel()

    assert gvb.converged
    assert np.isclose(gvb.e_tot, mc.e_tot, atol=1e-8), (
        f"GVB(1)={gvb.e_tot:.10f} vs CASSCF(2,2)={mc.e_tot:.10f}"
    )

    # Also verify exact FCI energy match
    e_fci, s2, mult = _cas_fci_expectation(mol, gvb.mo_coeff, gvb.ncore, gvb.nopen, gvb.ci)
    assert np.isclose(gvb.e_tot, e_fci, atol=1e-11)
    assert np.isclose(s2, 0.0, atol=1e-12)
    assert np.isclose(mult, 1.0, atol=1e-12)


@pytest.mark.parametrize(
    "atom,spin,npair,basis",
    [
        ("O 0 0 0; H 0 0.9 0.7; H 0 -0.9 0.7", 0, 2, "sto-3g"),  # closed-shell multi-pair
        ("O 0 0 0; H 0 0 1.3", 1, 2, "6-31g"),                    # doublet ROGVB-PP
        ("O 0 0 0; O 0 0 1.5", 2, 2, "6-31g"),                    # triplet ROGVB-PP
    ],
)
def test_gradient_and_coupled_hessian_vs_finite_difference(atom, spin, npair, basis):
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = scf.ROHF(mol).run() if spin > 0 else scf.RHF(mol).run()
    gvb = GVBPP(mf, npair=npair, init_guess="canonical")
    h1e = gvb.get_hcore()

    # Start at a non-stationary orbital point so gradient, 1e Hessian, and CI coupling are all nonzero
    mo0, _ = gvb.get_init_guess()
    rng = np.random.default_rng(42 + spin)
    nmo = mo0.shape[1]
    rows, cols = gvb.uniq_var_indices(nmo)
    nvar = rows.size
    x_shift = rng.normal(scale=0.10, size=nvar)
    mo_pt = mo0 @ scipy.linalg.expm(gvb.unpack_uniq_var(x_shift, nmo))

    eris_pt = gvb.ao2mo(mo_pt, h1e)
    _, ci_pt, _, _ = gvb.evaluate(mo_pt, h1e, eris=eris_pt, optimize_ci=True)
    g_ana, hop_coupled, _ = gvb.gen_g_hop(mo_pt, h1e, ci=ci_pt, eris=eris_pt, coupled_ci=True)
    _, hop_fixed, _ = gvb.gen_g_hop(mo_pt, h1e, ci=ci_pt, eris=eris_pt, coupled_ci=False)

    # 4a. Central finite difference for gradient along random directions
    eps_g = 1e-6
    for _ in range(4):
        d = rng.normal(size=nvar)
        d /= np.linalg.norm(d)
        mo_p = mo_pt @ scipy.linalg.expm(gvb.unpack_uniq_var(eps_g * d, nmo))
        mo_m = mo_pt @ scipy.linalg.expm(gvb.unpack_uniq_var(-eps_g * d, nmo))
        ep = gvb.evaluate(mo_p, h1e, ci=ci_pt, optimize_ci=True)[0]
        em = gvb.evaluate(mo_m, h1e, ci=ci_pt, optimize_ci=True)[0]
        dg_fd = (ep - em) / (2.0 * eps_g)
        dg_ana = float(np.dot(g_ana, d))
        assert np.isclose(dg_ana, dg_fd, atol=1e-7, rtol=1e-6), (
            f"Directional gradient err = {abs(dg_ana - dg_fd):.3e}"
        )

    # 4b. Exact coupled & uncoupled Hessian-vector product H * v via gradient FD
    # Using BCH: e^{s u + t v} = e^{t v} e^{s (u - (t/2)[v, u]) + O(s^2, s t^2)},
    # so u^T H_sym v = d/dt|_{t=0} <g(C e^{t v}), u> - (1/2) <g(C), [v, u]>.
    u = rng.normal(size=nvar)
    u /= np.linalg.norm(u)
    v = rng.normal(size=nvar)
    v /= np.linalg.norm(v)
    u_mat = gvb.unpack_uniq_var(u, nmo)
    v_mat = gvb.unpack_uniq_var(v, nmo)
    g_mat = gvb.unpack_uniq_var(g_ana, nmo)
    # Inner product of two packed antisymmetric vectors a, b is -0.5 * tr(A @ B)
    # Commutator [v_mat, u_mat] is antisymmetric:
    comm_vu = v_mat @ u_mat - u_mat @ v_mat
    bch_corr = -0.5 * (-0.5 * float(np.trace(g_mat @ comm_vu)))

    eps_h = 1e-6
    mo_p = mo_pt @ scipy.linalg.expm(eps_h * v_mat)
    mo_m = mo_pt @ scipy.linalg.expm(-eps_h * v_mat)
    for coupled, hop in [(False, hop_fixed), (True, hop_coupled)]:
        uhv_ana = float(np.dot(u, hop(v)))
        vhu_ana = float(np.dot(v, hop(u)))
        assert np.isclose(uhv_ana, vhu_ana, atol=1e-9), "Hessian must be symmetric"

        gp = gvb.evaluate(mo_p, h1e, ci=ci_pt, optimize_ci=coupled)[3]
        gm = gvb.evaluate(mo_m, h1e, ci=ci_pt, optimize_ci=coupled)[3]
        uhv_fd = float(np.dot(u, (gp - gm) / (2.0 * eps_h))) + bch_corr
        assert np.isclose(uhv_ana, uhv_fd, atol=1e-6, rtol=1e-6), (
            f"coupled={coupled} u^T H v ana={uhv_ana:.10f} vs fd={uhv_fd:.10f}"
        )


def test_h2o_stretched_2pair_fci_and_bounds():
    # Stretched water (both O-H bonds stretched to 1.5 A, classic MOKIT example)
    r = 1.5
    ang = np.deg2rad(104.5 / 2.0)
    mol = gto.M(
        atom=f"O 0 0 0; H 0 {r*np.sin(ang):.6f} {r*np.cos(ang):.6f}; "
             f"H 0 {-r*np.sin(ang):.6f} {r*np.cos(ang):.6f}",
        basis="6-31g",
        verbose=0,
    )
    mf = scf.RHF(mol).run()

    gvb_so = GVBPP(mf, npair=2, init_guess="lmo")
    gvb_so.conv_tol = 1e-10
    gvb_so.conv_tol_grad = 1e-6
    gvb_so.aughess()

    gvb_lb = GVBPP(mf, npair=2, init_guess="lmo")
    gvb_lb.max_cycle = 150
    gvb_lb.conv_tol = 1e-10
    gvb_lb.conv_tol_grad = 1e-6
    gvb_lb.lbfgs()

    # Use GVB-PP orbitals (in Gaussian/MOKIT order) as CASSCF(4,4) initial guess
    mc = mcscf.CASSCF(mf, 4, 4).run(gvb_so.to_gaussian_order())

    assert gvb_so.converged
    assert gvb_lb.converged
    # Both optimizers reach the same minimum
    assert np.isclose(gvb_so.e_tot, gvb_lb.e_tot, atol=1e-8)
    # Variational bounds: E(CASSCF(4,4)) <= E(GVB(2)) < E(RHF)
    assert mc.e_tot - 1e-7 <= gvb_so.e_tot < mf.e_tot - 0.04
    # Exact FCI energy check on the converged GVB-PP wavefunction
    e_fci, s2, mult = _cas_fci_expectation(
        mol, gvb_so.mo_coeff, gvb_so.ncore, gvb_so.nopen, gvb_so.ci
    )
    assert np.isclose(gvb_so.e_tot, e_fci, atol=1e-11)
    assert np.isclose(s2, 0.0, atol=1e-12)
    assert gvb_so.n_active_pairs(thres=0.1) == 2


def test_n2_stretched_3pair_uno_and_lmo():
    # Triple-bond stretching of N2 at R = 2.0 A -> 3 strongly correlated pairs
    mol = gto.M(atom="N 0 0 0; N 0 0 2.0", basis="6-31g", verbose=0)
    mf_r = scf.RHF(mol).run()
    # Broken-symmetry UHF guess
    mf_u = scf.UHF(mol)
    dm_init = mf_u.get_init_guess()
    # Break alpha/beta symmetry on the two nitrogens
    dm_a = dm_init[0].copy()
    dm_b = dm_init[1].copy()
    nao_half = mol.nao // 2
    dm_a[:nao_half, :nao_half] *= 1.4
    dm_b[nao_half:, nao_half:] *= 1.4
    mf_u.kernel(dm0=(dm_a, dm_b))

    gvb_uno = GVBPP(mf_u, npair=3, init_guess="uno")
    gvb_uno.conv_tol = 1e-10
    gvb_uno.conv_tol_grad = 1e-6
    gvb_uno.kernel()
    assert gvb_uno.converged

    mc = mcscf.CASSCF(mf_r, 6, 6).run(gvb_uno.to_gaussian_order())
    # Variational bounds: E(CASSCF(6,6)) <= E(GVB(3)) << E(RHF)
    assert mc.e_tot - 1e-7 <= gvb_uno.e_tot < mf_r.e_tot - 0.15
    e_fci, s2, _ = _cas_fci_expectation(
        mol, gvb_uno.mo_coeff, gvb_uno.ncore, gvb_uno.nopen, gvb_uno.ci
    )
    assert np.isclose(gvb_uno.e_tot, e_fci, atol=1e-11)
    assert np.isclose(s2, 0.0, atol=1e-12)
    assert gvb_uno.n_active_pairs(thres=0.1) == 3


def test_open_shell_rogvb_fci_exact():
    # Triplet O2 at stretched bond length (spin=2, nopen=2, npair=2)
    mol = gto.M(atom="O 0 0 0; O 0 0 1.6", basis="6-31g", spin=2, verbose=0)
    mf = scf.ROHF(mol).run()
    gvb = GVBPP(mf, npair=2, init_guess="lmo")
    gvb.conv_tol = 1e-10
    gvb.conv_tol_grad = 1e-6
    gvb.kernel()
    assert gvb.converged
    assert gvb.e_tot < mf.e_tot - 1e-3

    # Independent FCI expectation check (tests core-open, open-open, open-pair, pair-pair couplings)
    e_fci, s2, mult = _cas_fci_expectation(
        mol, gvb.mo_coeff, gvb.ncore, gvb.nopen, gvb.ci
    )
    assert np.isclose(gvb.e_tot, e_fci, atol=1e-11)
    assert np.isclose(s2, 2.0, atol=1e-12)
    assert np.isclose(mult, 3.0, atol=1e-12)
    assert gvb.spin_square() == (2.0, 3.0)


def test_density_fitting_and_frozen_core():
    mol = gto.M(
        atom="O 0 0 0; H 0 0.757 0.587; H 0 -0.757 0.587",
        basis="cc-pVDZ",
        verbose=0,
    )
    mf_df = scf.RHF(mol).density_fit().run()
    gvb_df = GVBPP(mf_df, npair=2, init_guess="lmo")
    gvb_df.conv_tol = 1e-9
    gvb_df.conv_tol_grad = 1e-5
    gvb_df.kernel()
    assert gvb_df.converged
    assert gvb_df.e_tot < mf_df.e_tot

    # Frozen core (FcGVB): 1s core orbital of O stays strictly unchanged
    gvb_fc = GVBPP(mf_df, npair=2, init_guess="lmo")
    gvb_fc.frozen = 1
    gvb_fc.conv_tol = 1e-10
    gvb_fc.conv_tol_grad = 1e-6
    mo_init, _ = gvb_fc.get_init_guess()
    gvb_fc.kernel(mo_init)
    assert gvb_fc.converged
    assert np.allclose(gvb_fc.mo_coeff[:, 0], mo_init[:, 0], atol=1e-13)

    # Relaxing the frozen 1s core from the same basin must strictly lower (or equal) energy
    gvb_relax = GVBPP(mf_df, npair=2)
    gvb_relax.conv_tol = 1e-10
    gvb_relax.conv_tol_grad = 1e-6
    gvb_relax.kernel(gvb_fc.mo_coeff)
    assert gvb_relax.converged
    assert gvb_relax.e_tot <= gvb_fc.e_tot + 1e-10


def test_benzene_3pi_df_gvbpp():
    # Planar benzene (D6h): 3 pi/pi* correlated pairs via density-fitted GVB-PP(3)
    r_cc = 1.397
    r_ch = 1.397 + 1.084
    atoms = []
    for k in range(6):
        th = k * np.pi / 3.0
        atoms.append(f"C {r_cc*np.cos(th):.6f} {r_cc*np.sin(th):.6f} 0.0")
        atoms.append(f"H {r_ch*np.cos(th):.6f} {r_ch*np.sin(th):.6f} 0.0")
    mol = gto.M(atom="; ".join(atoms), basis="6-31g", verbose=0)
    mf = scf.RHF(mol).density_fit().run()

    from pyscf import lo

    # Select and localize the 3 occupied pi and 3 lowest virtual pi* MOs
    # deterministically (in 6-31g, 2 pi + 1 C-C sigma lies ~1.1 mHa below 3 pi;
    # localizing inside the pi subspace guarantees the 3-Kekule-pi basin).
    ovlp = mf.get_ovlp()
    pz_idx = [i for i, lbl in enumerate(mol.ao_labels()) if "pz" in lbl]
    c_pz = mf.mo_coeff[pz_idx, :]
    pz_wt = np.einsum("up,uv,vp->p", c_pz, ovlp[np.ix_(pz_idx, pz_idx)], c_pz)
    nocc = mol.nelectron // 2
    pi_occ = [p for p in range(nocc) if pz_wt[p] > 0.5]
    pi_vir = [p for p in range(nocc, mf.mo_coeff.shape[1]) if pz_wt[p] > 0.5][:3]
    sig_occ = [p for p in range(nocc) if p not in pi_occ]
    rest_vir = [p for p in range(nocc, mf.mo_coeff.shape[1]) if p not in pi_vir]

    c_pi_o = lo.PM(mol, mf.mo_coeff[:, pi_occ]).kernel()
    c_pi_v = lo.PM(mol, mf.mo_coeff[:, pi_vir]).kernel()
    ao_o = (ovlp @ c_pi_o) * c_pi_o
    ao_v = (ovlp @ c_pi_v) * c_pi_v
    match_v = np.argmax(ao_o.T @ ao_v, axis=1)
    pair_cols = []
    for k in range(3):
        pair_cols.append(c_pi_o[:, k : k + 1])
        pair_cols.append(c_pi_v[:, int(match_v[k]) : int(match_v[k]) + 1])
    mo_3pi = np.hstack([mf.mo_coeff[:, sig_occ], *pair_cols, mf.mo_coeff[:, rest_vir]])

    gvb = GVBPP(mf, npair=3)
    gvb.conv_tol = 1e-9
    gvb.conv_tol_grad = 1e-5
    gvb.kernel(mo_3pi)
    assert gvb.converged
    assert gvb.e_tot < mf.e_tot - 0.04
    # Three Kekule pi pairs in benzene are degenerate in GVB-PP
    assert gvb.n_active_pairs(thres=0.1) == 3
    assert np.allclose(gvb.ci[:, 0], gvb.ci[0, 0], atol=1e-4)
    # Exact FCI energy check against CAS(6,6)
    e_fci, s2, mult = _cas_fci_expectation(
        mol, gvb.mo_coeff, gvb.ncore, gvb.nopen, gvb.ci
    )
    # Note: DF-GVB vs exact-ERI CASCI differs only by tiny DF error (~1e-4 Ha),
    # so verify exact-ERI energy via non-DF GVB evaluation on the same orbitals
    mf_exact = scf.RHF(mol)
    gvb_chk = GVBPP(mf_exact, npair=3)
    e_elec_ex = gvb_chk.evaluate(gvb.mo_coeff, gvb_chk.get_hcore(), ci=gvb.ci, optimize_ci=False)[0]
    e_exact = gvb_chk.energy_nuc() + e_elec_ex
    assert np.isclose(e_exact, e_fci, atol=1e-10)
    assert np.isclose(s2, 0.0, atol=1e-12)
    assert np.isclose(mult, 1.0, atol=1e-12)


def test_gms_gaussian_order_roundtrip_and_sorting():
    mol = gto.M(atom="O 0 0 0; H 0 0 1.2", basis="6-31g", spin=1, verbose=0)
    mf = scf.ROHF(mol).run()
    gvb = GVBPP(mf, npair=2, init_guess="lmo").run()
    assert gvb.converged
    # Pairs sorted descending in c_a (MOKIT gvb_sort_pairs convention)
    assert gvb.ci[0, 0] >= gvb.ci[1, 0] - 1e-12
    assert np.all(gvb.ci[:, 0] >= np.abs(gvb.ci[:, 1]) - 1e-12)
    assert np.all(gvb.ci[:, 0] > 0.0)

    # GAMESS <-> Gaussian roundtrip
    mo_gau = gvb.to_gaussian_order()
    mo_back = gvb.from_gaussian_order(mo_gau)
    assert np.allclose(mo_back, gvb.mo_coeff, atol=1e-14)
    # Check Gaussian ordering placement: [core | a1, a2 | open | b2, b1 | vir]
    nc, no, np_ = gvb.ncore, gvb.nopen, gvb.npair
    assert np.allclose(mo_gau[:, nc], gvb.mo_coeff[:, nc + no])          # a1
    assert np.allclose(mo_gau[:, nc + 1], gvb.mo_coeff[:, nc + no + 2])  # a2
    assert np.allclose(mo_gau[:, nc + 2], gvb.mo_coeff[:, nc])           # open
    assert np.allclose(mo_gau[:, nc + 3], gvb.mo_coeff[:, nc + no + 3])  # b2
    assert np.allclose(mo_gau[:, nc + 4], gvb.mo_coeff[:, nc + no + 1])  # b1

    # Gaussian-order NOONs must sum to total electron count and align with mo_gau
    occ_gau = gvb.get_mo_occ_gaussian()
    assert np.isclose(np.sum(occ_gau), mol.nelectron, atol=1e-12)
    assert np.allclose(occ_gau[nc : nc + np_], 2.0 * gvb.ci[:, 0] ** 2)
    assert np.allclose(occ_gau[nc + np_ : nc + np_ + no], 1.0)
    assert np.allclose(occ_gau[nc + np_ + no : nc + 2 * np_ + no], 2.0 * gvb.ci[::-1, 1] ** 2)


@pytest.mark.parametrize(
    "atom,spin,npair,basis",
    [
        ("O 0 0 0; H 0 0.9 0.7; H 0 -0.9 0.7", 0, 2, "6-31g"),
        ("O 0 0 0; H 0 0 1.3", 1, 2, "6-31g"),
        ("O 0 0 0; O 0 0 1.5", 2, 2, "6-31g"),
    ],
)
def test_df_gradient_and_coupled_hessian_vs_finite_difference(atom, spin, npair, basis):
    """Verify DF Incore & Outcore analytic gradient and coupled/uncoupled Hessian against BCH FD."""
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = (scf.ROHF(mol) if spin > 0 else scf.RHF(mol)).density_fit().run()
    gvb = GVBPP(mf, npair=npair, init_guess="lmo")
    h1e = gvb.get_hcore()

    mo0, _ = gvb.get_init_guess()
    rng = np.random.default_rng(7 + spin)
    nmo = mo0.shape[1]
    rows, cols = gvb.uniq_var_indices(nmo)
    nvar = rows.size
    mo_pt = _lowdin_orth(
        mo0 @ _expmat(gvb.unpack_uniq_var(0.08 * rng.standard_normal(nvar), nmo)),
        mf.get_ovlp(),
    )

    eris_inc = gvb.ao2mo(mo_pt, h1e)
    assert type(eris_inc) is DensityFitting and eris_inc.incore is True
    _, ci_pt, _, _ = gvb.evaluate(mo_pt, h1e, eris=eris_inc, optimize_ci=True)
    g_ana, hop_coupled, _ = gvb.gen_g_hop(mo_pt, h1e, ci=ci_pt, eris=eris_inc, coupled_ci=True)
    _, hop_fixed, _ = gvb.gen_g_hop(mo_pt, h1e, ci=ci_pt, eris=eris_inc, coupled_ci=False)

    u = rng.standard_normal(nvar)
    u /= np.linalg.norm(u)
    v = rng.standard_normal(nvar)
    v /= np.linalg.norm(v)
    u_mat = gvb.unpack_uniq_var(u, nmo)
    v_mat = gvb.unpack_uniq_var(v, nmo)
    g_mat = gvb.unpack_uniq_var(g_ana, nmo)
    comm_vu = v_mat @ u_mat - u_mat @ v_mat
    bch_corr = -0.5 * (-0.5 * float(np.trace(g_mat @ comm_vu)))

    eps = 1e-6
    mo_p = mo_pt @ scipy.linalg.expm(eps * v_mat)
    mo_m = mo_pt @ scipy.linalg.expm(-eps * v_mat)
    ep = gvb.evaluate(mo_p, h1e, ci=ci_pt, optimize_ci=True)[0]
    em = gvb.evaluate(mo_m, h1e, ci=ci_pt, optimize_ci=True)[0]
    assert np.isclose(float(np.dot(g_ana, v)), (ep - em) / (2.0 * eps), atol=1e-7, rtol=1e-6)

    for coupled, hop in [(False, hop_fixed), (True, hop_coupled)]:
        gp = gvb.evaluate(mo_p, h1e, ci=ci_pt, optimize_ci=coupled)[3]
        gm = gvb.evaluate(mo_m, h1e, ci=ci_pt, optimize_ci=coupled)[3]
        uhv_fd = float(np.dot(u, (gp - gm) / (2.0 * eps))) + bch_corr
        assert np.isclose(float(np.dot(u, hop(v))), uhv_fd, atol=1e-6, rtol=1e-6)


@pytest.mark.parametrize(
    "atom,spin,npair,basis,frozen",
    [
        ("O 0 0 0; H 0 0.9 0.7; H 0 -0.9 0.7", 0, 2, "6-31g", 0),
        ("O 0 0 0; H 0 0.9 0.7; H 0 -0.9 0.7", 0, 2, "6-31g", 3),  # frozen == ncore folding
        ("O 0 0 0; H 0 0 1.3", 1, 2, "6-31g", 0),
        ("O 0 0 0; O 0 0 1.5", 2, 2, "6-31g", 0),
        ("O 0 0 0; O 0 0 1.5", 2, 2, "6-31g", 5),  # open-shell frozen == ncore folding
    ],
)
def test_mo_eri_exact_equivalence(atom, spin, npair, basis, frozen):
    """Exact incore (MO-ERI) and outcore (shared-Fock AO) must match to machine precision."""
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = scf.RHF(mol).run() if spin == 0 else scf.ROHF(mol).run()

    gvb_out = GVBPP(mf, npair=npair, init_guess="lmo", frozen=frozen)
    gvb_out.use_mo_eri = False

    gvb_inc = GVBPP(mf, npair=npair, init_guess="lmo", frozen=frozen)
    gvb_inc.use_mo_eri = True

    mo0, _ = gvb_out.get_init_guess()
    rng = np.random.default_rng(19)
    nmo = mo0.shape[1]
    rows, cols = gvb_out.uniq_var_indices(nmo)
    mo = _lowdin_orth(mo0 @ _expmat(gvb_out.unpack_uniq_var(0.08 * rng.standard_normal(rows.size), nmo)), mf.get_ovlp())
    h1e = gvb_out.get_hcore()

    eris_out = gvb_out.ao2mo(mo, h1e)
    eris_inc = gvb_inc.ao2mo(mo, h1e)
    assert type(eris_out) is ElectronRepulsionIntegrals and eris_out.incore is False
    assert type(eris_inc) is ElectronRepulsionIntegrals and eris_inc.incore is True
    e_out, ci_out, _, g_out = gvb_out.evaluate(mo, h1e, eris=eris_out, optimize_ci=True)
    e_inc, ci_inc, _, g_inc = gvb_inc.evaluate(mo, h1e, eris=eris_inc, optimize_ci=True)

    assert np.isclose(e_inc, e_out, atol=1e-12)
    assert np.allclose(ci_inc, ci_out, atol=1e-12)
    assert np.allclose(g_inc, g_out, atol=1e-11)
    if frozen == 0:
        assert np.allclose(eris_inc.w_mat, eris_out.w_mat, atol=1e-11)

    v = rng.standard_normal(rows.size)
    v /= np.linalg.norm(v)
    # Call gen_g_hop repeatedly on the SAME eris_inc to verify idempotent kernel build
    for coupled in (False, True):
        g_o, hop_o, hd_o = gvb_out.gen_g_hop(mo, h1e, ci=ci_out, eris=eris_out, coupled_ci=coupled)
        g_i, hop_i, hd_i = gvb_inc.gen_g_hop(mo, h1e, ci=ci_inc, eris=eris_inc, coupled_ci=coupled)
        assert np.allclose(g_i, g_o, atol=1e-11)
        assert np.allclose(hop_i(v), hop_o(v), atol=1e-11)
        if not coupled:
            sample = np.linspace(0, rows.size - 1, min(rows.size, 8), dtype=int)
            for idx in sample:
                ei = np.zeros(rows.size)
                ei[idx] = 1.0
                assert np.isclose(hd_i[idx], hop_o(ei)[idx], atol=1e-11)


@pytest.mark.parametrize(
    "atom,spin,npair,basis,cache_mem",
    [
        ("O 0 0 0; H 0 0.9 0.7; H 0 -0.9 0.7", 0, 2, "6-31g", 4000.0),  # cached streaming DF
        ("O 0 0 0; H 0 0.9 0.7; H 0 -0.9 0.7", 0, 2, "6-31g", 0.001),   # uncached streaming DF
        ("O 0 0 0; H 0 0 1.3", 1, 2, "6-31g", 4000.0),                  # streaming DF doublet
        ("O 0 0 0; O 0 0 1.5", 2, 2, "6-31g", 0.001),                   # uncached streaming triplet
    ],
)
def test_df_incore_outcore_exact_equivalence(atom, spin, npair, basis, cache_mem):
    """DF incore (MO-ERI) and outcore (cached/uncached streaming) must match to machine precision."""
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)
    mf = (scf.RHF(mol) if spin == 0 else scf.ROHF(mol)).density_fit().run()

    gvb_inc = GVBPP(mf, npair=npair, init_guess="lmo")
    gvb_inc.use_mo_eri = True

    gvb_out = GVBPP(mf, npair=npair, init_guess="lmo")
    gvb_out.use_mo_eri = False
    gvb_out.max_memory = cache_mem

    mo0, _ = gvb_inc.get_init_guess()
    rng = np.random.default_rng(13)
    nmo = mo0.shape[1]
    rows, cols = gvb_inc.uniq_var_indices(nmo)
    mo = _lowdin_orth(mo0 @ _expmat(gvb_inc.unpack_uniq_var(0.08 * rng.standard_normal(rows.size), nmo)), mf.get_ovlp())
    h1e = gvb_inc.get_hcore()

    eris_inc = gvb_inc.ao2mo(mo, h1e)
    eris_out = gvb_out.ao2mo(mo, h1e)
    assert type(eris_inc) is DensityFitting and eris_inc.incore is True
    assert type(eris_out) is DensityFitting and eris_out.incore is False

    e_inc, ci_inc, _, g_inc = gvb_inc.evaluate(mo, h1e, eris=eris_inc, optimize_ci=True)
    e_out, ci_out, _, g_out = gvb_out.evaluate(mo, h1e, eris=eris_out, optimize_ci=True)
    if cache_mem < 0.01:
        assert eris_out.half_cache is None

    assert np.isclose(e_out, e_inc, atol=1e-12)
    assert np.allclose(ci_out, ci_inc, atol=1e-12)
    assert np.allclose(eris_out.w_mat, eris_inc.w_mat, atol=1e-11)
    assert np.allclose(g_out, g_inc, atol=1e-11)

    v = rng.standard_normal(rows.size)
    v /= np.linalg.norm(v)
    for coupled in (False, True):
        g_i, hop_i, hd_i = gvb_inc.gen_g_hop(mo, h1e, ci=ci_inc, eris=eris_inc, coupled_ci=coupled)
        g_o, hop_o, hd_o = gvb_out.gen_g_hop(mo, h1e, ci=ci_out, eris=eris_out, coupled_ci=coupled)
        assert np.allclose(g_o, g_i, atol=1e-11)
        assert np.allclose(hop_o(v), hop_i(v), atol=1e-11)
        if not coupled:
            sample = np.linspace(0, rows.size - 1, min(rows.size, 8), dtype=int)
            for idx in sample:
                ei = np.zeros(rows.size)
                ei[idx] = 1.0
                assert np.isclose(hd_i[idx], hop_i(ei)[idx], atol=1e-11)
                assert np.isclose(hd_o[idx], hop_o(ei)[idx], atol=1e-11)


def _fd_nuclear_gradient(build_gvb, mol, mo_ref, step=1e-4):
    """Central finite-difference nuclear gradient reusing converged orbitals."""
    coords0 = mol.atom_coords(unit="Bohr")
    grad_fd = np.zeros_like(coords0)
    for ia in range(mol.natm):
        for ix in range(3):
            e_pm = []
            for sign in (+1.0, -1.0):
                coords = coords0.copy()
                coords[ia, ix] += sign * step
                mol_d = mol.copy()
                mol_d.set_geom_(coords, unit="Bohr")
                gvb_d = build_gvb(mol_d)
                gvb_d.conv_tol = 1e-12
                gvb_d.conv_tol_grad = 1e-8
                gvb_d.kernel(mo_ref)
                assert gvb_d.converged
                e_pm.append(gvb_d.e_tot)
            grad_fd[ia, ix] = (e_pm[0] - e_pm[1]) / (2.0 * step)
    return grad_fd


@pytest.mark.parametrize(
    "atom,spin,npair,basis,use_df",
    [
        ("O 0 0 0; H 0 0.85 0.65; H 0 -0.85 0.65", 0, 2, "6-31g", False),
        ("O 0 0 0; H 0 0.85 0.65; H 0 -0.85 0.65", 0, 2, "6-31g", True),
        ("O 0 0 0; H 0 0 1.25", 1, 2, "6-31g", False),
        ("O 0 0 0; H 0 0 1.25", 1, 2, "6-31g", True),
        ("O 0 0 0; O 0 0 1.45", 2, 2, "6-31g", False),
    ],
)
def test_analytical_nuclear_gradient_exact_and_df(atom, spin, npair, basis, use_df):
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0)

    def build_gvb(m):
        mf = scf.RHF(m) if spin == 0 else scf.ROHF(m)
        if use_df:
            mf = mf.density_fit()
        mf.conv_tol = 1e-12
        mf.run()
        return GVBPP(mf, npair=npair, init_guess="lmo")

    gvb = build_gvb(mol)
    gvb.conv_tol = 1e-12
    gvb.conv_tol_grad = 1e-8
    gvb.kernel()
    assert gvb.converged

    g_ana = gvb.nuc_grad_method().kernel()
    g_fd = _fd_nuclear_gradient(build_gvb, mol, gvb.mo_coeff, step=1e-4)
    assert np.allclose(g_ana, g_fd, atol=1e-6)


def test_analytical_nuclear_gradient_ecp_x2c_qmmm_and_frozen_guard():
    # 1) ECP molecule (IH with Stuttgart ECP on I via def2-svp)
    mol_ecp = gto.M(atom="I 0 0 0; H 0 0 1.65", basis="def2-svp", ecp="def2-svp", verbose=0)
    assert mol_ecp.has_ecp()

    def build_ecp(m):
        mf = scf.RHF(m)
        mf.conv_tol = 1e-12
        mf.run()
        return GVBPP(mf, npair=1, init_guess="lmo")

    gvb_ecp = build_ecp(mol_ecp)
    gvb_ecp.conv_tol = 1e-12
    gvb_ecp.conv_tol_grad = 1e-8
    gvb_ecp.kernel()
    assert gvb_ecp.converged
    g_ana_ecp = gvb_ecp.nuc_grad_method().kernel()
    g_fd_ecp = _fd_nuclear_gradient(build_ecp, mol_ecp, gvb_ecp.mo_coeff, step=1e-4)
    assert np.allclose(g_ana_ecp, g_fd_ecp, atol=1e-6)

    # 2) Relativistic X2C (H2O / 6-31g)
    mol_x2c = gto.M(atom="O 0 0 0; H 0 0.8 0.6; H 0 -0.8 0.6", basis="6-31g", verbose=0)

    def build_x2c(m):
        mf = scf.RHF(m).x2c1e()
        mf.conv_tol = 1e-12
        mf.run()
        return GVBPP(mf, npair=2, init_guess="lmo")

    gvb_x2c = build_x2c(mol_x2c)
    gvb_x2c.conv_tol = 1e-12
    gvb_x2c.conv_tol_grad = 1e-8
    gvb_x2c.kernel()
    assert gvb_x2c.converged
    g_ana_x2c = gvb_x2c.nuc_grad_method().kernel()
    g_fd_x2c = _fd_nuclear_gradient(build_x2c, mol_x2c, gvb_x2c.mo_coeff, step=1e-4)
    assert np.allclose(g_ana_x2c, g_fd_x2c, atol=1e-6)

    # 3) QM/MM background point charges
    from pyscf import qmmm

    mm_coords = np.array([[2.5, 0.0, 0.0], [-2.0, 1.5, 0.5]])
    mm_charges = np.array([0.5, -0.5])

    def build_qmmm(m):
        mf = qmmm.mm_charge(scf.RHF(m), mm_coords, mm_charges, unit="Ang")
        mf.conv_tol = 1e-12
        mf.run()
        return GVBPP(mf, npair=2, init_guess="lmo")

    gvb_mm = build_qmmm(mol_x2c)
    gvb_mm.conv_tol = 1e-12
    gvb_mm.conv_tol_grad = 1e-8
    gvb_mm.kernel()
    assert gvb_mm.converged
    g_ana_mm = gvb_mm.nuc_grad_method().kernel()
    g_fd_mm = _fd_nuclear_gradient(build_qmmm, mol_x2c, gvb_mm.mo_coeff, step=1e-4)
    assert np.allclose(g_ana_mm, g_fd_mm, atol=1e-6)

    # 4) Frozen core must raise NotImplementedError for analytical gradients
    gvb_fc = GVBPP(scf.RHF(mol_x2c).run(), npair=2, frozen=1)
    gvb_fc.kernel()
    with pytest.raises(NotImplementedError):
        gvb_fc.nuc_grad_method().kernel()


def test_linear_dependency_basis_nmo_lt_nao():
    # Duplicate diffuse s-function on H to trigger linear dependency (nmo < nao)
    basis = {
        "O": gto.basis.load("6-31g", "O"),
        "H": gto.basis.parse(
            """
H S
  18.7311370 0.0334946
   2.8253937 0.2347269
   0.6401217 0.8137573
H S
   0.1612778 1.0
H S
   0.1612700 1.0
"""
        ),
    }
    mol = gto.M(atom="O 0 0 0; H 0 0.85 0.65; H 0 -0.85 0.65", basis=basis, verbose=0)
    mf_r = scf.remove_linear_dep_(scf.RHF(mol)).run()
    assert mf_r.mo_coeff.shape[1] < mol.nao

    gvb_r = GVBPP(mf_r, npair=2, init_guess="lmo")
    gvb_r.conv_tol = 1e-10
    gvb_r.conv_tol_grad = 1e-6
    gvb_r.kernel()
    assert gvb_r.converged
    assert gvb_r.mo_coeff.shape == mf_r.mo_coeff.shape
    ovlp = mol.intor_symmetric("int1e_ovlp")
    assert np.allclose(gvb_r.mo_coeff.T @ ovlp @ gvb_r.mo_coeff, np.eye(gvb_r.mo_coeff.shape[1]), atol=1e-11)

    mf_u = scf.remove_linear_dep_(scf.UHF(mol)).run()
    gvb_u = GVBPP(mf_u, npair=2, init_guess="uno")
    gvb_u.conv_tol = 1e-10
    gvb_u.conv_tol_grad = 1e-6
    gvb_u.kernel()
    assert gvb_u.converged
    assert gvb_u.mo_coeff.shape[1] == mf_r.mo_coeff.shape[1]
    assert np.isclose(gvb_u.e_tot, gvb_r.e_tot, atol=1e-8)


def test_pyscf_style_wrappers_density_fit_undo_df_and_newton():
    mol = gto.M(
        atom="O 0 0 0; H 0 0.85 0.65; H 0 -0.85 0.65",
        basis="6-31g",
        verbose=0,
    )
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    mf.run()

    gvb_exact = GVBPP(mf, npair=2, init_guess="lmo")
    gvb_exact.conv_tol = 1e-11
    gvb_exact.conv_tol_grad = 1e-7
    gvb_exact.kernel()
    assert gvb_exact.converged

    gvb_df_obj = GVBPP(mf, npair=2, init_guess="lmo").density_fit()
    assert gvb_df_obj.__class__ is GVBPP
    assert gvb_df_obj.with_df is not None
    assert getattr(mf, "with_df", None) is None
    gvb_df_obj.conv_tol = 1e-11
    gvb_df_obj.conv_tol_grad = 1e-7
    gvb_df_obj.kernel(gvb_exact.mo_coeff)
    assert gvb_df_obj.converged

    mf_df = scf.RHF(mol).density_fit()
    mf_df.conv_tol = 1e-12
    mf_df.run()
    gvb_from_df_mf = GVBPP(mf_df, npair=2)
    assert gvb_from_df_mf.__class__ is GVBPP
    assert gvb_from_df_mf.with_df is mf_df.with_df
    gvb_from_df_mf.conv_tol = 1e-11
    gvb_from_df_mf.conv_tol_grad = 1e-7
    gvb_from_df_mf.kernel(gvb_exact.mo_coeff)
    assert np.isclose(gvb_df_obj.e_tot, gvb_from_df_mf.e_tot, atol=1e-10)

    g_df_wrap = gvb_df_obj.nuc_grad_method().kernel()
    g_df_ref = gvb_from_df_mf.nuc_grad_method().kernel()
    assert isinstance(gvb_df_obj.nuc_grad_method(), Gradients)
    assert np.allclose(g_df_wrap, g_df_ref, atol=1e-7)

    gvb_undone = gvb_df_obj.undo_df()
    assert gvb_undone.__class__ is GVBPP
    assert gvb_undone.with_df is None
    gvb_undone.kernel(gvb_exact.mo_coeff)
    assert gvb_undone.converged
    assert np.isclose(gvb_undone.e_tot, gvb_exact.e_tot, atol=1e-10)

    # Also verify undo_df() on DF object built from mf_df runs exact ERIs without mutating mf_df
    gvb_undone_df_mf = gvb_from_df_mf.undo_df()
    assert gvb_undone_df_mf.__class__ is GVBPP
    assert gvb_undone_df_mf.with_df is None
    assert mf_df.with_df is not None
    gvb_undone_df_mf.kernel(gvb_exact.mo_coeff)
    assert np.isclose(gvb_undone_df_mf.e_tot, gvb_exact.e_tot, atol=1e-10)

    gvb_src = GVBPP(mf, npair=2, init_guess="lmo")
    gvb_nt = gvb_src.newton()
    assert gvb_nt is not gvb_src
    gvb_nt.kernel(gvb_exact.mo_coeff)
    assert gvb_nt.converged
    assert np.isclose(gvb_nt.e_tot, gvb_exact.e_tot, atol=1e-10)


@pytest.mark.parametrize("order", ["df_then_qmmm", "qmmm_then_df", "gvb_density_fit"])
def test_df_qmmm_gradient_all_wrapping_orders(order):
    """DF + QM/MM analytical nuclear gradient must match FD regardless of wrapping order."""
    from pyscf import qmmm

    mol = gto.M(atom="H 0 0 0; H 0 0 0.85", basis="6-31g", verbose=0)
    mm_coords = np.array([[0.0, 0.0, 2.5], [1.5, 0.5, -1.2]])
    mm_charges = np.array([0.8, -0.4])

    def build_gvb(m):
        if order == "df_then_qmmm":
            mf = qmmm.mm_charge(scf.RHF(m).density_fit(), mm_coords, mm_charges, unit="Ang")
            mf.conv_tol = 1e-12
            mf.run()
            return GVBPP(mf, npair=1, init_guess="canonical")
        if order == "qmmm_then_df":
            mf = qmmm.mm_charge(scf.RHF(m), mm_coords, mm_charges, unit="Ang").density_fit()
            mf.conv_tol = 1e-12
            mf.run()
            return GVBPP(mf, npair=1, init_guess="canonical")
        mf = qmmm.mm_charge(scf.RHF(m), mm_coords, mm_charges, unit="Ang")
        mf.conv_tol = 1e-12
        mf.run()
        return GVBPP(mf, npair=1, init_guess="canonical").density_fit()

    gvb = build_gvb(mol)
    gvb.conv_tol = 1e-12
    gvb.conv_tol_grad = 1e-8
    gvb.kernel()
    assert gvb.converged

    g_ana = gvb.nuc_grad_method().kernel()
    g_fd = _fd_nuclear_gradient(build_gvb, mol, gvb.mo_coeff, step=1e-4)
    # Non-symmetric point charge ensures genuine nonzero lateral gradient
    assert np.linalg.norm(g_fd[:, :2]) > 1e-3
    assert np.allclose(g_ana, g_fd, atol=1e-6)


@pytest.mark.parametrize("order", ["x2c_then_df", "df_then_x2c", "gvb_density_fit"])
def test_x2c_df_gradient_all_wrapping_orders(order):
    """Spin-free X2C + DF analytical nuclear gradient must match FD in all wrapping orders."""
    mol = gto.M(atom="O 0 0 0; H 0 0.8 0.6; H 0 -0.8 0.6", basis="6-31g", verbose=0)

    def build_gvb(m):
        if order == "x2c_then_df":
            mf = scf.RHF(m).x2c1e().density_fit()
            mf.conv_tol = 1e-12
            mf.run()
            return GVBPP(mf, npair=2, init_guess="lmo")
        if order == "df_then_x2c":
            mf = scf.RHF(m).density_fit().x2c1e()
            mf.conv_tol = 1e-12
            mf.run()
            return GVBPP(mf, npair=2, init_guess="lmo")
        mf = scf.RHF(m).x2c1e()
        mf.conv_tol = 1e-12
        mf.run()
        return GVBPP(mf, npair=2, init_guess="lmo").density_fit()

    gvb = build_gvb(mol)
    gvb.conv_tol = 1e-12
    gvb.conv_tol_grad = 1e-8
    gvb.kernel()
    assert gvb.converged

    g_ana = gvb.nuc_grad_method().kernel()
    g_fd = _fd_nuclear_gradient(build_gvb, mol, gvb.mo_coeff, step=1e-4)
    assert np.allclose(g_ana, g_fd, atol=1e-6)


def test_only_dfj_and_2c_x2c_rejected():
    mol = gto.M(atom="H 0 0 0; H 0 0 0.74", basis="6-31g", verbose=0)
    mf_dfj = scf.RHF(mol).density_fit(only_dfj=True).run()
    for ctor in (
        lambda: GVBBase(mf_dfj),
        lambda: GVBPP(mf_dfj, npair=1),
    ):
        with pytest.raises(NotImplementedError):
            ctor()

    mf_2c = scf.GHF(mol).x2c1e()
    with pytest.raises(NotImplementedError):
        GVBPP(mf_2c, npair=1)


@pytest.mark.parametrize("method", ["aughess", "lbfgs"])
def test_ci_nonconvergence_propagated_to_converged(method):
    """If pair CI fails to converge, gvb.converged must be False."""
    mol = gto.M(
        atom="H 0 0 0; H 0 0 1.2; H 1.5 0 0; H 1.5 0 1.2",
        basis="sto-3g",
        verbose=0,
    )
    mf = scf.RHF(mol).run()

    gvb_ok = GVBPP(mf, npair=2, init_guess="lmo")
    gvb_ok.conv_tol = 1e-10
    gvb_ok.conv_tol_grad = 1e-6
    getattr(gvb_ok, method)()
    assert gvb_ok.converged

    # Force pair CI to stop after 1 sweep from perturbed starting orbitals & CI
    gvb_bad = GVBPP(mf, npair=2, init_guess="lmo")
    gvb_bad.ci_max_cycle = 1
    gvb_bad.ci_conv_tol = 1e-14
    gvb_bad.conv_tol = 1e-10
    gvb_bad.conv_tol_grad = 1e-6
    gvb_bad.ci = np.array([[0.999, -np.sqrt(1.0 - 0.999**2)], [0.999, -np.sqrt(1.0 - 0.999**2)]])
    getattr(gvb_bad, method)(gvb_ok.mo_coeff)
    assert not gvb_bad.converged


@pytest.mark.parametrize("use_df", [False, True])
def test_pyscf_interfaces_scanner_reset_dump_flags_callback(use_df):
    """Verify dump_flags, callback, reset, and energy/gradient as_scanner()."""
    mol1 = gto.M(atom="H 0 0 0; H 0 0 0.74", basis="6-31g", verbose=0)
    mol2 = gto.M(atom="H 0 0 0; H 0 0 1.10", basis="6-31g", verbose=0)

    mf1 = scf.RHF(mol1)
    if use_df:
        mf1 = mf1.density_fit()
    mf1.conv_tol = 1e-12
    mf1.run()

    gvb = GVBPP(mf1, npair=1, init_guess="canonical")
    gvb.conv_tol = 1e-11
    gvb.conv_tol_grad = 1e-7

    # 1) dump_flags on GVB and Gradients
    buf = io.StringIO()
    gvb.stdout = buf
    gvb.dump_flags(verbose=4)
    gvb_grad = gvb.nuc_grad_method()
    gvb_grad.stdout = buf
    gvb_grad.dump_flags(verbose=4)
    out = buf.getvalue()
    assert "npair = 1" in out
    assert "max_memory" in out
    if use_df:
        assert "with_df" in out
        assert "auxbasis_response" in out

    # 2) callback invoked during optimization
    seen_iters = []
    gvb.callback = lambda envs: seen_iters.append(envs["imacro"])
    gvb.kernel()
    assert gvb.converged
    assert len(seen_iters) >= 1
    gvb.callback = None

    # 3) Energy scanner on displaced geometry matches fresh calculation
    e_scanner = gvb.as_scanner()
    e1_scan = e_scanner(mol1)
    e2_scan = e_scanner(mol2)
    assert e_scanner.converged

    mf2 = scf.RHF(mol2)
    if use_df:
        mf2 = mf2.density_fit()
    mf2.conv_tol = 1e-12
    mf2.run()
    gvb2_ref = GVBPP(mf2, npair=1, init_guess="canonical")
    gvb2_ref.conv_tol = 1e-11
    gvb2_ref.conv_tol_grad = 1e-7
    gvb2_ref.kernel()
    g2_ref = gvb2_ref.nuc_grad_method().kernel()

    assert np.isclose(e1_scan, gvb.e_tot, atol=1e-9)
    assert np.isclose(e2_scan, gvb2_ref.e_tot, atol=1e-9)

    # 4) Nuclear gradient scanner matches fresh energy + gradient
    g_scanner = gvb.nuc_grad_method().as_scanner()
    e2_gscan, g2_gscan = g_scanner(mol2)
    assert g_scanner.converged
    assert np.isclose(e2_gscan, gvb2_ref.e_tot, atol=1e-9)
    assert np.allclose(g2_gscan, g2_ref, atol=1e-7)

    # 5) Explicit reset(mol2) on GVB and Gradients
    gvb_reset = GVBPP(mf1, npair=1, init_guess="canonical")
    gvb_reset.reset(mol2)
    assert gvb_reset.mol is mol2
    assert gvb_reset._scf.mol is mol2
    gvb_grad_reset = gvb_reset.nuc_grad_method()
    gvb_grad_reset.reset(mol1)
    assert gvb_grad_reset.mol is mol1
    assert gvb_grad_reset.base.mol is mol1
