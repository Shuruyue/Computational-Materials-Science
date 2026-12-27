"""Task 0 and Task 1 tests: the hand-written Gibbs energies against hand values and pycalphad. Run: pytest -q"""
import numpy as np
import pytest

from pycalphad_checks import gm, pure_melting_point
from tdb_gibbs import (CUNI, CUNI_FCC, GCULIQ, GHSERCU, GHSERNI, GHSERPB, GHSERSN, GNILIQ, GPBLIQ, GSNLIQ, M,
                       NI_MAGNETIC, PBSN, PBSN_LIQUID, R_CODATA, cuni_beta, cuni_Tc, magnetic_D, magnetic_f, magnetic_G, magnetic_H,
                       melting_point, sublattice_entropy, sublattice_x, wt_to_x, x_to_wt)


def test_sgte_reference_state():
    T = 298.15
    assert abs(GHSERCU.H(T)) < 0.005
    assert GHSERCU.S(T) == pytest.approx(33.150, abs=5e-4)
    assert GHSERCU.Cp(T) == pytest.approx(24.45, abs=5e-3)
    h = 1e-3
    assert GHSERCU.Cp(T) == pytest.approx(-T * (GHSERCU.G(T + h) - 2 * GHSERCU.G(T) + GHSERCU.G(T - h)) / h**2, abs=5e-3)
    assert GHSERNI.H(T) == pytest.approx(1839.07, abs=5e-3)
    assert abs(GHSERNI.H(T) + magnetic_H(T, 633.0, 0.52)) < 0.005          # the SER condition includes magnetism


def test_melting_points():
    cuni, pbsn = ("COST507.tdb", ["CU", "NI", "VA"]), ("pbsn.tdb", ["PB", "SN", "VA"])
    for liq, sol, mag, lo, hi, Tm, dS, db, ph, x in (
            (GCULIQ, GHSERCU, None, 1300, 1400, 1357.770, 9.768, cuni, "FCC_A1", 0.0),
            (GNILIQ, GHSERNI, NI_MAGNETIC, 1700, 1750, 1728.2529, 10.1140, cuni, "FCC_A1", 1.0),
            (GPBLIQ, GHSERPB, None, 590, 610, 600.650, 7.948, pbsn, "FCC_A1", 0.0),
            (GSNLIQ, GHSERSN, None, 500, 510, 505.060, 13.917, pbsn, "BCT_A5", 1.0)):
        t, dH, s = melting_point(liq, sol, lo, hi, mag)
        assert t == pytest.approx(Tm, abs=5e-4) and s == pytest.approx(dS, abs=5e-4)
        assert dH == pytest.approx(t * s)
        assert pure_melting_point(*db, ph, x, lo, hi) == pytest.approx(t, abs=1e-7)
    t, dH, s = melting_point(GNILIQ, GHSERNI, 1700, 1750)                  # Ni without the magnetic term of the solid
    assert (t, s) == pytest.approx((1728.0854, 10.1097), abs=5e-5)
    G = lambda T: GNILIQ.G(T) - GHSERNI.G(T) - magnetic_G(T, *NI_MAGNETIC)  # no break near Tm: a difference works
    assert -(G(1728.2529 + 1e-3) - G(1728.2529 - 1e-3)) / 2e-3 == pytest.approx(10.1140, abs=5e-5)


def test_redlich_kister_and_magnetism():
    assert CUNI_FCC.excess(0.5, 1500) == pytest.approx(3295.24, abs=5e-3)
    assert CUNI_FCC.excess(0.3, 600) == pytest.approx(2000.0, abs=0.05)
    assert PBSN_LIQUID.excess(0.7, 456) == pytest.approx(1191.78, abs=5e-3)
    assert PBSN_LIQUID.excess(0.3, 456) != pytest.approx(PBSN_LIQUID.excess(0.7, 456))   # L1 makes it asymmetric
    assert magnetic_D() == pytest.approx(2.342457, abs=5e-7)
    assert magnetic_f(1.0) == pytest.approx(-0.044330, abs=5e-7)
    for T, g in ((300, -870.93), (633, -97.69), (1000, -15.11)):
        assert magnetic_G(T, 633.0, 0.52) == pytest.approx(g, abs=5e-3)
    assert (cuni_Tc(0.5), cuni_beta(0.5)) == pytest.approx((82.625, 0.39))
    t = np.array([0.999999, 1.000001])
    assert abs(np.diff(magnetic_f(t))[0]) < 1e-5                           # continuous at tau = 1


def test_sublattice_and_units():
    assert sublattice_x(0.00132, 0.99727) == pytest.approx(0.33330, abs=5e-6)
    assert sublattice_entropy(1 / 3, 1 / 3) == pytest.approx(5.292, abs=5e-4)
    assert sublattice_entropy(0.00132, 0.99727) == pytest.approx(0.108, abs=5e-4)
    assert wt_to_x(31.5, M["CU"], M["NI"]) == pytest.approx(0.3324, abs=5e-5)
    assert wt_to_x(42.5, M["CU"], M["NI"]) == pytest.approx(0.44452, abs=5e-6)
    assert x_to_wt(wt_to_x(61.9, M["PB"], M["SN"]), M["PB"], M["SN"]) == pytest.approx(61.9, rel=1e-13)


def test_pbsn_against_pycalphad():
    Ts, xs = [300, 456, 700], [0.01, 0.5, 0.99]
    for name, ph in PBSN.items():
        ref = gm("pbsn.tdb", ["PB", "SN", "VA"], name, Ts, xs, substitutional=(name == "LIQUID"))
        mine = np.array([[ph.G(x, T) for x in xs] for T in Ts])
        assert np.abs(ref - mine).max() < 3e-11
        mine_codata = np.array([[ph.G(x, T, R_CODATA) for x in xs] for T in Ts])
        assert np.abs(ref - mine_codata).max() == pytest.approx((8.3145 - R_CODATA) * 700 * np.log(2), rel=1e-6)


def test_every_sgte_piece_against_pycalphad():
    """Temperatures in the ranges that the tasks do not reach: Sn below 250 and above 800 K, Pb above 1200 K, Ni above 1728 K."""
    xs = [0.1, 0.5, 0.9]
    for db, comps, phases, Ts in (("pbsn.tdb", ["PB", "SN", "VA"], PBSN, (200.0, 270.0, 900.0, 1300.0, 2500.0)),
                                  ("COST507.tdb", ["CU", "NI", "VA"], CUNI, (1000.0, 1800.0, 2900.0))):
        for name, ph in phases.items():
            ref = gm(db, comps, name, Ts, xs, substitutional=(name == "LIQUID"))
            mine = np.real(np.array([[ph.G(x, T) for x in xs] for T in Ts]))
            assert np.abs(ref - mine).max() < 5e-10


def test_cuni_against_pycalphad_with_magnetism():
    Ts, xs = [300, 800, 1600], [0.01, 0.5, 0.99]
    for name, ph in CUNI.items():
        ref = gm("COST507.tdb", ["CU", "NI", "VA"], name, Ts, xs, substitutional=(name == "LIQUID"))
        mine = np.real(np.array([[ph.G(x, T) for x in xs] for T in Ts]))
        assert np.abs(ref - mine).max() < 5e-9
    shifted = CUNI_FCC.with_changes(magnetic=(lambda x: cuni_Tc(x) + 1e-9, cuni_beta))    # as in pycalphad's model.py
    assert np.abs(ref - np.real(np.array([[shifted.G(x, T) for x in xs] for T in Ts]))).max() < 2e-10
    assert abs(np.real(CUNI_FCC.Gmag(0.99, 300))) == pytest.approx(847.78, abs=5e-3)


def test_complex_step_derivative():
    h = 1e-20
    g1 = np.imag(PBSN_LIQUID.G(0.7 + 1j * h, 456)) / h
    assert g1 == pytest.approx(6543.780176677770, abs=1e-9)
    fd = (PBSN_LIQUID.G(0.7 + 1e-6, 456) - PBSN_LIQUID.G(0.7 - 1e-6, 456)) / 2e-6
    assert abs(fd - g1) < 1e-6
