"""Tasks 2–3 and 4(c) tests: hull, two-phase Newton, eutectic, miscibility gap, sensitivity. Run: pytest -q"""
import numpy as np
import pytest

from phase_equilibria import (continuation, critical_point, eutectic_with_shift, hull_gaps, lever, mu, three_phase,
                              tie_line, two_phase)
from pycalphad_checks import eq_point
from tdb_gibbs import CUNI, CUNI_FCC, CUNI_LIQUID, M, PBSN, PBSN_BCT, PBSN_FCC, PBSN_LIQUID, x_to_wt


def test_cuni_tie_line_against_pycalphad():
    n1, n2, x1, x2, it, err = tie_line(CUNI, 1523.15, 1000)
    assert (n1, n2) == ("LIQUID", "FCC_A1") and err < 1e-9 and it <= 3
    assert (x1, x2) == pytest.approx((0.3250119, 0.4663776), abs=5e-8)
    ref = {n: x for n, x, f, Y in eq_point("COST507.tdb", ["CU", "NI", "VA"], ["LIQUID", "FCC_A1"], "NI", 0.5 * (x1 + x2), 1523.15)}
    assert ref["LIQUID"] == pytest.approx(x1, abs=1e-7) and ref["FCC_A1"] == pytest.approx(x2, abs=1e-7)
    aL, bL = mu(CUNI["LIQUID"], x1, 1523.15)
    aS, bS = mu(CUNI["FCC_A1"], x2, 1523.15)
    assert abs(aL - aS) < 1e-9 and abs(bL - bS) < 1e-9
    assert x_to_wt(x1, M["CU"], M["NI"]) == pytest.approx(30.78, abs=5e-3)


def test_magnetism_matters_only_on_the_ni_side():
    nomag = {k: p.with_changes(mag_on=False) for k, p in CUNI.items()}
    for T, small in ((1400, 1e-10), (1700, None)):
        x1, x2 = tie_line(CUNI, T, 1000)[2:4]
        y1, y2 = two_phase(nomag["LIQUID"], nomag["FCC_A1"], T, x1, x2)[:2]
        if small:
            assert abs(y1 - x1) < small
        else:
            assert abs(y1 - x1) == pytest.approx(3.4e-4, abs=5e-5)


def test_continuation_follows_the_hull_and_ends_at_pure_ni():
    x1, x2 = tie_line(CUNI, 1500, 1000)[2:4]
    lens = continuation(CUNI_LIQUID, CUNI_FCC, np.linspace(1500, 1728.25, 60), x1, x2)
    T, a, b = lens[len(lens) // 2]
    assert (a, b) == pytest.approx(tie_line(CUNI, T, 1000)[2:4], abs=1e-10)
    assert (np.diff(lens[:, 1:], axis=0) > 0).all() and (lens[:, 1] < lens[:, 2]).all()
    assert 0.9999 < lens[-1, 1] < lens[-1, 2] < 1                          # Tm of Ni is 1728.253 K


def test_two_phase_finds_the_tie_line_or_raises():
    """From any start: the right tie line or RuntimeError, never a wrong one. Between liquid and fcc there is none outside
    1357.8–1728.3 K; inside fcc none above 644.19 K, although x1 = x2 solves the equations at any composition."""
    starts = np.vstack([[0.05, 0.08], np.random.default_rng(1).uniform(0.01, 0.99, (30, 2))])
    fcc = {"FCC_A1": CUNI_FCC}
    for phases, p1, T in ((CUNI, CUNI_LIQUID, 1300), (CUNI, CUNI_LIQUID, 1360), (CUNI, CUNI_LIQUID, 1523.15),
                          (CUNI, CUNI_LIQUID, 1750), (fcc, CUNI_FCC, 600), (fcc, CUNI_FCC, 650)):
        good = tie_line(phases, T, 1000)
        assert (good is None) == (T in (1300, 1750, 650))
        found = 0
        for x1, x2 in starts:
            try:
                a, b, _, err = two_phase(p1, CUNI_FCC, T, x1, x2)
            except RuntimeError:
                continue
            found += 1
            if p1 is CUNI_FCC:
                a, b = sorted((a, b))
            assert err < 1e-6 and good and (a, b) == pytest.approx(good[2:4], abs=1e-9)
        assert found == {1300: 0, 1523.15: len(starts), 1750: 0, 650: 0}.get(T, found)
        assert found > 0 or good is None


def test_fcc_miscibility_gap_and_critical_point():
    ph = {"FCC_A1": CUNI_FCC}
    g = hull_gaps(ph, 600, 2000)
    x1, x2 = two_phase(CUNI_FCC, CUNI_FCC, 600, g[0][0], g[0][2])[:2]
    assert (x1, x2) == pytest.approx((0.39303, 0.80727), abs=5e-6)
    assert hull_gaps(ph, 660, 2000) == []
    xc, Tc = critical_point(CUNI_FCC)
    assert xc == pytest.approx(0.6052465, abs=1e-6) and Tc == pytest.approx(644.189635, abs=1e-5)   # G'' = G''' = 0
    xc0, Tc0 = critical_point(CUNI_FCC.with_changes(mag_on=False))
    assert Tc0 == pytest.approx(639.79, abs=5e-3) and Tc0 < Tc


def test_pbsn_hull_and_eutectic():
    gaps = hull_gaps(PBSN, 455, 2000)
    assert [(n1, n2) for _, n1, _, n2 in gaps] == [("FCC_A1", "LIQUID"), ("LIQUID", "BCT_A5")]
    assert [(n1, n2) for _, n1, _, n2 in hull_gaps(PBSN, 450, 2000)] == [("FCC_A1", "BCT_A5")]
    sol, resid = three_phase(PBSN_LIQUID, PBSN_FCC, PBSN_BCT, (0.73, 0.29, 0.985, 456))
    assert sol[3] == pytest.approx(454.5621, abs=5e-5)
    assert sol[:3] == pytest.approx((0.737333, 0.263214, 0.975520), abs=5e-7)
    assert resid.max() < 1e-9
    with pytest.raises(RuntimeError):
        three_phase(PBSN_LIQUID, PBSN_FCC, PBSN_BCT, (0.36, 0.23, 0.89, 409))                # not the guess itself
    w = [x_to_wt(x, M["PB"], M["SN"]) for x in sol[:3]]
    assert lever(40, w[1], w[0]) == pytest.approx(1 - 0.485, abs=5e-4)        # liquid share above T_E


def test_sensitivity_of_the_eutectic():
    T0 = eutectic_with_shift(PBSN, {})[3]
    up = eutectic_with_shift(PBSN, {"LIQUID": 500})[3] - T0
    assert up == pytest.approx(6.58, abs=5e-3)
    assert abs(eutectic_with_shift(PBSN, {"BCT_A5": 1000})[3] - T0) < abs(eutectic_with_shift(PBSN, {"FCC_A1": 1000})[3] - T0) < up * 2
