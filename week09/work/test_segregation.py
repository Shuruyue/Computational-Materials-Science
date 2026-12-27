"""Tasks B1–B3: the moving interface with segregation."""
import numpy as np
import pytest

import segregation as sg
from hand_calculations import observed_order, orders, richardson, similarity_coefficients


@pytest.mark.parametrize("N", [150, 600])
def test_b1a_uniform_stays_uniform(N):
    r = sg.uniform_invariance(N)
    assert np.max(np.abs(r.c - 1)) < 3e-14
    assert r.Q_ox == pytest.approx(sg.X_dry(1.0) - sg.X_dry(0.0), abs=1e-14)
    assert r.Q_ox == pytest.approx(0.0377499048, abs=1e-10)
    assert abs(r.balance) < 3e-15


def test_b1b_nitrogen_matches_smith():
    runs = [sg.nitrogen_drivein(N) for N in (150, 300, 600)]
    j = [sg.junction(r) for r in runs]
    np.testing.assert_allclose(j, [1.441075, 1.438188, 1.437486], atol=5e-7)
    p = observed_order(*j)
    assert p == pytest.approx(2.04, abs=5e-3)
    assert richardson(j[1], j[2], p) == pytest.approx(sg.smith_junction(), abs=1e-5)
    surf = [sg.CS * r.c[0] for r in runs]
    np.testing.assert_allclose(surf, [7.45984e18, 7.45953e18, 7.45945e18], rtol=7e-7)
    assert sg.smith_surface() == pytest.approx(7.45943e18, rel=7e-7)
    assert richardson(surf[1], surf[2], 2) == pytest.approx(sg.smith_surface(), rel=2e-6)
    assert max(abs(r.balance) for r in runs) < 2e-12


def test_b1b_is_week7_finite_volumes_when_v_is_zero():
    """With X = 0 the scheme is week 7's Crank–Nicolson finite volumes with a Rannacher start."""
    N = 150
    r = sg.nitrogen_drivein(N)
    faces = sg.L * sg.xi_grid(N)
    prob = sg.doping.drivein_problem(faces, D=sg.D_DRIVE)
    ref = sg.doping.integrate(prob, sg.predep_cells(sg.xi_grid(N)), 1.0, 200, theta=0.5, rannacher=True)
    np.testing.assert_allclose(r.c, ref.c, rtol=1e-11, atol=1e-25)


def test_b2_second_order_against_the_similarity_solution():
    errs = []
    for N in (50, 100, 200):
        run, e = sg.similarity_run(N)
        errs.append(e)
        assert abs(run.balance) < 1e-14
    np.testing.assert_allclose(errs, [5.313e-3, 1.195e-3, 2.970e-4], rtol=5e-4)
    assert orders(errs) == pytest.approx([2.15, 2.01], abs=6e-3)


def test_b2_r_equal_to_one_keeps_the_background():
    run, e = sg.similarity_run(50, m=1 / 0.44)
    assert e < 1e-13
    assert similarity_coefficients(sg.ETA0, 1 / 0.44)[2] == 0


def test_b3_full_process_coarsest_grid():
    r = sg.dry_drivein(150)
    assert sg.junction(r) == pytest.approx(1.418331, abs=5e-7)
    assert sg.junction(r) - r.X == pytest.approx(1.380581, abs=5e-7)
    assert sg.CS * r.c_i == pytest.approx(1.73594e18, rel=3e-6)
    assert sg.dose_cm2(r.content) == pytest.approx(1.15823e14, rel=5e-6)
    assert sg.dose_cm2(r.Q_ox) == pytest.approx(2.02344e14, rel=5e-6)
    assert sg.dose_cm2(r.content0) == pytest.approx(sg.Q0, rel=1e-12)
    assert abs(r.balance) < 3e-14
    peak, depth = sg.peak(r)
    assert peak == pytest.approx(2.23028e18, rel=3e-6)
    assert depth == pytest.approx(0.1705, abs=5e-5)


def test_b3_start_from_bare_silicon():
    """The first 25 nm of oxide grown in the first 3 min consume the silicon with the highest boron content: the dose is
    still conserved, the interface ends 11 nm deeper, and less boron stays than with those 25 nm present at t = 0."""
    r = sg.bare_start_drivein(150, 0.05)
    assert abs(r.balance) < 3e-14
    assert r.X == pytest.approx(sg.X_dry(1.0) + 0.44 * 0.025, rel=1e-12)
    assert sg.dose_cm2(r.content) / sg.Q0 == pytest.approx(0.204, abs=2e-3)
    first = sg.predep_cells(np.array([0, 0.011 / sg.L]))[0] * 0.011              # the dose in the first 11 nm
    assert sg.dose_cm2(first) / sg.Q0 == pytest.approx(0.308, abs=5e-4)


def test_b3_more_segregation_keeps_less_boron():
    q = [sg.dose_cm2(sg.dry_drivein(150, m).content) / sg.Q0 for m in (0.1, 0.3, 1, 10)]
    assert np.all(np.diff(q) > 0)
    assert q[0] == pytest.approx(0.16246, abs=2e-4)
