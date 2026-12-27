"""Task 0 step 3 and Task 3 tests: Deal–Grove and the moving-grid finite volumes. Run: pytest -q"""
import numpy as np
import pytest

from oxidation import (EPS_DRY, UM2_PER_H_TO_CM2_PER_S, be_ode, be_ode_step, kT, moving_grid, oxidant_D_k, rates,
                       stable_root, textbook_root, thickness)


def test_hand_values_1000C_dry_100():
    r = rates(1000)
    assert kT(1000) == pytest.approx(0.1097116, abs=5e-8)
    assert (r.B, r.BA, r.A, r.tau) == pytest.approx((0.0104388, 0.0448908, 0.232537, 0.616781), rel=5e-6)
    assert r.x(1.0) == pytest.approx(0.0580747, abs=5e-8)
    assert r.time_to(0.1) == pytest.approx(2.56882, abs=5e-6)
    assert r.x(r.time_to(0.1)) == pytest.approx(0.1, rel=1e-14, abs=0)
    assert r.x(0.0) == pytest.approx(0.025, rel=1e-14, abs=0)             # tau reproduces the initial thickness
    D, k = oxidant_D_k(r.B, r.A, EPS_DRY)
    assert EPS_DRY == pytest.approx(2.31111e-6, rel=5e-6)
    assert D == pytest.approx(2258.39, abs=5e-3)
    assert D * UM2_PER_H_TO_CM2_PER_S == pytest.approx(6.2733e-9, rel=1e-4, abs=0)
    assert k == pytest.approx(19423.9, abs=0.05)


def test_parameter_table_spot_values():
    assert rates(900).x(1) == pytest.approx(0.033340, abs=5e-7)
    assert rates(1200).x(1) == pytest.approx(0.18474, abs=5e-6)
    assert rates(1000, "dry", "111").x(1) == pytest.approx(0.069767, abs=5e-7)
    w = rates(1000, "wet")
    assert (w.B, w.BA, w.tau) == pytest.approx((0.31546, 0.74461, 0.0), abs=5e-6)
    assert rates(1200, "wet", "111").x(1) == pytest.approx(0.88424, abs=5e-6)
    assert rates(1000, "dry", "111").BA / rates(1000).BA == pytest.approx(1.68)      # orientation acts on B/A only
    assert rates(1000, "dry", "111").B == rates(1000).B


def test_stable_root_and_the_limits():
    A = 0.2325
    assert textbook_root(A, 1e-14) == pytest.approx(4.3021e-14, rel=1e-4, abs=0)
    assert stable_root(A, 1e-14) == pytest.approx(4.3011e-14, rel=1e-4, abs=0)
    assert textbook_root(A, 1e-17) / stable_root(A, 1e-17) - 1 == pytest.approx(-0.032, abs=0.001)
    for s in (1e-18, 1e-3, 10.0):
        x = stable_root(A, s)
        assert abs(x * x + A * x - s) < 1e-15 * max(s, x * A)
    r = rates(1000)
    t = r.A**2 / (4 * r.B)
    x = thickness(t - r.tau, r.A, r.B, r.tau)
    assert x == pytest.approx((np.sqrt(2) - 1) * r.A / 2, rel=1e-14)         # (sqrt 2 - 1) A / 2 at the crossover


def test_backward_euler_ode():
    r = rates(1000)
    assert be_ode_step(0.025, 0.1, r.A, r.B) == pytest.approx(0.0286028, abs=5e-8)
    for x0 in (0.025, 0.2):                                    # both signs of A - 2x
        y = be_ode_step(x0, 0.1, r.A, r.B)
        assert (y - x0) / 0.1 == pytest.approx(r.B / (r.A + 2 * y), rel=1e-13)
    assert be_ode(0.025, 10, 0.1, r.A, r.B) - r.x(10) == pytest.approx(-6.722e-4, abs=5e-8)


def test_moving_grid_matches_deal_grove_up_to_the_quasi_steady_error():
    r = rates(1000)
    m = moving_grid(r.B, r.A, EPS_DRY, 0.025, 10, 0.1, 20)
    xo = be_ode(0.025, 10, 0.1, r.A, r.B)
    assert m.x - r.x(10) == pytest.approx(-6.723e-4, abs=5e-8)
    assert m.x - xo == pytest.approx(-9.93e-8, abs=1e-10)
    assert np.abs(m.residuals).max() < 3e-15                   # the oxygen budget
    assert np.all(np.diff(m.xs) > 0)


def test_moving_grid_is_exact_in_space_for_the_straight_profile():
    r = rates(1000)
    a = moving_grid(r.B, r.A, EPS_DRY, 0.025, 2, 0.05, 5).x
    b = moving_grid(r.B, r.A, EPS_DRY, 0.025, 2, 0.05, 40).x
    assert abs(a - b) < 2e-10


def test_quasi_steady_error_is_proportional_to_eps():
    r = rates(1000)
    xo = be_ode(0.025, 10, 0.025, r.A, r.B)
    q = [(moving_grid(r.B, r.A, e, 0.025, 10, 0.025, 20).x - xo) / e for e in (1e-4, 1e-3)]
    assert q[0] == pytest.approx(-0.0430, abs=2e-4)
    assert q[1] == pytest.approx(q[0], rel=0.01)
