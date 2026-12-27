"""Task 0 steps 4–5 and Tasks 2–3 tests: free energy, spinodal, common tangent, critical points. Run: pytest -q"""
import numpy as np
import pytest

from regular_solution import (R, G2_difference, Solution, binodal_symmetric, common_tangent, critical_fsolve,
                              critical_quadratic, critical_spinodal_max, critical_temperature_regular, hull_gap,
                              inverse_critical, lever, lower_hull, omega_ev_per_bond, regular, spinodal_brentq,
                              spinodal_regular, two_phase)


def test_hand_values():
    s = regular(20000, 1000)
    assert s.G(0.3) == pytest.approx(-879.0084, abs=5e-5)
    assert s.G1(0.3) == pytest.approx(955.1736, abs=5e-5)
    assert s.G2(0.3) == pytest.approx(-407.3209, abs=5e-5)
    assert s.mu(0.3) == pytest.approx((-1165.5605, -210.3869), abs=5e-5)
    assert s.ln_gamma(0.3) == pytest.approx((0.216490, 1.178669), abs=5e-7)
    assert s.G(0.0) == 0 and s.G(1.0) == 0
    assert critical_temperature_regular(20000) == pytest.approx(1202.7236, abs=5e-5)
    assert omega_ev_per_bond(20000, 12) == pytest.approx(0.017274, abs=5e-7)


def test_analytic_derivatives_against_differences():
    s = Solution([20000, -5000, 3000], 900)
    x = np.linspace(0.05, 0.95, 19)
    h = 1e-5
    assert s.G1(x) == pytest.approx((s.G(x + h) - s.G(x - h)) / (2 * h), rel=1e-7, abs=1e-6)
    assert s.G2(x) == pytest.approx((s.G1(x + h) - s.G1(x - h)) / (2 * h), rel=1e-6, abs=1e-4)
    assert s.G3(x) == pytest.approx((s.G2(x + h) - s.G2(x - h)) / (2 * h), rel=1e-6, abs=1e-2)


def test_chemical_potentials_are_intercepts_and_activities():
    s = regular(20000, 1000)
    x = np.arange(1, 10) / 10
    muA, muB = s.mu(x)
    assert np.abs(muB - s.RT * np.log(x * np.exp(s.ln_gamma(x)[1]))).max() < 1e-11
    assert np.abs(muA - s.RT * np.log((1 - x) * np.exp(s.ln_gamma(x)[0]))).max() < 1e-11
    assert np.abs((1 - x) * muA + x * muB - s.G(x)).max() < 1e-11              # G = x_A mu_A + x_B mu_B


def test_spinodal_three_ways():
    for T in (600, 1000, 1200):
        s = regular(20000, T)
        c = spinodal_regular(20000, T)
        assert spinodal_brentq(s) == pytest.approx(c, abs=5e-16)
        assert abs(s.G2(c[0])) < 1e-9
        fd = spinodal_brentq(s, G2_difference(s, 1e-5), lo=1e-3, mid=0.5)
        assert fd[0] == pytest.approx(c[0], abs=2e-6)


def test_symmetric_binodal():
    x1, x2 = binodal_symmetric(20000, 1000)
    assert x1 == pytest.approx(0.169141, abs=5e-7) and x1 + x2 == 1
    assert binodal_symmetric(20000, 300)[0] / np.exp(-20000 / (R * 300)) == pytest.approx(1.0050, abs=5e-5)
    s = regular(20000, 1000)
    assert s.G1(x1) == pytest.approx(0.0, abs=1e-9)                        # horizontal tangent
    assert s.G(x1) == pytest.approx(s.G(x2), abs=1e-9)


def test_hull_is_within_one_spacing_and_newton_converges():
    for T in (300, 600, 1000, 1150, 1200):
        x1, x2 = binodal_symmetric(20000, T)
        for M in (30, 40, 73, 133, 160, 269, 1280):
            a, b = hull_gap(regular(20000, T), M)
            assert abs(a - x1) < 1 / M and abs(b - x2) < 1 / M
    x1 = binodal_symmetric(20000, 1000)[0]
    s = regular(20000, 1000)
    assert 0.5 < 269 * abs(hull_gap(s, 269)[0] - x1) < 0.502                # not always within half a spacing
    assert 20 * abs(hull_gap(regular(20000, 300), 20)[0] - binodal_symmetric(20000, 300)[0]) == pytest.approx(0.99338, abs=5e-6)
    a, b, steps = common_tangent(s, *hull_gap(s, 40))
    assert a == pytest.approx(x1, abs=1e-15)
    assert steps[1] < 0.1 * steps[0] and steps[3] < steps[2] ** 1.5            # quadratic convergence
    assert len(lower_hull([0, 1, 2, 3], [0, -1, -1, 0])) == 4
    assert lower_hull([0, 1, 2], [0, 1, 0]) == [0, 2]                         # a bump is not on the lower hull


def test_critical_point_three_ways_and_the_inverse_problem():
    s, xc, Tc = critical_quadratic(20000, -5000)
    assert (s, xc, Tc) == pytest.approx((0.2841598, 0.6420799, 1341.2344), abs=5e-5)
    assert critical_fsolve([20000, -5000], (0.6, 1300)) == pytest.approx((xc, Tc), abs=1e-8)
    xm, Tm = critical_spinodal_max([20000, -5000])
    assert xm == pytest.approx(xc, abs=1e-8) and Tm == pytest.approx(Tc, abs=1e-8)
    L0, L1 = inverse_critical(0.730, 1089.5)
    assert (L0, L1) == pytest.approx((10644.59, -8938.50), abs=5e-3)
    assert critical_quadratic(L0, L1)[1:] == pytest.approx((0.730, 1089.5), abs=1e-9)   # picks the T_c > 0 root
    assert critical_quadratic(20000, 0)[1:] == pytest.approx((0.5, 20000 / (2 * R)))


def test_asymmetric_two_phase_and_lever_rule():
    sol = Solution([20000, -5000], 1000)
    x1, x2, steps = two_phase(sol)
    assert (x1, x2) == pytest.approx((0.239485, 0.930277), abs=5e-7)
    a1, b1 = sol.mu(x1)
    a2, b2 = sol.mu(x2)
    assert abs(a1 - a2) < 2e-11 and abs(b1 - b2) < 2e-11
    f = lever(0.5, x1, x2)
    assert f == pytest.approx(0.377125, abs=5e-7)
    assert (1 - f) * sol.G(x1) + f * sol.G(x2) < sol.G(0.5)
    assert two_phase(Solution([20000, -5000], 1400)) is None                  # above T_c: no gap
    y1, y2, steps = two_phase(Solution([20000, -5000], critical_quadratic(20000, -5000)[2] - 0.5))
    assert (y1, y2) == pytest.approx((0.628206058166, 0.655786649115), abs=1e-10) and len(steps) < 20      # 40-digit solution
    found = 0                                                                  # from any start: this gap or an error
    for a, b in np.sort(np.random.default_rng(1).uniform(0.01, 0.99, (40, 2)), axis=1):
        with pytest.raises(RuntimeError):
            common_tangent(Solution([20000, -5000], 1400), a, b)
        try:
            y1, y2, _ = common_tangent(sol, a, b)
        except RuntimeError:
            continue
        found += 1
        assert (y1, y2) == pytest.approx((x1, x2), abs=1e-13)
    assert 0 < found < 40
