"""The closed forms (Tasks 0 and 2, lecture notes §0.1–0.4, §14.1–14.4)."""
import numpy as np
import pytest
from scipy.integrate import quad

import scheme_theory as st
from solver_checks import after_steps, separated_state
from spectral_ch import SIGMA, Grid, Stepper, energy
from structure_factor import Shells

K2_MAX = 0.5                                            # k_max^2 = 1/2 for f'' = -1


def test_hand_values_of_task_0():
    assert st.difference_symbol(np.sqrt(0.5), 1.0) == pytest.approx(0.47951, abs=5e-6)
    assert st.difference_symbol(np.pi, 1.0) / np.pi**2 == pytest.approx(4 / np.pi**2, rel=1e-14)
    assert st.dt_critical_explicit(2, 1.0) == pytest.approx(0.025, rel=1e-14)
    assert st.dt_critical_explicit(-1, 1.0) == pytest.approx(1 / 28, rel=1e-14)
    assert st.dt_critical_explicit(2, 0.5) == pytest.approx(2 / 1088, rel=1e-14)
    assert st.amplification(K2_MAX, 0.5) == pytest.approx(1.25 / 1.125, rel=1e-14)
    assert st.amplification(np.pi**2, 0.5) == pytest.approx(0.119402, abs=5e-7)
    np.testing.assert_allclose([st.amplification(1.0, dt, 2.0) for dt in (0.5, 1, 2, 3)], [0, -0.5, -1, -1.25], atol=1e-15)
    assert st.imex_factor(1, 100, 0.1) == pytest.approx(0.1, rel=1e-14)
    mu, shift = st.gibbs_thomson(np.array([5, 10, 20]))
    np.testing.assert_allclose(mu, [0.0943, 0.0471, 0.0236], atol=5e-5)
    np.testing.assert_allclose(shift, mu / 2, rtol=1e-15)


@pytest.mark.parametrize("fpp", [0.7, 2.0, 5.0])
def test_smallest_g_is_minus_one_at_the_critical_step(fpp):
    k2 = np.linspace(0, 4 * fpp, 400001)
    g = st.amplification(k2, st.dt_critical(fpp), fpp)
    assert g.min() == pytest.approx(-1, abs=1e-9) and k2[np.argmin(g)] == pytest.approx(fpp / 2, rel=2e-3)
    assert st.amplification(k2, 0.99 * st.dt_critical(fpp), fpp).min() > -1
    assert np.all(st.amplification(k2, 50.0, -fpp) > 0)                   # no limit while f'' < 0


def test_growth_rate_errors_are_first_order():
    for dt in (1e-3, 1e-4):
        semi = st.rate_semi_implicit(K2_MAX, dt) - st.growth_rate(K2_MAX)
        explicit = st.rate_explicit(K2_MAX, dt) - st.growth_rate(K2_MAX)
        assert semi / dt == pytest.approx(-3 / 32, rel=2 * dt) and explicit / dt == pytest.approx(-1 / 32, rel=2 * dt)
    assert st.rate_semi_implicit(0.3, 0.2, 0.4) == pytest.approx(np.log(st.amplification(0.3, 0.2, 0.4)) / 0.2, rel=1e-13)


def test_ratios_with_a_finite_reference_step():
    exact, C, h = 1.0, 0.3, 0.01                                           # a first-order method: value = exact + C h
    e = [abs((exact + C * h * 2**j) - (exact + C * h)) for j in (1, 2, 3)]
    assert e[1] / e[0] == pytest.approx(st.reference_ratio(2), rel=1e-12) == pytest.approx(3, rel=1e-12)
    assert e[2] / e[1] == pytest.approx(st.reference_ratio(3), rel=1e-12) == pytest.approx(7 / 3, rel=1e-12)


def test_steps_above_the_limit_alternate_between_two_states():
    grid, ch = separated_state(N=64, T=100.0)
    below, above = (after_steps(ch, grid, dt, 1000) for dt in (1.9, 2.3))
    assert below["one_step"] < 0.05 and np.all(np.diff(below["F"]) < 0)
    assert above["one_step"] > 0.3 and above["two_steps"] < 0.1 * above["one_step"]
    end = Stepper(grid, 2.3).run(ch, 1000)                                 # the same 1000 steps by hand
    assert above["F"].size == 1001 and above["F"][0] == energy(ch, grid) and above["F"][-1] == energy(end, grid)
    assert above["one_step"] == np.max(np.abs(grid.inverse(Stepper(grid, 2.3)(end)) - grid.inverse(end)))
    assert st.dt_critical_on_grid(Grid(128), 2.0) == pytest.approx(2.0000113, abs=5e-8)


def test_linear_structure_factor():
    assert st.linear_structure_factor(0.5, 0.05, 20) == pytest.approx(1e-4 * st.amplification(0.5, 0.05) ** 40, rel=1e-13)


def test_porod_tail_of_a_round_domain():
    slope = lambda x: 1 / np.cosh(x / np.sqrt(2)) ** 2 / np.sqrt(2)        # of tanh(x/sqrt 2), a jump of 2
    for k in (0.3, 1.0, 2.0):
        transform = quad(lambda x: slope(x) * np.cos(k * x), -40, 40, epsabs=1e-12)[0]
        assert st.interface_factor(k) == pytest.approx((transform / 2) ** 2, rel=1e-9)
    grid = Grid(256)
    x, shells = grid.x() - 128, Shells(grid)
    use = (shells.k > 0.3) & (shells.k < 1.5)
    ratio = []
    for R in np.linspace(40, 50, 9):                                       # S of one circle oscillates with k R
        ch = grid.forward(np.tanh((R - np.hypot(x[:, None], x[None, :])) / np.sqrt(2)))
        L_F = 2 * SIGMA * grid.area / energy(ch, grid)
        ratio.append(shells.average(ch)[use] / st.porod_tail(shells.k[use], L_F))
    mean = np.mean(ratio, axis=0)
    assert np.mean(mean) == pytest.approx(1, abs=0.01) and np.max(np.abs(mean - 1)) < 0.25
    assert abs(np.polyfit(np.log(shells.k[use]), np.log(mean), 1)[0]) < 0.03                # the power of k is 3
