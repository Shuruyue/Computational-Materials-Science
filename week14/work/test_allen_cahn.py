"""The Allen–Cahn step, the flat boundaries and the shrinking circle (Tasks 0–2, lecture notes §15.1–15.3, §15.5)."""
import numpy as np
import pytest
from scipy.integrate import quad

from allen_cahn import (GAMMA, Grid, Stepper, amplification, double_well_force, dt_critical, dt_critical_explicit,
                        energy, f_double_well, f_grains, grain_force, growth_rate)
from single_grains import (STEP_COEFFICIENT, boundary_problem, grain_boundary, radius_slope, shrinking_circle,
                           velocity_factor)
from spectral_ch import SIGMA, two_interfaces                      # week 13


def one_mode(m, n, dt, steps, a0=1e-10, N=64):
    g = Grid(N)
    x = 2 * np.pi * np.arange(N) / N
    e0 = g.forward(a0 * np.cos(m * x)[:, None] * np.cos(n * x)[None, :])
    return (Stepper(g, dt).run(e0, steps)[m, n] / e0[m, n]).real, g.k2[m, n]


@pytest.mark.parametrize("dt", [0.1, 0.5])
def test_one_step_multiplies_a_mode_by_g(dt):
    for m, n in ((0, 0), (3, 4), (6, 8), (10, 0), (31, 20)):
        ratio, k2 = one_mode(m, n, dt, 1)
        assert ratio == pytest.approx(amplification(k2, dt), rel=1e-12)
    # about phi = 1, f'' = 2; the round-off of 1 limits this to about 1e-9
    g = Grid(64)
    e = g.forward(1 + 1e-7 * np.cos(2 * np.pi * 5 * np.arange(64) / 64)[:, None] * np.ones(64))
    assert (Stepper(g, dt)(e)[5, 0] / e[5, 0]).real == pytest.approx(amplification(g.k2[5, 0], dt, 2.0), abs=1e-8)


def test_modes_with_the_same_k_are_equal():
    a, k2 = one_mode(6, 8, 0.1, 100)
    assert a == pytest.approx(one_mode(10, 0, 0.1, 100)[0], rel=1e-13) == pytest.approx(1.3900964850, abs=1e-10)
    assert growth_rate(k2) == pytest.approx(1 - k2)


def test_step_limits():
    k2 = np.linspace(0, 20, 2001)
    assert amplification(k2, dt_critical(2.0), 2.0).min() == amplification(0.0, 1.0, 2.0) == -1
    for dx, value in ((1.0, 0.2), (0.5, 1 / 17)):
        assert dt_critical_explicit(2, dx) == pytest.approx(value, rel=1e-14)
        K2 = Grid(32, dx, symbol="difference").k2.max()
        assert 1 - value * (2 + K2) == pytest.approx(-1, rel=1e-13)


def test_forces_are_the_derivatives_of_the_free_energies():
    rng, h = np.random.default_rng(0), 1e-30
    phi, eta = rng.uniform(-1.2, 1.2, 50), rng.uniform(-0.2, 1.2, (4, 50))
    np.testing.assert_allclose(double_well_force(phi), f_double_well(phi + 1j * h).imag / h, rtol=1e-13, atol=1e-15)
    for gamma in (1.0, GAMMA, 3.0):
        force = grain_force(eta, gamma)
        for i in range(4):
            shifted = eta.astype(complex)
            shifted[i] += 1j * h
            np.testing.assert_allclose(force[i], f_grains(shifted, gamma).imag / h, rtol=1e-12, atol=1e-14)
    assert f_grains(np.array([[0.5], [0.5]])) == 0.125 and f_grains(np.array([[1.0], [0.0]])) == 0
    assert f_grains(np.array([[1.0], [1.0]])) == 1.25


def test_flat_interface_stays():
    g = Grid(160, 0.5, dim=1)
    phi0 = two_interfaces(g)
    e = Stepper(g, 0.5).run(g.forward(phi0), 4000)
    phi = g.inverse(e)
    assert np.max(np.abs(phi - phi0)) == pytest.approx(4.588e-7, rel=1e-3)       # the error of week 13 at the same dx
    assert energy(e, g) - 2 * SIGMA == pytest.approx(-3.240e-9, rel=1e-2) and abs(phi.mean()) < 1e-14


def test_grain_boundary_profile_and_energy():
    r = grain_boundary()
    assert r["sigma"] == pytest.approx(np.sqrt(2) / 3, rel=1e-8) and r["bulk_share"] == pytest.approx(0.5, abs=1e-6)
    assert np.max(np.abs(np.sum(r["eta"], axis=0) - 1)) < 1e-12
    left = r["x"] < 40
    np.testing.assert_allclose(r["eta"][0][left], 0.5 * (1 + np.tanh((r["x"][left] - 20) / np.sqrt(2))), atol=1e-6)
    assert r["width"] == pytest.approx(2 * np.sqrt(2) * np.arctanh(0.8), rel=1e-7)
    for gamma in (1.0, GAMMA, 3.0):
        q = grain_boundary(gamma, steps=10000)
        assert (q["sigma"], q["sum_at_centre"], q["width"]) == pytest.approx(boundary_problem(gamma), rel=2e-7)


def test_two_order_parameters_and_double_well_give_the_same_circle():
    t, a = shrinking_circle(12, 64, 0.5, 2.0)
    _, b = shrinking_circle(12, 64, 0.5, 2.0, model="two order parameters")
    assert t[-1] == 72 and np.max(np.abs(a - b)) < 1e-10
    with pytest.raises(ValueError):
        shrinking_circle(12, 64, 0.5, 2.0, model="other")


def test_circle_velocity_with_the_step_correction():
    u = np.sqrt(2)
    I1 = quad(lambda x: (1 / np.cosh(x / u) ** 2 / u) ** 2, -40, 40, epsabs=1e-13)[0]
    I2 = quad(lambda x: (np.tanh(x / u) / np.cosh(x / u) ** 2) ** 2, -40, 40, epsabs=1e-13)[0]
    assert I1 == pytest.approx(SIGMA, rel=1e-12) and I2 / I1 == pytest.approx(STEP_COEFFICIENT, rel=1e-12)
    for dt in (0.5, 0.1):
        t, R = shrinking_circle(20, 96, dt, 2.0)
        slope, _ = radius_slope(t, R, 20)
        assert slope / (-2 * velocity_factor(dt)) == pytest.approx(1.0042, abs=5e-4)      # 1 + O((width/R)^2)
