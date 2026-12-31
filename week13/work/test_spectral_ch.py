"""The grid, the semi-implicit step, the energy and the equilibrium (Task 1, lecture notes §14.1–14.3)."""
import math

import numpy as np
import pytest

from scheme_theory import amplification, dt_critical, gibbs_thomson
from solver_checks import (droplet, equilibrium, flat_interface, mode_amplification, relax, stripes, translation_part,
                           truncation_error, with_total)
from spectral_ch import (SIGMA, Grid, Stepper, chemical_potential, energy, f, fprime, gradient_energy, noise_field,
                         two_interfaces)


def random_field(grid, seed, band=1.0):
    """Random real field without the Nyquist modes, cut at `band` times the largest wave number."""
    ch = grid.forward(np.random.default_rng(seed).uniform(-1, 1, (grid.N,) * grid.dim))
    ch[grid.kabs >= band * np.pi / grid.dx * (1 - 1e-12)] = 0
    return grid.inverse(ch)


def test_wave_numbers_and_weights():
    np.testing.assert_allclose(Grid(8, dim=1).kabs, 2 * np.pi / 8 * np.arange(5), rtol=1e-15)
    k = 2 * np.pi / 8 * np.array([0, 1, 2, 3, -4, -3, -2, -1])
    np.testing.assert_allclose(Grid(8).kabs, np.hypot(k[:, None], k[None, :5]), rtol=1e-15)
    for N in (8, 9):                                  # every wave vector counted once, with an even and an odd N
        g = Grid(N, 0.5)
        assert g.ksum(np.ones_like(g.k2)) == N * N
        c = np.random.default_rng(N).standard_normal((N, N))
        assert g.ksum(np.abs(g.forward(c)) ** 2) == pytest.approx(N * N * np.sum(c * c), rel=1e-13)


def test_spectral_laplacian_is_exact_for_trigonometric_polynomials():
    N, dx = 32, 0.7
    g = Grid(N, dx)
    q, x = 2 * np.pi / g.L, g.x()
    rng = np.random.default_rng(0)
    c, minus_lap = np.zeros((N, N)), np.zeros((N, N))
    for m, n, a, p in zip(rng.integers(-15, 16, 20), rng.integers(-15, 16, 20), rng.uniform(-1, 1, 20), rng.uniform(0, 7, 20)):
        wave = a * np.cos(q * (m * x[:, None] + n * x[None, :]) + p)
        c += wave
        minus_lap += q * q * (m * m + n * n) * wave
    np.testing.assert_allclose(g.inverse(g.k2 * g.forward(c)), minus_lap, atol=1e-12 * np.abs(minus_lap).max())


def test_difference_symbol_is_the_five_point_laplacian():
    g = Grid(16, 0.5, symbol="difference")
    c = np.random.default_rng(1).standard_normal((16, 16))
    lap = sum(np.roll(c, s, a) for s in (1, -1) for a in (0, 1)) - 4 * c
    np.testing.assert_allclose(g.inverse(-g.k2 * g.forward(c)), lap / 0.25, atol=1e-12)


def test_gradient_energy_by_parseval_equals_the_gradient_in_real_space():
    g = Grid(24, 0.5)
    c = random_field(g, 2)
    k = 2 * np.pi * np.fft.fftfreq(24, 0.5)
    full = np.fft.fft2(c)
    grad = [np.fft.ifft2(1j * q * full).real for q in (k[:, None], k[None, :])]
    direct = 0.5 * sum(np.sum(v * v) for v in grad) * g.cell
    assert gradient_energy(g.forward(c), g) == pytest.approx(direct, rel=1e-13)
    assert energy(g.forward(c), g) == pytest.approx(direct + np.sum(f(c)) * g.cell, rel=1e-13)


@pytest.mark.parametrize("dt", [0.1, 0.5, 1.0])
def test_one_step_multiplies_a_small_mode_by_g(dt):
    g = Grid(64)
    x = 2 * np.pi * np.arange(64) / 64
    for m, n in ((3, 4), (6, 8), (10, 0), (0, 5), (20, 31)):
        ch = g.forward(1e-10 * np.cos(m * x)[:, None] * np.cos(n * x)[None, :])
        assert (Stepper(g, dt)(ch)[m, n] / ch[m, n]).real == pytest.approx(amplification(g.k2[m, n], dt), rel=1e-12)
    # about c0 = 0.6, f'' = 0.08, with the stabilised form; the round-off of c0 limits this to about 1e-9
    ch = g.forward(0.6 + 1e-7 * np.cos(9 * x)[:, None] * np.ones(64))
    for A in (0.0, 1.0):
        ratio = (Stepper(g, dt, A)(ch)[9, 0] / ch[9, 0]).real
        assert ratio == pytest.approx(amplification(g.k2[9, 0], dt, 3 * 0.36 - 1, A), rel=1e-8)


def test_modes_with_the_same_k_grow_alike_but_not_with_differences():
    a, n = mode_amplification(6, 8, 0.5)
    b, _ = mode_amplification(10, 0, 0.5)
    assert n == 40 and a == pytest.approx(b, rel=1e-13) and a == pytest.approx(1.6052880343, abs=5e-11)
    K2 = Grid(64, symbol="difference").k2
    assert abs(K2[6, 8] / K2[10, 0] - 1) > 0.01


def test_total_amount_is_conserved_and_energy_falls():
    g = Grid(64)
    c = np.random.default_rng(0).uniform(-1, 1, (64, 64))
    c += 0.1 - c.mean()
    ch0 = g.forward(c)
    ch = Stepper(g, 0.5).run(ch0, 200)
    assert ch[0, 0] == ch0[0, 0]                                        # not one bit changes
    assert abs(g.inverse(ch).sum() - c.sum()) < 1e-12
    ch, step, F = g.forward(noise_field(64, 0.0, 1)), Stepper(g, 0.5), []
    for _ in range(300):
        ch = step(ch)
        F.append(energy(ch, g))
    assert np.all(np.diff(F) < 0) and F[-1] < 0.6 * F[0]                  # t = 150: the domains have formed
    assert abs(noise_field(64, 0.4, 5).mean() - 0.4) < 1e-15


def test_equilibrium_does_not_depend_on_dt():
    runs = {dt: flat_interface(80, dt=dt) for dt in (0.5, 1.0, 1.9)}
    grid, newton = equilibrium(80)
    for r in runs.values():
        assert np.max(np.abs(r["c"] - newton)) < 1e-12 and r["std_mu"] < 1e-13 / 0.5
        assert r["error"] == pytest.approx(1.4969e-3, abs=5e-8)
    assert np.std(chemical_potential(grid.forward(newton), grid)) < 1e-14
    with pytest.raises(RuntimeError):
        relax(newton + 0.01 * np.cos(grid.x()), grid, 0.5, max_steps=200)


def test_relaxed_interface_keeps_the_total_of_the_start():
    """The tanh start lacks the tails of the periodic images; the steps conserve that amount, Newton's solution has none."""
    grid, newton = equilibrium(256)
    start = two_interfaces(grid)
    total = math.fsum(start) * grid.dx
    assert total == pytest.approx(-2 * np.sqrt(2) * np.exp(-20 * np.sqrt(2)), rel=0.02) and abs(math.fsum(newton)) < 1e-14
    relaxed = flat_interface(256)
    assert relaxed["steps"] * 0.5 > 480
    assert np.max(np.abs(relaxed["c"] - with_total(newton, total, grid))) < 5e-14                # 5e-13 with the wrong sign
    assert abs(relaxed["error"] - np.max(np.abs(with_total(newton, total, grid) - start))) < 5e-14
    assert relaxed["error"] - np.max(np.abs(newton - start)) > 2e-13


def test_spectral_accuracy_against_second_order_differences():
    spectral = [truncation_error(N) for N in (80, 160)]
    assert spectral[1] == pytest.approx(4.588e-7, rel=1e-3) and spectral[0] / spectral[1] > 3000
    difference = [truncation_error(N, "difference") for N in (80, 160, 320)]
    assert difference[1] == pytest.approx(7.353e-3, abs=1e-6)            # the value of week 12, whose box is half as long
    assert difference[1] / difference[2] == pytest.approx(4, abs=0.2)


def test_translation_part():
    g = Grid(160, 0.5, dim=1)
    ch = g.forward(np.sin(2 * np.pi * g.x() / g.L) + 0.3 * np.cos(6 * np.pi * g.x() / g.L))
    moved = g.inverse(np.exp(2j * np.pi * np.fft.rfftfreq(160, 0.5) * 1e-7) * ch)
    shift, rest = translation_part(moved, g.inverse(ch), g)
    assert shift == pytest.approx(1e-7, rel=1e-6) and rest < 1e-14


def test_stripes_carry_the_energy_of_two_interfaces():
    g, ch = stripes()
    F = energy(ch, g)
    assert F == pytest.approx(2 * SIGMA * 64, rel=1e-7) and F == pytest.approx(120.679557, abs=1e-6)
    assert dt_critical(2.0) == 2.0 and fprime(1.0) == 0


def test_droplet_obeys_gibbs_thomson():
    R, mu, inside, outside = droplet(10, 64)
    expected, shift = gibbs_thomson(R)
    assert mu == pytest.approx(expected, rel=0.01)
    assert inside == pytest.approx(shift, rel=0.08) and outside == pytest.approx(shift, rel=0.08)
