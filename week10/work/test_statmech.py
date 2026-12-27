"""Task 0 steps 1–3, 6 and Task 1 tests: Stirling, the two-level system, the Ising ring. Run: pytest -q"""
import numpy as np
import pytest

from statmech import (ISING_2D_EXACT, circle_line, ising_d2lnZ, ising_energy_variance, ising_neighbour_correlation,
                      ising_Z_enumeration, ising_Z_transfer, isothermal_compression_dG, ln_W_per_site, mixing_entropy,
                      newton_2d, stirling_correction, transfer_eigenvalues, two_level, two_level_C_by_difference,
                      two_level_peak)


def test_warm_up():
    assert isothermal_compression_dG() == pytest.approx(5743.43, abs=0.005)
    f, j = circle_line()
    its = newton_2d(f, j, (1.0, 0.0), 3)
    assert its[0] == pytest.approx([1, 1]) and its[1] == pytest.approx([0.75, 0.75])
    assert its[2][0] == pytest.approx(0.708333, abs=5e-7)
    e = [abs(v[0] - 2**-0.5) for v in its]
    assert e[2] == pytest.approx(e[1] ** 2 / (2 * 2**-0.5), rel=0.1)           # quadratic: e^2/(2x*), asymptotically


def test_stirling():
    assert mixing_entropy(0.3) == pytest.approx(0.6108643, abs=5e-8)
    assert mixing_entropy(0.0) == 0.0 and mixing_entropy(1.0) == 0.0
    assert ln_W_per_site(100, 0.3) == pytest.approx(0.5864210, abs=5e-8)
    for N, ratio in ((10, 1.0242), (1000, 1.00009), (10**6, 1.0)):
        d = mixing_entropy(0.3) - ln_W_per_site(N, 0.3)
        assert d / stirling_correction(N, 0.3) == pytest.approx(ratio, abs=6e-5)
    assert ln_W_per_site(4, 0.5) == pytest.approx(np.log(6) / 4)           # 4!/(2!2!) = 6


def test_two_level_three_ways():
    for tau in (0.2, 0.5, 1.8):
        U, Cf, Cfl = two_level(tau)
        assert abs(Cf - Cfl) < 2e-16
        assert abs(two_level_C_by_difference(tau) - Cf) < 3e-8
    assert two_level(0.5)[1] == pytest.approx(0.4199743, abs=5e-8)
    tau, C, tau2, C2, u = two_level_peak()
    assert u * np.tanh(u / 2) == pytest.approx(2, abs=1e-14)
    assert (tau, C) == pytest.approx((0.4167783, 0.4392288), abs=5e-8)
    assert tau2 == pytest.approx(tau, abs=1e-6) and C2 == pytest.approx(C, abs=1e-12)
    assert two_level(100.0)[0] == pytest.approx(0.5, abs=0.01)             # both levels equally occupied


def test_ising_ring_enumeration_against_transfer_matrix():
    for N, Z in ((6, 143.7377975209), (10, 3891.517107698)):
        assert ising_Z_enumeration(N, 0.5, 0.1) == pytest.approx(Z, rel=1e-12)
        assert ising_Z_transfer(N, 0.5, 0.1) == pytest.approx(ising_Z_enumeration(N, 0.5, 0.1), rel=2e-14)
    lp, lm = transfer_eigenvalues(0.5, 0.1)
    T = np.array([[np.exp(0.5 + 0.1), np.exp(-0.5)], [np.exp(-0.5), np.exp(0.5 - 0.1)]])
    assert sorted(np.linalg.eigvalsh(T)) == pytest.approx(sorted([lp, lm]), rel=1e-14)


def test_fluctuation_and_correlation():
    var = ising_energy_variance(10, 1.0, 0.2, 0.5)
    assert var == pytest.approx(11.32834542, abs=5e-9)
    assert ising_d2lnZ(10, 1.0, 0.2, 0.5) == pytest.approx(var, abs=5e-7)
    for N in (6, 10, 14):
        e, f = ising_neighbour_correlation(N, 0.5)
        assert abs(e - f) < 1e-12
    assert ising_neighbour_correlation(14, 0.5)[0] == pytest.approx(np.tanh(0.5), abs=5e-5)


def test_mean_field_ratios():
    assert ISING_2D_EXACT == pytest.approx(2.269185, abs=5e-7)
    assert 4 / ISING_2D_EXACT == pytest.approx(1.763, abs=5e-4)
