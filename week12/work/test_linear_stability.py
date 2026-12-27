"""Growth rates, the stability limit and the discretization errors (Task 0 steps 3–4, Tasks 1–3)."""
import numpy as np
import pytest
from scipy.optimize import minimize_scalar

import linear_stability as ls
from ch_explicit import L_MAIN, N_MAIN, amplitude, grid, step, single_mode_rate

X, DX = grid(N_MAIN, L_MAIN)


@pytest.mark.parametrize("c0, km, lam, rmax, kc", [(0, 0.707107, 8.885766, 0.25, 1), (0.3, 0.604152, 10.400002, 0.133225, 0.854400),
                                                   (0.5, 0.353553, 17.771532, 0.015625, 0.5),
                                                   (0.55, 0.215058, 29.216218, 0.00213906, 0.304138)])
def test_growth_table(c0, km, lam, rmax, kc):
    fpp = 3 * c0 * c0 - 1
    assert ls.k_max(fpp) == pytest.approx(km, abs=5e-7)
    assert ls.lambda_max(fpp) == pytest.approx(lam, abs=5e-7)
    assert ls.R_max(fpp) == pytest.approx(rmax, abs=5e-9)
    assert ls.k_c(fpp) == pytest.approx(kc, abs=5e-7)
    assert ls.R(ls.k_max(fpp), fpp) == pytest.approx(ls.R_max(fpp), rel=1e-14)
    assert ls.k_max(fpp, 0.5) ** 2 == pytest.approx(2 * ls.k_max(fpp) ** 2, rel=1e-14)       # M = 2, kappa = 0.5
    assert ls.R(ls.k_max(fpp, 0.5), fpp, 2.0, 0.5) == pytest.approx(4 * ls.R_max(fpp), rel=1e-14)
    assert ls.R_max(fpp, 2.0, 0.5) == pytest.approx(4 * ls.R_max(fpp), rel=1e-14)


def test_discrete_peak_equals_rmax():
    assert (L_MAIN, DX, 2 * np.pi / L_MAIN) == pytest.approx((142.172254, 0.555360, 0.0441942), abs=5e-7)
    assert ls.K2(ls.k_max(-1), DX) == pytest.approx(0.493607, abs=5e-7)
    assert ls.Rd(ls.k_max(-1), -1, DX) == pytest.approx(0.249959, abs=5e-7)
    res = minimize_scalar(lambda k: -ls.Rd(k, -1, DX), bounds=(0.5, 0.9), method="bounded", options={"xatol": 1e-10})
    assert -res.fun == pytest.approx(0.25, rel=1e-14, abs=0)
    assert res.x == pytest.approx(ls.k_of_Rd_max(-1, DX), abs=1e-7)
    assert ls.k_of_Rd_max(-1, DX) == pytest.approx(0.711731, abs=5e-7)


def test_dt_critical_is_g_minus_one():
    for fpp in (-1, 2):
        for M, kappa in ((1.0, 1.0), (2.0, 0.5)):
            dt = ls.dt_critical(fpp, DX, M, kappa)
            assert ls.g_factor(np.pi / DX, fpp, DX, dt, M, kappa) == pytest.approx(-1, abs=1e-14)
    assert ls.dt_critical(-1, DX) == pytest.approx(0.0128842, abs=5e-8)
    assert ls.dt_critical(2, DX) == pytest.approx(0.0103021, abs=5e-8)
    dx = L_MAIN / 1024
    assert ls.dt_critical(2, dx) / (dx**4 / 8) == pytest.approx(0.99045, abs=5e-5)   # 0.991 in 05 is a rounding slip


@pytest.mark.parametrize("m", [8, 16, 24])
def test_one_step_multiplies_a_mode_by_g(m):
    k = 2 * np.pi * m / L_MAIN
    a0, dt = 1e-10, 0.005
    for M, kappa in ((1.0, 1.0), (2.0, 0.5)):
        s = 4 / DX**2 * np.sin(k * DX / 2) ** 2
        assert ls.g_factor(k, -1, DX, dt, M, kappa) == pytest.approx(1 - dt * M * s * (-1 + kappa * s), rel=1e-14)
        c = step(a0 * np.cos(k * X), dt, DX, M=M, kappa=kappa)
        assert amplitude(c, m) / a0 == pytest.approx(ls.g_factor(k, -1, DX, dt, M, kappa), rel=1e-12)


def test_limit_about_a_state_that_is_not_uniform():
    """For a uniform state the eigenvalue limit is dt_critical; for a mixed one it lies between the values of the
    smallest and the largest f'', so dt_critical of the largest f'' is a safe bound."""
    for fpp in (-1.0, 2.0):
        for M, kappa in ((1.0, 1.0), (2.0, 0.5)):
            limit = ls.dt_critical_of_state(np.full(64, fpp), 0.6, M, kappa)[0]
            assert limit == pytest.approx(ls.dt_critical(fpp, 0.6, M, kappa), rel=1e-12)
    fpp = np.where(np.arange(64) < 32, -1.0, 2.0)
    limit, lam = ls.dt_critical_of_state(fpp, 0.6)
    assert ls.dt_critical(2.0, 0.6) < limit < ls.dt_critical(-1.0, 0.6) and limit == pytest.approx(-2 / lam, rel=1e-15)
    assert limit == pytest.approx(0.013780274, abs=5e-9)                   # 0.0155024 with the mean of f''


def test_mass_conserved_by_one_step():
    c = np.random.default_rng(1).uniform(-1, 1, N_MAIN)
    assert abs(np.sum(step(c, 0.005, DX)) - np.sum(c)) < 1e-12


def test_measured_rate_equals_the_difference_equation():
    for m, ref in ((16, 0.2498031), (24, -0.1014906)):
        k = 2 * np.pi * m / L_MAIN
        r = single_mode_rate(m, 1e-10, 0.005, 8000)
        assert r == pytest.approx(ref, abs=5e-8)
        assert abs(r - ls.predicted_rate(k, -1, DX, 0.005)) < 1e-12


def test_cubic_term_scales_with_the_square_of_the_amplitude():
    """What is left between the measured and the predicted rate at m = 16 is the cubic term of f', 100 times smaller for
    a tenth of the amplitude."""
    k = 2 * np.pi * 16 / L_MAIN
    e = [single_mode_rate(16, a0, 0.005, 8000) - ls.predicted_rate(k, -1, DX, 0.005) for a0 in (1e-8, 1e-9)]
    assert e[1] == pytest.approx(-8.825e-12, rel=2e-3, abs=0) and e[0] / e[1] == pytest.approx(100, rel=2e-3)


def test_time_error_and_predicted_rate_for_small_steps():
    """The time error is -dt R_d^2/2 to leading order, and the predicted rate keeps its digits when dt R_d is tiny
    (np.log(1 + x) would lose half of them): ln(1 + x)/dt = R_d (1 - x/2 + x^2/3 - ...)."""
    km, rd = ls.k_max(-1), float(ls.Rd(ls.k_max(-1), -1, DX))
    for dt in (1e-3, 1e-4):
        e = ls.predicted_rate(km, -1, DX, dt) - rd
        assert e == pytest.approx(ls.time_error(km, -1, DX, dt), rel=dt)
    x = 1e-8 * rd
    assert ls.predicted_rate(km, -1, DX, 1e-8) == pytest.approx(rd * (1 - x / 2 + x * x / 3), rel=1e-15)


def test_space_errors_second_order_and_fourth_at_kmax():
    km = ls.k_max(-1)
    k8 = km / 2
    e16 = [ls.Rd(km, -1, L_MAIN / N) - ls.R(km, -1) for N in (256, 512, 1024)]
    e8 = [ls.Rd(k8, -1, L_MAIN / N) - ls.R(k8, -1) for N in (256, 512, 1024)]
    assert e16[1] / e16[2] == pytest.approx(16, abs=0.1)
    assert e8[1] / e8[2] == pytest.approx(4, abs=0.01)
    assert e16[0] == pytest.approx(-4.0865e-5, rel=5e-5)
    assert ls.space_error_at_kmax(-1, DX) == pytest.approx(-4.13e-5, abs=5e-8)
    assert ls.space_error_off_peak(k8, -1, DX) == pytest.approx(-3.012e-4, abs=5e-8)
    k, dx = ls.k_max(-1, 0.5), L_MAIN / 1024                               # the same formulas with M = 2, kappa = 0.5
    assert ls.Rd(k, -1, dx, 2.0, 0.5) - ls.R(k, -1, 2.0, 0.5) == pytest.approx(ls.space_error_at_kmax(-1, dx, 2.0, 0.5), rel=2e-3)
    assert ls.Rd(k / 2, -1, dx, 2.0, 0.5) - ls.R(k / 2, -1, 2.0, 0.5) == pytest.approx(
        ls.space_error_off_peak(k / 2, -1, dx, 2.0, 0.5), rel=2e-4)
