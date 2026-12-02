"""Task 0 steps 3-4, Task 3 and Task 4(a)(b) tests: discrete solutions of the steady schemes, upwinding as extra
diffusion, the exact numerical diffusion of upwinding and Lax-Wendroff. Run: pytest -q"""
import numpy as np
import pytest

from advection import (SCHEMES, advect, discrete_solution, downward_segments, exact_steady, lax_wendroff_step,
                       moments, numerical_diffusion, one_step_table, rho, steady_solve, upwind_diffusion_step,
                       upwind_step)

DX = 0.005
X = DX * np.arange(400)
G0 = np.exp(-(X - 0.5) ** 2 / (2 * 0.03 ** 2))


def test_rho_and_c9():
    assert rho(5, 'central') == pytest.approx(-7 / 3) and rho(5, 'upwind') == 6
    assert discrete_solution(10, 5, 'central')[9] == pytest.approx(-0.428870, abs=5e-7)
    assert discrete_solution(10, 5, 'upwind')[9] == pytest.approx(0.166667, abs=5e-7)
    assert discrete_solution(10, 1, 'central')[9] == pytest.approx(0.333322, abs=5e-7)
    assert discrete_solution(10, 0.5, 'upwind')[9] == pytest.approx(0.660784, abs=5e-7)
    assert exact_steady(0.9, 50) == pytest.approx(0.006738, abs=5e-7)


@pytest.mark.parametrize('scheme', SCHEMES)
def test_thomas_matches_discrete_solution(scheme):
    for N, Pe in ((10, 50), (20, 50), (40, 50), (10, 5)):
        x, c = steady_solve(N, Pe, scheme)
        ref = exact_steady(x, Pe) if scheme == 'expfit' else discrete_solution(N, Pe / N, scheme)
        assert np.abs(c - ref).max() < 1e-14


def test_central_P_equal_2_wipes_out_the_layer():
    x, c = steady_solve(25, 50, 'central')
    assert np.all(c[:-1] == 0) and c[-1] == 1
    assert np.abs(c - exact_steady(x, 50)).max() == pytest.approx(np.exp(-2), rel=2e-3)


def test_task3a_errors_and_oscillation():
    x, c = steady_solve(10, 50, 'central')
    assert np.abs(c - exact_steady(x, 50)).max() == pytest.approx(0.43561, abs=5e-6)
    assert c.min() == pytest.approx(-0.42887, abs=5e-6) and downward_segments(c) == 5
    x, c = steady_solve(20, 50, 'central')
    assert c.min() == pytest.approx(-1 / 9, abs=1e-12) and downward_segments(c) == 7
    x, c = steady_solve(640, 50, 'upwind')
    assert np.abs(c - exact_steady(x, 50)).max() == pytest.approx(0.013922, abs=5e-6) and downward_segments(c) == 0


def test_upwind_is_central_with_extra_diffusion():
    _, c1 = steady_solve(20, 50, 'upwind')
    _, c2 = steady_solve(20, 50, 'upwind', form='central')
    assert np.abs(c1 - c2).max() < 1e-15


def test_one_step_tables():
    for C in (0.2, 0.5, 0.8):
        up, dm, dv, lw, dml, dvl = one_step_table(C)
        assert dm == pytest.approx(C, abs=1e-15) and dv == pytest.approx(C * (1 - C), abs=1e-15)
        assert dml == pytest.approx(C, abs=1e-15) and abs(dvl) < 1e-15
        assert lw[1:4] == pytest.approx([(C * C - C) / 2, 1 - C * C, (C * C + C) / 2], abs=1e-15)


@pytest.mark.parametrize('C,steps', [(0.2, 500), (0.5, 200), (0.8, 125)])
def test_numerical_diffusion_is_exact(C, steps):
    m0, mu0, v0 = moments(X, G0, DX)
    c = advect(G0, steps, upwind_step, C)
    m, mu, v = moments(X, c, DX)
    assert (v - v0) / (2 * 0.5) == pytest.approx(numerical_diffusion(1.0, DX, C), rel=5e-15)
    assert mu - mu0 == pytest.approx(0.5, abs=1e-14) and m / m0 == pytest.approx(1, abs=1e-15)


def test_courant_one_is_exact_shift():
    c = advect(G0, 100, upwind_step, 1.0)
    assert np.abs(c - np.roll(G0, 100)).max() < 1e-15                       # c + (c_{i-1} - c_i): exact up to round-off


def test_lax_wendroff_keeps_variance_but_overshoots():
    m0, mu0, v0 = moments(X, G0, DX)
    c = advect(G0, 200, lax_wendroff_step, 0.5)
    assert abs(moments(X, c, DX)[2] - v0) < 1e-17 and c.min() == pytest.approx(-6.520e-3, abs=5e-6)
    sq = np.zeros(400)
    sq[91:110] = 1
    up = advect(sq, 200, upwind_step, 0.5)
    lw = advect(sq, 200, lax_wendroff_step, 0.5)
    assert up.min() >= 0 and up.max() == pytest.approx(0.82104, abs=5e-6)
    assert lw.min() == pytest.approx(-0.21083, abs=5e-6) and lw.max() == pytest.approx(1.22230, abs=5e-6)


def test_physical_plus_numerical_diffusion():
    m0, mu0, v0 = moments(X, G0, DX)
    for C in (0.2, 0.4, 0.5):
        dt = C * DX
        s = 1e-3 * dt / DX ** 2
        c = advect(G0, round(0.5 / dt), upwind_diffusion_step, C, s)
        assert (moments(X, c, DX)[2] - v0) / 1.0 == pytest.approx(1e-3 + numerical_diffusion(1, DX, C), rel=1e-14)


def test_upwind_plus_diffusion_unstable_above_one():
    C = 0.8
    s = 1e-3 * C * DX / DX ** 2
    assert C + 2 * s == pytest.approx(1.12) and 1 - 2 * (C + 2 * s) == pytest.approx(-1.24)
    c = advect(G0, 250, upwind_diffusion_step, C, s)
    assert np.abs(c).max() > 1e4
