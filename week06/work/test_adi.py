"""Task 0 steps 1 and 5, Task 1 tests: Thomas on many lines, the five-point Laplacian, ADI and manufactured solutions.
Run: pytest -q"""
import numpy as np
import pytest
from scipy.linalg import solve_banded

from adi import (adi_dirichlet, adi_step, c_A, c_B, f_A, f_B, ftcs2d, g_adi, g_exact, laplacian5, time_steps,
                 ustar_boundary)
from tridiag import Tridiagonal, thomas


def test_thomas_many_lines_against_solve_banded():
    rng = np.random.default_rng(4)
    n, m = 30, 7
    a, c = rng.uniform(-1, 0, n), rng.uniform(-1, 0, n)
    b = 2.2 + rng.random(n)
    d = rng.normal(size=(n, m))
    ab = np.vstack([np.r_[0, c[:-1]], b, np.r_[a[1:], 0]])
    ref = solve_banded((1, 1), ab, d)
    T = Tridiagonal(a, b, c)
    assert np.abs(T.solve(d) - ref).max() < 1e-14
    assert np.abs(T.solve(d[:, 3]) - ref[:, 3]).max() < 1e-14            # the list-based vector path
    assert np.abs(thomas(a, b, c, d) - ref).max() < 1e-14
    assert np.abs(T.matvec(T.solve(d)) - d).max() < 1e-13


def test_five_point_laplacian():
    q = lambda x, y: x * x + 2 * y * y
    s = lambda x, y: np.sin(np.pi * x) * np.sin(np.pi * y)
    for h, val in ((0.25, -18.7452), (0.125, -19.4868), (0.0625, -19.6759)):
        assert laplacian5(q, 0.5, 0.5, h) == pytest.approx(6.0, abs=1e-12)
        v = laplacian5(s, 0.5, 0.5, h)
        assert v == pytest.approx(val, abs=5e-5)
        ratio = (v + 2 * np.pi ** 2) / (h * h / 12 * 2 * np.pi ** 4)
        assert ratio - 1 == pytest.approx(-np.pi ** 2 * h * h / 30, rel=0.02)      # next term (h^4/360) c^(6)


def test_manufactured_sources_by_finite_differences():
    x, y, t, e = 0.3, 0.7, 0.4, 1e-4
    for c, f in ((c_A, f_A), (c_B, f_B)):
        ct = (c(x, y, t + e) - c(x, y, t - e)) / (2 * e)
        lap = (c(x + e, y, t) + c(x - e, y, t) + c(x, y + e, t) + c(x, y - e, t) - 4 * c(x, y, t)) / e ** 2
        assert ct - lap == pytest.approx(f(x, y, t), abs=2e-5)


def test_adi_amplification_table():
    assert g_adi(0.5, np.pi, np.pi / 2) == pytest.approx(0, abs=1e-15)
    assert g_adi(1, np.pi, np.pi) == pytest.approx(1 / 9, abs=1e-15)
    assert g_adi(100, np.pi, np.pi) == pytest.approx(0.980199, abs=5e-7)
    assert g_adi(10, np.pi / 8, np.pi / 8) == pytest.approx(0.018384, abs=5e-7)
    assert g_exact(10, np.pi / 8, np.pi / 8) == pytest.approx(0.045764, abs=5e-7)
    th = np.linspace(0, np.pi, 25)
    TX, TY = np.meshgrid(th, th)
    for r in (0.1, 1, 10, 1000):
        assert np.all(np.abs(g_adi(r, TX, TY)) <= 1 + 1e-15)


def test_adi_step_multiplies_a_mode_by_g():
    # with zero Dirichlet data and no source, sin(p pi x) sin(q pi y) is multiplied by g(p pi h, q pi h)
    N, p, q, r = 16, 13, 5, 3.0
    h = 1 / N
    dt = r * h * h
    x = np.linspace(0, 1, N + 1)
    X, Y = np.meshgrid(x, x, indexing='ij')
    U = np.sin(p * np.pi * X) * np.sin(q * np.pi * Y)
    zero = lambda X_, Y_, t: 0 * X_ * Y_
    new = adi_step(U, 0.0, dt, h, zero, zero)
    assert np.abs(new - g_adi(r, p * np.pi * h, q * np.pi * h) * U).max() < 1e-14


def test_adi_equals_crank_nicolson_plus_cross_term():
    # (I - r/2 Lx)(I - r/2 Ly) U^{n+1} = (I + r/2 Lx)(I + r/2 Ly) U^n for zero boundary data and no source
    N, r = 8, 2.5
    n = N - 1
    T = np.diag(-2.0 * np.ones(n)) + np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)
    I = np.eye(n)
    Lx, Ly = np.kron(T, I), np.kron(I, T)
    I2 = np.eye(n * n)
    rng = np.random.default_rng(1)
    U = np.zeros((N + 1, N + 1))
    U[1:-1, 1:-1] = rng.random((n, n))
    zero = lambda X_, Y_, t: 0 * X_ * Y_
    new = adi_step(U, 0.0, r / N ** 2, 1 / N, zero, zero)
    lhs = (I2 - r / 2 * Lx) @ (I2 - r / 2 * Ly)
    rhs = (I2 + r / 2 * Lx) @ (I2 + r / 2 * Ly) @ U[1:-1, 1:-1].ravel()
    assert np.abs(new[1:-1, 1:-1].ravel() - np.linalg.solve(lhs, rhs)).max() < 1e-13


def test_ustar_boundary_exercise_7_2():
    assert ustar_boundary([0, 0.25, 1], [0, 0.2, 0.8], 2.0)[0] == pytest.approx(0.275, abs=1e-15)
    # linear boundary data: the correction vanishes and U* is the mean
    g0, g1 = np.linspace(1, 2, 9), np.linspace(0.5, 1.5, 9)
    assert np.abs(ustar_boundary(g0, g1, 7.0) - 0.5 * (g0 + g1)[1:-1]).max() < 1e-15


def test_task1a_time_order_and_N_independence():
    e = [adi_dirichlet(32, s, case='A')[0] for s in (8, 16, 32)]
    assert e[0] == pytest.approx(3.7738e-4, rel=1e-4)
    assert np.log2(e[0] / e[1]) == pytest.approx(2.020, abs=1e-3) and np.log2(e[1] / e[2]) == pytest.approx(2.005, abs=1e-3)
    e8 = [adi_dirichlet(N, 8, case='A')[0] for N in (8, 16, 64)]
    assert e8 == pytest.approx([3.7307e-4, 3.7651e-4, 3.7761e-4], rel=1e-4)


def test_task1b_midpoint_boundary_is_22_times_worse():
    good = adi_dirichlet(32, 8, case='A')[0]
    bad = adi_dirichlet(32, 8, case='A', ustar='midpoint')[0]
    assert bad == pytest.approx(8.3098e-3, rel=1e-4) and bad / good == pytest.approx(22.02, abs=0.01)


def test_task1c_space_time_order():
    e = [adi_dirichlet(N, N, case='B')[0] for N in (8, 16, 32)]
    assert e == pytest.approx([2.4352e-2, 6.1100e-3, 1.5288e-3], rel=1e-4)


def test_task1d_ftcs_limit():
    steps, r, err = ftcs2d(32, 0.25)
    assert steps == 4096 and r == 0.25 and err == pytest.approx(4.6884e-4, rel=1e-4)
    steps, r, err = ftcs2d(32, 0.26)
    assert steps == 3938 and err > 1e100


def test_time_steps_assert():
    assert time_steps(1 / 64, 1.0) == 64
    with pytest.raises(AssertionError):
        time_steps(0.3, 1.0)
