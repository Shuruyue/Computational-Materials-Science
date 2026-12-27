"""Tests of the finite-volume core: Thomas (and its row-excess form), grids, the hand example, conservation. Run: pytest -q"""
from fractions import Fraction

import numpy as np
import pytest
from scipy.linalg import solve_banded

from fvm import (FVProblem, T_harmonic, Tridiagonal, centres, explicit_limits, explicit_step, integrate,
                 stretched_faces, thomas, thomas_excess, widths)


def test_thomas_against_solve_banded():
    rng = np.random.default_rng(7)
    n = 40
    a, c = rng.uniform(-1, 1, n), rng.uniform(-1, 1, n)
    b = 3 + rng.uniform(0, 1, n)
    d = rng.normal(size=n)
    ab = np.zeros((3, n))
    ab[0, 1:], ab[1], ab[2, :-1] = c[:-1], b, a[1:]
    assert np.abs(thomas(a, b, c, d) - solve_banded((1, 1), ab, d)).max() < 1e-14
    T = Tridiagonal(a, b, c)
    x = T.solve(d)
    assert np.abs(T.matvec(x) - d).max() < 1e-14


def _exact(lo_abs, up_abs, s, d):
    n = len(s)
    A = [[Fraction(0)] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = Fraction(float(s[i])) + Fraction(float(lo_abs[i])) + Fraction(float(up_abs[i]))
        if i:
            A[i][i - 1] = -Fraction(float(lo_abs[i]))
        if i < n - 1:
            A[i][i + 1] = -Fraction(float(up_abs[i]))
    b = [Fraction(float(v)) for v in d]
    for i in range(1, n):                      # tridiagonal elimination in exact arithmetic
        m = A[i][i - 1] / A[i - 1][i - 1]
        A[i][i] -= m * A[i - 1][i]
        b[i] -= m * b[i - 1]
    x = [Fraction(0)] * n
    x[-1] = b[-1] / A[-1][-1]
    for i in range(n - 2, -1, -1):
        x[i] = (b[i] - A[i][i + 1] * x[i + 1]) / A[i][i]
    return np.array([float(v) for v in x])


def test_thomas_excess_is_accurate_where_the_excess_is_small():
    """Large conductances 1e6 with excesses 1e-2..1: the row-excess form is accurate to round-off in every
    component; the plain form (diagonal = excess + conductances) loses about g/s of relative accuracy."""
    n = 20
    g = 1.6e6
    lo_abs = np.r_[0.0, np.full(n - 1, g)]
    up_abs = np.r_[np.full(n - 1, g), 0.0]
    s = np.full(n, 0.03)
    s[0] += 2 * g
    s[-1] = 0.05 + 1.7e4
    d = np.full(n, 0.03 * 2.3e-6)
    d[0] += 2 * g * 2.3e-6
    exact = _exact(lo_abs, up_abs, s, d)
    acc = thomas_excess(lo_abs, up_abs, s, d)
    assert np.abs(acc / exact - 1).max() < 2e-15
    plain = Tridiagonal(-lo_abs, s + lo_abs + up_abs, -up_abs).solve(d)
    assert np.abs(plain / exact - 1).max() < 1e-12          # same answer, fewer correct digits


def test_hand_example_three_cells():
    """Lecture notes exercise 8.1: T = 2/3, 1/3; two explicit steps of 0.3; limits 1.5, 2, 3."""
    h = np.array([1.0, 2.0, 1.0])
    p = FVProblem(h, T_harmonic(h, [1.0, 1.0, 0.25]))
    assert p.T[1:-1] == pytest.approx([2 / 3, 1 / 3], abs=1e-15)
    c = np.array([1.0, 0.0, 0.0])
    c, F = explicit_step(p, c, 0.3)
    assert c == pytest.approx([0.8, 0.1, 0.0], abs=1e-15)
    assert p.total(c) == pytest.approx(1, abs=1e-15)
    c, F = explicit_step(p, c, 0.3)
    assert c == pytest.approx([0.66, 0.165, 0.01], abs=1e-15)
    assert F[1:-1] == pytest.approx([0.7 * 2 / 3, 0.1 / 3], abs=1e-15)
    assert abs(p.total(c) - 1) < 1e-15
    assert explicit_limits(p) == pytest.approx([1.5, 2.0, 3.0])
    c1, F1 = explicit_step(p, np.array([1.0, 0, 0]), 0.3)
    wrong = np.array([1.0, 0, 0]) + 0.3 * (F1[:-1] - F1[1:])     # forgetting to divide by the width 2

    assert wrong @ h == pytest.approx(1.2)


def test_theta_method_conserves_and_balances_the_boundaries():
    """Sum h c changes by exactly the time integral of the boundary fluxes, for any grid, D and theta."""
    rng = np.random.default_rng(3)
    faces = np.cumsum(np.r_[0, rng.uniform(0.2, 1.0, 30)])
    h = widths(faces)
    T = np.r_[0.0, rng.uniform(0.1, 5.0, 29), 0.0]
    closed = FVProblem(h, T)
    c0 = rng.uniform(0, 1, 30)
    for theta, ran in ((0.5, False), (1.0, False), (0.5, True)):
        run = integrate(closed, c0, 3.0, 60, theta=theta, rannacher=ran)
        assert abs(closed.total(run.c) - closed.total(c0)) < 1e-13 * closed.total(c0)
    T2 = T.copy()
    T2[0], T2[-1] = 2.0, 0.7
    open_ = FVProblem(h, T2, cL=1.3, cR=0.2)
    run = integrate(open_, c0, 3.0, 60, theta=0.5, rannacher=True)
    assert open_.total(run.c) - open_.total(c0) == pytest.approx(run.inflow[-1] - run.outflow[-1], abs=1e-13)


def test_steady_state_is_the_fixed_point():
    h = np.array([0.5, 1.0, 0.25, 2.0])
    T = T_harmonic(h, [1.0, 0.1, 3.0, 0.5])
    T[0], T[-1] = 4.0, 1.0
    p = FVProblem(h, T, cL=1.0, cR=0.0)
    css = p.steady()
    F = p.face_fluxes(css)
    assert F.max() - F.min() < 1e-15
    run = integrate(p, css, 5.0, 10)
    assert np.abs(run.c - css).max() < 1e-15


def test_stretched_grid():
    """L = 4 um, beta = 4.5, N = 150: first cell 1.3685 nm, last 0.11955 um, neighbours in ratio e^{beta/N}."""
    f = stretched_faces(150, 4.0, 4.5)
    h = widths(f)
    assert f[0] == 0 and f[-1] == pytest.approx(4.0, abs=1e-15)
    assert h[0] * 1e3 == pytest.approx(1.3685, abs=5e-5)
    assert h[-1] == pytest.approx(0.11955, abs=5e-6)
    assert h[1:] / h[:-1] == pytest.approx(np.exp(4.5 / 150), rel=1e-12)
    assert np.allclose(stretched_faces(10, 2.0, 0.0), np.linspace(0, 2, 11))
    assert np.all(np.diff(centres(f)) > 0)
