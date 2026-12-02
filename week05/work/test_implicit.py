"""Tasks 0-2 tests: Thomas, the theta method, Rannacher, amplification factors and the error split. Run: pytest -q"""
from fractions import Fraction

import numpy as np
import pytest
from scipy.linalg import solve_banded

from implicit import (ConstantTridiagonal, g_btcs, g_cn, g_ftcs, g_mol, g_pde, hand_steps, log2_slopes,
                      method_of_lines, run_stats, sawtooth_left, theta_method, thomas, thomas_trace, time_steps)
from diffusion import erfc_solution

M, L = 100, 10.0


def max_err(c, x, T=1.0):
    return np.abs(c - erfc_solution(x, T)).max()


def banded(a, b, c, d):
    ab = np.vstack([np.r_[0, c[:-1]], b, np.r_[a[1:], 0]])
    return solve_banded((1, 1), ab, d)


def exact_solve(a, b, c, d):
    """Gaussian elimination in rational arithmetic (exact), for comparison with Thomas."""
    n = len(d)
    A = [[Fraction(0)] * n + [Fraction(d[i])] for i in range(n)]
    for i in range(n):
        A[i][i] = Fraction(b[i])
        if i > 0:
            A[i][i - 1] = Fraction(a[i])
        if i < n - 1:
            A[i][i + 1] = Fraction(c[i])
    for i in range(n):
        for k in range(i + 1, n):
            f = A[k][i] / A[i][i]
            A[k] = [u - f * v for u, v in zip(A[k], A[i])]
    x = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        x[i] = (A[i][n] - sum(A[i][j] * x[j] for j in range(i + 1, n))) / A[i][i]
    return np.array([float(v) for v in x])


def test_thomas_against_solve_banded_and_exact_rational():
    rng = np.random.default_rng(3)
    n = 40
    a, c = rng.uniform(-1, 0, n), rng.uniform(-1, 0, n)
    b = 2.5 + rng.random(n)
    d = rng.normal(size=n)
    x = thomas(a, b, c, d)
    assert np.abs(x - banded(a, b, c, d)).max() < 1e-14
    assert np.abs(x - exact_solve(a, b, c, d)).max() < 1e-14
    s = ConstantTridiagonal(-0.7, 2.4, -0.7, n)
    assert np.abs(s.solve(d) - thomas(np.full(n, -0.7), np.full(n, 2.4), np.full(n, -0.7), d)).max() < 1e-15


def test_lecture_example_0_1_and_exercise():
    x, cp, dp = thomas_trace([-1] * 5, [3] * 5, [-1] * 5, [1, 0, 0, 0, 0])
    assert x == pytest.approx([0.381944, 0.145833, 0.055556, 0.020833, 0.006944], abs=5e-7)
    assert cp[:4] == pytest.approx([-1 / 3, -0.375, -0.38095, -0.38182], abs=5e-6)
    assert dp == pytest.approx([1 / 3, 0.125, 0.047619, 0.018182, 0.006944], abs=5e-7)
    x, cp, _ = thomas_trace([-10] * 5, [21] * 5, [-10] * 5, [10, 0, 0, 0, 0])
    assert cp[:2] == pytest.approx([-0.47619, -0.61584], abs=5e-6) and x[0] == pytest.approx(0.714875, abs=5e-7)
    # diagonal dominance: every pivot of tridiag(-r, 1 + 2r, -r) exceeds 1 + r
    for r in (0.4, 1, 10, 1000):
        s = ConstantTridiagonal(-r, 1 + 2 * r, -r, 200)
        assert min(s.piv) > 1 + r and max(abs(v) for v in s.cp) < 1


HAND = {  # lecture notes §6.1 and §6.3, digit for digit
    (1, 1.0): [[0.381944, 0.145833, 0.055556, 0.020833, 0.006944], [0.552662, 0.276042, 0.129630, 0.057292, 0.021412]],
    (1, 0.5): [[0.535897, 0.143590, 0.038462, 0.010256, 0.002564], [0.618790, 0.331571, 0.133136, 0.047127, 0.014346]],
    (10, 1.0): [[0.714875, 0.501237, 0.337724, 0.207982, 0.099039]],
    (10, 0.5): [[1.274498, 0.803895, 0.494071, 0.283062, 0.128664], [0.522275, 0.639206, 0.562421, 0.400491, 0.205435]],
}


@pytest.mark.parametrize('key', list(HAND))
def test_hand_tables(key):
    r, th = key
    rows = hand_steps(r, th, len(HAND[key]))
    for row, want in zip(rows, HAND[key]):
        assert np.round(row['x'], 6).tolist() == pytest.approx(want, abs=1e-12)
        assert np.abs(row['x'] - banded(row['a'], row['b'], row['a'], row['rhs'])).max() < 1e-14
        assert np.abs(row['x'] - exact_solve(row['a'], row['b'], row['a'], row['rhs'])).max() < 1e-15


def test_cn_right_side_has_both_boundary_halves():
    rows = hand_steps(10, 0.5, 2)
    assert rows[0]['rhs'][0] == 10.0                       # 5 (old corner) + 5 (new surface)
    assert rows[1]['rhs'][0] == pytest.approx(2.548995, abs=5e-7)


def test_theta_zero_is_ftcs():
    import ftcs
    x, c, _ = theta_method(M, L, 0.004, 1.0, 0.0)
    _, cf, _ = ftcs.ftcs(M, L, 0.4, 1.0)
    assert np.abs(c - cf).max() < 1e-15


def test_amplification_table_values():
    assert g_ftcs(10, np.pi) == pytest.approx(-39, abs=1e-12)
    assert g_btcs(10, np.pi) == pytest.approx(1 / 41, abs=1e-15)
    assert g_cn(10, np.pi) == pytest.approx(-19 / 21, abs=1e-15)
    assert g_btcs(0.4, np.pi) == pytest.approx(1 / 2.6, abs=1e-15)
    assert g_cn(0.4, np.pi) == pytest.approx(1 / 9, abs=1e-15)
    th = np.linspace(0, np.pi, 50)
    for r in (0.1, 0.5, 2, 10, 100):
        assert np.all((g_btcs(r, th) > 0) & (g_btcs(r, th) <= 1))
        assert np.all(np.abs(g_cn(r, th)) <= 1)
    assert g_cn(0.5, np.pi) == pytest.approx(0, abs=1e-15) and g_cn(0.51, np.pi) < 0
    assert g_mol(10, np.pi) == pytest.approx(np.exp(-40)) and g_pde(10, np.pi) == pytest.approx(np.exp(-10 * np.pi ** 2))


@pytest.mark.parametrize('r', [0.4, 2.0, 10.0])
def test_one_step_multiplies_a_periodic_mode_by_g(r):
    # interior mode sin(p pi i / M) with fixed zero ends is an eigenvector: one step multiplies it by g(p pi / M)
    p = 37
    i = np.arange(M + 1)
    v = np.sin(p * np.pi * i / M)
    for th, g in ((1.0, g_btcs), (0.5, g_cn), (0.0, g_ftcs)):
        from implicit import theta_step
        new = theta_step(v, r, th, 0.0, 0.0)
        assert np.abs(new - g(r, p * np.pi / M) * v).max() < 1e-13 * max(1, abs(g(r, p * np.pi / M)))


def test_btcs_maximum_principle_any_r():
    rng = np.random.default_rng(5)
    from implicit import theta_step
    for r in (0.4, 10, 1e4):
        c = rng.random(51)
        lo, hi = c.min(), c.max()
        for _ in range(20):
            c = theta_step(c, r, 1.0, c[0], c[-1])
            assert lo - 1e-14 <= c.min() and c.max() <= hi + 1e-14


def test_task1a_errors_and_corner():
    x, cb, _ = theta_method(M, L, 0.004, 1.0, 1.0)
    _, cb5, _ = theta_method(M, L, 0.004, 1.0, 1.0, corner=0.5)
    assert np.array_equal(cb, cb5)                         # BTCS never uses the corner
    assert max_err(cb, x) == pytest.approx(5.9495e-4, rel=1e-4)
    _, cn, _ = theta_method(M, L, 0.004, 1.0, 0.5)
    _, cnm, _ = theta_method(M, L, 0.004, 1.0, 0.5, corner=0.5)
    assert max_err(cn, x) == pytest.approx(1.3533e-4, rel=1e-4)
    assert max_err(cnm, x) == pytest.approx(2.6680e-4, rel=1e-4)
    _, cm = method_of_lines(M, L, 1.0)
    assert np.abs(cn - cm).max() < 1e-6                    # r = 0.4: CN's time error is already negligible


def test_task1b_large_steps():
    expected = {0.1: (1.3813e-2, 5.6285e-2, 1.28348, 10, 4.8673e-4), 0.05: (6.9266e-3, 9.3206e-4, 1.07335, 2, 1.2976e-4),
                0.025: (3.4827e-3, 1.2263e-4, 1.0, 0, 1.3065e-4)}
    for dt, (eb, ec, mx, bad, er) in expected.items():
        x, c, mxb, badb, _ = run_stats(M, L, dt, 1.0, 1.0)
        assert max_err(c, x) == pytest.approx(eb, rel=1e-4) and mxb == 1.0 and badb == 0
        x, c, mxc, badc, _ = run_stats(M, L, dt, 1.0, 0.5)
        assert max_err(c, x) == pytest.approx(ec, rel=1e-4) and mxc == pytest.approx(mx, abs=5e-6) and badc == bad
        x, c, mxr, badr, _ = run_stats(M, L, dt, 1.0, 0.5, rannacher=True)
        assert max_err(c, x) == pytest.approx(er, rel=1e-4) and mxr == 1.0 and badr == 0


def test_rannacher_half_steps_use_half_r():
    # the first Rannacher step equals two BTCS runs of dt/2
    _, c1, _ = theta_method(M, L, 0.1, 0.1, 0.5, rannacher=True)
    _, c2, _ = theta_method(M, L, 0.05, 0.1, 1.0)
    assert np.abs(c1 - c2).max() < 1e-15


def test_task2_time_error_orders():
    _, cm = method_of_lines(M, L, 1.0)
    e = {}
    for lab, th, ra in (('b', 1.0, False), ('c', 0.5, False), ('r', 0.5, True)):
        e[lab] = [np.abs(theta_method(M, L, 1 / N, 1.0, th, rannacher=ra)[1] - cm).max() for N in (40, 80, 160)]
    assert log2_slopes(e['b']) == pytest.approx([1.0, 1.0], abs=2e-3)
    assert log2_slopes(e['c']) == pytest.approx([2.0, 2.0], abs=2e-3)
    assert log2_slopes(e['r']) == pytest.approx([2.0, 2.0], abs=2e-3)
    assert e['c'][0] == pytest.approx(2.998e-5, rel=1e-3)


def test_richardson_estimate_matches_true_time_error():
    _, cm = method_of_lines(M, L, 1.0)
    c20 = theta_method(M, L, 1 / 20, 1.0, 0.5, rannacher=True)[1]
    c40 = theta_method(M, L, 1 / 40, 1.0, 0.5, rannacher=True)[1]
    est = 4 / 3 * np.abs(c20 - c40).max()
    assert est / np.abs(c20 - cm).max() == pytest.approx(1.0, abs=5e-4)


def test_method_of_lines_spatial_error():
    x, cm = method_of_lines(M, L, 1.0)
    e = cm - erfc_solution(x, 1.0)
    assert np.abs(e).max() == pytest.approx(1.3567e-4, rel=1e-4) and x[np.abs(e).argmax()] == pytest.approx(2.7)


def test_sawtooth_fraction_tends_to_exp():
    for lam in (0.5, 1.0):
        vals = [sawtooth_left(lam, L / m) for m in (50, 100, 200, 400)]
        assert np.all(np.diff(vals) > 0) and vals[-1] == pytest.approx(np.exp(-1 / lam ** 2), rel=2e-3)
        # |g|^N = exp(-1/lam^2) exp(-dx^2/(12 lam^4) + O(dx^4))
        dx = L / 50
        assert vals[0] == pytest.approx(np.exp(-1 / lam ** 2 - dx ** 2 / (12 * lam ** 4)), rel=2e-4 / lam ** 4)
    assert sawtooth_left(1, 0.2) == pytest.approx((9 / 11) ** 5, rel=1e-15)


def test_time_steps_round_and_assert():
    assert time_steps(0.004, 1.0) == 250
    with pytest.raises(AssertionError):
        time_steps(0.016, 1.0)                             # 62.5 steps
