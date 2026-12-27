"""Tests of the one-dimensional finite elements (Tasks 0–2). Run: pytest -q"""
import numpy as np
import pytest
from scipy.linalg import solve_banded

from fem1d import (FLUX_BILAYER, G10, assemble, bilayer, dense, element_load, errors, gauss_integral,
                   heat_decay, lambda_formula, mass_bands, robin, slopes, solve, task1, thomas, u_bilayer,
                   u_manufactured, du_manufactured)


def test_thomas_against_solve_banded():
    rng = np.random.default_rng(1)
    n = 30
    a, c = rng.uniform(-1, 0, n), rng.uniform(-1, 0, n)
    b = 2.5 + rng.uniform(0, 1, n)
    d = rng.normal(size=n)
    ab = np.zeros((3, n))
    ab[0, 1:], ab[1], ab[2, :-1] = c[:-1], b, a[1:]
    assert np.abs(thomas(a, b, c, d) - solve_banded((1, 1), ab, d)).max() < 1e-14


def test_assembly_by_hand():
    x = np.array([0, 0.25, 0.5, 1.0])
    d, o, b = assemble(x, f=lambda s: np.ones_like(s))
    assert d == pytest.approx([4, 8, 6, 2]) and o == pytest.approx([-4, -4, -2])
    assert b == pytest.approx([0.125, 0.25, 0.375, 0.25])
    K = dense(d, o)
    assert np.abs(K.sum(axis=1)).max() < 1e-15                 # constants are in the kernel
    s = solve(x, f=lambda s: np.ones_like(s))
    assert np.abs(s.u - x * (1 - x) / 2).max() < 1e-15


def test_gauss_and_interpolation():
    assert gauss_integral(np.exp, 0, 1, 2) - (np.e - 1) == pytest.approx(-3.855e-4, abs=5e-8)
    assert gauss_integral(lambda t: t**2, -1, 1, 2) == pytest.approx(2 / 3, abs=1e-15)
    assert gauss_integral(lambda t: t**4, -1, 1, 2) == pytest.approx(2 / 9, abs=1e-15)    # not 2/5
    assert gauss_integral(lambda t: t**19, -1, 1, 10) == pytest.approx(0, abs=1e-15)
    assert gauss_integral(lambda t: t**18, -1, 1, 10) == pytest.approx(2 / 19, rel=1e-14)  # exact to degree 19
    xx = np.linspace(0, 1, 100001)
    xn = np.linspace(0, 1, 5)
    e = np.abs(np.sin(np.pi * xx) - np.interp(xx, xn, np.sin(np.pi * xn)))
    assert e.max() == pytest.approx(0.070378, abs=5e-7)
    assert e.max() < 0.25**2 * np.pi**2 / 8


def test_weak_form_with_robin_term():
    u = lambda x: -x**2 / 2 + 2 * x / 3
    du = lambda x: -x + 2 / 3
    for v, dv, rhs in ((lambda x: x, lambda x: np.ones_like(x), 0.5), (lambda x: x**2, lambda x: 2 * x, 1 / 3)):
        lhs = gauss_integral(lambda x: du(x) * dv(x), 0, 1, 10) + 2 * u(1.0) * v(1.0)
        assert lhs == pytest.approx(rhs, abs=1e-14)
        assert gauss_integral(v, 0, 1, 10) == pytest.approx(rhs, abs=1e-14)


def test_mass_matrix_formulas_are_the_eigenvalues():
    """sin(k pi x_i) is an eigenvector of both K and M on a uniform grid; lambda = K-eigenvalue / M-eigenvalue."""
    N = 8
    x = np.linspace(0, 1, N + 1)
    kd, ko, _ = assemble(x)
    K = dense(kd, ko)[1:-1, 1:-1]
    v = np.sin(np.pi * x[1:-1])
    for kind in ("consistent", "lumped", "average"):
        md, mo = mass_bands(x, kind)
        M = dense(md, mo)[1:-1, 1:-1]
        lam = (K @ v) / (M @ v)
        assert np.ptp(lam) < 1e-12
        assert lam[0] == pytest.approx(lambda_formula(N, kind), rel=1e-13)
    assert lambda_formula(8, "consistent") == pytest.approx(9.997081, abs=5e-7)
    assert lambda_formula(8, "lumped") == pytest.approx(9.743420, abs=5e-7)
    assert lambda_formula(8, "average") == pytest.approx(9.868621, abs=5e-7)
    md, mo = mass_bands(x, "consistent")
    assert dense(md, mo).sum() == pytest.approx(1.0)        # the mass matrix integrates 1 x 1
    assert mass_bands(x, "lumped")[0].sum() == pytest.approx(1.0)


def test_task1_exact_load_is_exact_at_the_nodes_and_equals_interpolation():
    l2s, h1s, hs = [], [], []
    for N in (4, 8, 16, 32):
        x = np.linspace(0, 1, N + 1)
        sol, (l2, h1, nodal) = task1(x)
        assert nodal < 1e-14
        il2, ih1, _ = errors(x, u_manufactured(x), u_manufactured, du_manufactured)
        assert l2 == pytest.approx(il2, rel=1e-10) and h1 == pytest.approx(ih1, rel=1e-10)
        l2s.append(l2), h1s.append(h1), hs.append(1 / N)
    assert l2s[0] == pytest.approx(3.552e-2, rel=5e-4) and h1s[0] == pytest.approx(0.4504, rel=5e-4)
    assert slopes(l2s, hs)[-1] == pytest.approx(2.0, abs=0.01)
    assert slopes(h1s, hs)[-1] == pytest.approx(1.0, abs=0.01)


def test_task1_load_rules():
    """Gauss2 leaves O(h^4) at the nodes, the nodal load O(h^2)."""
    g, n = [], []
    for N in (8, 16, 32):
        x = np.linspace(0, 1, N + 1)
        g.append(task1(x, "gauss2")[1][2])
        n.append(task1(x, "nodal")[1][2])
    assert g[0] == pytest.approx(9.122e-6, rel=5e-4) and n[0] == pytest.approx(6.713e-3, rel=5e-4)
    assert np.log2(g[1] / g[2]) == pytest.approx(4.0, abs=0.02)
    assert np.log2(n[1] / n[2]) == pytest.approx(2.0, abs=0.02)
    bl, br = element_load(np.linspace(0, 1, 5), lambda s: 1 + s, "exact")
    h = 0.25
    assert (bl[1:] + br[:-1]) == pytest.approx(h * (1 + np.linspace(0, 1, 5)[1:-1]), abs=1e-15)   # f linear: h f_i


def test_task1_nonuniform_grid_is_still_exact_at_the_nodes():
    x = (np.arange(17) / 16) ** 2
    sol, (l2, h1, nodal) = task1(x)
    assert nodal < 1e-14
    assert l2 == pytest.approx(6.429e-3, rel=5e-4)


def test_bilayer():
    sol, fe, (l2, h1, nodal) = bilayer(10)
    assert abs(fe) < 1e-12 and nodal < 1e-14
    sol, fe, (l2, h1, nodal) = bilayer(11)
    assert fe == pytest.approx(0.09570, abs=5e-6)
    assert sol.kbar[5] == pytest.approx(0.505, abs=1e-15)    # the middle element: arithmetic mean
    _, fe10, (l210, _, _) = bilayer(11, G10)
    assert fe10 == pytest.approx(fe, abs=1e-12) and l210 == pytest.approx(l2, abs=1e-12)   # same to round-off
    assert FLUX_BILAYER == pytest.approx(1 / 50.5)


def test_l2_error_of_the_cut_element_is_exact():
    """u and u_h are piecewise linear, so the integral of the squared error has a closed form on every interval between
    the nodes and the kink: h (d0^2 + d0 d1 + d1^2)/3. A Gauss rule across the kink would miss it (3.5135e-2)."""
    for N in (11, 21):
        sol, fe, (l2, h1, nodal) = bilayer(N)
        xs = np.union1d(sol.x, [0.5])
        d = u_bilayer(xs) - np.interp(xs, sol.x, sol.u)
        closed = np.sqrt((np.diff(xs) * (d[:-1]**2 + d[:-1] * d[1:] + d[1:]**2) / 3).sum())
        assert l2 == pytest.approx(closed, rel=1e-12)
        # elements in series: (N - 1)/2 of kappa = 1, one of 0.505, (N - 1)/2 of 0.01
        assert fe == pytest.approx(50.5 * N / ((N - 1) / 2 * 101 + 1 / 0.505) - 1, rel=1e-10)


def test_neumann_and_robin_ends_with_data():
    """kappa u'(1) = q, and -u'(1) = alpha (u(1) - u_inf) with u_inf different from 0: both exact at the nodes."""
    x = np.linspace(0, 1, 6)
    s = solve(x, kappa=lambda t: np.full_like(t, 2.0), f=lambda t: np.ones_like(t), right=("N", 0.5))
    assert np.abs(s.u - (1.5 * x - x**2 / 2) / 2).max() < 1e-15
    s = solve(x, left=("D", 1.0), right=("R", 2.0, 0.25))          # f = 0: a straight line, slope -0.5
    assert np.abs(s.u - (1 - 0.5 * x)).max() < 1e-15


def test_robin_end_is_nodally_exact():
    for N in (4, 8):
        sol, (l2, h1, nodal) = robin(N)
        assert abs(sol.u[-1] - 1 / 6) < 1e-15 and nodal < 1e-15
    sol, (l2, h1, nodal) = robin(4)
    assert l2 == pytest.approx(5.705e-3, rel=5e-4) and h1 == pytest.approx(7.217e-2, rel=5e-4)
    assert sol.diag[-1] == pytest.approx(4 + 2)               # K_NN = kappa/h + alpha


def test_heat_decay_matches_the_formula_up_to_the_cn_error():
    """One CN step multiplies the eigenvector by (1 - z)/(1 + z), z = lambda dt/2, so the measured rate is exactly
    (2/dt) artanh(lambda dt/2) = lambda + lambda^3 dt^2/12 + ..."""
    for kind in ("consistent", "lumped"):
        lam, exact = heat_decay(8, kind), lambda_formula(8, kind)
        assert lam == pytest.approx(2 / 1e-4 * np.arctanh(exact * 1e-4 / 2), rel=1e-12)
        assert lam - exact == pytest.approx(8e-7, abs=1.5e-7)
    lam_c, lam_l = heat_decay(16, "consistent"), heat_decay(16, "lumped")
    assert (lam_c / np.pi**2 - 1) == pytest.approx(-(lam_l / np.pi**2 - 1), rel=0.01)   # same size, opposite sign
