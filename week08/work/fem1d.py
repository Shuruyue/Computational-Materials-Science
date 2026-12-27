"""Week 8: linear finite elements in one dimension, written from scratch (lecture notes §9.1–9.7).

-(kappa u')' = f on nodes x_0 < ... < x_N. On element e = [x_e, x_{e+1}] of length h_e the stiffness matrix is
(kbar_e / h_e) [[1, -1], [-1, 1]] with kbar_e the element average of kappa (by Gauss points), and the load is
b_i = int f phi_i, integrated three ways:
    "exact"   10 Gauss points per element (exact to round-off for smooth f),
    "gauss2"  2 Gauss points per element,
    "nodal"   h_e f / 2 at each end of each element (h f_i, as in finite differences).
Dirichlet nodes are eliminated and moved to the right-hand side; a Robin end -kappa u'(L) = alpha (u - u_inf) adds
alpha to K_NN and alpha u_inf to b_N. The matrix is tridiagonal and solved with the Thomas algorithm (written here;
scipy.linalg.solve_banded appears only in the tests). Errors: L2 and the H1 seminorm with 10 Gauss points per
element (an element that contains a kink of the exact solution is integrated on either side of it); the nodal error is
the maximum over the nodes.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.polynomial.legendre import leggauss

G10 = leggauss(10)
G2 = leggauss(2)


# ------------------------------------------------------------------------------------------------ helpers
def thomas(a, b, c, d) -> np.ndarray:
    """Tridiagonal solve: a_i x_{i-1} + b_i x_i + c_i x_{i+1} = d_i (a[0], c[-1] unused)."""
    a, b, c, d = (np.asarray(v, float).tolist() for v in (a, b, c, d))
    n = len(b)
    cp = [0.0] * n
    dp = [0.0] * n
    cp[0] = c[0] / b[0] if n > 1 else 0.0
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        p = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / p if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / p
    for i in range(n - 2, -1, -1):
        dp[i] -= cp[i] * dp[i + 1]
    return np.array(dp)


def gauss_points(xa, xb, rule=G10):
    """Points and weights of a Gauss rule mapped to each [xa_e, xb_e] (arrays of shape (E, n))."""
    xi, w = rule
    xa, xb = np.asarray(xa, float)[:, None], np.asarray(xb, float)[:, None]
    return 0.5 * (xa + xb) + 0.5 * (xb - xa) * xi, 0.5 * (xb - xa) * w


def gauss_integral(f, a, b, n):
    """int_a^b f with n Gauss–Legendre points."""
    xi, w = leggauss(n)
    return float(0.5 * (b - a) * np.dot(w, f(0.5 * (a + b) + 0.5 * (b - a) * xi)))


# ------------------------------------------------------------------------------------------------ assembly
def element_kappa(x, kappa, rule=G2):
    """kbar_e = (1/h_e) int_e kappa dx by the given Gauss rule (kappa a function of x)."""
    X, W = gauss_points(x[:-1], x[1:], rule)
    return (kappa(X) * W).sum(axis=1) / np.diff(x)


def element_load(x, f, how="exact"):
    """The two load entries of every element: (int f phi_left, int f phi_right)."""
    h = np.diff(x)
    if how == "nodal":
        return 0.5 * h * f(x[:-1]), 0.5 * h * f(x[1:])
    X, W = gauss_points(x[:-1], x[1:], G10 if how == "exact" else G2)
    phi_r = (X - x[:-1, None]) / h[:, None]
    fx = f(X)
    return (fx * (1 - phi_r) * W).sum(axis=1), (fx * phi_r * W).sum(axis=1)


def assemble(x, kappa=None, f=None, load="exact", kappa_rule=G2):
    """Global tridiagonal stiffness (diag, off) and load vector b on all N + 1 nodes."""
    h = np.diff(x)
    kb = np.ones_like(h) if kappa is None else element_kappa(x, kappa, kappa_rule)
    s = kb / h
    diag = np.zeros(len(x))
    diag[:-1] += s
    diag[1:] += s
    off = -s
    b = np.zeros(len(x))
    if f is not None:
        bl, br = element_load(x, f, load)
        b[:-1] += bl
        b[1:] += br
    return diag, off, b


def dense(diag, off):
    return np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)


@dataclass
class Solution:
    x: np.ndarray
    u: np.ndarray            # nodal values (Dirichlet values included)
    diag: np.ndarray
    off: np.ndarray
    b: np.ndarray
    kbar: np.ndarray


def solve(x, kappa=None, f=None, left=("D", 0.0), right=("D", 0.0), load="exact", kappa_rule=G2):
    """left/right: ("D", g) Dirichlet, ("R", alpha, u_inf) Robin -kappa u' = alpha(u - u_inf) at the right end,
    ("N", q) Neumann kappa u' = q at the right end."""
    x = np.asarray(x, float)
    diag, off, b = assemble(x, kappa, f, load, kappa_rule)
    kb = np.ones(len(x) - 1) if kappa is None else element_kappa(x, kappa, kappa_rule)
    diag, b = diag.copy(), b.copy()
    if right[0] == "R":
        diag[-1] += right[1]
        b[-1] += right[1] * right[2]
    elif right[0] == "N":
        b[-1] += right[1]
    lo, hi = 0, len(x)
    u = np.zeros(len(x))
    if left[0] == "D":
        u[0] = left[1]
        b[1] -= off[0] * left[1]
        lo = 1
    if right[0] == "D":
        u[-1] = right[1]
        b[-2] -= off[-1] * right[1]
        hi = len(x) - 1
    d_in = diag[lo:hi]
    o_in = off[lo:hi - 1]
    u[lo:hi] = thomas(np.concatenate([[0.0], o_in]), d_in, np.concatenate([o_in, [0.0]]), b[lo:hi])
    return Solution(x, u, diag, off, b, kb)


# ------------------------------------------------------------------------------------------------ errors
def errors(x, u_h, u, du, breaks=()):
    """(L2, H1 seminorm, max nodal error) of the piecewise-linear u_h against u, with 10 Gauss points per element.
    breaks: positions of kinks of u; an element that contains one is integrated on either side of it."""
    xs = np.union1d(x, breaks)
    e = np.searchsorted(x, 0.5 * (xs[:-1] + xs[1:])) - 1           # the element of each integration interval
    X, W = gauss_points(xs[:-1], xs[1:], G10)
    h = np.diff(x)[e, None]
    t = (X - x[e, None]) / h
    uh = u_h[e, None] * (1 - t) + u_h[e + 1, None] * t
    duh = (np.diff(u_h)[e, None] / h) * np.ones_like(t)
    l2 = np.sqrt(((u(X) - uh) ** 2 * W).sum())
    h1 = np.sqrt(((du(X) - duh) ** 2 * W).sum())
    return l2, h1, np.abs(u(x) - u_h).max()


def slopes(e, h):
    e, h = np.asarray(e, float), np.asarray(h, float)
    return np.log(e[:-1] / e[1:]) / np.log(h[:-1] / h[1:])


# ------------------------------------------------------------------------------------------------ Task 1 problem
def u_manufactured(x):
    return x * np.sin(3 * x)


def du_manufactured(x):
    return np.sin(3 * x) + 3 * x * np.cos(3 * x)


def f_manufactured(x):
    return 9 * x * np.sin(3 * x) - 6 * np.cos(3 * x)


def task1(x, load="exact"):
    sol = solve(x, f=f_manufactured, left=("D", 0.0), right=("D", np.sin(3.0)), load=load)
    return sol, errors(x, sol.u, u_manufactured, du_manufactured)


# ------------------------------------------------------------------------------------------------ Task 2
KAPPA1, KAPPA2 = 1.0, 0.01


def kappa_bilayer(x):
    return np.where(np.asarray(x) < 0.5, KAPPA1, KAPPA2)


FLUX_BILAYER = 1 / (0.5 / KAPPA1 + 0.5 / KAPPA2)


def u_bilayer(x):
    x = np.asarray(x, float)
    return np.where(x <= 0.5, 1 - FLUX_BILAYER * x / KAPPA1, FLUX_BILAYER * (1 - x) / KAPPA2)


def du_bilayer(x):
    return np.where(np.asarray(x) < 0.5, -FLUX_BILAYER / KAPPA1, -FLUX_BILAYER / KAPPA2)


def bilayer(N, rule=G2):
    x = np.linspace(0, 1, N + 1)
    sol = solve(x, kappa=kappa_bilayer, left=("D", 1.0), right=("D", 0.0), kappa_rule=rule)
    flux = sol.kbar[0] * (sol.u[0] - sol.u[1]) / (x[1] - x[0])
    return sol, flux / FLUX_BILAYER - 1, errors(x, sol.u, u_bilayer, du_bilayer, breaks=(0.5,))


def u_robin(x):
    """-u'' = 1, u(0) = 0, -u'(1) = 2 u(1): u = -x^2/2 + 2x/3."""
    return -np.asarray(x, float) ** 2 / 2 + 2 * np.asarray(x, float) / 3


def du_robin(x):
    return -np.asarray(x, float) + 2 / 3


def robin(N):
    x = np.linspace(0, 1, N + 1)
    sol = solve(x, f=lambda s: np.ones_like(s), left=("D", 0.0), right=("R", 2.0, 0.0))
    return sol, errors(x, sol.u, u_robin, du_robin)


# ------------------------------------------------------------------------------------------------ mass matrices
def mass_bands(x, kind):
    """Diagonal and off-diagonal of the consistent (h/6)[[2,1],[1,2]], lumped (h/2)I or average mass matrix."""
    h = np.diff(x)
    if kind == "consistent":
        d, o = np.zeros(len(x)), h / 6
        d[:-1] += h / 3
        d[1:] += h / 3
        return d, o
    if kind == "lumped":
        d = np.zeros(len(x))
        d[:-1] += h / 2
        d[1:] += h / 2
        return d, np.zeros(len(h))
    dc, oc = mass_bands(x, "consistent")
    dl, ol = mass_bands(x, "lumped")
    return 0.5 * (dc + dl), 0.5 * (oc + ol)


def lambda_formula(N, kind, k=np.pi):
    """Decay rate of sin(k x) on a uniform grid, theta = k h (lecture notes §9.7)."""
    h = 1.0 / N
    c = np.cos(k * h)
    if kind == "consistent":
        return 6 / h**2 * (1 - c) / (2 + c)
    if kind == "lumped":
        return 2 / h**2 * (1 - c)
    return 12 / h**2 * (1 - c) / (5 + c)


def heat_decay(N, kind, dt=1e-4, T=0.1):
    """u_t = u_xx, u(0) = u(1) = 0, u0 = sin(pi x) at the nodes, CN with M + dt/2 K. Returns the decay rate
    measured at x = 0.5: -ln(u(0.5, T)/u(0.5, 0))/T."""
    n = round(T / dt)
    assert abs(n * dt - T) < 1e-9 * T
    x = np.linspace(0, 1, N + 1)
    kd, ko, _ = assemble(x)
    md, mo = mass_bands(x, kind)
    kd, ko, md, mo = kd[1:-1], ko[1:-1], md[1:-1], mo[1:-1]      # interior nodes (u = 0 at both ends)
    Ad, Ao = md + 0.5 * dt * kd, mo + 0.5 * dt * ko
    Bd, Bo = md - 0.5 * dt * kd, mo - 0.5 * dt * ko
    lo = np.concatenate([[0.0], Ao])
    up = np.concatenate([Ao, [0.0]])
    u = np.sin(np.pi * x[1:-1])
    mid = N // 2 - 1
    u0 = u[mid]
    for _ in range(n):
        rhs = Bd * u
        rhs[1:] += Bo * u[:-1]
        rhs[:-1] += Bo * u[1:]
        u = thomas(lo, Ad, up, rhs)
    return -np.log(u[mid] / u0) / T
