"""Week 6, Task 0 steps 1 and 5, Task 1: the five-point Laplacian, Peaceman-Rachford ADI with Dirichlet boundaries,
manufactured solutions, and 2D FTCS (lecture notes §0.1, §7.1-7.3).

Grid on [0, 1]^2 with N x N cells, h = 1/N, x_i = i h, y_j = j h; arrays are indexed U[i, j]. With r = D dt/h^2 and
delta^2 the second difference along one direction, one ADI step is (lecture notes §7.2)

    (I - r/2 dx^2) U* = (I + r/2 dy^2) U^n + dt/2 f^{n+1/2}        x-implicit: one system per line j
    (I - r/2 dy^2) U^{n+1} = (I + r/2 dx^2) U* + dt/2 f^{n+1/2}    y-implicit: one system per line i

Each half step solves all its lines at once with the vectorized Thomas algorithm of tridiag.py. On the Dirichlet
boundaries x = 0, 1 the intermediate U* is (lecture notes §7.2)

    U*|_bdry = 1/2 (I + r/2 dy^2) g^n + 1/2 (I - r/2 dy^2) g^{n+1},   dy^2 along the boundary line,

or, for comparison, simply g(t + dt/2). The corners are taken from g directly.
"""
from __future__ import annotations

import numpy as np

from tridiag import Tridiagonal


# ---------------------------------------------------------------- five-point Laplacian (lecture notes §0.1)

def laplacian5(c, x: float, y: float, h: float) -> float:
    """(c(x+h, y) + c(x-h, y) + c(x, y+h) + c(x, y-h) - 4 c(x, y)) / h^2 for a function c(x, y)."""
    return (c(x + h, y) + c(x - h, y) + c(x, y + h) + c(x, y - h) - 4 * c(x, y)) / h ** 2


# ---------------------------------------------------------------- manufactured solutions (lecture notes §7.3)

def c_A(x, y, t):
    """Manufactured solution A: (1 + x^2 + 2 y^2) e^-t (quadratic in space: the 5-point Laplacian is exact)."""
    return (1 + x * x + 2 * y * y) * np.exp(-t)


def f_A(x, y, t, D: float = 1.0):
    """f = dc/dt - D lap c = -(1 + x^2 + 2 y^2) e^-t - 6 D e^-t."""
    return -(1 + x * x + 2 * y * y) * np.exp(-t) - 6 * D * np.exp(-t)


def c_B(x, y, t):
    """Manufactured solution B: e^-t (x^2 + y^2) + cos t sin(pi x) sin(pi y)."""
    return np.exp(-t) * (x * x + y * y) + np.cos(t) * np.sin(np.pi * x) * np.sin(np.pi * y)


def f_B(x, y, t, D: float = 1.0):
    """f = dc/dt - D lap c = -e^-t (x^2 + y^2) - sin t sin sin - D [4 e^-t - 2 pi^2 cos t sin sin]."""
    ss = np.sin(np.pi * x) * np.sin(np.pi * y)
    return -np.exp(-t) * (x * x + y * y) - np.sin(t) * ss - D * (4 * np.exp(-t) - 2 * np.pi ** 2 * np.cos(t) * ss)


MANUFACTURED = {'A': (c_A, f_A), 'B': (c_B, f_B)}


# ---------------------------------------------------------------- amplification factor (lecture notes §7.2)

def g_adi(r, thx, thy):
    """g = [(1 - 2 r sx)/(1 + 2 r sx)] [(1 - 2 r sy)/(1 + 2 r sy)], s = sin^2(theta/2): two 1D CN factors."""
    sx = np.sin(np.asarray(thx, float) / 2) ** 2
    sy = np.sin(np.asarray(thy, float) / 2) ** 2
    return (1 - 2 * r * sx) / (1 + 2 * r * sx) * (1 - 2 * r * sy) / (1 + 2 * r * sy)


def g_exact(r, thx, thy):
    """Exact decay of the mode over one step: exp(-r (theta_x^2 + theta_y^2))."""
    return np.exp(-r * (np.asarray(thx, float) ** 2 + np.asarray(thy, float) ** 2))


def ustar_boundary(g_n, g_n1, r: float):
    """Corrected U* along a boundary line, from the boundary values g^n and g^{n+1} at its points (ends included).

    Returns the interior points: 1/2 (g^n + r/2 d^2 g^n) + 1/2 (g^{n+1} - r/2 d^2 g^{n+1}).
    """
    g_n, g_n1 = np.asarray(g_n, float), np.asarray(g_n1, float)
    d2n = g_n[2:] - 2 * g_n[1:-1] + g_n[:-2]
    d2n1 = g_n1[2:] - 2 * g_n1[1:-1] + g_n1[:-2]
    return 0.5 * (g_n[1:-1] + r / 2 * d2n) + 0.5 * (g_n1[1:-1] - r / 2 * d2n1)


def time_steps(dt: float, T: float) -> int:
    """N = T/dt must be an integer: N = round(T/dt), asserting |N dt - T| < 1e-9 T."""
    N = round(T / dt)
    assert abs(N * dt - T) < 1e-9 * T, f'T/dt = {T / dt!r} is not an integer'
    return N


# ---------------------------------------------------------------- ADI with Dirichlet boundaries

def adi_step(U, t: float, dt: float, h: float, exact, source, D: float = 1.0, ustar: str = 'corrected',
             solver=None):
    """One Peaceman-Rachford step of c_t = D lap c + f with Dirichlet values exact(x, y, t) on the boundary.

    U: (N+1) x (N+1) array at time t (boundary included). ustar: 'corrected' (lecture notes §7.2) or 'midpoint'
    (U* on x = 0, 1 set to g(t + dt/2)). The source is evaluated at t + dt/2 in both half steps.
    Returns U at t + dt.
    """
    n1 = U.shape[0]
    N = n1 - 1
    r = D * dt / h ** 2
    x = np.linspace(0.0, 1.0, n1)
    X, Y = np.meshgrid(x, x, indexing='ij')
    if solver is None:
        solver = Tridiagonal(np.full(N - 1, -r / 2), np.full(N - 1, 1 + r), np.full(N - 1, -r / 2))
    fh = dt / 2 * source(X, Y, t + dt / 2)
    G1 = exact(X, Y, t + dt)

    # U* on all grid points that are used: the interior (solved) and the lines x = 0, 1 (given)
    Us = np.empty_like(U)
    if ustar == 'corrected':
        Us[0, 1:-1] = ustar_boundary(U[0, :], G1[0, :], r)
        Us[-1, 1:-1] = ustar_boundary(U[-1, :], G1[-1, :], r)
    elif ustar == 'midpoint':
        Us[0, 1:-1] = exact(0.0, x[1:-1], t + dt / 2)
        Us[-1, 1:-1] = exact(1.0, x[1:-1], t + dt / 2)
    else:
        raise ValueError(ustar)
    Us[:, 0], Us[:, -1] = G1[:, 0], G1[:, -1]          # corners and the lines y = 0, 1: from g (not used below)

    # first half step: x-implicit, one system per interior line j (unknowns i = 1..N-1 down axis 0)
    rhs = U[1:-1, 1:-1] + r / 2 * (U[1:-1, 2:] - 2 * U[1:-1, 1:-1] + U[1:-1, :-2]) + fh[1:-1, 1:-1]
    rhs[0, :] += r / 2 * Us[0, 1:-1]
    rhs[-1, :] += r / 2 * Us[-1, 1:-1]
    Us[1:-1, 1:-1] = solver.solve(rhs)

    # second half step: y-implicit, one system per interior line i (unknowns j = 1..N-1)
    rhs = Us[1:-1, 1:-1] + r / 2 * (Us[2:, 1:-1] - 2 * Us[1:-1, 1:-1] + Us[:-2, 1:-1]) + fh[1:-1, 1:-1]
    rhs[:, 0] += r / 2 * G1[1:-1, 0]
    rhs[:, -1] += r / 2 * G1[1:-1, -1]
    new = G1.copy()
    new[1:-1, 1:-1] = solver.solve(rhs.T).T
    return new


def adi_dirichlet(N: int, steps: int, T: float = 1.0, case: str = 'A', D: float = 1.0, ustar: str = 'corrected'):
    """ADI for a manufactured solution ('A' or 'B') on N x N cells with `steps` steps up to T.
    Returns x and the maximum error over all grid points at T, and the final array."""
    exact, src = MANUFACTURED[case]
    h = 1.0 / N
    dt = T / steps
    x = np.linspace(0.0, 1.0, N + 1)
    X, Y = np.meshgrid(x, x, indexing='ij')
    U = exact(X, Y, 0.0)
    r = D * dt / h ** 2
    solver = Tridiagonal(np.full(N - 1, -r / 2), np.full(N - 1, 1 + r), np.full(N - 1, -r / 2))
    source = lambda X_, Y_, t_: src(X_, Y_, t_, D)
    for n in range(steps):
        U = adi_step(U, n * dt, dt, h, exact, source, D, ustar, solver)
    return np.abs(U - exact(X, Y, T)).max(), U


# ---------------------------------------------------------------- 2D FTCS (lecture notes §7.1)

def ftcs2d(N: int, r_target: float, T: float = 1.0, case: str = 'B', D: float = 1.0):
    """Explicit 2D FTCS with the source at t_n: steps = round(T/(r h^2)), dt = T/steps.
    Returns (steps, actual r, max error at T)."""
    exact, src = MANUFACTURED[case]
    h = 1.0 / N
    steps = round(T / (r_target * h * h / D))
    dt = T / steps
    r = D * dt / h ** 2
    x = np.linspace(0.0, 1.0, N + 1)
    X, Y = np.meshgrid(x, x, indexing='ij')
    U = exact(X, Y, 0.0)
    with np.errstate(over='ignore', invalid='ignore'):
        for n in range(steps):
            t = n * dt
            new = exact(X, Y, t + dt)
            new[1:-1, 1:-1] = (U[1:-1, 1:-1] + r * (U[2:, 1:-1] + U[:-2, 1:-1] + U[1:-1, 2:] + U[1:-1, :-2]
                                                    - 4 * U[1:-1, 1:-1]) + dt * src(X, Y, t, D)[1:-1, 1:-1])
            U = new
        err = np.abs(U - exact(X, Y, T)).max()
    return steps, r, err
