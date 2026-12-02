"""Week 6, Task 4(c)(d): the solute boundary layer ahead of a planar solidification front (lecture notes §7.9).

In the frame of the interface (x into the liquid) the liquid flows toward the interface at speed V:

    c_t = D c_xx + V c_x,   -D c_x(0) = V (1 - k) c(0) (Robin),   c(L) = C0,   c(x, 0) = C0.

Central differences, CN with the first step as two backward-Euler half steps (Rannacher). The interface uses the
ghost point c_{-1} = c_1 + 2 dx V (1 - k) c_0 / D; eliminated, the interface row becomes

    dc_0/dt = (2D/dx^2)(c_1 - c_0) + (2 V (1 - k)/dx) c_0 - (V^2 (1 - k)/D) c_0.

Lengths in m, times in s, concentrations in wt% Cu.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.special import erf, erfc

from tridiag import Tridiagonal

K_PART = 0.17          # partition coefficient
D_LIQ = 3e-9           # m^2/s
V_FRONT = 10e-6        # m/s
C_ALLOY = 2.0          # wt% Cu
LENGTH = 20e-3         # m


def operator(M: int, dx: float, D: float = D_LIQ, V: float = V_FRONT, k: float = K_PART):
    """The semi-discrete operator A (dc/dt = A c + b) on the unknowns c_0..c_{M-1} as three diagonals;
    c_M = C0 is the Dirichlet end. Returns (sub, main, sup, coefficient of c_M in the last row)."""
    n = M
    sub = np.full(n, D / dx ** 2 - V / (2 * dx))
    main = np.full(n, -2 * D / dx ** 2)
    sup = np.full(n, D / dx ** 2 + V / (2 * dx))
    main[0] = -2 * D / dx ** 2 + 2 * V * (1 - k) / dx - V ** 2 * (1 - k) / D
    sup[0] = 2 * D / dx ** 2
    sub[0] = 0.0
    right = sup[-1]
    sup[-1] = 0.0
    return sub, main, sup, right


def apply(op, c):
    sub, main, sup, _ = op
    y = main * c
    y[1:] += sub[1:] * c[:-1]
    y[:-1] += sup[:-1] * c[1:]
    return y


def solidify(dx: float, dt: float, t_end: float = 2000.0, D: float = D_LIQ, V: float = V_FRONT,
             k: float = K_PART, C0: float = C_ALLOY, L: float = LENGTH, snapshots=()):
    """CN + Rannacher run. Returns t (after every step), the liquid at the interface c(0, t) after every step,
    x, the final profile and a dict of profiles at the snapshot times."""
    M = round(L / dx)
    N = round(t_end / dt)
    assert abs(N * dt - t_end) < 1e-9 * t_end
    op = operator(M, dx, D, V, k)
    sub, main, sup, right = op
    cn = Tridiagonal(-dt / 2 * sub, 1 - dt / 2 * main, -dt / 2 * sup)
    half = cn                                         # backward Euler with dt/2 has the same matrix
    snap_at = {round(ts / dt): ts for ts in snapshots}
    c = np.full(M, C0)
    bvec = np.zeros(M)
    bvec[-1] = right * C0
    t = np.arange(1, N + 1) * dt
    c_int = np.empty(N)
    snaps = {}
    for n in range(1, N + 1):
        if n == 1:
            c = half.solve(c + dt / 2 * bvec)
            c = half.solve(c + dt / 2 * bvec)
        else:
            c = cn.solve(c + dt / 2 * apply(op, c) + dt * bvec)
        c_int[n - 1] = c[0]
        if n in snap_at:
            snaps[snap_at[n]] = np.append(c, C0)
    x = np.linspace(0.0, L, M + 1)
    return t, c_int, x, np.append(c, C0), snaps


def str_exact(xs, D: float = D_LIQ, V: float = V_FRONT, k: float = K_PART):
    """Smith-Tiller-Rutter (1955): C_s/C0 after a solidified length xs = V t."""
    a = np.sqrt(V * np.asarray(xs, float) / D)
    return 0.5 * (1 + erf(a / 2) + (2 * k - 1) * np.exp(-k * (1 - k) * a * a) * erfc((2 * k - 1) * a / 2))


def tiller_transient(xs, D: float = D_LIQ, V: float = V_FRONT, k: float = K_PART):
    """Tiller's approximation C_s/C0 = 1 - (1 - k) exp(-k V xs / D)."""
    return 1 - (1 - k) * np.exp(-k * V * np.asarray(xs, float) / D)


def tiller_steady(x, C0: float = C_ALLOY, D: float = D_LIQ, V: float = V_FRONT, k: float = K_PART):
    """Steady state c = C0 [1 + ((1 - k)/k) exp(-V x/D)], c(0) = C0/k."""
    return C0 * (1 + (1 - k) / k * np.exp(-V * np.asarray(x, float) / D))


def transient_length(level: float = 0.95, exact: bool = True, D: float = D_LIQ, V: float = V_FRONT,
                     k: float = K_PART) -> float:
    """Solidified length where C_s/C0 = level: brentq on the exact solution, or Tiller's closed form."""
    if not exact:
        return D / (k * V) * np.log((1 - k) / (1 - level))
    return brentq(lambda xs: float(str_exact(xs, D, V, k)) - level, 1e-9, 0.1, xtol=1e-15, rtol=1e-14)
