"""Week 6, Task 0 steps 3-4, Task 3 and Task 4(a)(b): convection-diffusion, central differences against upwinding,
exponential fitting, and the numerical diffusion of the upwind scheme (lecture notes §0.4, §0.5, §7.6-7.8).

Steady problem: u c' = D c'' on [0, 1], c(0) = 0, c(1) = 1, N cells, P = Pe_dx = u dx / D. Each scheme is a
tridiagonal system for c_1..c_{N-1}, and each has an exact discrete solution c_i = (rho^i - 1)/(rho^N - 1):

    central      (1 - P/2) c_{i+1} - 2 c_i + (1 + P/2) c_{i-1} = 0     rho = (1 + P/2)/(1 - P/2)
    upwind       c_{i+1} - (2 + P) c_i + (1 + P) c_{i-1} = 0          rho = 1 + P
    exp. fitting central with D -> D (P/2) coth(P/2)                   rho = e^P (exact at the grid points)

Transient pure convection on a periodic grid (np.roll), C = u dt/dx:

    upwind        c_i <- c_i + C (c_{i-1} - c_i) = (1 - C) c_i + C c_{i-1}
    Lax-Wendroff  c_i <- c_i - (C/2)(c_{i+1} - c_{i-1}) + (C^2/2)(c_{i+1} - 2 c_i + c_{i-1})

with optional FTCS diffusion s (c_{i+1} - 2 c_i + c_{i-1}), s = D dt/dx^2.
"""
from __future__ import annotations

import numpy as np

from tridiag import Tridiagonal

SCHEMES = ('central', 'upwind', 'expfit')


# ---------------------------------------------------------------- steady convection-diffusion

def exact_steady(x, Pe: float):
    """c = (e^{Pe x} - 1)/(e^{Pe} - 1), with expm1 for accuracy."""
    return np.expm1(Pe * np.asarray(x, float)) / np.expm1(Pe)


def rho(P: float, scheme: str) -> float:
    """Root of the characteristic equation of each scheme (lecture notes §7.7)."""
    if scheme == 'central':
        return (1 + P / 2) / (1 - P / 2)
    if scheme == 'upwind':
        return 1 + P
    if scheme in ('expfit', 'exact'):
        return float(np.exp(P))
    raise ValueError(scheme)


def discrete_solution(N: int, P: float, scheme: str):
    """c_i = (rho^i - 1)/(rho^N - 1), i = 0..N. For P = 2 (central, rho infinite): c = 0 except c_N = 1."""
    if scheme == 'central' and P == 2:
        c = np.zeros(N + 1)
        c[-1] = 1.0
        return c
    r = rho(P, scheme)
    i = np.arange(N + 1)
    if scheme in ('expfit', 'exact'):
        return np.expm1(P * i) / np.expm1(P * N)
    return (r ** i - 1) / (r ** N - 1)


def effective_D(D: float, u: float, dx: float, scheme: str) -> float:
    """Diffusivity put into the central-difference system: D, D + u dx/2 (upwind = central with extra diffusion),
    or D (P/2) coth(P/2) (exponential fitting)."""
    P = u * dx / D
    if scheme == 'central':
        return D
    if scheme == 'upwind':
        return D + u * dx / 2
    if scheme == 'expfit':
        return D * (P / 2) / np.tanh(P / 2)
    raise ValueError(scheme)


def steady_system(N: int, Pe: float, scheme: str, u: float = 1.0, form: str = 'native'):
    """Diagonals (a, b, c) and right side for u c' = D c'' with c(0) = 0, c(1) = 1, D = u/Pe, unknowns c_1..c_{N-1}.

    form 'native': upwind written as u (c_i - c_{i-1})/dx; 'central': every scheme as a central difference with the
    effective D of effective_D (for upwind this is the identity of lecture notes §7.7).
    Rows multiplied by dx^2 / D_eff.
    """
    dx = 1.0 / N
    D = u / Pe
    n = N - 1
    if scheme == 'upwind' and form == 'native':
        P = u * dx / D
        a, b, c = np.full(n, 1 + P), np.full(n, -(2 + P)), np.full(n, 1.0)     # (1+P) c_{i-1} - (2+P) c_i + c_{i+1}
    else:
        De = effective_D(D, u, dx, scheme)
        Pe_ = u * dx / De
        a, b, c = np.full(n, 1 + Pe_ / 2), np.full(n, -2.0), np.full(n, 1 - Pe_ / 2)
    d = np.zeros(n)
    d[-1] = -c[-1] * 1.0                                                         # c_N = 1 moved to the right
    return a, b, c, d


def steady_solve(N: int, Pe: float, scheme: str, form: str = 'native'):
    """Solve the steady scheme with the Thomas algorithm; returns x and c (ends included)."""
    a, b, c, d = steady_system(N, Pe, scheme, form=form)
    inner = Tridiagonal(a, b, c).solve(d)
    return np.linspace(0.0, 1.0, N + 1), np.concatenate([[0.0], inner, [1.0]])


def downward_segments(c, tol: float = 1e-14) -> int:
    """Number of segments where the profile goes down: c_{i+1} < c_i - tol."""
    c = np.asarray(c, float)
    return int(np.sum(c[1:] < c[:-1] - tol))


# ---------------------------------------------------------------- transient convection (lecture notes §7.8)

def upwind_step(c, C: float):
    """c_i + C (c_{i-1} - c_i), i.e. (1 - C) c_i + C c_{i-1}. Written as an increment: in floating point 1 - C and C
    need not add up to exactly 1 (C = 0.2), and the weighted form drifts in total amount by about 1e-16 per step."""
    return c + C * (np.roll(c, 1) - c)


def lax_wendroff_step(c, C: float):
    cp, cm = np.roll(c, -1), np.roll(c, 1)
    return c - C / 2 * (cp - cm) + C * C / 2 * (cp - 2 * c + cm)


def upwind_diffusion_step(c, C: float, s: float):
    """Upwind convection + FTCS diffusion: c + C (c_{i-1} - c_i) + s (c_{i+1} - 2 c_i + c_{i-1})."""
    cp, cm = np.roll(c, -1), np.roll(c, 1)
    return c + C * (cm - c) + s * (cp - 2 * c + cm)


def moments(x, c, dx: float):
    """m0 = sum c dx, mean = sum x c / sum c, variance = sum (x - mean)^2 c / sum c."""
    m0 = np.sum(c) * dx
    mean = np.sum(x * c) / np.sum(c)
    var = np.sum((x - mean) ** 2 * c) / np.sum(c)
    return m0, mean, var


def advect(c0, steps: int, step, *args):
    """Apply `step(c, *args)` `steps` times; returns the final array."""
    c = np.array(c0, float)
    with np.errstate(over='ignore', invalid='ignore'):
        for _ in range(steps):
            c = step(c, *args)
    return c


def numerical_diffusion(u: float, dx: float, C: float) -> float:
    """D_num = (u dx/2)(1 - C) of the upwind scheme (lecture notes §7.8)."""
    return u * dx / 2 * (1 - C)


def one_step_table(C: float, start=(0.0, 0.0, 1.0, 0.0, 0.0)):
    """One upwind and one Lax-Wendroff step from `start` (indices as positions, unit spacing, no wrap needed).
    Returns (upwind row, its mean shift and variance increase, LW row, its mean shift and variance increase)."""
    c0 = np.array(start, float)
    pos = np.arange(len(c0), dtype=float)
    _, m0, v0 = moments(pos, c0, 1.0)
    out = []
    for row in (upwind_step(c0, C), lax_wendroff_step(c0, C)):
        _, m, v = moments(pos, row, 1.0)
        out += [row, m - m0, v - v0]
    return out
