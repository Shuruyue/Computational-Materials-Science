"""Week 6, Task 0 step 2 and Task 2: ghost points for Neumann and Robin boundaries, the slab series solution, the
square bar by ADI, and the quenching of a 50 mm steel bar (lecture notes §0.2, §0.3, §7.4, §7.5).

Dimensionless form: theta = (T - T_inf)/(T0 - T_inf), x measured from the centre in units of the half thickness L,
Fo = alpha t / L^2, Bi = h L / k. The slab occupies x in [0, 1] with symmetry at x = 0 and the Robin condition
d theta/dx = -Bi theta at x = 1. Grid x_i = i dx, i = 0..M; the boundary points are unknowns.

Ghost points (lecture notes §0.3): theta_{-1} = theta_1 at the centre; theta_{M+1} = theta_{M-1} - 2 Bi dx theta_M at
the surface. Eliminated, they leave the rows

    row 0:  (2 theta_1 - 2 theta_0) / dx^2,      row M:  (2 theta_{M-1} - (2 + 2 Bi dx) theta_M) / dx^2.

One-sided alternative (first order): theta_M = theta_{M-1} / (1 + Bi dx), with theta_M eliminated from row M-1.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from tridiag import Tridiagonal

# steel and quenchants (lecture notes §7.5)
K_STEEL = 30.0          # W/(m K)
RHO = 7800.0            # kg/m^3
CP = 600.0              # J/(kg K)
HALF = 0.025            # m, half width of the 50 mm bar
T_START = 850.0         # °C
T_TARGET = 550.0        # °C at the centre
MEDIA = {'water': (5000.0, 30.0), 'oil': (1000.0, 60.0), 'air': (50.0, 30.0)}   # h W/(m^2 K), T_inf °C
ALPHA = K_STEEL / (RHO * CP)
TIME_SCALE = HALF ** 2 / ALPHA                                                  # L^2/alpha in s


# ---------------------------------------------------------------- the slab series (lecture notes §7.4)

def slab_roots(Bi: float, n: int) -> np.ndarray:
    """First n roots of lambda tan lambda = Bi; the k-th lies in (k pi, k pi + pi/2).
    Solved as lambda sin lambda - Bi cos lambda = 0 (no poles) with brentq."""
    f = lambda lam: lam * np.sin(lam) - Bi * np.cos(lam)
    return np.array([brentq(f, k * np.pi, k * np.pi + np.pi / 2, xtol=1e-15, rtol=1e-15) for k in range(n)])


def slab_coeffs(lam) -> np.ndarray:
    """C_n = 4 sin(lambda_n) / (2 lambda_n + sin(2 lambda_n))."""
    lam = np.asarray(lam, float)
    return 4 * np.sin(lam) / (2 * lam + np.sin(2 * lam))


def slab_series(x, Fo, Bi: float, terms: int = 200, lam=None):
    """theta(x, Fo) = sum C_n exp(-lambda_n^2 Fo) cos(lambda_n x), x in units of the half thickness."""
    lam = slab_roots(Bi, terms) if lam is None else lam
    C = slab_coeffs(lam)
    x = np.asarray(x, float)
    Fo = np.asarray(Fo, float)
    if Fo.ndim:                                   # several times at one position
        assert x.ndim == 0, 'give either several x or several Fo'
        return (C * np.exp(-np.multiply.outer(Fo, lam ** 2)) * np.cos(lam * x)).sum(-1)
    return np.tensordot(C * np.exp(-lam ** 2 * Fo), np.cos(np.multiply.outer(lam, x)), axes=1)


# ---------------------------------------------------------------- ghost points (lecture notes §0.3, §7.4)

def robin_ghost(theta_Mm1: float, theta_M: float, Bi: float, dx: float) -> float:
    """theta_{M+1} = theta_{M-1} - 2 Bi dx theta_M."""
    return theta_Mm1 - 2 * Bi * dx * theta_M


def robin_row(theta_Mm1: float, theta_M: float, Bi: float, dx: float) -> float:
    """dx^2 times the second difference at the surface point after the ghost is eliminated."""
    return 2 * theta_Mm1 - (2 + 2 * Bi * dx) * theta_M


def one_sided_surface(theta_Mm1: float, Bi: float, dx: float) -> float:
    """theta_M = theta_{M-1} / (1 + Bi dx) from (theta_M - theta_{M-1})/dx = -Bi theta_M."""
    return theta_Mm1 / (1 + Bi * dx)


def slab_operator(M: int, Bi: float, dx: float, surface: str = 'ghost'):
    """dx^2 times the 1D operator as three diagonals (sub, main, super) for the unknowns.

    'ghost': unknowns 0..M (Neumann ghost at 0, Robin ghost at M).
    'one-sided': unknowns 0..M-1; theta_M = theta_{M-1}/(1 + Bi dx) is folded into row M-1.
    """
    n = M + 1 if surface == 'ghost' else M
    sub = np.ones(n)
    main = -2.0 * np.ones(n)
    sup = np.ones(n)
    sup[0] = 2.0                                   # centre: theta_{-1} = theta_1
    if surface == 'ghost':
        sub[-1] = 2.0
        main[-1] = -(2 + 2 * Bi * dx)
    elif surface == 'one-sided':
        main[-1] = -2 + 1 / (1 + Bi * dx)
    else:
        raise ValueError(surface)
    sub[0] = 0.0
    sup[-1] = 0.0
    return sub, main, sup


def apply_operator(op, U, axis: int = 0):
    """op applied along `axis` of U (op from slab_operator)."""
    sub, main, sup = op
    V = np.moveaxis(np.asarray(U, float), axis, 0)
    out = (main * V.T).T.copy()
    out[1:] += (sub[1:] * V[:-1].T).T
    out[:-1] += (sup[:-1] * V[1:].T).T
    return np.moveaxis(out, 0, axis)


def slab_cn(M: int, Bi: float, Fo: float, steps: int, surface: str = 'ghost', rannacher: bool = True):
    """CN (+ Rannacher: the first step as two backward-Euler half steps) for the slab, theta = 1 at Fo = 0.
    Returns x (0..1) and theta at Fo on every grid point (for 'one-sided' theta_M is recovered from the relation)."""
    dx = 1.0 / M
    dt = Fo / steps
    r = dt / dx ** 2
    op = slab_operator(M, Bi, dx, surface)
    sub, main, sup = op
    n = len(main)
    cn = Tridiagonal(-r / 2 * sub, 1 - r / 2 * main, -r / 2 * sup)
    be_half = Tridiagonal(-r / 2 * sub, 1 - r / 2 * main, -r / 2 * sup)   # backward Euler with dt/2: same matrix
    th = np.ones(n)
    for k in range(steps):
        if rannacher and k == 0:
            th = be_half.solve(th)
            th = be_half.solve(th)
        else:
            th = cn.solve(th + r / 2 * apply_operator(op, th))
    x = np.linspace(0.0, 1.0, M + 1)
    if surface == 'one-sided':
        th = np.concatenate([th, [one_sided_surface(th[-1], Bi, dx)]])
    return x, th


# ---------------------------------------------------------------- square bar by ADI (lecture notes §7.4)

def square_adi(M: int, Bi: float, Fo: float, steps: int):
    """Quarter of the square bar, x, y in [0, 1]: symmetry at 0, Robin at 1 in both directions, theta = 1 at Fo = 0.
    Peaceman-Rachford ADI with the ghost-point rows in each 1D operator (no source, no U* boundary values: the
    boundary points are unknowns). Returns x and theta[i, j]."""
    dx = 1.0 / M
    dt = Fo / steps
    r = dt / dx ** 2
    op = slab_operator(M, Bi, dx, 'ghost')
    sub, main, sup = op
    solver = Tridiagonal(-r / 2 * sub, 1 - r / 2 * main, -r / 2 * sup)
    U = np.ones((M + 1, M + 1))
    for _ in range(steps):
        Us = solver.solve(U + r / 2 * apply_operator(op, U, axis=1))          # x-implicit, systems along axis 0
        U = solver.solve((Us + r / 2 * apply_operator(op, Us, axis=0)).T).T  # y-implicit, systems along axis 1
    return np.linspace(0.0, 1.0, M + 1), U


def product_solution(x, y, Fo, Bi: float, terms: int = 200):
    """theta(x, y) = theta_1(x) theta_1(y) (lecture notes §0.2)."""
    lam = slab_roots(Bi, terms)
    return np.multiply.outer(slab_series(x, Fo, Bi, lam=lam), slab_series(y, Fo, Bi, lam=lam))


# ---------------------------------------------------------------- quenching (lecture notes §7.5)

def biot(h: float) -> float:
    return h * HALF / K_STEEL


def theta_target(T_inf: float) -> float:
    return (T_TARGET - T_inf) / (T_START - T_inf)


def time_to_target(h: float, T_inf: float, shape: str = 'square', terms: int = 200) -> float:
    """Fo at which the centre reaches T_TARGET: theta_1(0, Fo) = theta_c (slab) or theta_1(0, Fo)^2 = theta_c."""
    Bi = biot(h)
    lam = slab_roots(Bi, terms)
    tc = theta_target(T_inf)
    power = {'slab': 1, 'square': 2}[shape]
    f = lambda Fo: float(slab_series(0.0, Fo, Bi, lam=lam)) ** power - tc
    return brentq(f, 1e-6, 1e3, xtol=1e-14, rtol=1e-14)


def lumped_Fo(h: float, T_inf: float) -> float:
    """Lumped capacity of the square bar (two directions): theta = exp(-2 Bi Fo)."""
    return -np.log(theta_target(T_inf)) / (2 * biot(h))


def to_celsius(theta, T_inf: float):
    return T_inf + (T_START - T_inf) * np.asarray(theta, float)
