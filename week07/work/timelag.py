"""Week 7, Task 0 step 2 and Task 2: material interfaces and the time lag (lecture notes §0.2, §8.3–8.4).

Two layers on [0, 1]: D1 = 1 on [0, 0.5), D2 = 0.01 on (0.5, 1], one D per cell chosen by the cell centre
(x_j >= 0.5 belongs to D2). Steady state with c(0) = 1, c(1) = 0: the exact solution is a broken line with flux
1/(l1/D1 + l2/D2) = 1/50.5.

Time lag (Daynes 1920; Frisch 1957): from c = 0 with c(0) = 1, c(1) = 0, the outflow Q(t) -> F (t - t_L), and
    t_L = (1/F) int_0^L c_ss (1 - c_ss) dx.
The finite-volume matrix is symmetric, so the same holds for the grid: the numerical time lag equals
sum_j h_j c_j (1 - c_j) / F_h with the discrete steady state. With CN (and backward-Euler start-up steps) and the
outflow integrated as dt [theta F^{n+1} + (1 - theta) F^n], the sum of the steps telescopes to the semi-discrete
value whatever the time step, so only the not yet decayed transient at T and round-off remain.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np

from fvm import FVProblem, T_arithmetic, T_harmonic, centres, dirichlet_T, integrate, uniform_faces, widths

D1, D2 = 1.0, 0.01
L1 = L2 = 0.5


# ------------------------------------------------------------------------------------------------ hand values
def two_cell_T(Da=D1, Db=D2, h=1.0):
    """Harmonic and arithmetic transmissibility between two cells of width h."""
    return 1.0 / (h / (2 * Da) + h / (2 * Db)), 0.5 * (Da + Db) / h


def series_flux(l=(L1, L2), Ds=(D1, D2), dc=1.0):
    """Steady flux through layers in series: dc / sum(l_i / D_i) (lecture notes §0.2)."""
    return dc / sum(li / Di for li, Di in zip(l, Ds))


def time_lag_single(L=1.0, D=1.0):
    return L**2 / (6 * D)


def time_lag_bilayer(l1=L1, l2=L2, d1=D1, d2=D2):
    """The two-layer time lag of lecture notes §8.4; works with floats or Fractions."""
    num = l1**2 / d1 * (l1 / (6 * d1) + l2 / (2 * d2)) + l2**2 / d2 * (l2 / (6 * d2) + l1 / (2 * d1))
    return num / (l1 / d1 + l2 / d2)


def time_lag_bilayer_exact():
    """The same formula in exact rational arithmetic (D2 = 1/100)."""
    h = Fraction(1, 2)
    return time_lag_bilayer(h, h, Fraction(1), Fraction(1, 100))


def steady_errors_exact(N, mean="harmonic"):
    """Task 2(a) in rational arithmetic: the relative error of the flux and the largest error at the cell centres.
    The resistances of the faces in series give the flux F_h of the grid; in the second layer the error is
    |F_h - F| (1 - x) / D2, largest in its first cell. N even: the interface lies on a face; N odd: in the middle of
    a cell, which takes D2."""
    h, Da, Db, half = Fraction(1, N), Fraction(1), Fraction(1, 100), Fraction(1, 2)
    n1 = N // 2                                                              # cells of the first layer
    face = h / ((Da + Db) / 2) if mean == "arithmetic" else h / (2 * Da) + h / (2 * Db)
    Fh = 1 / ((n1 * h - h / 2) / Da + face + ((N - n1) * h - h / 2) / Db)
    F = 1 / (half / Da + half / Db)
    return (Fh - F) / F, abs(Fh - F) * (1 - (n1 + half) * h) / Db


def discrete_time_lag(c, h, F):
    """sum_j h_j c_j (1 - c_j) / F: the time lag of the grid, from its steady state."""
    return float(np.dot(h, c * (1 - c)) / F)


# ------------------------------------------------------------------------------------------------ the problems
def cell_D(faces, layered=True):
    """One D per cell by its centre; x_j >= 0.5 is D2. The centre of the middle cell of an odd N is 0.5 only up to
    round-off ((10/21 + 11/21)/2 = 0.49999999999999994), hence the 1e-12 allowance."""
    xc = centres(faces)
    if not layered:
        return np.full(len(xc), D1)
    return np.where(xc >= 0.5 - 1e-12, D2, D1)


def problem(N, layered=True, mean="harmonic"):
    """c(0) = 1, c(1) = 0 on the boundary faces; interior faces by the harmonic (or arithmetic) rule."""
    faces = uniform_faces(N)
    h = widths(faces)
    Dc = cell_D(faces, layered)
    T = (T_harmonic if mean == "harmonic" else T_arithmetic)(h, Dc)
    T[0], T[-1] = dirichlet_T(Dc[0], h[0]), dirichlet_T(Dc[-1], h[-1])
    return FVProblem(h, T, cL=1.0, cR=0.0), faces


def exact_bilayer(x):
    """The broken line: c = 1 - F x / D1 on [0, 0.5], c = F (1 - x) / D2 on [0.5, 1]."""
    x = np.asarray(x, float)
    F = series_flux()
    return np.where(x <= 0.5, 1 - F * x / D1, F * (1 - x) / D2)


def steady(N, layered=True, mean="harmonic"):
    """Cell centres, steady values and the outflow face flux."""
    prob, faces = problem(N, layered, mean)
    c = prob.steady()
    F = prob.face_fluxes(c)
    return centres(faces), c, F, prob


def time_lag_run(N, layered, T_end, dt, keep_curve=False):
    """CN with a Rannacher start from c = 0. Returns t_L = T - Q(T)/F_h, the discrete prediction, F_h and (t, Q)."""
    prob, faces = problem(N, layered)
    css = prob.steady()
    Fh = prob.face_fluxes(css)[-1]
    run = integrate(prob, np.zeros(N), T_end, round(T_end / dt), theta=0.5, rannacher=True)
    tL = T_end - run.outflow[-1] / Fh
    pred = discrete_time_lag(css, prob.h, Fh)
    curve = (run.t, run.outflow) if keep_curve else None
    return tL, pred, Fh, curve
