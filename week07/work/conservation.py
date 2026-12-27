"""Week 7, Task 1: the conservative finite-volume method against the non-conservative difference scheme
(lecture notes §8.1–8.2).

D(x) = 10^{2x} = e^{beta x}, beta = 2 ln 10, on [0, 1].

FV:   N equal cells, face values D(x_{j+1/2}); Dirichlet faces half a cell from the centres; zero flux T = 0.
FD-N: nodes x_i = i/N, dc_i/dt = D_i (c_{i+1} - 2c_i + c_{i-1})/h^2 + D'_i (c_{i+1} - c_{i-1})/(2h), zero flux by
      ghost points c_{-1} = c_1, c_{N+1} = c_{N-1}; totals with trapezoid weights (h/2 at the two ends).

The FD-N matrix M (dc/dt = M c) has column sums that are not zero, so sum_i w_i c_i drifts; what the theta method
keeps exactly is sum_i l_i c_i with l the left null vector (l^T M = 0), which therefore predicts the final uniform
value c_inf = sum l_i c_i^0 / sum l_i independently of the time step.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import null_space

from fvm import FVProblem, T_face_function, Tridiagonal, centres, dirichlet_T, integrate, uniform_faces, widths

BETA = 2 * np.log(10.0)
F_EXACT = BETA / (1 - np.exp(-BETA))          # the steady flux with c(0) = 1, c(1) = 0


def D(x):
    return np.exp(BETA * np.asarray(x, float))


def dD(x):
    return BETA * D(x)


def exact_steady(x):
    """c = (e^{-beta x} - e^{-beta}) / (1 - e^{-beta}): D c' = -F is constant."""
    x = np.asarray(x, float)
    return (np.exp(-BETA * x) - np.exp(-BETA)) / (1 - np.exp(-BETA))


# ------------------------------------------------------------------------------------------------ FV
def fv_problem(N, dirichlet=True):
    faces = uniform_faces(N)
    h = widths(faces)
    T = T_face_function(faces, D)
    if dirichlet:
        T[0], T[-1] = dirichlet_T(D(0.0), h[0]), dirichlet_T(D(1.0), h[-1])
    return FVProblem(h, T, cL=1.0 if dirichlet else 0.0, cR=0.0), faces


def fv_steady(N):
    """Cell centres, cell values and the N + 1 face fluxes (both boundary faces included)."""
    prob, faces = fv_problem(N)
    c = prob.steady()
    return centres(faces), c, prob.face_fluxes(c), faces


def fv_initial(N):
    """Exact cell averages of 1 + cos(pi x): 1 + [sin(pi x_{j+1/2}) - sin(pi x_{j-1/2})] / (pi h)."""
    faces = uniform_faces(N)
    return 1 + np.diff(np.sin(np.pi * faces)) / (np.pi * widths(faces))


def fv_transient(N, dt=1e-3, T_end=1.0):
    """Zero flux at both ends, CN from the exact cell averages. Returns (total at 0, total at T_end, final c)."""
    prob, faces = fv_problem(N, dirichlet=False)
    c0 = fv_initial(N)
    run = integrate(prob, c0, T_end, round(T_end / dt), theta=0.5)
    return prob.total(c0), prob.total(run.c), run.c


# ------------------------------------------------------------------------------------------------ FD-N
def fdn_nodes(N):
    return np.arange(N + 1) / N


def fdn_bands(N):
    """Sub-, main and super-diagonal of M on all N + 1 nodes with the ghost-point zero-flux ends."""
    h = 1.0 / N
    x = fdn_nodes(N)
    Di, dDi = D(x), dD(x)
    lo = Di / h**2 - dDi / (2 * h)              # coefficient of c_{i-1}
    up = Di / h**2 + dDi / (2 * h)              # coefficient of c_{i+1}
    main = -2 * Di / h**2
    lo, up = lo.copy(), up.copy()
    up[0] = 2 * Di[0] / h**2                    # c_{-1} = c_1: the c_{i-1} term moves onto c_1 (the D' terms cancel)
    lo[0] = 0.0
    lo[-1] = 2 * Di[-1] / h**2                  # c_{N+1} = c_{N-1}
    up[-1] = 0.0
    return lo, main, up


def fdn_matrix(N):
    lo, main, up = fdn_bands(N)
    return np.diag(main) + np.diag(lo[1:], -1) + np.diag(up[:-1], 1)


def trapezoid_weights(N):
    w = np.full(N + 1, 1.0 / N)
    w[0] = w[-1] = 0.5 / N
    return w


def fdn_steady(N):
    """c(0) = 1, c(1) = 0 on the nodes; returns nodes, values and the face fluxes -D(x_{i+1/2})(c_{i+1} - c_i)/h."""
    lo, main, up = fdn_bands(N)
    n = N - 1                                   # interior unknowns 1..N-1
    a = np.concatenate([[0.0], lo[2:N]])
    b = main[1:N]
    c = np.concatenate([up[1:N - 1], [0.0]])
    rhs = np.zeros(n)
    rhs[0] -= lo[1] * 1.0                       # c_0 = 1
    cin = Tridiagonal(a, b, c).solve(rhs)
    x = fdn_nodes(N)
    cc = np.concatenate([[1.0], cin, [0.0]])
    h = 1.0 / N
    F = -D(0.5 * (x[:-1] + x[1:])) * np.diff(cc) / h
    return x, cc, F


def fdn_initial(N):
    return 1 + np.cos(np.pi * fdn_nodes(N))


def fdn_transient(N, dt=1e-3, T_end=1.0):
    """CN with zero-flux ghost points from the nodal values. Returns (total at 0, total at T_end, final c)."""
    nsteps = round(T_end / dt)
    assert abs(nsteps * dt - T_end) < 1e-9 * T_end
    lo, main, up = fdn_bands(N)
    A = Tridiagonal(-0.5 * dt * lo, 1 - 0.5 * dt * main, -0.5 * dt * up)
    c = fdn_initial(N)
    w = trapezoid_weights(N)
    total0 = float(w @ c)
    for _ in range(nsteps):
        rhs = c + 0.5 * dt * (main * c)
        rhs[1:] += 0.5 * dt * lo[1:] * c[:-1]
        rhs[:-1] += 0.5 * dt * up[:-1] * c[1:]
        c = A.solve(rhs)
    return total0, float(w @ c), c


def left_null_vector(N):
    """l with l^T M = 0 (scipy.linalg.null_space of M^T), scaled to sum 1."""
    l = null_space(fdn_matrix(N).T)[:, 0]
    return l / l.sum()


def predicted_final_value(N):
    """c_inf = sum l_i c_i^0 / sum l_i: what the FD-N solution settles to."""
    l = left_null_vector(N)
    return float(l @ fdn_initial(N))


def column_sums(N):
    """Column sums of M (what each node leaks per unit time and unit value); 0 for a conservative scheme."""
    return trapezoid_weights(N) @ fdn_matrix(N)
