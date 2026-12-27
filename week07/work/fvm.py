"""Week 7: the cell-centred finite-volume method in one dimension (lecture notes §8.1–8.5).

The unknowns are cell averages c_j on cells [x_{j-1/2}, x_{j+1/2}] of width h_j, centred at x_j. Each cell obeys
    h_j dc_j/dt = F_{j-1/2} - F_{j+1/2},   F_{j+1/2} = T_{j+1/2} (c_j - c_{j+1}),
and the only approximation is the face flux. A grid is described by its N + 1 face positions; the N + 1 face
transmissibilities T include the two boundary faces: a Dirichlet face has T = D / (h/2) (half a cell from the
centre to the face) and a boundary value, a zero-flux face has T = 0. Time stepping is the theta method, each
step one tridiagonal solve; the first step can be replaced by two backward-Euler half steps (Rannacher start-up).

The Thomas algorithm and every time loop are written here; no library linear solver or PDE solver is called
(scipy.linalg.solve_banded appears only in the tests).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


# ------------------------------------------------------------------------------------------------ linear algebra
class Tridiagonal:
    """A fixed tridiagonal matrix  a_i x_{i-1} + b_i x_i + c_i x_{i+1}  (a[0] and c[-1] unused).

    The pivots p_i = b_i - a_i c'_{i-1} and c'_i = c_i / p_i depend only on the matrix and are computed once; each
    solve is then one forward and one backward sweep on Python floats (fast for the few thousand unknowns and the
    few thousand steps of this week).
    """

    def __init__(self, a, b, c):
        a, b, c = (np.broadcast_to(np.asarray(v, float), np.shape(b)).copy() for v in (a, b, c))
        n = len(b)
        cp = [0.0] * n
        piv = [0.0] * n
        piv[0] = float(b[0])
        cp[0] = float(c[0]) / piv[0] if n > 1 else 0.0
        for i in range(1, n):
            piv[i] = float(b[i]) - float(a[i]) * cp[i - 1]
            cp[i] = float(c[i]) / piv[i] if i < n - 1 else 0.0
        self.n, self.a, self.b, self.c = n, a, b, c
        self._a, self._cp, self._piv = a.tolist(), cp, piv

    def solve(self, d) -> np.ndarray:
        a, cp, piv, n = self._a, self._cp, self._piv, self.n
        d = np.asarray(d, float).tolist()
        y = [0.0] * n
        y[0] = d[0] / piv[0]
        for i in range(1, n):
            y[i] = (d[i] - a[i] * y[i - 1]) / piv[i]
        for i in range(n - 2, -1, -1):
            y[i] -= cp[i] * y[i + 1]
        return np.array(y)

    def matvec(self, x) -> np.ndarray:
        x = np.asarray(x, float)
        y = self.b * x
        y[1:] += self.a[1:] * x[:-1]
        y[:-1] += self.c[:-1] * x[1:]
        return y


def thomas(a, b, c, d) -> np.ndarray:
    """Solve one tridiagonal system with the Thomas algorithm."""
    return Tridiagonal(a, b, c).solve(d)


def thomas_excess(lo_abs, up_abs, s, d) -> np.ndarray:
    """Thomas for a diagonally dominant M-matrix given by its off-diagonal magnitudes and its row excesses.

    Row i is  -lo_abs[i] x_{i-1} + (s[i] + lo_abs[i] + up_abs[i]) x_i - up_abs[i] x_{i+1} = d[i]  with lo_abs, up_abs,
    s >= 0. Writing each pivot as p_i = e_i + up_abs[i], the excess obeys e_i = s_i + lo_abs[i] e_{i-1} / p_{i-1}: only
    sums of non-negative numbers, so a small excess (a weak boundary coupling next to a large conductance) keeps
    its full relative accuracy instead of being the difference of two large diagonal entries. With d >= 0 the two
    sweeps also add only non-negative terms. (The device of accurate elimination for M-matrices with known row
    sums, as in the Grassmann–Taksar–Heyman algorithm.)
    """
    lo_abs, up_abs, s, d = (np.asarray(v, float).tolist() for v in (lo_abs, up_abs, s, d))
    n = len(s)
    p = [0.0] * n
    y = [0.0] * n
    e = s[0]
    p[0] = e + up_abs[0]
    y[0] = d[0] / p[0]
    for i in range(1, n):
        e = s[i] + lo_abs[i] * e / p[i - 1]
        p[i] = e + up_abs[i]
        y[i] = (d[i] + lo_abs[i] * y[i - 1]) / p[i]
    for i in range(n - 2, -1, -1):
        y[i] += up_abs[i] / p[i] * y[i + 1]
    return np.array(y)


# ------------------------------------------------------------------------------------------------ grids
def uniform_faces(N, L=1.0) -> np.ndarray:
    return np.linspace(0.0, L, N + 1)


def stretched_faces(N, L, beta) -> np.ndarray:
    """Faces x(s) = L (e^{beta s} - 1) / (e^beta - 1) at s = j/N (lecture notes §8.5); beta -> 0 is uniform."""
    s = np.arange(N + 1) / N
    if beta == 0:
        return L * s
    return L * np.expm1(beta * s) / np.expm1(beta)


def centres(faces) -> np.ndarray:
    return 0.5 * (faces[:-1] + faces[1:])


def widths(faces) -> np.ndarray:
    return np.diff(faces)


# ------------------------------------------------------------------------------------------------ transmissibilities
def T_face_function(faces, D):
    """Interior faces with D known as a function: T_{j+1/2} = D(x_{j+1/2}) / (x_{j+1} - x_j); boundary faces 0."""
    xc = centres(faces)
    T = np.zeros(len(faces))
    T[1:-1] = D(faces[1:-1]) / np.diff(xc)
    return T


def T_harmonic(h, Dcell):
    """Interior faces between two materials: T = 1 / (h_j/(2 D_j) + h_{j+1}/(2 D_{j+1})) (lecture notes §8.3)."""
    h, Dcell = np.asarray(h, float), np.asarray(Dcell, float)
    T = np.zeros(len(h) + 1)
    T[1:-1] = 1.0 / (h[:-1] / (2 * Dcell[:-1]) + h[1:] / (2 * Dcell[1:]))
    return T


def T_arithmetic(h, Dcell):
    """The arithmetic face value (D_j + D_{j+1})/2 over the centre distance (h_j + h_{j+1})/2, for comparison."""
    h, Dcell = np.asarray(h, float), np.asarray(Dcell, float)
    T = np.zeros(len(h) + 1)
    T[1:-1] = 0.5 * (Dcell[:-1] + Dcell[1:]) / (0.5 * (h[:-1] + h[1:]))
    return T


def dirichlet_T(D, h_cell):
    """A Dirichlet boundary face: half a cell from the centre to the face, T = D / (h/2)."""
    return D / (0.5 * h_cell)


# ------------------------------------------------------------------------------------------------ the operator
@dataclass
class FVProblem:
    """h_j dc_j/dt = F_{j-1/2} - F_{j+1/2} with face transmissibilities T (N + 1 values, the two boundary faces
    included) and boundary values cL, cR on the boundary faces (ignored where the boundary T is 0).

    In matrix form h dc/dt = -A c + r with A tridiagonal (A_jj = T_{j-1/2} + T_{j+1/2}, A_{j,j+-1} = -T) and
    r_1 = T_{1/2} cL, r_N = T_{N+1/2} cR."""
    h: np.ndarray
    T: np.ndarray
    cL: float = 0.0
    cR: float = 0.0
    _cache: dict = field(default_factory=dict, repr=False)

    def __post_init__(self):
        self.h = np.asarray(self.h, float)
        self.T = np.asarray(self.T, float)
        assert len(self.T) == len(self.h) + 1

    @property
    def N(self):
        return len(self.h)

    def diag(self):
        return self.T[:-1] + self.T[1:]

    def rhs_bc(self):
        r = np.zeros(self.N)
        r[0] += self.T[0] * self.cL
        r[-1] += self.T[-1] * self.cR
        return r

    def apply_A(self, c):
        """A c (the negative of the flux divergence without the boundary values)."""
        c = np.asarray(c, float)
        y = self.diag() * c
        y[1:] -= self.T[1:-1] * c[:-1]
        y[:-1] -= self.T[1:-1] * c[1:]
        return y

    def face_fluxes(self, c):
        """F_{j+1/2} for all N + 1 faces, the boundary faces with their boundary values."""
        c = np.asarray(c, float)
        F = np.empty(self.N + 1)
        F[0] = self.T[0] * (self.cL - c[0])
        F[1:-1] = self.T[1:-1] * (c[:-1] - c[1:])
        F[-1] = self.T[-1] * (c[-1] - self.cR)
        return F

    def steady(self):
        """A c = r: the discrete steady state."""
        offd = -self.T[1:-1]
        a = np.concatenate([[0.0], offd])
        cc = np.concatenate([offd, [0.0]])
        return thomas(a, self.diag(), cc, self.rhs_bc())

    def stepper(self, dt, theta):
        """The matrix (h/dt + theta A) of one theta step, factored once."""
        key = (dt, theta)
        if key not in self._cache:
            offd = -theta * self.T[1:-1]
            a = np.concatenate([[0.0], offd])
            cc = np.concatenate([offd, [0.0]])
            self._cache[key] = Tridiagonal(a, self.h / dt + theta * self.diag(), cc)
        return self._cache[key]

    def step(self, c, dt, theta):
        """One theta step: h (c' - c)/dt = theta (r - A c') + (1 - theta)(r - A c). Returns c' and the time integral
        of the two boundary fluxes over the step, dt [theta F' + (1 - theta) F], which is what the step uses."""
        rhs = self.h / dt * c - (1 - theta) * self.apply_A(c) + self.rhs_bc()
        new = self.stepper(dt, theta).solve(rhs)
        F0, F1 = self.face_fluxes(c), self.face_fluxes(new)
        flow = dt * (theta * F1[[0, -1]] + (1 - theta) * F0[[0, -1]])
        return new, flow

    def total(self, c):
        return float(np.dot(self.h, c))


@dataclass
class Run:
    c: np.ndarray                    # final values
    t: np.ndarray                    # time after each step, starting with 0
    inflow: np.ndarray               # cumulative time integral of the left boundary flux F_{1/2} (into the domain)
    outflow: np.ndarray              # cumulative time integral of the right boundary flux F_{N+1/2} (out of it)


def integrate(prob: FVProblem, c0, T_end, nsteps, theta=0.5, rannacher=False):
    """theta method from c0 over [0, T_end] in nsteps equal steps; with rannacher the first step is two
    backward-Euler half steps. Returns the final state and the cumulative boundary flows after each step."""
    dt = T_end / nsteps
    n_check = round(T_end / dt)
    assert n_check == nsteps and abs(n_check * dt - T_end) < 1e-9 * T_end
    c = np.asarray(c0, float).copy()
    t, inflow, outflow = [0.0], [0.0], [0.0]
    qin = qout = 0.0
    for n in range(nsteps):
        if rannacher and n == 0:
            flow = np.zeros(2)
            for _ in range(2):
                c, f = prob.step(c, dt / 2, 1.0)
                flow += f
        else:
            c, flow = prob.step(c, dt, theta)
        qin += flow[0]
        qout += flow[1]
        t.append((n + 1) * dt)
        inflow.append(qin)
        outflow.append(qout)
    return Run(c, np.array(t), np.array(inflow), np.array(outflow))


def explicit_step(prob: FVProblem, c, dt):
    """One forward-Euler step h (c' - c)/dt = F_{j-1/2} - F_{j+1/2}; returns c' and the face fluxes used."""
    F = prob.face_fluxes(c)
    return c + dt * (F[:-1] - F[1:]) / prob.h, F


def explicit_limits(prob: FVProblem):
    """Each cell's explicit limit h_j / (T_{j-1/2} + T_{j+1/2}) (lecture notes §8.1)."""
    return prob.h / prob.diag()
