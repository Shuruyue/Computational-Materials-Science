"""Week 9, option A, Tasks A1 and A3: reaction–diffusion in a trench of varying width (lecture notes §10.2, §10.4).

Dimensionless: depth zeta = z/L in [0, 1], concentration c = n/n0, width omega = w/w0. With Knudsen diffusion
(D_K proportional to w) the flux through the slice is proportional to omega^2 c', and the two walls consume a
width-independent amount, so the quasi-steady balance is (omega^2 c')' = phi0^2 c, phi0 = AR sqrt(1.5 s), with c = 1 at
the opening and zero flux at the bottom; for omega = 1 the exact solution is c = cosh(phi (1 - zeta))/cosh(phi).
Two simplifications come with the assignment: D_K = w vbar/3 is the value of a circular pore of diameter w (a slit has
the hydraulic diameter 2w, which would halve phi^2), and the floor of the trench does not react (reacting_floor gives
the step coverage if it does).

Cell-centred finite volumes on N equal cells (h = 1/N, centres (j + 1/2) h), each cell
    K_{j-1/2} (c_{j-1} - c_j) - K_{j+1/2} (c_j - c_{j+1}) = phi0^2 h c_j,
with interior coefficients the harmonic mean of omega^2 over the centre distance h, the opening a Dirichlet face
half a cell away (K = omega_0^2 / (h/2), c = 1 outside) and the bottom closed. The opening flux is
K_{1/2} (1 - c_0). The matrix is an M-matrix whose row excess is the reaction phi0^2 h (plus the opening coefficient
in the first row), so it is solved with week 7's row-excess Thomas: a weak reaction next to the large
conductances 1/h keeps its relative accuracy.

Filling (A3, §10.4): the walls grow by d omega / d tau = -c. Each Heun step solves c(omega), takes
omega* = max(omega - dtau c, 0), solves c* with max(omega*, 1e-12) and sets omega <- omega - dtau (c + c*)/2. When
min omega reaches omega_min the step is interpolated linearly (by min omega) to omega_min and the run stops; the
void fraction is h sum omega. void_graded computes the void a second way, as a check.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded

WEEK07 = Path(__file__).resolve().parents[2] / "week07" / "work"
if str(WEEK07) not in sys.path:
    sys.path.append(str(WEEK07))
from fvm import thomas_excess  # noqa: E402

OMEGA_FLOOR = 1e-12


# ------------------------------------------------------------------------------------------------ steady profile
def centres(N):
    return (np.arange(N) + 0.5) / N


def face_coefficients(omega, h):
    """K at the N + 1 faces: the opening omega_0^2/(h/2), interior harmonic means of omega^2 over h, the bottom 0."""
    w2 = np.asarray(omega, float) ** 2
    K = np.empty(len(w2) + 1)
    K[0] = w2[0] / (0.5 * h)
    K[1:-1] = 2 * w2[:-1] * w2[1:] / (w2[:-1] + w2[1:]) / h
    K[-1] = 0.0
    return K


def solve_profile(omega, phi0):
    """c in the N cells for the width profile omega; returns (c, K)."""
    omega = np.asarray(omega, float)
    N = len(omega)
    h = 1.0 / N
    K = face_coefficients(omega, h)
    lo = K[:-1].copy()
    lo[0] = 0.0                                    # the opening face couples to the boundary value, not a cell
    up = K[1:].copy()
    s = np.full(N, phi0 * phi0 * h)
    s[0] += K[0]
    rhs = np.zeros(N)
    rhs[0] = K[0]
    return thomas_excess(lo, up, s, rhs), K


def opening_flux(c, K):
    return float(K[0] * (1 - c[0]))


def exact_profile(zeta, phi):
    return np.cosh(phi * (1 - np.asarray(zeta, float))) / np.cosh(phi)


def exact_bottom_cell(phi, N):
    """The exact solution at the centre of the last cell, cosh(phi h/2)/cosh(phi)."""
    return np.cosh(phi * 0.5 / N) / np.cosh(phi)


def reacting_floor(phi, s, AR):
    """Step coverage of the 1D model when the floor reacts like the walls: the flux s n vbar/4 into it gives
    -c'(1) = b c(1) with b = 0.75 s AR, so c(1) = 1/(cosh phi + (b/phi) sinh phi) instead of 1/cosh phi."""
    b = 0.75 * s * AR
    return 1 / (np.cosh(phi) + b / phi * np.sinh(phi))


def uniform_trench(N, phi):
    """A1: omega = 1. Returns a dict of the profile, its errors and the fluxes."""
    c, K = solve_profile(np.ones(N), phi)
    h = 1.0 / N
    z = centres(N)
    flux = opening_flux(c, K)
    reaction = phi * phi * h * float(np.sum(c))
    return dict(zeta=z, c=c, max_err=float(np.max(np.abs(c - exact_profile(z, phi)))), flux=flux,
                flux_minus_reaction=flux - reaction, bottom=float(c[-1]), mean=h * float(np.sum(c)))


# ------------------------------------------------------------------------------------------------ filling
@dataclass
class Fill:
    tau: float                    # closing time (the interpolated time at which min omega = omega_min)
    void: float                   # h sum omega at that time
    omega: np.ndarray             # width profile at closing
    steps: int


def fill(N, phi0, omega_min=1e-4, dtau=None, max_steps=10_000_000):
    """A3: Heun steps of d omega/d tau = -c(omega) from omega = 1 until min omega = omega_min."""
    dtau = 0.2 / N if dtau is None else dtau
    h = 1.0 / N
    omega = np.ones(N)
    tau = 0.0
    for n in range(1, max_steps + 1):
        c, _ = solve_profile(omega, phi0)
        star = np.maximum(omega - dtau * c, 0.0)
        c_star, _ = solve_profile(np.maximum(star, OMEGA_FLOOR), phi0)
        new = omega - dtau * 0.5 * (c + c_star)
        m_old, m_new = float(omega.min()), float(new.min())
        if m_new <= omega_min:
            frac = (m_old - omega_min) / (m_old - m_new)
            omega = omega + frac * (new - omega)
            return Fill(tau + frac * dtau, h * float(np.sum(omega)), omega, n)
        omega, tau = new, n * dtau
    raise RuntimeError("the trench did not close")


def void_graded(AR, s, n=400, sigma_end=12.0):
    """The void at closing by a second discretization (scipy's banded solver, no code shared with fill). Lengths in
    units of the width, AR and s given separately: (omega^2 c')' = 1.5 s c on 0 <= y <= AR. Vertex-centred finite
    volumes on the nodes y = AR (i/n)^4; the first node is the opening itself, where c = 1 and omega = 1 - tau, so the
    trench closes at tau = 1 as in the continuum. Classical Runge–Kutta in sigma, tau = 1 - exp(-sigma): the steps
    shrink with the opening. Second order in 1/n."""
    y = AR * np.linspace(0, 1, n + 1) ** 4
    h = np.diff(y)
    V = np.zeros(n + 1)
    V[:-1] += h / 2
    V[1:] += h / 2

    def growth(sigma, w):
        K = w[:-1] * w[1:] / h                     # geometric mean of omega^2 on each interval
        ab = np.zeros((3, n))
        ab[1] = 1.5 * s * V[1:] + K
        ab[1, :-1] += K[1:]
        ab[0, 1:] = ab[2, :-1] = -K[1:]
        rhs = np.zeros(n)
        rhs[0] = K[0]
        return -np.exp(-sigma) * np.concatenate([[1.0], solve_banded((1, 1), ab, rhs)])

    w = np.ones(n + 1)
    d = sigma_end / (4 * n)
    for i in range(4 * n):
        k1 = growth(i * d, w)
        k2 = growth((i + 0.5) * d, w + 0.5 * d * k1)
        k3 = growth((i + 0.5) * d, w + 0.5 * d * k2)
        k4 = growth((i + 1) * d, w + d * k3)
        w = w + d / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return float(V @ w) / AR


def fill_summary(N, phi0, omega_min=1e-4, dtau=None, profile_up_to=400):
    """fill() as a dict of plain numbers (for case_store); the closing profile is kept for N <= profile_up_to."""
    f = fill(N, phi0, omega_min, dtau)
    return dict(tau=f.tau, void=f.void, steps=f.steps, bottom=float(f.omega[-1]),
                omega=f.omega.tolist() if N <= profile_up_to else None)
