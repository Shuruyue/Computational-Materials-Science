"""Week 10, Task 0 steps 1–3, 6 and Task 1: statistical-mechanics checks (lecture notes §0.2, §0.4, §11.2–11.4).

Stirling's formula for the configurational entropy against the exact count ln W = ln(N!/(N_A! N_B!)) (gammaln);
the two-level system (energies 0 and Delta) by formula, by fluctuation and by differentiating U; the periodic
one-dimensional Ising ring by enumerating all 2^N states and by the transfer matrix; the mean-field and exact
critical temperatures of the Ising model.
"""
from __future__ import annotations

import itertools

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import gammaln, xlogy

R = 8.314462618                    # J/(mol K)


# ------------------------------------------------------------------------------------------------ warm-up
def isothermal_compression_dG(T=300.0, ratio=10.0):
    """Ideal gas: dG = RT ln(p2/p1) (J/mol)."""
    return R * T * np.log(ratio)


def newton_2d(f, jac, x0, steps):
    """Plain Newton in two unknowns; returns the list of iterates (x0 excluded)."""
    x = np.asarray(x0, float)
    out = []
    for _ in range(steps):
        x = x - np.linalg.solve(jac(x), f(x))
        out.append(x.copy())
    return out


def circle_line():
    """f1 = x1^2 + x2^2 - 1, f2 = x1 - x2 (lecture notes §0.4); root (1/sqrt 2, 1/sqrt 2)."""
    f = lambda v: np.array([v[0] ** 2 + v[1] ** 2 - 1, v[0] - v[1]])
    jac = lambda v: np.array([[2 * v[0], 2 * v[1]], [1.0, -1.0]])
    return f, jac


# ------------------------------------------------------------------------------------------------ Stirling
def mixing_entropy(x):
    """-[x ln x + (1 - x) ln(1 - x)] per site, in units of k."""
    return -(xlogy(x, x) + xlogy(1 - x, 1 - x))


def ln_W_per_site(N, x):
    """Exact ln(N!/(N_A! N_B!))/N with N_B = x N."""
    NB = round(x * N)
    return (gammaln(N + 1) - gammaln(NB + 1) - gammaln(N - NB + 1)) / N


def stirling_correction(N, x):
    """The next term: Stirling's main term exceeds the exact ln W/N by about ln(2 pi N x(1 - x))/(2N)."""
    return np.log(2 * np.pi * N * x * (1 - x)) / (2 * N)


# ------------------------------------------------------------------------------------------------ two-level system
def two_level(tau):
    """tau = kT/Delta. Returns (U/Delta, C/k by formula, C/k by fluctuation u^2 p(1 - p))."""
    u = 1.0 / np.asarray(tau, float)
    p = np.exp(-u) / (1 + np.exp(-u))            # occupation of the upper level
    U = p
    C_formula = u * u * np.exp(u) / (1 + np.exp(u)) ** 2
    C_fluct = u * u * p * (1 - p)
    return U, C_formula, C_fluct


def two_level_C_by_difference(tau, h=1e-4):
    """C/k = d(U/Delta)/d(kT/Delta) by a central difference."""
    return (two_level(tau + h)[0] - two_level(tau - h)[0]) / (2 * h)


def two_level_peak():
    """dC/du = 0 gives u tanh(u/2) = 2 (brentq); returns (kT/Delta, C_max/k), and the same by minimize_scalar."""
    u = brentq(lambda u: u * np.tanh(u / 2) - 2, 1.0, 5.0, xtol=1e-15, rtol=1e-15)
    tau = 1 / u
    res = minimize_scalar(lambda t: -two_level(t)[1], bounds=(0.2, 1.0), method="bounded", options={"xatol": 1e-10})
    return tau, float(two_level(tau)[1]), res.x, float(-res.fun), u


# ------------------------------------------------------------------------------------------------ Ising ring
def ising_states(N):
    return np.array(list(itertools.product((-1, 1), repeat=N)), dtype=float)


def ising_energy(s, J=1.0, h=0.0):
    """E = -J sum s_i s_{i+1} - h sum s_i with periodic boundaries (np.roll), for every row of s."""
    return -J * (s * np.roll(s, -1, axis=1)).sum(axis=1) - h * s.sum(axis=1)


def ising_Z_enumeration(N, K, H):
    """Z = sum exp(K sum s s' + H sum s) over all 2^N states."""
    s = ising_states(N)
    return float(np.exp(-ising_energy(s, K, H)).sum())


def transfer_eigenvalues(K, H):
    root = np.sqrt(np.exp(2 * K) * np.sinh(H) ** 2 + np.exp(-2 * K))
    return np.exp(K) * np.cosh(H) + root, np.exp(K) * np.cosh(H) - root


def ising_Z_transfer(N, K, H):
    lp, lm = transfer_eigenvalues(K, H)
    return lp**N + lm**N


def ising_energy_variance(N, J, h, beta):
    s = ising_states(N)
    E = ising_energy(s, J, h)
    w = np.exp(-beta * (E - E.min()))
    w /= w.sum()
    m = (w * E).sum()
    return float((w * (E - m) ** 2).sum())


def ising_d2lnZ(N, J, h, beta, d=1e-4):
    """d^2 ln Z / d beta^2 from the transfer matrix by a central difference."""
    lnZ = lambda b: np.log(ising_Z_transfer(N, b * J, b * h))
    return (lnZ(beta + d) - 2 * lnZ(beta) + lnZ(beta - d)) / d**2


def ising_neighbour_correlation(N, K):
    """<s_0 s_1> at h = 0 by enumeration, and the closed form (t + t^{N-1})/(1 + t^N), t = tanh K."""
    s = ising_states(N)
    w = np.exp(K * (s * np.roll(s, -1, axis=1)).sum(axis=1))
    enum = float((w * s[:, 0] * s[:, 1]).sum() / w.sum())
    t = np.tanh(K)
    return enum, (t + t ** (N - 1)) / (1 + t**N)


# ------------------------------------------------------------------------------------------------ mean field
ISING_2D_EXACT = 2 / np.log(1 + np.sqrt(2))       # square lattice, kTc/J (Onsager)
ISING_3D_SC = 4.5115                              # simple cubic, kTc/J (series / Monte Carlo)
