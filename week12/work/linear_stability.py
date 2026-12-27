"""Week 12: linear stability of the Cahn–Hilliard equation, continuous and discrete (lecture notes §13.4–13.6).

Continuous: a mode e^{ikx + Rt} about a uniform c0 grows at R = -M k^2 (f'' + kappa k^2); for f'' < 0 the band
0 < k < k_c = sqrt(-f''/kappa) grows, fastest at k_max^2 = -f''/(2 kappa) with R_max = M f''^2/(4 kappa).

Discrete: the three-point Laplacian D2 has the symbol -K^2 with K^2 = (4/dx^2) sin^2(k dx/2) < k^2, so the semi-discrete
rate is R_d = -M K^2 (f'' + kappa K^2), and one forward-Euler step of the linearised equation multiplies the mode by
g = 1 + dt R_d. A small mode run for n steps of length dt therefore grows by g^n, and the measured rate
ln(a(T)/a0)/T must equal ln(1 + dt R_d)/dt (program verification): the cubic term of f' changes it by an amount
proportional to a^2, so the difference goes to round-off as a0 -> 0. The highest mode k = pi/dx has K^2 = 4/dx^2;
g >= -1 there gives dt_c = 2 / (M (4/dx^2)(f'' + 4 kappa/dx^2)), about dx^4/(8 M kappa) on fine grids.

About a state that is not uniform, f'' varies from point to point. dt_critical with the largest f'' is then a safe
bound (K^2 <= 4/dx^2 and f''(c_j) <= max f''), and dt_critical_of_state gives the limit itself.
"""
from __future__ import annotations

import numpy as np

M_MOB = 1.0
KAPPA = 1.0


def R(k, fpp, M=M_MOB, kappa=KAPPA):
    k2 = np.asarray(k, float) ** 2
    return -M * k2 * (fpp + kappa * k2)


def K2(k, dx):
    return 4.0 / dx**2 * np.sin(np.asarray(k, float) * dx / 2) ** 2


def Rd(k, fpp, dx, M=M_MOB, kappa=KAPPA):
    s = K2(k, dx)
    return -M * s * (fpp + kappa * s)


def g_factor(k, fpp, dx, dt, M=M_MOB, kappa=KAPPA):
    return 1 + dt * Rd(k, fpp, dx, M, kappa)


def predicted_rate(k, fpp, dx, dt, M=M_MOB, kappa=KAPPA):
    """ln(1 + dt R_d)/dt, the exact rate of the explicit difference equation (log1p: no cancellation)."""
    return np.log1p(dt * Rd(k, fpp, dx, M, kappa)) / dt


def dt_critical(fpp, dx, M=M_MOB, kappa=KAPPA):
    s = 4.0 / dx**2
    return 2.0 / (M * s * (fpp + kappa * s))


def dt_critical_of_state(fpp, dx, M=M_MOB, kappa=KAPPA):
    """The explicit limit 2/|lambda| about a state c_j, fpp = f''(c_j) at every grid point: lambda is the most negative
    eigenvalue of the linearised operator M D2 (diag(f''(c_j)) - kappa D2). Returns (limit, lambda)."""
    fpp = np.asarray(fpp, float)
    I = np.eye(len(fpp))
    D2 = (np.roll(I, 1, axis=0) - 2 * I + np.roll(I, -1, axis=0)) / dx**2
    lam = float(np.linalg.eigvals(M * D2 @ (np.diag(fpp) - kappa * D2)).real.min())
    return -2.0 / lam, lam


def k_max(fpp, kappa=KAPPA):
    return np.sqrt(-fpp / (2 * kappa))


def R_max(fpp, M=M_MOB, kappa=KAPPA):
    return M * fpp * fpp / (4 * kappa)


def k_c(fpp, kappa=KAPPA):
    return np.sqrt(-fpp / kappa)


def lambda_max(fpp, kappa=KAPPA):
    return 2 * np.pi / k_max(fpp, kappa)


def k_of_Rd_max(fpp, dx, kappa=KAPPA):
    """The wavenumber where R_d peaks: K^2 = k_max^2, i.e. k = (2/dx) arcsin(k_max dx/2)."""
    return 2 / dx * np.arcsin(k_max(fpp, kappa) * dx / 2)


def space_error_at_kmax(fpp, dx, M=M_MOB, kappa=KAPPA):
    """R_d - R at k_max to leading order: R is stationary in k^2 there, so the O(dx^2) shift K^2 - k^2 enters squared:
    -M kappa (K^2 - k^2)^2 with K^2 - k^2 = -k^4 dx^2/12, i.e. -M kappa k_max^8 dx^4 / 144."""
    return -M * kappa * k_max(fpp, kappa) ** 8 * dx**4 / 144


def space_error_off_peak(k, fpp, dx, M=M_MOB, kappa=KAPPA):
    """R_d - R to leading order elsewhere: dR/d(k^2) (K^2 - k^2) = -M (f'' + 2 kappa k^2) (-k^4 dx^2/12)."""
    k = np.asarray(k, float)
    return -M * (fpp + 2 * kappa * k * k) * (-(k**4) * dx * dx / 12)


def time_error(k, fpp, dx, dt, M=M_MOB, kappa=KAPPA):
    """ln(1 + dt R_d)/dt - R_d to leading order: -dt R_d^2/2."""
    return -dt * Rd(k, fpp, dx, M, kappa) ** 2 / 2
