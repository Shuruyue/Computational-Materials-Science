"""Week 14: Allen–Cahn equations by the semi-implicit Fourier method (lecture notes §15.1–15.5).

One order parameter    phi_t = -L [f'(phi) - kappa lap phi],        f = (phi^2 - 1)^2/4;
p order parameters     eta_i,t = -L [df/deta_i - kappa lap eta_i],  f = sum_i (eta_i^4/4 - eta_i^2/2)
                                                                        + gamma sum_{i<j} eta_i^2 eta_j^2 + 1/4.
L = kappa = 1. kappa lap is taken at the new time, df/deta at the old one:
    eta_hat <- [eta_hat - dt L F(df/deta)] / (1 + dt L kappa k^2).
Nothing here is conserved: the mode k = 0 changes too. A stack of p fields has the shape (p, N, N); one rfft2 call
transforms all of them. The grid, its k^2 and the rfft weights come from week 13.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2] / "week13" / "work"))
from spectral_ch import Grid, abs2, f as f_double_well, fprime as double_well_force    # noqa: E402,F401

L_KIN = 1.0
KAPPA = 1.0
GAMMA = 1.5


# ------------------------------------------------------------------------------------------------ several order parameters
def f_grains(eta, gamma=GAMMA):
    """Free-energy density of p order parameters (first axis)."""
    e2 = eta * eta
    s2, s4 = np.sum(e2, axis=0), np.sum(e2 * e2, axis=0)
    return s4 / 4 - s2 / 2 + 0.5 * gamma * (s2 * s2 - s4) + 0.25


def grain_force(eta, gamma=GAMMA):
    """df/deta_i = eta_i^3 - eta_i + 2 gamma eta_i sum_{j != i} eta_j^2."""
    out = eta * eta
    total = np.sum(out, axis=0)
    out *= 1 - 2 * gamma
    out += 2 * gamma * total - 1
    out *= eta
    return out


# ------------------------------------------------------------------------------------------------ time stepping, energy
class Stepper:
    """One semi-implicit step eta_hat -> eta_hat for one field or a stack of fields."""

    def __init__(self, grid, dt, force=double_well_force):
        self.grid, self.force, self.scale = grid, force, -dt * L_KIN
        self.inverse_den = 1 / (1 + dt * L_KIN * KAPPA * grid.k2)

    def __call__(self, eh):
        new = self.grid.forward(self.force(self.grid.inverse(eh)))
        new *= self.scale
        new += eh
        new *= self.inverse_den
        return new

    def run(self, eh, nsteps):
        for _ in range(nsteps):
            eh = self(eh)
        return eh


def energy(eh, grid, density=f_double_well, field=None):
    """Total free energy: the density summed over the grid plus (kappa/2) sum_i int |grad eta_i|^2 by Parseval."""
    field = grid.inverse(eh) if field is None else field
    return float(np.sum(density(field))) * grid.cell + 0.5 * KAPPA * grid.ksum(grid.k2 * abs2(eh)) * grid.cell / grid.points


# ------------------------------------------------------------------------------------------------ linear theory
def growth_rate(k2, fpp=-1.0):
    return -L_KIN * (fpp + KAPPA * k2)


def amplification(k2, dt, fpp=-1.0):
    return (1 - dt * L_KIN * fpp) / (1 + dt * L_KIN * KAPPA * k2)


def dt_critical(fpp):
    """Semi-implicit: g(k = 0) = 1 - dt L f'' is the most negative factor, so dt <= 2/(L f'')."""
    return 2 / (L_KIN * fpp)


def dt_critical_explicit(fpp, dx, dim=2):
    return 2 / (L_KIN * (fpp + 4 * dim * KAPPA / dx**2))
