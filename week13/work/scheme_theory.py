"""Week 13: closed forms for the semi-implicit scheme and for coarsening (lecture notes §0.1–0.4, §14.1–14.7).

A small mode on a uniform state with second derivative f'' grows at R(k) = -M k^2 (f'' + kappa k^2). One semi-implicit
step multiplies it by g = (1 - dt M k^2 f'')/(1 + dt M kappa k^4), so the measured rate is ln g/dt = R - (a^2 - b^2) dt/2
+ ... with a = -M k^2 f'', b = M kappa k^4: at k_max of the double well the error is -(3/32) dt, three times that of the
explicit Euler step, -(1/32) dt.

Interfaces of the length 2 A/L_F in the area A, at all angles, scatter as S = 16/(L_F k^3) (Porod's law in 2D, for a
jump of 2) when they are sharp; the tanh profile multiplies this by (x/sinh x)^2, x = pi k/sqrt 2.
"""
from __future__ import annotations

import numpy as np

from spectral_ch import KAPPA, M_MOB, SIGMA


def difference_symbol(k, dx):
    """K^2 of the three-point Laplacian."""
    return (2 / dx * np.sin(np.asarray(k) * dx / 2)) ** 2


def growth_rate(k2, fpp=-1.0):
    return -M_MOB * k2 * (fpp + KAPPA * k2)


def amplification(k2, dt, fpp=-1.0, A=0.0):
    """g(k) of the semi-implicit step; A is the coefficient of the stabilised form."""
    return (1 + dt * M_MOB * k2 * (A - fpp)) / (1 + dt * M_MOB * (A * k2 + KAPPA * k2 * k2))


def rate_semi_implicit(k2, dt, fpp=-1.0):
    """ln g/dt from log1p, which keeps all digits for small dt."""
    return (np.log1p(-dt * M_MOB * k2 * fpp) - np.log1p(dt * M_MOB * KAPPA * k2 * k2)) / dt


def rate_explicit(k2, dt, fpp=-1.0):
    return np.log1p(dt * growth_rate(k2, fpp)) / dt


def dt_critical(fpp):
    """8 kappa/(M f''^2): the largest dt with g >= -1 for every real k, for f'' > 0."""
    return 8 * KAPPA / (M_MOB * fpp**2)


def dt_critical_on_grid(grid, fpp):
    """The same limit over the wave numbers that the grid has."""
    return 2 / (M_MOB * float(np.max(grid.k2 * (fpp - KAPPA * grid.k2))))


def dt_critical_explicit(fpp, dx, dim=2):
    """Explicit differences: the highest mode has K^2 = 4 dim/dx^2."""
    K2 = 4 * dim / dx**2
    return 2 / (M_MOB * K2 * (fpp + KAPPA * K2))


def imex_factor(a, b, dt):
    """u' = -b u + a u with b implicit and a explicit."""
    return (1 + a * dt) / (1 + b * dt)


def reference_ratio(j):
    """Error ratio e(2^j h)/e(2^(j-1) h) of a first-order method whose reference solution was made with step h."""
    return (2**j - 1) / (2 ** (j - 1) - 1)


def gibbs_thomson(R, delta_c=2.0, fpp=2.0):
    """mu and the plateau shift of a circular domain of radius R: sigma/(R delta_c) and mu/f''."""
    mu = SIGMA / (R * delta_c)
    return mu, mu / fpp


def linear_structure_factor(k2, dt, nsteps, scale=0.01, fpp=-1.0):
    """Expected S(k) after nsteps from white noise of standard deviation `scale`, as long as the growth is linear."""
    return scale**2 * amplification(k2, dt, fpp) ** (2 * nsteps)


def interface_factor(k):
    """(x/sinh x)^2, x = pi k/sqrt 2: |Fourier transform|^2 of the slope of tanh(x/sqrt 2) relative to a sharp step."""
    x = np.pi * np.asarray(k, float) / np.sqrt(2)
    return (x / np.sinh(x)) ** 2


def porod_tail(k, L_F):
    """S(k) of tanh interfaces at all angles with the length 2 A/L_F, for k well above 2 pi/L_F; no free parameter."""
    return 16 / (L_F * np.asarray(k, float) ** 3) * interface_factor(k)
