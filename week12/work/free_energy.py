"""Week 12: the homogeneous free energies, the flat interface and the common tangent (lecture notes §13.1–13.3,
§13.7–13.8).

Dimensionless units M = kappa = 1. Double well f = (c^2 - 1)^2/4, f' = c^3 - c, f'' = 3c^2 - 1. Regular solution in
units of Omega with theta = T/Tc: f = c(1 - c) + (theta/2)[c ln c + (1 - c) ln(1 - c)], f'' = -2 + theta/(2c(1 - c)).
Near c = 1/2 the simulation works with u = c - 1/2, f'(u) = -2u + theta artanh(2u): the perturbation is then stored
directly instead of as the last digits of 0.5 (§13.8). The binodal of the symmetric regular solution is the root of
f'(x) = 0 in (0, 1/2) (the common tangent is horizontal), found by brentq on ln x with the logarithmic c form, which
stays accurate for x down to 1e-300. A flat interface obeys f - (kappa/2) c_x^2 = f_b (the first integral of
mu = const), so its energy is sigma = int sqrt(2 kappa (f - f_b)) dc between the two plateaus; for the double well the
profile is c = tanh(x / sqrt(2 kappa)) and sigma = (2/3) sqrt(2 kappa).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

KAPPA = 1.0


# ------------------------------------------------------------------------------------------------ double well
def f_dw(c):
    c = np.asarray(c, float)
    return 0.25 * (c * c - 1) ** 2


def f1_dw(c):
    c = np.asarray(c, float)
    return c * c * c - c


def f2_dw(c):
    c = np.asarray(c, float)
    return 3 * c * c - 1


def tanh_profile(x, kappa=KAPPA):
    return np.tanh(np.asarray(x, float) / np.sqrt(2 * kappa))


def tanh_minus_kappa_cxx(x, kappa=KAPPA):
    """-kappa c_xx of the tanh profile in closed form: c (1 - c^2) (equal to f'(c) with the opposite sign)."""
    c = tanh_profile(x, kappa)
    return c * (1 - c * c)


def spinodal_dw():
    return 1 / np.sqrt(3)


def sigma_dw_exact(kappa=KAPPA):
    return 2 * np.sqrt(2 * kappa) / 3


# ------------------------------------------------------------------------------------------------ regular solution
def f_rs(c, theta):
    """c form (in units of Omega)."""
    c = np.asarray(c, float)
    return c * (1 - c) + 0.5 * theta * (c * np.log(c) + (1 - c) * np.log1p(-c))


def f_rs_u(u, theta):
    """The same f written in u = c - 1/2."""
    u = np.asarray(u, float)
    a, b = 0.5 + u, 0.5 - u
    return 0.25 - u * u + 0.5 * theta * (a * np.log(a) + b * np.log(b))


def f1_rs_c(c, theta):
    """f'(c) = 1 - 2c + (theta/2) ln(c/(1 - c))."""
    c = np.asarray(c, float)
    return 1 - 2 * c + 0.5 * theta * (np.log(c) - np.log1p(-c))


def f1_rs_u(u, theta):
    """f' in u = c - 1/2: -2u + theta artanh(2u)."""
    u = np.asarray(u, float)
    return -2 * u + theta * np.arctanh(2 * u)


def f2_rs(c, theta):
    c = np.asarray(c, float)
    return -2 + theta / (2 * c * (1 - c))


def binodal(theta):
    """x_b in (0, 1/2) with f'(x_b) = 0, by brentq on ln x (bracket up to the spinodal, where f' is largest)."""
    x_spin = 0.5 * (1 - np.sqrt(1 - theta))
    g = lambda lx: f1_rs_c(np.exp(lx), theta)
    return float(np.exp(brentq(g, np.log(1e-300), np.log(x_spin), xtol=1e-15, rtol=8.9e-16)))


def sigma(f, a, b, kappa=KAPPA):
    """int_a^b sqrt(2 kappa (f(c) - f_b)) dc with f_b = f(a) = f(b) (the horizontal common tangent)."""
    fb = float(f(a))
    integrand = lambda c: np.sqrt(max(2 * kappa * (float(f(c)) - fb), 0.0))
    val, _ = quad(integrand, a, b, epsabs=1e-13, limit=200)
    return float(val)


def sigma_dw(kappa=KAPPA):
    return sigma(f_dw, -1.0, 1.0, kappa)


def sigma_rs(theta, kappa=KAPPA):
    xb = binodal(theta)
    return sigma(lambda c: f_rs(c, theta), xb, 1 - xb, kappa)
