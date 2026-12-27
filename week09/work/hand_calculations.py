"""Week 9, Task 0: the hand calculations of both options (lecture notes §0.1–0.3, §10.1–10.6).

Option A: the Thiele modulus of a trench, phi = AR sqrt(1.5 s), from the slice balance D_K w n'' = 2 s n vbar/4 with the
Knudsen diffusivity D_K = w vbar / 3; the step coverage SC = 1/cosh phi, the effectiveness eta = tanh(phi)/phi and the
wall Biot number Bi_w = 3s/8. Option B: boron diffusivity, Deal–Grove for dry oxidation of (100) silicon (both from
week 7), and the similarity solution of a boron profile ahead of an interface moving as X = alpha sqrt(t) with the
segregation coefficient m: r = 1/(0.44 m), g = sqrt(pi) eta0 (1 - r), A = g / (exp(-eta0^2) - g erfc eta0),
c_i / C_B = 1 + A erfc eta0, eta0 = alpha / (2 sqrt(D)).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfc

R_GAS = 8.314462618               # J/(mol K)
K_B_SI = 1.380649e-23             # J/K
SQRT_PI = np.sqrt(np.pi)


# ------------------------------------------------------------------------------------------------ option A
def thiele_modulus(AR, s):
    return AR * np.sqrt(1.5 * s)


def step_coverage(phi):
    return 1.0 / np.cosh(phi)


def effectiveness(phi):
    return np.tanh(phi) / phi


def wall_biot(s):
    return 3.0 * s / 8.0


def kinetic_theory(M=0.1, T=700.0, w=1e-6, p=133.322, d=0.5e-9):
    """Mean speed (m/s), Knudsen diffusivity w vbar/3 (m^2/s), mean free path (m) and Knudsen number lambda/w."""
    vbar = np.sqrt(8 * R_GAS * T / (np.pi * M))
    DK = w * vbar / 3
    lam = K_B_SI * T / (np.sqrt(2) * np.pi * d * d * p)
    return dict(vbar=vbar, DK=DK, lam=lam, Kn=lam / w)


def s_for_coverage(AR, SC=0.9):
    """The sticking coefficient at which 1/cosh(AR sqrt(1.5 s)) = SC, by brentq (log s as the unknown)."""
    f = lambda ls: step_coverage(thiele_modulus(AR, np.exp(ls))) - SC
    return float(np.exp(brentq(f, np.log(1e-12), np.log(1.0), xtol=1e-15, rtol=8.9e-16)))


def s_for_coverage_formula(AR, SC=0.9):
    """arccosh(1/SC)^2 / (1.5 AR^2)."""
    return np.arccosh(1 / SC) ** 2 / (1.5 * AR * AR)


# ------------------------------------------------------------------------------------------------ option B
def molar_volumes(rho_si=2.329, rho_ox=2.21, M_si=28.0855, M_ox=60.0843):
    """cm^3/mol of Si and SiO2 and their ratio (the 0.44 of X = 0.44 (x_ox - x_i))."""
    v_si, v_ox = M_si / rho_si, M_ox / rho_ox
    return v_si, v_ox, v_si / v_ox


def segregation_ratio(m):
    """r = 1/(0.44 m): the boron concentration entering the oxide per unit concentration in the consumed silicon."""
    return 1.0 / (0.44 * m)


def similarity_coefficients(eta0, m):
    """(r, g, A, c_i/C_B) of c = C_B (1 + A erfc(x / (2 sqrt(D t)))) ahead of X = alpha sqrt(t)."""
    r = segregation_ratio(m)
    g = SQRT_PI * eta0 * (1 - r)
    A = g / (np.exp(-eta0 * eta0) - g * erfc(eta0))
    return r, g, A, 1 + A * erfc(eta0)


# ------------------------------------------------------------------------------------------------ Richardson
def observed_order(q1, q2, q3):
    """p = log2((q1 - q2)/(q2 - q3)) for three results on grids refined by 2."""
    return float(np.log2((q1 - q2) / (q2 - q3)))


def richardson(q2, q3, p):
    """q3 + (q3 - q2)/(2^p - 1)."""
    return float(q3 + (q3 - q2) / (2.0**p - 1))


def orders(errors):
    """Observed orders log2(e_k / e_{k+1}) of a sequence on grids refined by 2."""
    e = np.asarray(errors, float)
    return np.log2(e[:-1] / e[1:])
