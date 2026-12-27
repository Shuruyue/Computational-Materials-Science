"""Week 10, Task 4: miscibility gaps of real alloys (lecture notes §11.4, §11.7, §11.8).

InGaN: a symmetric regular solution with Omega = 5.98 kcal/mol (Ho and Stringfellow, Appl. Phys. Lett. 69, 2701
(1996)). Au–Ni: two Redlich–Kister coefficients fitted to the critical point (x_c, T_c) = (0.730, 1089.5 K) of a
CALPHAD assessment (Wang, Lu, Sundman, Su, Calphad 29, 263 (2005)), against a regular solution with the same T_c.
The fit uses one point of the phase diagram; far below T_c it is an extrapolation, and AUNI_DIAGRAM shows how far
off it is.
"""
from __future__ import annotations

import numpy as np

from regular_solution import (KCAL, R, binodal_symmetric, critical_quadratic, critical_temperature_regular,
                              inverse_critical, spinodal_regular)
from statmech import ISING_3D_SC

OMEGA_INGAN = 5.98 * KCAL          # J/mol
TC_HO_STRINGFELLOW = 1523.0        # K, their own critical temperature, as quoted in arXiv:cond-mat/0607051
TC_MONTE_CARLO_INGAN = 1550.0      # K, Monte Carlo (valence force field): Adhikari, Kofke, J. Appl. Phys. 95, 6129 (2004)
SOLUBILITY_HS_800C = 0.06          # Ho and Stringfellow: below 6% at 800 C
AUNI_CRITICAL = (0.730, 1089.5)    # (x_Ni, K)
# x_Ni of the Au-rich and the Ni-rich phase at T (deg C) in the diagram of the same assessment, as read from it by
# Collette, Wu, Rack, J. Alloys Compd. 793, 695 (2019)
AUNI_DIAGRAM = {300: (0.02, 0.995), 600: (0.22, 0.96)}
K0 = 273.15


def ingan_table(temps_C=(600, 700, 800, 900, 1000)):
    """(T in C, binodal x, spinodal x) on the GaN side."""
    out = []
    for TC in temps_C:
        T = TC + K0
        out.append((TC, binodal_symmetric(OMEGA_INGAN, T)[0], spinodal_regular(OMEGA_INGAN, T)[0]))
    return out


def spinodal_T(Omega, x):
    """Spinodal temperature of a regular solution at composition x: 2 Omega x(1 - x)/R."""
    return 2 * Omega * x * (1 - x) / R


def binodal_T(Omega, x):
    """Temperature at which x lies on the symmetric binodal: Omega(1 - 2x) = RT ln((1 - x)/x)."""
    return Omega * (1 - 2 * x) / (R * np.log((1 - x) / x))


def auni_coefficients():
    """L0, L1 from the critical point, and the forward check of the critical point."""
    L0, L1 = inverse_critical(*AUNI_CRITICAL)
    s, x, T = critical_quadratic(L0, L1)
    return L0, L1, x, T


def auni_regular_omega():
    return 2 * R * AUNI_CRITICAL[1]


def mean_field_omega_ratio(z=6, exact=ISING_3D_SC):
    """Omega = 2R T_c assumes kT_c = zJ; the true J from the exact kT_c/J is larger: J_mf / J_true = exact / z."""
    return exact / z


def ingan_Tc():
    return critical_temperature_regular(OMEGA_INGAN)
