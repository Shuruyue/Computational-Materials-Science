"""Week 7, Task 0 step 4 and Task 4: two-step boron diffusion (lecture notes §0.3, §0.5, §8.5, §8.9–8.10).

Boron in silicon, intrinsic D = 0.797 exp(-3.46 eV / kT) cm^2/s (0.037 + 0.76 for the neutral and the positively
charged vacancy, Fair's values as given in lecture notes §8.9), surface concentration Cs = 1e20 cm^-3, background
C_B = 1e15 cm^-3. Predeposition at 950 C for 30 min (surface held at Cs), drive-in at 1100 C for 60 min (surface
closed). D is held constant, as the assignment asks; at Cs, far above the intrinsic carrier density (about 5e18 cm^-3
at 950 C), the real D is larger. Lengths in um and times in s in the numerical part (D in um^2/s); doses in
cm^-2 = Cs sum h_j u_j 1e-4 with u = c / Cs.

Exact solutions:
  predeposition  u = erfc(x / (2 sqrt(D1 t1))), dose Q = 2 Cs sqrt(D1 t1 / pi), cell averages from
                 int_0^z erfc = z erfc z - e^{-z^2}/sqrt(pi) + 1/sqrt(pi) (§0.1);
  drive-in       c(x) = (2 Cs / pi) int_0^beta exp(-alpha^2 (1 + u^2)) / (1 + u^2) du,
                 alpha = x / (2 sqrt(D1 t1 + D2 t2)), beta = sqrt(D1 t1 / (D2 t2))  (§8.10),
                 checked against the image-method convolution of the erfc with the heat kernel.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfc

from fvm import FVProblem, centres, dirichlet_T, integrate, stretched_faces, widths
from oxidation import kT

D0, EA = 0.797, 3.46              # cm^2/s, eV
CS, CB = 1e20, 1e15               # cm^-3
T1_C, T1 = 950, 1800.0            # predeposition: C, s
T2_C, T2 = 1100, 3600.0           # drive-in
L, BETA_GRID = 4.0, 4.5           # um; stretching
NSTEPS = 200
CM2_TO_UM2 = 1e8
UM_TO_CM = 1e-4
SQRT_PI = np.sqrt(np.pi)


def D_boron(T_C):
    """cm^2/s."""
    return D0 * np.exp(-EA / kT(T_C))


D1_CM2 = D_boron(T1_C)
D2_CM2 = D_boron(T2_C)
D1 = D1_CM2 * CM2_TO_UM2          # um^2/s
D2 = D2_CM2 * CM2_TO_UM2
S1 = np.sqrt(D1 * T1)             # um: sqrt(D1 t1)
S2 = np.sqrt(D2 * T2)
BETA = S1 / S2                    # sqrt(D1 t1 / (D2 t2))
Q_EXACT = 2 * CS * S1 * UM_TO_CM / SQRT_PI          # cm^-2


# ------------------------------------------------------------------------------------------------ exact values
def predep_profile(x, s=S1):
    return erfc(np.asarray(x, float) / (2 * s))


def int_erfc_tail(z):
    """J(z) = int_z^inf erfc = e^{-z^2}/sqrt(pi) - z erfc(z) (so int_0^z erfc = 1/sqrt(pi) - J(z))."""
    z = np.asarray(z, float)
    return np.exp(-z * z) / SQRT_PI - z * erfc(z)


def predep_cell_averages(faces, s=S1):
    """Exact cell averages of erfc(x / (2s)): (2s/h_j) [J(z_{j-1/2}) - J(z_{j+1/2})]."""
    J = int_erfc_tail(np.asarray(faces) / (2 * s))
    return 2 * s * (J[:-1] - J[1:]) / np.diff(faces)


def predep_junction(s=S1):
    """erfc(x/(2s)) = C_B/Cs by brentq."""
    return brentq(lambda x: erfc(x / (2 * s)) - CB / CS, 0.0, 20 * s, xtol=1e-15, rtol=1e-15)


def drivein_profile(x, s1=S1, s2=S2):
    """u = c/Cs after the drive-in: (2/pi) int_0^beta exp(-alpha^2 (1 + w^2)) / (1 + w^2) dw (§8.10)."""
    beta = s1 / s2
    out = []
    for xx in np.atleast_1d(np.asarray(x, float)):
        alpha2 = xx * xx / (4 * (s1 * s1 + s2 * s2))
        val, _ = quad(lambda w: np.exp(-alpha2 * (1 + w * w)) / (1 + w * w), 0.0, beta, epsabs=0.0, epsrel=1e-13,
                      limit=200)
        out.append(2 / np.pi * val)
    return np.array(out) if np.ndim(x) else out[0]


def drivein_surface(s1=S1, s2=S2):
    return 2 / np.pi * np.arctan(s1 / s2)


def drivein_convolution(x, s1=S1, s2=S2):
    """The same profile by the image method: int_0^inf erfc(xi/(2 s1)) [G(x - xi) + G(x + xi)] dxi with G the heat
    kernel of variance 2 s2^2, integrated where the erfc is not negligible (xi < 24 s1, erfc(12) ~ 1e-64)."""
    var4 = 4 * s2 * s2
    norm = 1 / np.sqrt(np.pi * var4)
    f = lambda xi: erfc(xi / (2 * s1)) * (np.exp(-(x - xi) ** 2 / var4) + np.exp(-(x + xi) ** 2 / var4)) * norm
    edges = np.linspace(0.0, 24 * s1, 13)
    return sum(quad(f, a, b, epsabs=0.0, epsrel=1e-13, limit=200)[0] for a, b in zip(edges[:-1], edges[1:]))


def gauss_surface(Q=Q_EXACT, s2=S2):
    """Q / sqrt(pi D2 t2) in cm^-3."""
    return Q / (SQRT_PI * s2 * UM_TO_CM)


def gauss_junction(s2=S2):
    """2 sqrt(D2 t2) sqrt(ln(C0 / C_B)) in um."""
    return 2 * s2 * np.sqrt(np.log(gauss_surface(s2=s2) / CB))


def exact_junction():
    """c(x) = C_B from the §8.10 integral, by brentq (um)."""
    return brentq(lambda x: drivein_profile(x) - CB / CS, 0.1, 3.0, xtol=1e-14, rtol=1e-15)


# ------------------------------------------------------------------------------------------------ finite volumes
def grid(N, beta=BETA_GRID):
    faces = stretched_faces(N, L, beta)
    return faces, widths(faces), centres(faces)


def predep_problem(faces, D=D1):
    h = widths(faces)
    T = np.zeros(len(faces))
    T[1:-1] = D / np.diff(centres(faces))
    T[0] = dirichlet_T(D, h[0])                 # c = Cs on the surface face
    return FVProblem(h, T, cL=1.0, cR=0.0)


def drivein_problem(faces, D=D2):
    h = widths(faces)
    T = np.zeros(len(faces))
    T[1:-1] = D / np.diff(centres(faces))
    return FVProblem(h, T)                      # both ends closed


def dose(u, h):
    """cm^-2."""
    return CS * float(np.dot(h, u)) * UM_TO_CM


def two_step(N, beta=BETA_GRID, rannacher_drive=True):
    """Predeposition then drive-in, 200 CN steps each with a Rannacher start (optionally none for the drive-in).
    Returns a dict of the profiles, doses and fluxes."""
    faces, h, xc = grid(N, beta)
    pre = predep_problem(faces)
    r1 = integrate(pre, np.zeros(N), T1, NSTEPS, theta=0.5, rannacher=True)
    u1 = r1.c
    drv = drivein_problem(faces)
    r2 = integrate(drv, u1, T2, NSTEPS, theta=0.5, rannacher=rannacher_drive)
    u2 = r2.c
    return dict(faces=faces, h=h, xc=xc, u1=u1, u2=u2,
                dose1=dose(u1, h), flux_in=CS * r1.inflow[-1] * UM_TO_CM, dose2=dose(u2, h))


def junction_numeric(xc, u):
    """Depth where c = C_B, by linear interpolation of ln c between the two cell centres around it."""
    c = CS * np.asarray(u)
    j = int(np.nonzero(c < CB)[0][0])
    x0, x1 = xc[j - 1], xc[j]
    l0, l1 = np.log(c[j - 1]), np.log(c[j])
    return x0 + (np.log(CB) - l0) * (x1 - x0) / (l1 - l0)
