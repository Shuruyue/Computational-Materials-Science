"""Week 8, Task 0 step 6 and Task 4: Joule heating of a copper line in SiO2 (lecture notes §9.9).

Half a period, x in [0, 2] um, y in [0, 1.5] um; copper in 0 <= x <= 0.5, 0.5 <= y <= 1.0. k = 1.4 (SiO2) and
390 W/(m K) (Cu), q = j^2 rho with j = 5 MA/cm^2 and rho = 2.2 uOhm cm in the copper only. The silicon below is at
dT = 0 (y = 0); the other three sides have zero flux (symmetry or insulation). Lengths in um: k in W/(um K) (x 1e-6),
q in W/um^3 (x 1e-18), temperature rises in K. The structured mesh (MeshTri.init_tensor) has grid lines on the
material boundaries x = 0.5, y = 0.5, 1.0 and spacing h = 0.25/r um; each element takes the material of its centroid.

The heat leaving through the bottom is computed two ways: the reaction -(A T - b) summed over the Dirichlet nodes
(equal to the total source to round-off, because the hat functions sum to 1) and the gradient k dT/dy of the bottom
elements times the edge length (first order).

The resistivity is held at 2.2 uOhm cm, the lecture notes' value for a thin copper film; with +0.4% per K (§9.9) it
would be about twice that at a test temperature of 300 C, and q and dT with it.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from skfem import Basis, BilinearForm, ElementTriP1, LinearForm, MeshTri, asm, condense, solve
from skfem.helpers import dot, grad

J = 5e10                      # A/m^2 (5 MA/cm^2)
RHO = 2.2e-8                  # Ohm m (2.2 uOhm cm)
Q_SI = J**2 * RHO             # W/m^3
Q = Q_SI * 1e-18              # W/um^3
K_OX, K_LOWK, K_CU = 1.4, 0.3, 390.0          # W/(m K)
WIDTH, HEIGHT = 2.0, 1.5      # um (half period)
CU_X, CU_Y = (0.0, 0.5), (0.5, 1.0)
LINE_W, LINE_T, OX_BELOW = 1.0, 0.5, 0.5      # um: full line width, thickness, SiO2 below
HEAT_HALF = Q * 0.5 * 0.5     # W/um: heat of the half line
P = 4 / 3                     # convergence order set by the 270-degree corner around a perfect conductor
KB = 8.617333262e-5


def heat_per_metre():
    """W/m of a whole line: q x width x thickness."""
    return Q_SI * LINE_W * 1e-6 * LINE_T * 1e-6


def one_d_estimate(k_ox=K_OX):
    """Heat straight down through the SiO2 below the line: q t d / k_ox (K)."""
    return Q_SI * LINE_T * 1e-6 * OX_BELOW * 1e-6 / k_ox


@BilinearForm
def conduction(u, v, w):
    return w.k * dot(grad(u), grad(v))


@LinearForm
def source(v, w):
    return w.q * v


def in_copper(xc, yc):
    return (xc >= CU_X[0]) & (xc <= CU_X[1]) & (yc >= CU_Y[0]) & (yc <= CU_Y[1])


def solve_line(r, k_ox=K_OX):
    """Returns a dict with the mesh, the nodal temperature rise, the reaction flux and the gradient flux."""
    h = 0.25 / r
    xs = np.linspace(0, WIDTH, round(WIDTH / h) + 1)
    ys = np.linspace(0, HEIGHT, round(HEIGHT / h) + 1)
    m = MeshTri.init_tensor(xs, ys)
    basis = Basis(m, ElementTriP1(), intorder=4)
    centroid = m.p[:, m.t].mean(axis=1)
    cu = in_copper(centroid[0], centroid[1])
    nq = basis.X.shape[1]
    k = np.where(cu, K_CU, k_ox)[:, None] * 1e-6 * np.ones((1, nq))
    q = np.where(cu, Q, 0.0)[:, None] * np.ones((1, nq))
    A = asm(conduction, basis, k=k)
    b = asm(source, basis, q=q)
    D = np.nonzero(np.abs(m.p[1]) < 1e-9)[0]
    T = solve(*condense(A, b, D=D))
    reaction = -(A @ T - b)[D].sum()
    # gradient flux through the bottom: k dT/dy of each bottom element times its edge length
    bf = m.boundary_facets()
    fy = m.p[1, m.facets[:, bf]]
    bottom = bf[np.all(np.abs(fy) < 1e-9, axis=0)]
    flux = 0.0
    for f in bottom:
        e = m.f2t[0, f]
        tri = m.t[:, e]
        x, y = m.p[0, tri], m.p[1, tri]
        M = np.column_stack([np.ones(3), x, y])
        coef = np.linalg.solve(M, T[tri])
        length = np.hypot(*np.diff(m.p[:, m.facets[:, f]], axis=1).ravel())
        flux += np.where(cu[e], K_CU, k_ox) * 1e-6 * coef[2] * length
    node_cu = in_copper(m.p[0], m.p[1])
    return dict(r=r, h=h, mesh=m, T=T, dofs=basis.N, tmax=T.max(), argmax=m.p[:, T.argmax()],
                cu_min=T[node_cu].min(), cu_max=T[node_cu].max(), reaction=reaction, grad_flux=flux,
                cu_elements=cu)


def convergence_table(values):
    """Successive differences, their ratios and the orders log2(ratio)."""
    v = np.asarray(values, float)
    d = np.diff(v)
    ratio = d[:-1] / d[1:]
    return d, ratio, np.log2(ratio)


def corner_order(k_ratio):
    """Convergence order 2s set by a corner where a conductor fills 90 degrees and the dielectric 270 degrees, for
    k_ratio = k_conductor / k_dielectric. Near the corner dT varies as r^s cos(s phi) in the conductor (phi from its
    diagonal) and as r^s cos(s (pi - phi)) in the dielectric; continuity of T and of the heat flux at phi = pi/4 gives
    k_ratio tan(s pi/4) + tan(3 s pi/4) = 0 with 2/3 < s <= 1. A perfect conductor has s = 2/3, order 4/3."""
    return 2 * brentq(lambda s: k_ratio * np.tan(s * np.pi / 4) + np.tan(3 * s * np.pi / 4), 2 / 3 + 1e-12, 1 + 1e-9, xtol=1e-15)


def richardson(fine, coarse, p=P, ratio=2.0):
    return fine + (fine - coarse) / (ratio**p - 1)


def black_factor(dT, Ea=0.9, T_C=300.0):
    """Lifetime factor exp(Ea dT / (k T^2)) of Black's law for a temperature rise dT at T."""
    T = T_C + 273.15
    return np.exp(Ea * dT / (KB * T * T))
