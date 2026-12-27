"""Week 9, option A, Task A2: the trench cross-section resolved with P1 finite elements (lecture notes §10.3).

Half a trench, lengths in units of the width w: [0, 1/2] x [0, AR]. Laplace's equation for the precursor (constant
Knudsen diffusivity), the reaction on the sidewall x = 1/2 as a Robin condition dc/dn = -k c with k = 0.75 s
(the wall flux s vbar n / 4 over D_K / w = w vbar / 3), c = 1 on the opening y = 0, zero flux on the centre line x = 0
and on the bottom y = AR. Weak form: int grad u . grad v + k int_wall u v ds = 0, assembled by scikit-fem
(MeshTri.init_tensor, ElementTriP1, Basis and FacetBasis with intorder = 4); the opening values are imposed with
condense. The inflow is the sum of the reactions (A u)_i at the Dirichlet nodes, which equals the total wall
reaction k int_wall u ds because the constants are in the null space of the Laplacian part.

The averaged one-dimensional model of the same trench is c'' = 2k c on [0, AR], so phi = AR sqrt(1.5 s) and the
1D inflow through the half width is (1/2)(phi/AR) tanh(phi). Across the width the 2D profile is a parabola: the
centre is higher than the wall by Bi_w / 2 with Bi_w = k / 2 = 3s/8 (§10.3), and to first order in Bi_w the wall
value differs from the 1D value by phi tanh(phi) Bi_w / 6 - Bi_w / 3.

Both models take D_K = w vbar/3, the value of a circular pore, and a floor that does not react; this comparison tests
the averaging over the width, not those two simplifications. trench(..., floor=True) lets the floor react.
"""
from __future__ import annotations

import numpy as np
from skfem import Basis, BilinearForm, ElementTriP1, FacetBasis, MeshTri, asm, condense, solve
from skfem.helpers import dot, grad

from hand_calculations import thiele_modulus, wall_biot


@BilinearForm
def laplace(u, v, w):
    return dot(grad(u), grad(v))


@BilinearForm
def wall_mass(u, v, w):
    return u * v


def trench(nx, ny, s, AR=10.0, floor=False):
    """Solve on an nx x ny tensor mesh of [0, 1/2] x [0, AR]. Returns a dict of the values compared in Task A2.
    floor=True puts the Robin condition of the sidewall on the floor y = AR as well."""
    m = MeshTri.init_tensor(np.linspace(0, 0.5, nx + 1), np.linspace(0, AR, ny + 1))
    e = ElementTriP1()
    basis = Basis(m, e, intorder=4)
    reacting = lambda x: np.isclose(x[0], 0.5) | (floor & np.isclose(x[1], AR))
    wall = FacetBasis(m, e, facets=m.facets_satisfying(reacting, boundaries_only=True), intorder=4)
    k = 0.75 * s
    A = asm(laplace, basis) + k * asm(wall_mass, wall)
    D = m.nodes_satisfying(lambda p: np.isclose(p[1], 0.0))
    u = np.zeros(basis.N)
    u[D] = 1.0
    u = solve(*condense(A, np.zeros(basis.N), x=u, D=D))
    inflow = abs(float(np.sum((A @ u)[D])))

    x, y = m.p
    on_wall = np.isclose(x, 0.5)
    order = np.argsort(y[on_wall])
    y_wall = y[on_wall][order]
    c_wall = u[on_wall][order]
    phi = thiele_modulus(AR, s)
    c1d = np.cosh(phi * (1 - y_wall / AR)) / np.cosh(phi)
    bottom_wall = float(u[np.flatnonzero(np.isclose(x, 0.5) & np.isclose(y, AR))[0]])
    bottom_centre = float(u[np.flatnonzero(np.isclose(x, 0.0) & np.isclose(y, AR))[0]])
    inflow_1d = 0.5 * (phi / AR) * np.tanh(phi)
    return dict(nx=nx, ny=ny, s=s, phi=phi, sc_1d=float(1 / np.cosh(phi)), bottom_wall=bottom_wall,
                bottom_centre=bottom_centre, max_wall_vs_1d=float(np.max(np.abs(c_wall - c1d))),
                inflow=inflow, inflow_ratio=inflow / inflow_1d if inflow_1d else float("nan"), y_wall=y_wall, c_wall=c_wall,
                wall_reaction=float(k * np.sum(asm(wall_mass, wall) @ u)))


def cross_section_estimate(s):
    """(centre - wall)/wall at the bottom to first order: Bi_w / 2 = 3s/16."""
    return wall_biot(s) / 2


def wall_vs_1d_estimate(s, AR=10.0):
    """(2D wall SC)/(1D SC) - 1 to first order in Bi_w: phi tanh(phi) Bi_w/6 - Bi_w/3."""
    phi = thiele_modulus(AR, s)
    b = wall_biot(s)
    return phi * np.tanh(phi) * b / 6 - b / 3
