"""Week 14: what the finite width of the boundaries adds to motion by curvature (Tasks 2 and 4, lecture notes §15.3, §15.6).

Both corrections have no free parameter and vanish as width/size -> 0.

Circle. The expansion of phi_t = L (kappa lap phi - f') about phi = Phi(r - R) in powers of 1/R gives
    dR/dt = -(L kappa/R) (1 + C kappa/R^2),    C = int x^2 Phi'^2 / int Phi'^2 = (pi^2 - 6)/6    (kappa = 1),
and the radius from the area, R_A^2 = int (1 + phi) r dr, is R_A^2 = R^2 + pi^2/6.

Triple junction. A moving pattern loses the energy (1/L) int sum_i (d eta_i/dt)^2 per unit time. Three boundaries overlap
at a junction, so a junction with the velocity U loses less than three boundaries that end in a point would, by
-J U^2/L with J = (1/2) [int sum_i |grad eta_i|^2 - (sigma_gb/kappa) x length] < 0. In two dimensions kappa J is also the
excess energy of the junction at rest (scaling x changes only int f, so int f has no excess). The balance of forces at
the junction is then sum_b t_b = j U/(L kappa), j = kappa J/sigma_gb, with t_b the unit vectors along the boundaries: a
junction that moves into a grain opens the angle of that grain beyond 120 degrees by -(2/sqrt 3) j U/(L kappa). For a
regular grain that shrinks (n < 6) or grows (n > 6) without changing its shape, A = g rho^2 with the corners at the
distance rho, this gives
    dA/dt = (pi/3) L kappa (n - 6) (1 + b_n/sqrt A),    b_n = -n j/sqrt(3 g).
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from allen_cahn import Grid, Stepper, energy, f_grains, grain_force
from growth_runs import start
from single_grains import velocity_factor

CURVATURE_COEFFICIENT = (np.pi**2 - 6) / 6
AREA_OFFSET = np.pi**2 / 6                              # R_A^2 - R^2
SIGMA_GB = np.sqrt(2) / 3                               # gamma = 1.5


def circle_radius(t, R0, dt=0.0):
    """R_A(t) of the circle phi = tanh((R0 - r)/sqrt 2): R^2 - R0^2 - C ln[(R^2 + C)/(R0^2 + C)] = -2 velocity_factor t."""
    c, s0, v = CURVATURE_COEFFICIENT, float(R0) ** 2, 2 * velocity_factor(dt)

    def square(time):
        left = lambda s: s - s0 - c * np.log((s + c) / (s0 + c)) + v * time
        return brentq(left, 0, s0 + 1, xtol=1e-12) if left(0) < 0 else np.nan          # nan: the circle has vanished
    return np.sqrt(np.array([square(time) for time in np.atleast_1d(t)]) + AREA_OFFSET)


def junction_energy(N=96, dx=0.5, dt=0.5, steps=3000):
    """(j from the energy, j from the gradient term, max |d eta/dt|) of the triple junctions of a network at rest.

    Four grains as a 2 x 2 brick wall relax to straight boundaries that meet at 120 degrees in 8 points; in the periodic
    box of side L their length is (2 + sqrt 3) L.
    """
    grid = Grid(N, dx)
    x, L = grid.x(centred=True), grid.L
    X, Y = np.meshgrid(x, x, indexing="ij")
    row = (Y > L / 2).astype(int)
    step = Stepper(grid, dt, grain_force)
    eh = step.run(start(grid, 2 * row + ((X + row * L / 4) % L > L / 2), 4), steps)
    eta = grid.inverse(eh)
    F, bulk = energy(eh, grid, f_grains, eta), float(np.sum(f_grains(eta))) * grid.cell
    length = (2 + np.sqrt(3)) * L
    rate = float(np.max(np.abs(grid.inverse(step(eh)) - eta))) / dt
    return (F / SIGMA_GB - length) / 8, (2 * (F - bulk) / SIGMA_GB - length) / 16, rate


def regular_shape(n):
    """g = A/rho^2 of the regular n-sided grain that shrinks (n < 6) or grows (n > 6) without changing its shape, with 120
    degrees at each corner and straight boundaries leaving the corners outwards.

    Its sides have the curvature K = q (r . normal), q < 0 for a growing grain. Half a side is integrated from its middle,
    at distance 1 from the centre, to the polar angle pi/n; q is such that the tangent there makes 60 degrees with the
    radius.
    """
    def end(q):
        slope = lambda s, y: [np.cos(y[2]), np.sin(y[2]), q * (y[0] * np.sin(y[2]) - y[1] * np.cos(y[2]))]
        corner = lambda s, y: np.arctan2(y[1], y[0]) - np.pi / n
        corner.terminal = True
        return solve_ivp(slope, (0, 10), [1, 0, np.pi / 2], events=corner, rtol=1e-11, atol=1e-12).y[:, -1]
    q = brentq(lambda q: end(q)[2] - (np.pi / n + np.pi / 3), *((0, 2) if n < 6 else (-2, 0)), xtol=1e-13)
    x, y, _ = end(q)
    return np.pi / 6 * (6 - n) / q / (x * x + y * y)                        # A from int K ds = q int (r . normal) ds = 2 q A


def junction_coefficient(n, j):
    """b_n of dA/dt = (pi/3) L kappa (n - 6) (1 + b_n/sqrt A) for a regular grain."""
    return -n * j / np.sqrt(3 * regular_shape(n))
