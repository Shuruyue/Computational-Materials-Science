"""Week 14: one boundary and one grain at a time (Tasks 1 and 2, lecture notes §15.2, §15.3, §15.5).

A boundary moves at v = -L kappa K whatever f is, so a circle obeys R^2 = R0^2 - 2 L kappa t. With the semi-implicit
step the velocity is divided by 1 + dt L kappa I2/I1, I1 = int Phi'^2, I2 = int Phi''^2 over the flat profile, which is
0.4 for the double well: kappa lap phi at the new time equals kappa lap (phi + dt phi_t) and phi_t = -v Phi'. Terms of
higher order in dt come with higher powers of the curvature.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

from allen_cahn import GAMMA, KAPPA, L_KIN, Grid, Stepper, energy, f_grains, grain_force

STEP_COEFFICIENT = 0.4                          # I2/I1 of tanh(x/sqrt 2)


def velocity_factor(dt):
    """Boundary velocity of the semi-implicit scheme relative to -L kappa K."""
    return 1 / (1 + STEP_COEFFICIENT * dt * L_KIN * KAPPA)


# ------------------------------------------------------------------------------------------------ circle
def shrinking_circle(R0, N, dt, every, dx=1.0, model="double well"):
    """(t, R) of a circular grain, R from the integral of (1 + phi)/2 or of eta_1; to t = R0^2/2 or R < 0.2 R0."""
    grid = Grid(N, dx)
    x = grid.x() - grid.L / 2
    phi = np.tanh((R0 - np.sqrt(x[:, None] ** 2 + x[None, :] ** 2)) / np.sqrt(2))
    if model == "double well":
        eh, step = grid.forward(phi), Stepper(grid, dt)
        area = lambda eh: (eh[0, 0].real + grid.points) / 2 * grid.cell
    elif model == "two order parameters":
        eh, step = grid.forward(np.stack([(1 + phi) / 2, (1 - phi) / 2])), Stepper(grid, dt, grain_force)
        area = lambda eh: eh[0, 0, 0].real * grid.cell
    else:
        raise ValueError(model)
    per = round(every / dt)
    t, R = [0.0], [np.sqrt(area(eh) / np.pi)]
    while t[-1] < 0.5 * R0**2 - 1e-9 and R[-1] > 0.2 * R0:
        eh = step.run(eh, per)
        t.append(len(t) * per * dt)
        R.append(np.sqrt(max(area(eh), 0.0) / np.pi))
    return np.array(t), np.array(R)


def radius_slope(t, R, R0, low=0.3, high=0.9):
    """(slope, intercept) of R^2 against t over low R0 < R < high R0."""
    use = (R > low * R0) & (R < high * R0)
    return tuple(float(v) for v in np.polyfit(t[use], R[use] ** 2, 1))


# ------------------------------------------------------------------------------------------------ flat grain boundary
def interpolant(values, grid):
    """The trigonometric polynomial through the values at the cell centres of a 1D grid, as a function of x."""
    k, weighted = grid.kabs, grid.weight * grid.forward(values) / grid.N
    return lambda x: float(np.sum(weighted * np.exp(1j * k * (x - grid.dx / 2))).real)


def grain_boundary(gamma=GAMMA, N=400, dx=0.2, dt=0.2, steps=40000):
    """Two flat boundaries between eta_1 and eta_2 relaxed in one dimension, at x = L/4 (eta_1 rising) and 3L/4."""
    grid = Grid(N, dx, dim=1)
    x, L = grid.x(centred=True), grid.L
    s = 0.25 * (1 + np.tanh(x - L / 4)) * (1 + np.tanh(3 * L / 4 - x))
    force, density = (lambda e: grain_force(e, gamma)), (lambda e: f_grains(e, gamma))
    eh = Stepper(grid, dt, force).run(grid.forward(np.stack([s, 1 - s])), steps)
    eta = grid.inverse(eh)
    F = energy(eh, grid, density, eta)
    eta1, total = interpolant(eta[0], grid), interpolant(np.sum(eta, axis=0), grid)
    x10, x90 = (brentq(lambda v: eta1(v) - level, L / 4 - 8, L / 4 + 8, xtol=1e-12) for level in (0.1, 0.9))
    return dict(sigma=F / 2, bulk_share=float(np.sum(density(eta))) * dx / F, sum_at_centre=total(L / 4), width=x90 - x10,
                x=x, eta=eta)


def boundary_problem(gamma=GAMMA, X=16.0):
    """The same boundary without time steps: kappa eta_i'' = df/deta_i on 0 < x < X with eta_1(x) = eta_2(-x), solved as
    a boundary-value problem. Returns (sigma_gb, eta_1 + eta_2 in the centre, 10-90 % width)."""
    def equations(x, y):
        return np.vstack([y[2:4], grain_force(y[:2], gamma) / KAPPA, f_grains(y[:2], gamma) + 0.5 * KAPPA * np.sum(y[2:4] ** 2, axis=0)])

    def ends(a, b):
        return np.array([a[0] - a[1], a[2] + a[3], a[4], b[0] - 1, b[1]])
    x = np.linspace(0, X, 200)
    s, ds = 0.5 * (1 + np.tanh(x / np.sqrt(2))), 0.5 / np.sqrt(2) / np.cosh(x / np.sqrt(2)) ** 2
    r = solve_bvp(equations, ends, x, np.vstack([s, 1 - s, ds, -ds, 0 * x]), tol=1e-10, max_nodes=100_000)
    if not r.success:
        raise RuntimeError(r.message)
    x90, x10 = brentq(lambda v: r.sol(v)[0] - 0.9, 0, X, xtol=1e-12), brentq(lambda v: r.sol(v)[1] - 0.1, 0, X, xtol=1e-12)
    return float(2 * r.y[4, -1]), float(2 * r.y[0, 0]), x90 + x10                    # eta_1(-x10) = eta_2(x10) = 0.1
