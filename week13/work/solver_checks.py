"""Week 13: the runs that test the solver (Tasks 1 and 2, lecture notes §14.2–14.4)."""
from __future__ import annotations

import numpy as np

from spectral_ch import KAPPA, M_MOB, SIGMA, Grid, Stepper, chemical_potential, energy, fprime, noise_field, two_interfaces


def mode_amplification(m, n, dt, T=20.0, N=64, a0=1e-10):
    """Growth a(T)/a0 of c = a0 cos(kx x) cos(ky y), (kx, ky) = 2 pi (m, n)/L, and the number of steps."""
    grid = Grid(N)
    x = 2 * np.pi * np.arange(N) / N
    ch0 = grid.forward(a0 * np.cos(m * x)[:, None] * np.cos(n * x)[None, :])
    nsteps = round(T / dt)
    ch = Stepper(grid, dt).run(ch0, nsteps)
    return float((ch[m, n] / ch0[m, n]).real), nsteps


# ------------------------------------------------------------------------------------------------ the flat interface
def relax(c, grid, dt, tol=None, min_time=0.0, max_steps=1_000_000, check=100):
    """Step for min_time at least and until the standard deviation of mu is below tol; raises if that does not happen.

    One step changes c_hat by -dt M k^2 mu_hat/(1 + ...), so round-off of c_hat (about 1e-16) hides any mu_hat below about
    1e-16/(dt M k^2), which is 2e-14/dt for the longest wave in a box of 80: the default tolerance is 5e-14/dt.
    Returns (c_hat, number of steps, standard deviation of mu).
    """
    tol = 5e-14 / dt if tol is None else tol
    ch, step = grid.forward(c), Stepper(grid, dt)
    spread = np.inf
    for n in range(check, max_steps + 1, check):
        ch = step.run(ch, check)
        spread = float(np.std(chemical_potential(ch, grid)))
        if spread < tol and n * dt >= min_time:
            return ch, n, spread
    raise RuntimeError(f"no equilibrium after {max_steps} steps: std of mu = {spread:.1e}, wanted {tol:.1e}")


def flat_interface(N, symbol="spectral", dt=0.5, L=80.0):
    """Task 1(c): two flat interfaces relaxed with the time stepping, against the tanh profile they start from.

    The plateaus come to equilibrium by diffusion over the box, with the time constant (L/2 pi)^2/(M f''(1)), 81 for L = 80.
    At small dx the start is so close to equilibrium that mu passes the test long before that: six time constants at least.
    """
    grid = Grid(N, L / N, dim=1, symbol=symbol)
    c0 = two_interfaces(grid)
    ch, steps, spread = relax(c0, grid, dt, min_time=6 * (L / (2 * np.pi)) ** 2 / (M_MOB * 2))
    c = grid.inverse(ch)
    return dict(dx=grid.dx, c=c, error=float(np.max(np.abs(c - c0))), F_minus_2sigma=energy(ch, grid, c) - 2 * SIGMA,
                steps=steps, std_mu=spread)


def equilibrium(N, symbol="spectral", L=80.0, tol=1e-13, max_iter=30):
    """The same discrete equilibrium without time steps: Newton on f'(c) - kappa lap c = 0.

    The iterates are even about x = L/2 and odd about x = L/4, as the solution is; this leaves out the rigid
    translation of the profile, which costs no energy and would make the Newton matrix singular.
    """
    grid = Grid(N, L / N, dim=1, symbol=symbol)

    def symmetric(v):
        return 0.25 * (v + v[::-1] - np.roll(v, N // 2) - np.roll(v[::-1], N // 2))

    def minus_lap(v):
        return grid.inverse(grid.k2 * grid.forward(v))

    matrix = KAPPA * np.array([minus_lap(e) for e in np.eye(N)]).T
    c = symmetric(two_interfaces(grid))
    for _ in range(max_iter):
        residual = fprime(c) + KAPPA * minus_lap(c)
        step = symmetric(np.linalg.lstsq(np.diag(3 * c * c - 1) + matrix, -residual, rcond=1e-7)[0])
        c = c + step
        if np.max(np.abs(step)) < tol:
            return grid, c
    raise RuntimeError(f"Newton did not converge: last step {np.max(np.abs(step)):.1e}")


def truncation_error(N, symbol="spectral", L=80.0):
    """max|c_N - c| at the points of the N grid, with the spectral equilibrium on 3N points (which contains them) as c."""
    return float(np.max(np.abs(equilibrium(N, symbol, L)[1] - equilibrium(3 * N, "spectral", L)[1][1::3])))


def derivative(c, grid):
    return grid.inverse(2j * np.pi * np.fft.rfftfreq(grid.N, grid.dx) * grid.forward(c))


def with_total(c, total, grid):
    """An equilibrium c of total amount 0 with both interfaces moved so that the total is `total`.

    The jump of c is 2 and there are two interfaces, so each moves by total/4 (to first order in this shift).
    """
    return c + total / 4 * np.abs(derivative(c, grid))


def translation_part(c, reference, grid):
    """Split c - reference into a rigid shift s (c = reference(x + s)) and the rest; returns (s, max|rest|)."""
    slope = derivative(reference, grid)
    d = c - reference
    s = float(np.dot(d, slope) / np.dot(slope, slope))
    return s, float(np.max(np.abs(d - s * slope)))


def stripes(N=128, dx=0.5):
    """Task 1(d): the tanh stripe pattern of period L = N dx (one period in the box), constant along the second axis."""
    grid = Grid(N, dx)
    c = np.repeat(two_interfaces(Grid(N, dx, dim=1))[:, None], N, axis=1)
    return grid, grid.forward(c)


# ------------------------------------------------------------------------------------------------ time steps
def forming_pattern(dt, T=60.0, N=64):
    """Task 2(b): the pattern at t = T from three modes of amplitude 0.05, without random numbers."""
    grid = Grid(N)
    x = 2 * np.pi * np.arange(N) / N
    X, Y = np.meshgrid(x, x, indexing="ij")
    c = 0.05 * (np.cos(5 * X) + np.cos(6 * Y)) + 0.05 * np.sin(4 * X + 5 * Y)
    nsteps = round(T / dt)
    if abs(nsteps * dt - T) > 1e-9 * T:
        raise ValueError(f"T = {T} is not a whole number of steps of {dt}")
    return grid.inverse(Stepper(grid, dt).run(grid.forward(c), nsteps))


def separated_state(N=128, seed=3, dt=0.1, T=300.0):
    """Task 2(c): the separated state from which the large steps start."""
    grid = Grid(N)
    return grid, Stepper(grid, dt).run(grid.forward(noise_field(N, 0.0, seed)), round(T / dt))


def after_steps(ch, grid, dt, nsteps, A=0.0):
    """nsteps steps, then two more: the largest change over one and over two steps, max|c| after nsteps, and F before the
    first and after every one of the nsteps steps."""
    step = Stepper(grid, dt, A)
    F = [energy(ch, grid)]
    for _ in range(nsteps):
        ch = step(ch)
        F.append(energy(ch, grid))
    c0 = grid.inverse(ch)
    ch1 = step(ch)
    c1, c2 = grid.inverse(ch1), grid.inverse(step(ch1))
    return dict(one_step=float(np.max(np.abs(c1 - c0))), two_steps=float(np.max(np.abs(c2 - c0))),
                max_abs=float(np.max(np.abs(c0))), F=np.array(F))


# ------------------------------------------------------------------------------------------------ curvature
def droplet(R, N, dt=0.5, dx=1.0):
    """A circular + domain of radius about R relaxed to equilibrium in an N x N box: (radius from the area, mu,
    plateau shift inside, plateau shift outside). Checks the Gibbs–Thomson relation of Task 0."""
    grid = Grid(N, dx)
    x = grid.x(centred=True) - grid.L / 2
    r = np.sqrt(x[:, None] ** 2 + x[None, :] ** 2)
    ch, _, _ = relax(np.tanh((R - r) / np.sqrt(2)), grid, dt, tol=1e-10)
    c = grid.inverse(ch)
    inside, outside = float(c[N // 2, N // 2]), float(c[0, 0])
    area = float(np.sum(c - outside)) * grid.cell / (inside - outside)
    return np.sqrt(area / np.pi), float(np.mean(chemical_potential(ch, grid))), inside - 1, outside + 1
