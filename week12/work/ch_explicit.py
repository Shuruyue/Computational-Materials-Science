"""Week 12: the Cahn–Hilliard equation c_t = (M mu_x)_x, mu = f'(c) - kappa c_xx, by explicit differences (lecture
notes §13.5–13.8).

Periodic grid (np.roll along the last axis, so several runs can be stacked in one array) with x_j = j dx (or
(j + 1/2) dx), the three-point Laplacian D2, one step
    mu = f'(c) - kappa D2 c,    c <- c + dt M D2 mu.
Each step changes sum c only by round-off (D2 sums to zero on a periodic grid). The total free energy is
F = sum_j [f(c_j) + (kappa/2) ((c_{j+1} - c_j)/dx)^2] dx, the discrete energy whose gradient is exactly mu. The amplitude
of mode m is 2|c_hat_m|/N (|c_hat_{N/2}|/N for the highest mode), and a growth rate is ln(a(T)/a0)/T with T the number of
steps times dt.

Long runs stop when max|c| > 1e3 (the explicit instability) inside np.errstate, so an overflow never prints a warning.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from free_energy import (KAPPA, binodal, f_dw, f1_dw, f1_rs_u, f2_rs, f_rs, f_rs_u, sigma_dw_exact, sigma_rs)
from linear_stability import dt_critical

M_MOB = 1.0
L_MAIN = 16 * 2 * np.pi * np.sqrt(2)          # 16 lambda_max of the double well at c0 = 0
N_MAIN = 256
BLOW_UP = 1e3


def grid(N, L, centred=False):
    dx = L / N
    x = (np.arange(N) + (0.5 if centred else 0.0)) * dx
    return x, dx


def laplacian(c, dx):
    return (np.roll(c, -1, axis=-1) - 2 * c + np.roll(c, 1, axis=-1)) / (dx * dx)


def chemical_potential(c, dx, fprime=f1_dw, kappa=KAPPA):
    return fprime(c) - kappa * laplacian(c, dx)


def step(c, dt, dx, fprime=f1_dw, M=M_MOB, kappa=KAPPA):
    return c + dt * M * laplacian(chemical_potential(c, dx, fprime, kappa), dx)


def run(c, nsteps, dt, dx, fprime=f1_dw, M=M_MOB, kappa=KAPPA):
    """nsteps explicit steps (no checks)."""
    c = np.array(c, float)
    for _ in range(nsteps):
        c = step(c, dt, dx, fprime, M, kappa)
    return c


def energy(c, dx, f=f_dw, kappa=KAPPA):
    grad = (np.roll(c, -1) - c) / dx
    return float(np.sum(f(c) + 0.5 * kappa * grad * grad) * dx)


def amplitude(c, m, c0=0.0):
    N = len(c)
    chat = np.fft.rfft(np.asarray(c, float) - c0)
    return float((1 if 2 * m == N else 2) * abs(chat[m]) / N)


def positive_regions(c):
    """Number of sign changes around the periodic grid, divided by 2."""
    s = np.signbit(c)
    return int(np.count_nonzero(s != np.roll(s, -1)) // 2)


def structure_peak(c, c0=0.0):
    """The mode m >= 1 with the largest |c_hat_m|^2."""
    p = np.abs(np.fft.rfft(np.asarray(c, float) - c0)) ** 2
    return int(np.argmax(p[1:]) + 1)


def noise_peaks(seeds, T, dt=0.005, scale=1e-3, N=N_MAIN, L=L_MAIN):
    """The structure-factor peak at time T of one double-well run from noise per seed, all runs stepped together."""
    _, dx = grid(N, L)
    c = run(np.array([noise(N, s, scale) for s in seeds]), round(T / dt), dt, dx)
    return np.array([structure_peak(v) for v in c])


def noise(N, seed, scale):
    """scale x standard normal numbers from default_rng(seed), mean removed."""
    r = np.random.default_rng(seed).standard_normal(N)
    return scale * (r - r.mean())


# ------------------------------------------------------------------------------------------------ growth rates
def single_mode_rate(m, a0, dt, nsteps, N=N_MAIN, L=L_MAIN, fprime=f1_dw, c0=0.0):
    """Start from c0 + a0 cos(k x), k = 2 pi m / L; returns ln(a(T)/a0)/T with T = nsteps dt."""
    x, dx = grid(N, L)
    k = 2 * np.pi * m / L
    c = run(c0 + a0 * np.cos(k * x), nsteps, dt, dx, fprime)
    return float(np.log(amplitude(c, m, c0) / a0) / (nsteps * dt))


# ------------------------------------------------------------------------------------------------ the noise run
@dataclass
class History:
    t: np.ndarray
    peak_m: np.ndarray
    F: np.ndarray
    mass_drift: np.ndarray
    max_abs: np.ndarray
    regions: np.ndarray
    snapshots: dict = field(default_factory=dict)


def noise_run(T_end=400.0, dt=0.005, record_every=1.0, snap_times=(0, 30, 60, 400), N=N_MAIN, L=L_MAIN, seed=12,
              scale=1e-3):
    """Task 1(c): double well from noise, records every record_every time units."""
    x, dx = grid(N, L)
    c = noise(N, seed, scale)
    per = round(record_every / dt)
    nrec = round(T_end / record_every)
    mass0 = float(np.sum(c) * dx)
    rows = []
    snaps = {0: c.copy()} if 0 in snap_times else {}

    def rec(t, c):
        rows.append((t, structure_peak(c), energy(c, dx), float(np.sum(c) * dx) - mass0, float(np.max(np.abs(c))),
                     positive_regions(c)))

    rec(0.0, c)
    for r in range(1, nrec + 1):
        c = run(c, per, dt, dx)
        t = r * per * dt
        rec(t, c)
        for ts in snap_times:
            if ts and abs(t - ts) < 1e-9:
                snaps[ts] = c.copy()
    a = np.array(rows)
    return History(a[:, 0], a[:, 1].astype(int), a[:, 2], a[:, 3], a[:, 4], a[:, 5].astype(int), snaps)


# ------------------------------------------------------------------------------------------------ stability
@dataclass
class StabilityRun:
    steps: np.ndarray             # step numbers of the records
    amp: np.ndarray               # |c_hat_{N/2}|/N
    blow_up_step: int | None      # first step with max|c| > 1e3, None if stable
    max_abs: float


def stability_run(c_start, dt, max_steps, dx, record_every=10, fprime=f1_dw):
    c = np.array(c_start, float)
    N = len(c)
    steps, amp = [0], [amplitude(c, N // 2)]
    with np.errstate(over="ignore", invalid="ignore"):
        for n in range(1, max_steps + 1):
            c = step(c, dt, dx, fprime)
            if not np.all(np.isfinite(c)) or np.max(np.abs(c)) > BLOW_UP:
                return StabilityRun(np.array(steps), np.array(amp), n, float(np.max(np.abs(c))))
            if n % record_every == 0:
                steps.append(n)
                amp.append(amplitude(c, N // 2))
    return StabilityRun(np.array(steps), np.array(amp), None, float(np.max(np.abs(c))))


# ------------------------------------------------------------------------------------------------ equilibria
def relax(c_start, dt, dx, checkpoints, fprime=f1_dw, f=f_dw):
    """Run to each number of steps in checkpoints (increasing); returns {n: (c, F, std of mu)}."""
    c = np.array(c_start, float)
    out = {}
    done = 0
    for n in checkpoints:
        c = run(c, n - done, dt, dx, fprime)
        done = n
        mu = chemical_potential(c, dx, fprime)
        out[n] = (c.copy(), energy(c, dx, f), float(np.std(mu)))
    return out


def double_well_interface(N, L=40.0, times=(50.0, 100.0)):
    """Task 4(b): two tanh interfaces on [0, L] (cell centres), dt = 0.9 dt_c(f'' = 2), relaxed to each time.
    Returns plain numbers: the largest change from the initial tanh product, F - 2 sigma and the spread of mu."""
    x, dx = grid(N, L, centred=True)
    c0 = np.tanh((x - L / 4) / np.sqrt(2)) * np.tanh((3 * L / 4 - x) / np.sqrt(2))
    dt = 0.9 * dt_critical(2.0, dx)
    steps = [round(t / dt) for t in times]
    out = relax(c0, dt, dx, steps)
    two_sigma = 2 * sigma_dw_exact()
    return dict(dx=dx, dt=dt, steps=steps, max_change=[float(np.max(np.abs(out[n][0] - c0))) for n in steps],
                F_minus_2sigma=[out[n][1] - two_sigma for n in steps], std_mu=[out[n][2] for n in steps])


def regular_equilibrium(theta, N, L, T):
    """Task 4(d): two interfaces of the regular solution in the u form, u0 = u_b tanh((x - L/4)/(sqrt(2) w))
    tanh((3L/4 - x)/(sqrt(2) w)) with u_b = 1/2 - x_b, w = 1/sqrt(f''(x_b)), dt = 0.9 dt_c(f''(x_b)), run to T."""
    xb = binodal(theta)
    fpp = float(f2_rs(xb, theta))
    ub, w = 0.5 - xb, 1 / np.sqrt(fpp)
    x, dx = grid(N, L, centred=True)
    u0 = ub * np.tanh((x - L / 4) / (np.sqrt(2) * w)) * np.tanh((3 * L / 4 - x) / (np.sqrt(2) * w))
    dt = 0.9 * dt_critical(fpp, dx)
    n = round(T / dt)
    u, F, smu = relax(u0, dt, dx, (n,), fprime=lambda v: f1_rs_u(v, theta), f=lambda v: f_rs_u(v, theta))[n]
    two_sigma = 2 * sigma_rs(theta)
    excess = F - float(f_rs(xb, theta)) * L
    return dict(xb=xb, dx=dx, dt=dt, steps=n, plateau_minus_xb=float(0.5 - u.max() - xb),
                other_plateau=float(0.5 + u.min() - xb), excess=excess, two_sigma=two_sigma,
                excess_minus_2sigma=excess - two_sigma, std_mu=smu, mass_change=float(np.sum(u - u0) * dx),
                u=u.tolist())
