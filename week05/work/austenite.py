"""Week 5, Task 4: carbon in austenite with a concentration-dependent D (lecture notes §6.10).

Wells and Mehl (1940): D = (0.07 + 0.06 %C) exp(-32000/(R T)) cm^2/s, R = 1.987 cal/(mol K), %C in wt%.
All runs are at 925 °C (1198.15 K). Lengths in m, times in s, concentrations in wt% C, D in m^2/s.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy.signal import savgol_filter

from nonlinear import Similarity, matano_D, nonlinear_run, step_initial

WEEK04 = Path(__file__).resolve().parent.parent.parent / 'week04' / 'work'
if str(WEEK04) not in sys.path:
    sys.path.append(str(WEEK04))
from carburizing import wells_mehl, case_time  # noqa: E402,F401  (week 4: the constant 0.12 cm^2/s fit)
from diffusion import depth_interp  # noqa: E402

T_C = 925.0
T_K = T_C + 273.15
Q_CAL = 32000.0
R_CAL = 1.987
EXPF = math.exp(-Q_CAL / (R_CAL * T_K))     # exp(-32000/RT) at 925 °C
HOUR = 3600.0
SCALE = 1e-11                                # m^2/s, scale of the similarity variable s = x/sqrt(SCALE t)
C_BASE = 0.20                                # wt% C of the steel
CASE = 0.40                                  # wt% C that defines the effective case depth


def D_carbon(C):
    """Wells-Mehl linear fit at 925 °C in m^2/s: (0.07 + 0.06 C) exp(-32000/RT) cm^2/s times 1e-4."""
    return (0.07 + 0.06 * np.asarray(C, float)) * EXPF * 1e-4


def carbon_for(D: float) -> float:
    """wt% C at which the linear fit equals D (m^2/s)."""
    return (D / (EXPF * 1e-4) - 0.07) / 0.06


def constant(D: float):
    """A D(c) function that is the constant D."""
    return lambda c: np.full(np.shape(c), D)


# ---------------------------------------------------------------- (b) the diffusion couple

def couple(dx: float = 20e-6, dt: float = 60.0, t: float = 10 * HOUR, half: float = 8e-3, cL: float = 1.0,
           cR: float = 0.1, Dfun=D_carbon):
    """Diffusion couple cL | cR on [-half, half] with CN + Picard + Rannacher; x = 0 starts at the mean.
    Returns x, c(t), info."""
    M = round(2 * half / dx)
    x = np.linspace(-half, half, M + 1)
    x, c, _, info = nonlinear_run(x, step_initial(x, cL, cR), Dfun, dt, t, cL, cR)
    return x, c, info


def couple_reference(cL: float = 1.0, cR: float = 0.1, Dfun=D_carbon) -> Similarity:
    return Similarity(Dfun, cL, cR, -12.0, 12.0, scale=SCALE)


# ---------------------------------------------------------------- (c) simulated layer analysis

def layers(x, c, x_layers):
    """Concentration of each analysed layer: linear interpolation of the profile."""
    return np.interp(x_layers, x, c)


def matano_layers(x_l, c_l, t: float, c_star, smooth: bool = False, window: int = 15, order: int = 3):
    """Boltzmann-Matano on layer data; smooth = True applies savgol_filter(window, order) to c first.
    Returns D(c*), x_M."""
    c_use = savgol_filter(c_l, window, order) if smooth else np.asarray(c_l, float)
    return matano_D(x_l, c_use, t, c_star)


def noisy(c_l, seed: int, sigma: float = 0.01):
    """Layer data plus analysis noise sigma * default_rng(seed).standard_normal(n)."""
    return np.asarray(c_l, float) + sigma * np.random.default_rng(seed).standard_normal(len(c_l))


# ---------------------------------------------------------------- (d) single-stage carburizing with D(C)

def semi_infinite(cs: float, c0: float = C_BASE, Dfun=D_carbon, s_max: float = 10.0) -> Similarity:
    """Similarity solution of the semi-infinite solid: f(0) = Cs, f(s_max) = C0, s = x/sqrt(SCALE t)."""
    return Similarity(Dfun, cs, c0, 0.0, s_max, scale=SCALE)


def similarity_case_time(cs: float, depth: float = 1e-3, level: float = CASE, c0: float = C_BASE,
                         Dfun=D_carbon) -> float:
    """Time for `level` to reach `depth`: f(s*) = level, t = (depth/(s* sqrt(SCALE)))^2."""
    s_star = semi_infinite(cs, c0, Dfun).crossing(level)
    return (depth / (s_star * math.sqrt(SCALE))) ** 2


def single_stage(cs: float, t: float, Dfun=D_carbon, L: float = 6e-3, dx: float = 10e-6, dt0: float = 60.0,
                 c0: float = C_BASE):
    """CN + Picard + Rannacher on [0, L], surface Cs, right end C0, N = ceil(t/dt0), dt = t/N."""
    N = math.ceil(t / dt0)
    dt = t / N
    M = round(L / dx)
    x = np.linspace(0.0, L, M + 1)
    c_init = np.full(M + 1, c0)
    c_init[0] = cs
    x, c, _, info = nonlinear_run(x, c_init, Dfun, dt, N * dt, cs, c0)
    return dict(x=x, c=c, N=N, dt=dt, info=info)


# ---------------------------------------------------------------- (e) boost-diffuse

def two_stage(Dfun=D_carbon, cb: float = 1.10, cd: float = 0.80, tb: float = 3 * HOUR, dt: float = 60.0,
              target: float = 1e-3, restart: bool = True, L: float = 6e-3, dx: float = 10e-6, c0: float = C_BASE,
              t_max: float = 24 * HOUR, switch_old: str = 'new'):
    """Boost at Cb for tb, then diffuse at Cd, until the case depth first reaches `target`.

    dt must divide tb. The switching step Nb + 1 uses Cd at both of its time levels; with restart = True it is
    replaced by two BTCS half steps (a new start, lecture notes §6.4). switch_old = 'old' instead keeps Cb on the
    old level of the switching step (the jump inside the step: the wrong way, for comparison). The time is interpolated linearly between
    the depths of the two steps around the target. Returns a dict with the time, the boost-end profile and depth,
    the final profile and the step count.
    """
    Nb = round(tb / dt)
    assert abs(Nb * dt - tb) < 1e-9 * tb, 'dt must divide the boost time'
    M = round(L / dx)
    x = np.linspace(0.0, L, M + 1)
    c_init = np.full(M + 1, c0)
    c_init[0] = cb
    store = {}
    prev = {'d': None}

    def watch(n, t, c):
        d = depth_interp(x, c, CASE)
        if n == Nb:
            store['boost'] = c.copy()
            store['d_boost'] = d
        if n > Nb and d >= target:
            dprev = prev['d']
            store['t'] = t - dt + (target - dprev) / (d - dprev) * dt
            store['n'] = n
            store['final'] = c.copy()
            return True
        prev['d'] = d
        return False

    N_max = math.ceil(t_max / dt)
    half_steps = (1, Nb + 1) if restart else (1,)
    left_old = None if switch_old == 'new' else (lambda n: cb if n <= Nb + 1 else cd)
    nonlinear_run(x, c_init, Dfun, dt, N_max * dt, lambda n: cb if n <= Nb else cd, c0,
                  half_steps=half_steps, callback=watch, left_old=left_old)
    if 't' not in store:
        raise RuntimeError('case depth not reached before t_max')
    return dict(x=x, t=store['t'], n=store['n'], t_final=store['n'] * dt, final=store['final'],
                boost=store['boost'], d_boost=store['d_boost'], Nb=Nb)


def ftcs_limit(dx: float, D_max: float, t: float):
    """FTCS step limit dx^2/(2 D_max) and the number of steps ceil(t/limit)."""
    lim = dx * dx / (2 * D_max)
    return lim, math.ceil(t / lim)
