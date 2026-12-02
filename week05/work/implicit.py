"""Week 5, Tasks 0-2: the theta method (FTCS, BTCS, Crank-Nicolson) for c_t = D c_xx (lecture notes §0.1, §6.1-6.5).

    (c_i^{n+1} - c_i^n)/dt = theta D (D^2 c)_i^{n+1} + (1 - theta) D (D^2 c)_i^n,   r = D dt / dx^2

theta = 0 is FTCS, theta = 1 is BTCS, theta = 1/2 is CN. Grid x_i = i dx (i = 0..M) with Dirichlet ends:
c_0 = Cs for t > 0 and c_M = C0. The corner c_0^0 (the old surface value of the first step) is a separate
choice: CN takes Cs (lecture notes §6.3), BTCS never uses it. The new level is the tridiagonal system

    -theta r c_{i-1}^{n+1} + (1 + 2 theta r) c_i^{n+1} - theta r c_{i+1}^{n+1}
        = c_i^n + (1 - theta) r (c_{i+1}^n - 2 c_i^n + c_{i-1}^n),   i = 1..M-1,

with theta r c_0^{n+1} and theta r c_M^{n+1} moved to the right side of the first and last rows. It is solved
with the Thomas algorithm written here; no PDE solver and no library linear solver is called
(scipy.linalg.solve_banded appears only in the tests and the notebook, as a comparison).

Rannacher start-up (lecture notes §6.4): the first CN step is replaced by two BTCS steps of dt/2.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

WEEK04 = Path(__file__).resolve().parent.parent.parent / 'week04' / 'work'
if str(WEEK04) not in sys.path:
    sys.path.append(str(WEEK04))
from ftcs import method_of_lines  # noqa: E402,F401  (re-exported: the exact-in-time semi-discrete solution)


# ---------------------------------------------------------------- Thomas algorithm (lecture notes §0.1)

def thomas_trace(a, b, c, d):
    """Thomas algorithm for a_i x_{i-1} + b_i x_i + c_i x_{i+1} = d_i (a[0], c[-1] unused).

    Forward sweep  c'_1 = c_1/b_1, d'_1 = d_1/b_1,
                   c'_i = c_i/(b_i - a_i c'_{i-1}),  d'_i = (d_i - a_i d'_{i-1})/(b_i - a_i c'_{i-1}),
    back substitution  x_n = d'_n,  x_i = d'_i - c'_i x_{i+1}.
    Returns (x, c', d') as arrays; c'[-1] is 0 (c_n is unused). The loop runs on Python floats.
    """
    a, b, c, d = (np.asarray(v, float).tolist() for v in (a, b, c, d))
    n = len(d)
    cp = [0.0] * n
    dp = [0.0] * n
    cp[0] = c[0] / b[0] if n > 1 else 0.0
    dp[0] = d[0] / b[0]
    for i in range(1, n):
        den = b[i] - a[i] * cp[i - 1]
        cp[i] = c[i] / den if i < n - 1 else 0.0
        dp[i] = (d[i] - a[i] * dp[i - 1]) / den
    x = [0.0] * n
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return np.array(x), np.array(cp), np.array(dp)


def thomas(a, b, c, d) -> np.ndarray:
    """Solution of the tridiagonal system (see thomas_trace)."""
    return thomas_trace(a, b, c, d)[0]


class ConstantTridiagonal:
    """Thomas algorithm for a fixed matrix with constant diagonals (a, b, c) of size n.

    c' and the pivots b - a c'_{i-1} depend only on the matrix (lecture notes §0.1, "c' only depends on the
    matrix"), so they are computed once; solve(d) does the d' sweep and the back substitution, about 5n operations.
    """

    def __init__(self, a: float, b: float, c: float, n: int):
        self.a = float(a)
        self.n = n
        cp = [0.0] * n
        piv = [0.0] * n
        piv[0] = float(b)
        cp[0] = c / b
        for i in range(1, n):
            piv[i] = b - a * cp[i - 1]
            cp[i] = c / piv[i]
        cp[-1] = 0.0
        self.cp = cp
        self.piv = piv

    def solve(self, d) -> np.ndarray:
        d = np.asarray(d, float).tolist()
        a, cp, piv, n = self.a, self.cp, self.piv, self.n
        dp = [0.0] * n
        dp[0] = d[0] / piv[0]
        for i in range(1, n):
            dp[i] = (d[i] - a * dp[i - 1]) / piv[i]
        x = dp
        for i in range(n - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]
        return np.array(x)


# ---------------------------------------------------------------- the theta method

def time_steps(dt: float, T: float):
    """N = T/dt must be an integer: N = round(T/dt), asserting |N dt - T| < 1e-9 T."""
    N = round(T / dt)
    assert abs(N * dt - T) < 1e-9 * T, f'T/dt = {T / dt!r} is not an integer'
    return N


def theta_rhs(c, r: float, theta: float, left_new: float, right_new: float) -> np.ndarray:
    """Right side of the theta step for the interior unknowns c_1..c_{M-1}, from the full old row c
    (its ends are the old boundary values) and the new boundary values."""
    d = c[1:-1] + (1 - theta) * r * (c[2:] - 2 * c[1:-1] + c[:-2])
    d[0] += theta * r * left_new
    d[-1] += theta * r * right_new
    return d


def theta_step(c, r: float, theta: float, left_new: float, right_new: float, solver=None) -> np.ndarray:
    """One theta step from the old row c (ends included) to a new row with ends left_new, right_new."""
    n = len(c) - 2
    if solver is None:
        solver = ConstantTridiagonal(-theta * r, 1 + 2 * theta * r, -theta * r, n)
    new = np.empty_like(c, dtype=float)
    new[1:-1] = solver.solve(theta_rhs(c, r, theta, left_new, right_new))
    new[0], new[-1] = left_new, right_new
    return new


def theta_method(M: int, L: float, dt: float, T: float, theta: float, cs: float = 1.0, c0: float = 0.0,
                 corner: float | None = None, rannacher: bool = False, D: float = 1.0,
                 snapshots=(), callback=None, x0: float = 0.0, initial=None):
    """theta method on [x0, x0 + L] with M intervals, Dirichlet ends c_0 = cs (t > 0) and c_M = c0, up to T.

    corner: c_0^0, the old surface value used by the first step (default cs).
    rannacher: replace the first step by two BTCS steps of dt/2 (only meaningful for theta = 1/2).
    initial: optional initial row (length M + 1); default c0 in the interior.
    snapshots: times at which to keep the profile (whole numbers of steps).
    callback(n, t_n, c): called after every full step; returning True stops the run.
    Returns x, c at the last step, and a dict {time: profile}.
    """
    dx = L / M
    r = D * dt / dx ** 2
    N = time_steps(dt, T)
    snap_at = {}
    for ts in snapshots:
        n = round(ts / dt)
        assert abs(n * dt - ts) <= 1e-9 * max(ts, dt), f'snapshot t = {ts} is not a whole number of steps'
        snap_at[n] = ts
    x = x0 + dx * np.arange(M + 1)
    if initial is None:
        c = np.full(M + 1, float(c0))
    else:
        c = np.array(initial, float)
    c[0] = cs if corner is None else corner
    c[-1] = c0
    snaps = {snap_at[0]: c.copy()} if 0 in snap_at else {}
    main = ConstantTridiagonal(-theta * r, 1 + 2 * theta * r, -theta * r, M - 1)
    half = ConstantTridiagonal(-r / 2, 1 + r, -r / 2, M - 1) if rannacher else None
    for n in range(1, N + 1):
        if rannacher and n == 1:
            c = theta_step(c, r / 2, 1.0, cs, c0, half)
            c = theta_step(c, r / 2, 1.0, cs, c0, half)
        else:
            c = theta_step(c, r, theta, cs, c0, main)
        if n in snap_at:
            snaps[snap_at[n]] = c.copy()
        if callback is not None and callback(n, n * dt, c):
            break
    return x, c, snaps


def run_stats(M: int, L: float, dt: float, T: float, theta: float, **kw):
    """theta_method plus the largest concentration seen at any step and the number of steps whose profile
    is not monotone (some c_{i+1} > c_i). Returns x, c, max_c, nonmonotone_steps, N."""
    stats = {'max': -np.inf, 'bad': 0}

    def watch(n, t, c):
        stats['max'] = max(stats['max'], c.max())
        stats['bad'] += bool(np.any(c[1:] > c[:-1]))

    x, c, _ = theta_method(M, L, dt, T, theta, callback=watch, **kw)
    return x, c, stats['max'], stats['bad'], time_steps(dt, T)


# ---------------------------------------------------------------- Task 0 step 1: the hand table of §6.1, §6.3

def hand_steps(r: float, theta: float, steps: int, n_points: int = 7):
    """Lecture notes §6.1, §6.3 by hand: c_0 = 1 and c_{n-1} = 0 fixed (corner 1), the interior starts at 0.

    Returns a list of dicts per step: right side d, the forward-sweep c' and d', the solution (interior),
    and the same system solved by thomas() for the full row.
    """
    m = n_points - 2
    c = np.zeros(n_points)
    c[0] = 1.0
    out = []
    for _ in range(steps):
        d = theta_rhs(c, r, theta, 1.0, 0.0)
        a = np.full(m, -theta * r)
        b = np.full(m, 1 + 2 * theta * r)
        x, cp, dp = thomas_trace(a, b, a, d)
        out.append(dict(rhs=d, cp=cp[:-1], dp=dp, x=x, a=a, b=b))
        c = np.concatenate([[1.0], x, [0.0]])
    return out


# ---------------------------------------------------------------- amplification factors (lecture notes §6.2-6.4)

def g_theta(r, theta_wave, theta: float):
    """von Neumann factor of the theta method: (1 - 4(1 - theta) r s)/(1 + 4 theta r s), s = sin^2(theta_wave/2)."""
    s = np.sin(np.asarray(theta_wave, float) / 2) ** 2
    return (1 - 4 * (1 - theta) * r * s) / (1 + 4 * theta * r * s)


def g_ftcs(r, th):
    return g_theta(r, th, 0.0)


def g_btcs(r, th):
    """1 / (1 + 4 r sin^2(theta/2)): always in (0, 1]."""
    return g_theta(r, th, 1.0)


def g_cn(r, th):
    """(1 - 2 r sin^2(theta/2)) / (1 + 2 r sin^2(theta/2)): |g| <= 1, negative for 2 r sin^2 > 1."""
    return g_theta(r, th, 0.5)


def g_mol(r, th):
    """Exact time integration of the semi-discrete system: exp(-4 r sin^2(theta/2))."""
    return np.exp(-4 * r * np.sin(np.asarray(th, float) / 2) ** 2)


def g_pde(r, th):
    """Exact solution of the PDE over one step: exp(-D k^2 dt) = exp(-r theta^2)."""
    return np.exp(-r * np.asarray(th, float) ** 2)


def sawtooth_left(lam: float, dx: float, T: float = 1.0, D: float = 1.0) -> float:
    """|g(pi)|^N for dt = lam dx, r = D dt/dx^2, N = T/dt: the fraction of the start-up sawtooth left at T
    (lecture notes §6.4; tends to exp(-T/(D lam^2)) as dx -> 0)."""
    dt = lam * dx
    r = D * dt / dx ** 2
    N = time_steps(dt, T)
    return abs((1 - 2 * r) / (1 + 2 * r)) ** N


def log2_slopes(errors):
    """log2 of the ratios of consecutive errors (for a halving of the step)."""
    e = np.asarray(errors, float)
    return np.log2(e[:-1] / e[1:])
