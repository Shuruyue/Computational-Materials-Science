"""Week 5, Task 0 steps 3-4 and Task 3: concentration-dependent diffusion, the Boltzmann similarity solution and the
Boltzmann-Matano method (lecture notes §0.3, §0.4, §6.6-6.9).

Conservative form c_t = (D(c) c_x)_x, discretized with face fluxes (lecture notes §6.6):

    D_{i+1/2} = D((c_i + c_{i+1})/2),   F_i(c) = [D_{i+1/2}(c_{i+1} - c_i) - D_{i-1/2}(c_i - c_{i-1})] / dx^2

One step of the theta method, c^{n+1} - theta dt F(c^{n+1}) = c^n + (1 - theta) dt F(c^n), is a tridiagonal system
once the D in F(c^{n+1}) is fixed. Three ways of fixing it (lecture notes §6.7):

    'lagged'      D from c^n                              1 solve per step, O(dt)
    'picard'      D from the previous iterate, repeated    until max|change| < tol, O(dt^2)
    'extrapolate' D from c* = (3 c^n - c^{n-1})/2 in both F(c^{n+1}) and F(c^n), 1 solve, O(dt^2)

The tridiagonal systems are solved with implicit.thomas (written in this course); the similarity solution uses
scipy.integrate.solve_bvp, as the assignment asks. No PDE solver is called.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_bvp

from implicit import thomas, time_steps

MODES = ('picard', 'lagged', 'extrapolate')


def D_exp10(c):
    """Task 3 diffusivity D(c) = 10^(c - 1): 0.1 at c = 0, 1 at c = 1."""
    return 10.0 ** (np.asarray(c, float) - 1.0)


def face_D(c, Dfun) -> np.ndarray:
    """D on the M faces between M + 1 grid values: D((c_i + c_{i+1})/2)."""
    return Dfun(0.5 * (c[1:] + c[:-1]))


def flux_divergence(c, Df, dx: float) -> np.ndarray:
    """F_i = [D_{i+1/2}(c_{i+1} - c_i) - D_{i-1/2}(c_i - c_{i-1})]/dx^2 for the interior i = 1..M-1."""
    J = Df * (c[1:] - c[:-1])
    return (J[1:] - J[:-1]) / dx ** 2


def total_amount(x, c) -> float:
    """sum(c) dx over the grid (the grid sum used for the conservation check)."""
    return float(np.sum(c) * (x[1] - x[0]))


def _solve(c_old, rhs_explicit, Df_new, k, left, right):
    """Solve u - k [D(u_x)]_x = rhs for the interior, faces Df_new fixed, Dirichlet ends left, right.

    Row i: -k D_{i-1/2} u_{i-1} + (1 + k (D_{i-1/2} + D_{i+1/2})) u_i - k D_{i+1/2} u_{i+1} = rhs_i.
    """
    Dl, Dr = Df_new[:-1], Df_new[1:]
    a = -k * Dl
    b = 1 + k * (Dl + Dr)
    cc = -k * Dr
    d = rhs_explicit.copy()
    d[0] += k * Dl[0] * left
    d[-1] += k * Dr[-1] * right
    u = np.empty_like(c_old)
    u[1:-1] = thomas(a, b, cc, d)
    u[0], u[-1] = left, right
    return u


def nonlinear_step(c, Dfun, dt: float, dx: float, theta: float, left: float, right: float, mode: str = 'picard',
                   c_prev=None, tol: float = 1e-10, max_iter: int = 200):
    """One theta step of c_t = (D(c) c_x)_x from the old row c (its ends are used as the old boundary values).

    Returns (new row, number of tridiagonal solves).
    """
    k = theta * dt / dx ** 2
    if mode == 'extrapolate':
        cstar = c if c_prev is None else 1.5 * c - 0.5 * c_prev
        Df = face_D(cstar, Dfun)
        rhs = c[1:-1] + (1 - theta) * dt * flux_divergence(c, Df, dx)
        return _solve(c, rhs, Df, k, left, right), 1
    rhs = c[1:-1] + (1 - theta) * dt * flux_divergence(c, face_D(c, Dfun), dx) if theta < 1 else c[1:-1].copy()
    guess = c.copy()
    guess[0], guess[-1] = left, right
    if mode == 'lagged':
        return _solve(c, rhs, face_D(c, Dfun), k, left, right), 1
    if mode != 'picard':
        raise ValueError(f'mode must be one of {MODES}, got {mode!r}')
    for it in range(1, max_iter + 1):
        new = _solve(c, rhs, face_D(guess, Dfun), k, left, right)
        change = np.abs(new - guess).max()
        guess = new
        if change < tol:
            return new, it
    raise RuntimeError(f'Picard did not converge in {max_iter} iterations (last change {change:.2e})')


def nonlinear_run(x, c_init, Dfun, dt: float, T: float, left, right, mode: str = 'picard', theta: float = 0.5,
                  half_steps=(1,), tol: float = 1e-10, snapshots=(), callback=None, t0: float = 0.0, c_prev=None,
                  left_old=None):
    """theta method + (Picard | lagged | extrapolate) for c_t = (D(c) c_x)_x on the grid x, from t0 to t0 + T.

    left, right: boundary values, either numbers or functions n -> value for step n (n = 1..N; step n goes from
    t_{n-1} to t_n). At the start of step n the old row gets these values at its ends (the CN corner rule of
    lecture notes §6.3: after a jump both levels of the step use the new value).
    half_steps: steps replaced by two BTCS (theta = 1) steps of dt/2 with Picard (Rannacher, lecture notes §6.4);
    the default (1,) starts with them, () switches them off.
    left_old: optional function n -> left value of the old level of step n (default: left(n)); only used to show
    what happens when a jump is put inside a step.
    c_prev: row at t0 - dt for the first extrapolated step (default: the first step uses c* = c^0).
    snapshots: times (measured from t = 0, i.e. t0 + n dt) at which to keep the profile.
    callback(n, t, c): after each full step; True stops the run.
    Returns x, c, snaps, info with 'iters' (solves per (half) step), 'solves' and 'N'.
    """
    x = np.asarray(x, float)
    dx = x[1] - x[0]
    N = time_steps(dt, T)
    lf = left if callable(left) else (lambda n, v=float(left): v)
    rf = right if callable(right) else (lambda n, v=float(right): v)
    snap_at = {}
    for ts in snapshots:
        n = round((ts - t0) / dt)
        assert abs(t0 + n * dt - ts) <= 1e-9 * max(ts, dt), f'snapshot t = {ts} is not a whole number of steps'
        snap_at[n] = ts
    c = np.array(c_init, float)
    snaps = {snap_at[0]: c.copy()} if 0 in snap_at else {}
    iters = []
    prev = None if c_prev is None else np.array(c_prev, float)
    half = set(half_steps)
    for n in range(1, N + 1):
        L, R = lf(n), rf(n)
        old = c.copy()
        old[0], old[-1] = (L if left_old is None else left_old(n)), R
        if n in half:
            c, k1 = nonlinear_step(old, Dfun, dt / 2, dx, 1.0, L, R, 'picard', tol=tol)
            c, k2 = nonlinear_step(c, Dfun, dt / 2, dx, 1.0, L, R, 'picard', tol=tol)
            iters += [k1, k2]
        else:
            c, k = nonlinear_step(old, Dfun, dt, dx, theta, L, R, mode, c_prev=prev, tol=tol)
            iters.append(k)
        prev = old
        if n in snap_at:
            snaps[snap_at[n]] = c.copy()
        if callback is not None and callback(n, t0 + n * dt, c):
            break
    return x, c, snaps, dict(iters=iters, solves=int(np.sum(iters)), N=N)


def step_initial(x, cL: float, cR: float, c_mid: float | None = None) -> np.ndarray:
    """Diffusion-couple start: cL for x < 0, cR for x > 0, and c_mid (default the mean) at x = 0."""
    x = np.asarray(x, float)
    c = np.where(x < 0, cL, cR).astype(float)
    c[np.isclose(x, 0.0, atol=1e-12 * (x[-1] - x[0]))] = 0.5 * (cL + cR) if c_mid is None else c_mid
    return c


def wrong_form_btcs(x, c_init, Dfun, dt: float, T: float, left: float, right: float):
    """The non-conservative form D(c_i)(c_{i+1} - 2 c_i + c_{i-1})/dx^2, BTCS with D from the old row (Task 3(g))."""
    dx = x[1] - x[0]
    N = time_steps(dt, T)
    k = dt / dx ** 2
    c = np.array(c_init, float)
    for _ in range(N):
        Di = Dfun(c[1:-1])
        d = c[1:-1].copy()
        d[0] += k * Di[0] * left
        d[-1] += k * Di[-1] * right
        new = np.empty_like(c)
        new[1:-1] = thomas(-k * Di, 1 + 2 * k * Di, -k * Di, d)
        new[0], new[-1] = left, right
        c = new
    return c


# ---------------------------------------------------------------- one grid point by hand (lecture notes §0.3)

def one_point_g(c1: float, Dfun=D_exp10) -> float:
    """One Picard sweep for c1 = D((1 + c1)/2)(1 - c1) - D(c1/2) c1: c1 <- D_L/(1 + D_L + D_R)."""
    DL, DR = Dfun((1 + c1) / 2), Dfun(c1 / 2)
    return float(DL / (1 + DL + DR))


def one_point_residual(c1: float, Dfun=D_exp10) -> float:
    return float(c1 - (Dfun((1 + c1) / 2) * (1 - c1) - Dfun(c1 / 2) * c1))


def one_point_picard(c1: float = 0.0, tol: float = 1e-12, Dfun=D_exp10, max_iter: int = 200):
    """Picard iterates from c1, until two consecutive iterates differ by less than tol."""
    out = []
    for _ in range(max_iter):
        new = one_point_g(c1, Dfun)
        out.append(new)
        if abs(new - c1) < tol:
            break
        c1 = new
    return np.array(out)


def one_point_newton(c1: float = 0.0, tol: float = 1e-12, h: float = 1e-6, Dfun=D_exp10, max_iter: int = 50):
    """Newton iterates c1 <- c1 - R/R', R' by a central difference with step h."""
    out = []
    for _ in range(max_iter):
        dR = (one_point_residual(c1 + h, Dfun) - one_point_residual(c1 - h, Dfun)) / (2 * h)
        new = c1 - one_point_residual(c1, Dfun) / dR
        out.append(new)
        if abs(new - c1) < tol:
            break
        c1 = new
    return np.array(out)


# ---------------------------------------------------------------- Boltzmann similarity solution (lecture notes §6.8)

class Similarity:
    """Solution c = f(eta), eta = x/sqrt(t), of -(eta/2) f' = (D(f) f')', f(s_min) = c_left, f(s_max) = c_right.

    Solved with solve_bvp as the first-order system y1 = f, y2 = D(f) f':
        y1' = y2 / D(y1),   y2' = -(s/2) y2 / D(y1),
    in the scaled variable s = eta / sqrt(scale) with D/scale (scale = 1 for Task 3; 1e-11 m^2/s for the steel of
    Task 4, so that s is of order 1). Outside [s_min, s_max] f is held at the end values.
    """

    def __init__(self, Dfun, c_left: float, c_right: float, s_min: float, s_max: float, scale: float = 1.0,
                 tol: float = 1e-12, nodes: int = 401):
        self.Dfun, self.scale = Dfun, scale
        self.c_left, self.c_right = c_left, c_right
        self.s_min, self.s_max = s_min, s_max
        Ds = lambda f: Dfun(f) / scale
        s = np.linspace(s_min, s_max, nodes)
        if s_min < 0:
            w = 0.5 * (1 - np.tanh(s / 1.5))
        else:
            w = np.exp(-s)
        f0 = c_right + (c_left - c_right) * w
        y = np.vstack([f0, Ds(f0) * np.gradient(f0, s)])

        def rhs(s, y):
            dy1 = y[1] / Ds(y[0])
            return np.vstack([dy1, -0.5 * s * dy1])

        def bc(ya, yb):
            return np.array([ya[0] - c_left, yb[0] - c_right])

        sol = solve_bvp(rhs, bc, s, y, tol=tol, max_nodes=200000, bc_tol=1e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        self.sol = sol
        self.Ds = Ds

    def f_s(self, s):
        """f in the scaled variable s (clipped to the end values outside the interval)."""
        s = np.asarray(s, float)
        inside = self.sol.sol(np.clip(s, self.s_min, self.s_max))[0]
        return np.where(s < self.s_min, self.c_left, np.where(s > self.s_max, self.c_right, inside))

    def fprime_s(self, s):
        y = self.sol.sol(np.asarray(s, float))
        return y[1] / self.Ds(y[0])

    def profile(self, x, t):
        """c(x, t) = f(x / sqrt(scale t))."""
        return self.f_s(np.asarray(x, float) / np.sqrt(self.scale * t))

    def flux_s(self, s):
        """-D f' in scaled units (= -y2); times sqrt(scale)/sqrt(t) it is the physical flux."""
        return -self.sol.sol(np.asarray(s, float))[1]

    def crossing(self, level: float) -> float:
        """s where f = level (f is monotone)."""
        from scipy.optimize import brentq
        return brentq(lambda s: float(self.f_s(s)) - level, self.s_min, self.s_max, xtol=1e-15, rtol=1e-15)

    def _mesh_integral(self, func, a: float, b: float) -> float:
        """int_a^b func(s) ds: 10-point Gauss-Legendre on every interval of the solve_bvp mesh, summed with fsum."""
        nodes = self.sol.x
        nodes = np.concatenate([[a], nodes[(nodes > a) & (nodes < b)], [b]])
        xg, wg = np.polynomial.legendre.leggauss(10)
        parts = []
        for lo, hi in zip(nodes[:-1], nodes[1:]):
            s = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
            parts.extend((0.5 * (hi - lo) * wg * func(s)).tolist())
        return math.fsum(parts)

    def area_right(self) -> float:
        """int_0^s_max (f - c_right) ds: the amount that crossed x = 0 by t = 1 (scaled units)."""
        return self._mesh_integral(lambda s: self.sol.sol(s)[0] - self.c_right, 0.0, self.s_max)

    def eta_df(self) -> float:
        """int s df = int s f'(s) ds over [s_min, s_max], with f' the derivative of the solve_bvp interpolant
        (zero: the Matano plane is at s = 0)."""
        return self._mesh_integral(lambda s: s * self.sol.sol(s, 1)[0], self.s_min, self.s_max)


# ---------------------------------------------------------------- Boltzmann-Matano (lecture notes §6.9)

def matano_plane(x, c) -> float:
    """x_M = (1/(c_first - c_last)) int x dc, trapezoid rule: mean position of each segment times its drop in c."""
    x = np.asarray(x, float)
    c = np.asarray(c, float)
    return float(np.sum(0.5 * (x[:-1] + x[1:]) * (c[:-1] - c[1:])) / (c[0] - c[-1]))


def boltzmann_matano(x, c, t: float, x_M: float | None = None):
    """D_j = -I_j / (2 t (dc/dx)_j) at every grid point, with I_j = int_{c_R}^{c_j} (x - x_M) dc accumulated from
    the right end (trapezoid) and dc/dx by np.gradient (central differences).

    x_M = None: the Matano plane from matano_plane(x, c); a number (e.g. 0 for the semi-infinite case, origin at
    the surface): use that origin. Returns (D_j, x_M, I_j, dc/dx).
    """
    x = np.asarray(x, float)
    c = np.asarray(c, float)
    xm = matano_plane(x, c) if x_M is None else float(x_M)
    seg = (0.5 * (x[:-1] + x[1:]) - xm) * (c[:-1] - c[1:])
    I = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
    slope = np.gradient(c, x)
    with np.errstate(divide='ignore', invalid='ignore'):
        Dj = -I / (2 * t * slope)
    return Dj, xm, I, slope


def interp_at(c, Dj, slope, c_star):
    """D at the concentrations c_star by linear interpolation in c of the pairs (c_j, D_j).

    Only grid points with a negative slope dc/dx are used (elsewhere the formula gives a negative or infinite D);
    they are sorted by c and interpolated with np.interp. For a monotone profile this is the interpolation between
    the two grid points around c*; for noisy layer data it is one well-defined value.
    """
    c = np.asarray(c, float)
    keep = np.asarray(slope, float) < 0
    order = np.argsort(c[keep], kind='stable')
    return np.interp(np.atleast_1d(np.asarray(c_star, float)), c[keep][order], np.asarray(Dj, float)[keep][order])


def matano_D(x, c, t: float, c_star, x_M: float | None = None):
    """Boltzmann-Matano D(c*) and the Matano plane (see boltzmann_matano, interp_at)."""
    Dj, xm, _, slope = boltzmann_matano(x, c, t, x_M)
    return interp_at(c, Dj, slope, c_star), xm
