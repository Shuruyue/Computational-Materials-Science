"""Week 10, Task 0 steps 4–5 and Tasks 2–3: regular and Redlich–Kister solutions (lecture notes §0.3–0.4, §11.4–11.7).

DeltaG_m(x) = x(1 - x) sum_k L_k (1 - 2x)^k + RT [x ln x + (1 - x) ln(1 - x)],  x = x_B.

The excess part is a polynomial in x; it is built with numpy.polynomial and differentiated exactly, so G', G'' and
G''' are analytic (no numerical differentiation). x ln x uses xlogy, so G(0) = G(1) = 0. Chemical potentials relative
to the pure elements are the intercepts of the tangent: mu_A = G - x G', mu_B = G + (1 - x) G'.

Two-phase regions: the symmetric one by brentq in u = ln x; in general a lower convex hull of sampled points
(monotone chain) locates the gap to within one sampling step and Newton on (x1, x2) refines it to machine precision. The critical point of an
asymmetric solution three ways: the quadratic of §11.7, fsolve on G''/RT = G'''/RT = 0, and the maximum of the
spinodal temperature T_s(x) = -x(1 - x) G_ex''(x)/R.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.optimize import brentq, fsolve, minimize_scalar
from scipy.special import xlogy

R = 8.314462618                    # J/(mol K)
FARADAY = 96485.33212              # C/mol: J/mol -> eV per particle
KCAL = 4184.0                      # J


@dataclass
class Solution:
    """A binary solution with Redlich–Kister coefficients L = [L0, L1, ...] (J/mol) at temperature T (K)."""
    L: list
    T: float
    _poly: dict = field(default_factory=dict, repr=False)

    def __post_init__(self):
        P = Poly([0.0])
        for k, Lk in enumerate(self.L):
            P = P + Lk * Poly([1.0, -2.0]) ** k
        gex = Poly([0.0, 1.0, -1.0]) * P               # x(1 - x) * sum L_k (1 - 2x)^k
        self._poly = {0: gex, 1: gex.deriv(1), 2: gex.deriv(2), 3: gex.deriv(3)}

    @property
    def RT(self):
        return R * self.T

    def at(self, T):
        return Solution(list(self.L), T)

    # excess and total free energy with analytic derivatives
    def Gex(self, x, d=0):
        return self._poly[d](np.asarray(x, float))

    def G(self, x):
        x = np.asarray(x, float)
        return self.Gex(x) + self.RT * (xlogy(x, x) + xlogy(1 - x, 1 - x))

    def G1(self, x):
        x = np.asarray(x, float)
        return self.Gex(x, 1) + self.RT * (np.log(x) - np.log1p(-x))

    def G2(self, x):
        x = np.asarray(x, float)
        return self.Gex(x, 2) + self.RT / (x * (1 - x))

    def G3(self, x):
        x = np.asarray(x, float)
        return self.Gex(x, 3) + self.RT * (2 * x - 1) / (x * x * (1 - x) ** 2)

    def mu(self, x):
        """(mu_A, mu_B) relative to the pure elements: the intercepts of the tangent at x."""
        g, g1 = self.G(x), self.G1(x)
        return g - x * g1, g + (1 - x) * g1

    def ln_gamma(self, x):
        """(ln gamma_A, ln gamma_B) from the excess part: mu_i^ex / RT."""
        g, g1 = self.Gex(x), self.Gex(x, 1)
        return (g - x * g1) / self.RT, (g + (1 - x) * g1) / self.RT


def regular(Omega, T):
    return Solution([Omega], T)


def critical_temperature_regular(Omega):
    return Omega / (2 * R)


def spinodal_regular(Omega, T):
    """x(1 - x) = RT/(2 Omega): (1 -+ sqrt(1 - 2RT/Omega))/2."""
    d = np.sqrt(1 - 2 * R * T / Omega)
    return (1 - d) / 2, (1 + d) / 2


def spinodal_brentq(sol, second=None, lo=1e-9, mid=None):
    """The spinodal pair as the roots of G'' (or of `second`, e.g. a finite-difference G'') on both sides of the
    minimum of G'' (the critical composition for a regular solution)."""
    g2 = second or sol.G2
    if mid is None:
        res = minimize_scalar(g2, bounds=(1e-3, 1 - 1e-3), method="bounded", options={"xatol": 1e-12})
        mid = res.x
    a = brentq(g2, lo, mid, xtol=1e-15, rtol=8.9e-16)
    b = brentq(g2, mid, 1 - lo, xtol=1e-15, rtol=8.9e-16)
    return a, b


def G2_difference(sol, h):
    return lambda x: (sol.G(x + h) - 2 * sol.G(x) + sol.G(x - h)) / (h * h)


def binodal_symmetric(Omega, T):
    """Solve Omega(1 - 2x) + RT ln(x/(1 - x)) = 0 in u = ln x on [ln 1e-300, ln x_s] (x_s the lower spinodal)."""
    RT = R * T
    f = lambda u: Omega * (1 - 2 * np.exp(u)) + RT * (u - np.log1p(-np.exp(u)))
    xs = spinodal_regular(Omega, T)[0]
    u = brentq(f, np.log(1e-300), np.log(xs), xtol=1e-15, rtol=1e-15)
    x = np.exp(u)
    return x, 1 - x


# ------------------------------------------------------------------------------------------------ convex hull + Newton
def lower_hull(px, py):
    """Monotone-chain lower convex hull of points sorted by x; returns the indices of the hull vertices."""
    hull = []
    for i in range(len(px)):
        while len(hull) >= 2:
            j, k = hull[-2], hull[-1]
            cross = (px[k] - px[j]) * (py[i] - py[j]) - (py[k] - py[j]) * (px[i] - px[j])
            if cross <= 0:                    # k is not below the chord j -> i: drop it
                hull.pop()
            else:
                break
        hull.append(i)
    return hull


def hull_gap(sol, M):
    """Sample x_i = i/M (i = 1..M-1), take the lower hull; the widest step between neighbouring vertices brackets the
    two-phase region. Returns (x1, x2) or None when there is no gap wider than one spacing.

    In a symmetric solution each end is the sample with the lowest G, one of the two next to the binodal, so its
    error is below one spacing 1/M. It can exceed half a spacing, because G rises faster on one side of the binodal
    than on the other (0.99/M for Omega = 20 kJ/mol at 300 K, M = 20)."""
    x = np.arange(1, M) / M
    g = sol.G(x)
    h = lower_hull(x, g)
    gaps = np.diff(x[h])
    k = int(np.argmax(gaps))
    if gaps[k] <= 1.5 / M:
        return None
    return float(x[h[k]]), float(x[h[k + 1]])


def common_tangent(sol, x1, x2, tol=1e-14, max_iter=50):
    """Newton on f1 = G'(x1) - G'(x2), f2 = G(x2) - G(x1) - G'(x1)(x2 - x1) with the step halved whenever it would
    leave 0 < x1 < x2 < 1. Returns (x1, x2, list of max|dx| per step). It stops when the step is below tol, or below 1e-9
    and no longer falling: near a critical point G'' is small and round-off keeps the step above tol. Start it from the
    hull's gap: x1 = x2 solves the equations at any composition, and from other starts Newton may run towards it. That
    raises RuntimeError, like any other failure to converge."""
    if not 0 < x1 < x2 < 1:
        raise ValueError("the start needs 0 < x1 < x2 < 1")
    steps = []
    for _ in range(max_iter):
        g1a, g1b = sol.G1(x1), sol.G1(x2)
        g2a, g2b = sol.G2(x1), sol.G2(x2)
        f = np.array([g1a - g1b, sol.G(x2) - sol.G(x1) - g1a * (x2 - x1)])
        J = np.array([[g2a, -g2b], [-g2a * (x2 - x1), g1b - g1a]])
        try:
            dx = -np.linalg.solve(J, f)
        except np.linalg.LinAlgError:
            break
        if not np.all(np.isfinite(dx)):
            break
        lam = 1.0
        while not (0 < x1 + lam * dx[0] < x2 + lam * dx[1] < 1):
            lam /= 2
        x1, x2 = x1 + lam * dx[0], x2 + lam * dx[1]
        steps.append(float(np.max(np.abs(lam * dx))))
        stalled = len(steps) > 1 and steps[-2] <= steps[-1] < 1e-9
        if steps[-1] < tol or stalled:
            if x2 - x1 < 1e-6:
                break
            return float(x1), float(x2), steps
    raise RuntimeError(f"no common tangent found (last x1 = {x1}, x2 = {x2})")


def two_phase(sol, M=400):
    gap = hull_gap(sol, M)
    if gap is None:
        return None
    return common_tangent(sol, *gap)


def lever(x0, x1, x2):
    """Fraction of the x2 phase."""
    return (x0 - x1) / (x2 - x1)


# ------------------------------------------------------------------------------------------------ critical points
def critical_quadratic(L0, L1):
    """-9 L1 s^2 + 2 L0 s + 3 L1 = 0 with s = 2x - 1; RT_c = x(1 - x)(2 L0 - 6 L1 s). Returns (s, x_c, T_c).

    Both roots can lie in (-1, 1) (Au–Ni: s = 0.46 and -0.72); the critical point is the one with the highest
    positive T_c (the other gives T_c < 0, a maximum of G'' rather than a critical point)."""
    if L1 == 0:
        cands = [0.0]
    else:
        roots = np.roots([-9 * L1, 2 * L0, 3 * L1])
        cands = [float(r.real) for r in roots if abs(r.imag) < 1e-12 and abs(r.real) < 1]
    best = None
    for s in cands:
        x = (1 + s) / 2
        Tc = x * (1 - x) * (2 * L0 - 6 * L1 * s) / R
        if Tc > 0 and (best is None or Tc > best[2]):
            best = (s, x, Tc)
    return best


def critical_fsolve(L, guess):
    """G''/RT = G'''/RT = 0 in (x, T)."""
    def eqs(v):
        sol = Solution(L, v[1])
        return [sol.G2(v[0]) / sol.RT, sol.G3(v[0]) / sol.RT]
    x, T = fsolve(eqs, guess, xtol=1e-12)
    return float(x), float(T)


def spinodal_temperature(L, x):
    """T_s(x) = -x(1 - x) G_ex''(x) / R."""
    return -x * (1 - x) * Solution(L, 1.0).Gex(x, 2) / R


def critical_spinodal_max(L):
    res = minimize_scalar(lambda x: -spinodal_temperature(L, x), bounds=(0.01, 0.99), method="bounded",
                          options={"xatol": 1e-12})
    return float(res.x), float(-res.fun)


def inverse_critical(xc, Tc):
    """L0, L1 from a measured critical point: G'' = G''' = 0 are linear in (L0, L1)."""
    RT = R * Tc
    s = 2 * xc - 1
    L1 = -RT * s / (12 * xc**2 * (1 - xc) ** 2)
    L0 = 0.5 * (6 * L1 * s + RT / (xc * (1 - xc)))
    return L0, L1


def omega_ev_per_bond(Omega, z):
    """omega = Omega/(z N_A) in eV."""
    return Omega / (z * FARADAY)
