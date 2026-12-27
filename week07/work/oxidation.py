"""Week 7, Task 0 step 3 and Task 3: thermal oxidation of silicon (lecture notes §0.4–0.5, §8.6–8.8).

Deal–Grove: x^2 + A x = B (t + tau), B = C1 exp(-E1/kT), B/A = C2 exp(-E2/kT) (Plummer, Deal & Griffin, Table 6-2;
(100) silicon has C2 of (111) divided by 1.68; "wet" is the H2O row, not the slower wet O2), tau = (x_i^2 + A x_i)/B. Thickness always in the stable form
x = 2B(t + tau) / (A + sqrt(A^2 + 4B(t + tau))) (no cancellation for small B(t + tau)). Units: um and hours.

Moving-grid finite volumes (§8.8): xi = y / x(t) in [0, 1], M equal cells. Each cell holds x c_j dxi and
    d/dt (x c_j dxi) = G_{j-1/2} - G_{j+1/2},   G = -(D/x) dc/dxi - xi xdot c,
with the interior xi xdot c from the mean of the two sides. Outer surface (xi = 0, at rest): c = C* (h -> infinity),
half a cell away, G = (2D/(x dxi)) (C* - c_1). Interface (xi = 1): c_i = a c_M / (a + k + xdot) with a = 2D/(x dxi),
G = k c_i and N1 xdot = k c_i. Concentrations in units of N1, so C* = eps = C*/N1. Backward Euler for (x c) and x,
with xdot = (x^{n+1} - x^n)/dt (geometric conservation); each step a fixed-point iteration on x^{n+1}, with one
tridiagonal solve per iteration, until |x change| <= 1e-15 x.

The tridiagonal system is solved in its row-excess form (fvm.thomas_excess). The conductance of a cell, D/(x dxi), is
1.8e6 at 25 nm and the interface term about 1% of it; added into one diagonal entry it keeps only about 14 digits, and
the fixed point can then cycle about 3e-15 x wide without meeting 1e-15 x. The excess of each row over its off-diagonals is
known in closed form instead: x^n dxi/dt inside (the geometric conservation law), plus the surface or interface term.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from fvm import thomas_excess

KB = 8.617333262e-5               # eV/K
N1_DRY = 2.25e22                  # O2 molecules per cm^3 of oxide
CSTAR_DRY = 5.2e16                # cm^-3 (Deal & Grove)
EPS_DRY = CSTAR_DRY / N1_DRY
UM2_PER_H_TO_CM2_PER_S = 1e-8 / 3600
ORIENTATION_FACTOR = 1.68         # (111) / (100) for B/A

# ambient: (C1 um^2/h, E1 eV, C2 um/h for (111), E2 eV, x_i um)
PARAMS = {
    "dry": (7.72e2, 1.23, 6.23e6, 2.0, 0.025),
    "wet": (3.86e2, 0.78, 1.63e8, 2.05, 0.0),
}
TEMPS_C = (900, 1000, 1100, 1200)


def kT(T_C):
    return KB * (T_C + 273.15)


@dataclass(frozen=True)
class Rates:
    T_C: float
    ambient: str
    orientation: str
    B: float                      # um^2/h
    BA: float                     # um/h
    A: float                      # um
    xi: float                     # um
    tau: float                    # h

    def x(self, t):
        return thickness(t, self.A, self.B, self.tau)

    def time_to(self, x):
        return time_to(x, self.A, self.B, self.tau)


def rates(T_C, ambient="dry", orientation="100"):
    C1, E1, C2, E2, xi = PARAMS[ambient]
    if orientation == "100":
        C2 = C2 / ORIENTATION_FACTOR
    B = C1 * np.exp(-E1 / kT(T_C))
    BA = C2 * np.exp(-E2 / kT(T_C))
    A = B / BA
    tau = (xi**2 + A * xi) / B
    return Rates(T_C, ambient, orientation, B, BA, A, xi, tau)


def stable_root(A, s):
    """The positive root of x^2 + A x - s = 0 written without cancellation: 2s / (A + sqrt(A^2 + 4s))."""
    return 2 * s / (A + np.sqrt(A * A + 4 * s))


def textbook_root(A, s):
    """(-A + sqrt(A^2 + 4s)) / 2: loses every digit when 4s is below the round-off of A^2."""
    return (-A + np.sqrt(A * A + 4 * s)) / 2


def thickness(t, A, B, tau):
    return stable_root(A, B * (np.asarray(t, float) + tau))


def time_to(x, A, B, tau):
    return (x * x + A * x) / B - tau


def be_ode_step(x, dt, A, B):
    """Backward Euler on dx/dt = B/(A + 2x): 2y^2 + (A - 2x) y - (A x + dt B) = 0, the positive root written so
    that nothing cancels for either sign of A - 2x."""
    b = A - 2 * x
    c = A * x + dt * B
    disc = np.sqrt(b * b + 8 * c)
    return 2 * c / (b + disc) if b >= 0 else (-b + disc) / 4


def be_ode(x0, T_end, dt, A, B):
    n = round(T_end / dt)
    assert abs(n * dt - T_end) < 1e-9 * T_end
    x = x0
    for _ in range(n):
        x = be_ode_step(x, dt, A, B)
    return x


def oxidant_D_k(B, A, eps):
    """D = B/(2 eps) and k = 2D/A (h -> infinity) in um^2/h and um/h."""
    D = B / (2 * eps)
    return D, 2 * D / A


# ------------------------------------------------------------------------------------------------ moving grid
@dataclass
class MovingGridResult:
    x: float
    c: np.ndarray
    times: np.ndarray
    xs: np.ndarray
    residuals: np.ndarray        # per-step oxygen budget residual (um, concentrations in units of N1)
    iterations: np.ndarray       # tridiagonal solves per step


def moving_grid(B, A, eps, x0, T_end, dt, M=20, tol=1e-15, max_iter=100):
    """Transient diffusion of the oxidant in the growing oxide (lecture notes §8.8), backward Euler."""
    D, k = oxidant_D_k(B, A, eps)
    dxi = 1.0 / M
    xi_f = np.arange(M + 1) * dxi                 # faces
    xi_c = (np.arange(M) + 0.5) * dxi             # centres
    ci0 = eps / (1 + k * x0 / D)
    c = eps - (eps - ci0) * xi_c                  # quasi-steady straight profile
    x = x0
    n = round(T_end / dt)
    assert abs(n * dt - T_end) < 1e-9 * T_end
    xs, res, its = [x], [], []
    for _ in range(n):
        x_old, c_old = x, c
        content_old = x_old + x_old * c_old.sum() * dxi
        x_new = x_old
        for it in range(1, max_iter + 1):
            xdot = (x_new - x_old) / dt
            a = 2 * D / (x_new * dxi)
            g = D / (x_new * dxi)
            gamma = k * a / (a + k + xdot)
            # cell j: (x_new dxi/dt) c_j - G_{j-1/2} + G_{j+1/2} = (x_old dxi/dt) c_j^old, with the interior faces
            # G_f = (g - v_f) c_{f-1} - (g + v_f) c_f, v_f = xi_f xdot / 2. Off-diagonal magnitudes and row excesses:
            v = xi_f[1:M] * xdot / 2                  # interior faces 1..M-1
            lo_abs = np.concatenate([[0.0], g - v])
            up_abs = np.concatenate([g + v, [0.0]])
            s = np.full(M, x_old * dxi / dt)          # x_new dxi/dt + 2 v_j - 2 v_{j+1} = x_old dxi/dt (interior)
            s[0] += a                                 # first cell: the outer-surface face instead of a left face
            s[-1] = x_new * dxi / dt + (1 - dxi) * xdot + gamma   # last cell: the interface flux gamma c_M
            rhs = x_old * dxi / dt * c_old
            rhs[0] += a * eps
            c_new = thomas_excess(lo_abs, up_abs, s, rhs)
            ci = a * c_new[-1] / (a + k + xdot)
            x_next = x_old + dt * k * ci
            done = abs(x_next - x_new) <= tol * x_next
            x_new = x_next
            if done:
                break
        else:
            raise RuntimeError("fixed-point iteration did not converge")
        x, c = x_new, c_new
        G_surface = 2 * D / (x * dxi) * (eps - c[0])
        res.append(x + x * c.sum() * dxi - content_old - dt * G_surface)
        its.append(it)
        xs.append(x)
    return MovingGridResult(x, c, np.arange(n + 1) * dt, np.array(xs), np.array(res), np.array(its))
