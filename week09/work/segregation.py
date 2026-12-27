"""Week 9, option B: boron drive-in under a growing oxide, with segregation at the moving Si/SiO2 interface
(lecture notes §10.5–10.7).

Physics. Dry oxidation at 1100 C of (100) silicon (week 7's Deal–Grove) consumes silicon: the interface sits at
X(t) = 0.44 (x_ox(t) - x_i) below the original surface and moves with V = dX/dt. Boron entering the oxide has
concentration c_i / m per oxide volume; per unit of consumed silicon that is r c_i with r = 1/(0.44 m). The boron
balance across the moving interface is -D c_x = c_i V (1 - r): for m < 2.27 (r > 1, boron) the oxide takes more
than the consumed silicon held and the silicon side is depleted. The silicon occupies [X(t), L], L = 4 um, with a
closed far end. At t = 0 the x_i = 25 nm of oxide are already there and free of boron, as the assignment sets it up: the
0.44 x_i = 11 nm of silicon they consumed are not counted (bare_start_drivein grows them during the first minutes
instead). Boron neither diffuses in the oxide nor escapes from it, and D is constant.

Scheme. Landau coordinate xi = (x - X)/(L - X) in [0, 1], fixed cells in xi (stretched faces
xi_f = (e^{beta s} - 1)/(e^beta - 1), beta = 4.5, or uniform), cell widths h_j = (L - X) dxi_j. A face at xi_f
moves with v_f = V (1 - xi_f), and the flux through it is
    G = (D/dx)(c_L - c_R) - v_f (c_L + c_R)/2,          dx = the actual distance of the two centres,
the interface face carries -r c_i V with c_i = c_0 / (1 + (r - 1) V h_0 / (2D)) (the first cell extrapolated
half a cell to the interface with the interface condition), and the far end is closed. Each cell then obeys
d(h_j c_j)/dt = G_{j-1/2} - G_{j+1/2}. Per step V = (X(t + dt) - X(t))/dt, the cell widths and centre distances
are taken at both time levels (the geometric conservation law: a cell changes its width by exactly dt times
the difference of its two face velocities, h^{n+1} - h^n = -V dt dxi), and the theta method is applied:
Crank–Nicolson, the first step replaced by two backward-Euler half steps (Rannacher). The boron that leaves through
the interface is accumulated with the same theta weights, Q_ox += dt [theta g^{n+1} c_0^{n+1} + (1 - theta) g^n c_0^n], g = r V/(1 + (r - 1) V h_0/(2D)),
so Q_Si + Q_ox is conserved to round-off. One tridiagonal solve per step (week 7's Thomas).

Units: um, hours, D in um^2/h; concentrations divided by the predeposition Cs (by C_B in the similarity test);
doses in cm^-2 = Cs x (um x c) x 1e-4.
"""
from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.special import erfc

WEEK07 = Path(__file__).resolve().parents[2] / "week07" / "work"
if str(WEEK07) not in sys.path:
    sys.path.append(str(WEEK07))
import doping  # noqa: E402
from fvm import stretched_faces, thomas  # noqa: E402
from oxidation import rates  # noqa: E402

from hand_calculations import segregation_ratio, similarity_coefficients  # noqa: E402

L = 4.0                                   # um
BETA = 4.5
M_BORON = 0.3
T_DRIVE = 1.0                             # h
T0_SIM = 0.01                             # h: start of the similarity test
CS, CB = doping.CS, doping.CB             # cm^-3
UM_TO_CM = 1e-4
CM2_S_TO_UM2_H = 1e8 * 3600
D_DRIVE = doping.D_boron(1100) * CM2_S_TO_UM2_H       # um^2/h
DRY = rates(1100, "dry", "100")
ALPHA = 0.44 * np.sqrt(DRY.B)             # um/h^(1/2): X = alpha sqrt(t) when x_i = 0 and A is negligible
ETA0 = ALPHA / (2 * np.sqrt(D_DRIVE))
S1 = doping.S1                            # sqrt(D1 t1) of the predeposition, um
Q0 = doping.Q_EXACT                       # 2 Cs sqrt(D1 t1 / pi), cm^-2


def X_dry(t):
    """Interface depth (um) after t hours of dry oxidation at 1100 C from x_i = 25 nm."""
    return 0.44 * (DRY.x(t) - DRY.xi)


def X_still(t):
    return 0.0


def X_similarity(t, t0=T0_SIM):
    return ALPHA * np.sqrt(t0 + t)


# ------------------------------------------------------------------------------------------------ the scheme
@dataclass
class MovingRun:
    xi_faces: np.ndarray
    X: float                      # final interface position (um)
    c: np.ndarray                 # final cell values
    content0: float               # sum h c at t = 0 (um x concentration unit)
    content: float                # sum h c at the end
    Q_ox: float                   # accumulated boron in the oxide, same units
    c_i: float                    # final interface value (extrapolated)

    @property
    def x_centres(self):
        xc = 0.5 * (self.xi_faces[:-1] + self.xi_faces[1:])
        return self.X + xc * (L - self.X)

    @property
    def balance(self):
        """Q_Si + Q_ox - Q_Si(0), relative to Q_Si(0)."""
        return (self.content + self.Q_ox - self.content0) / self.content0


def xi_grid(N, beta=BETA):
    return stretched_faces(N, 1.0, beta)


def _operator(X, V, xi_f, D, r):
    """Net inflow R c = G_{j-1/2} - G_{j+1/2} at geometry X and step velocity V: (lower, diag, upper, g)."""
    dxi = np.diff(xi_f)
    xi_c = 0.5 * (xi_f[:-1] + xi_f[1:])
    span = L - X
    a = D / (span * np.diff(xi_c))                # interior faces 1..N-1
    v = V * (1 - xi_f[1:-1])
    h0 = span * dxi[0]
    g = r * V / (1 + (r - 1) * V * h0 / (2 * D))
    N = len(dxi)
    lower = np.zeros(N)
    upper = np.zeros(N)
    diag = np.zeros(N)
    lower[1:] = a - v / 2                         # c_{j-1} through the left face of cell j
    upper[:-1] = a + v / 2                        # c_{j+1} through the right face of cell j
    diag[1:] -= a + v / 2                         # the left face takes G = a (c_{j-1} - c_j) - v (c_{j-1} + c_j)/2
    diag[:-1] -= a - v / 2                        # the right face
    diag[0] -= g                                  # the interface face: G = -g c_0
    return lower, diag, upper, g


def _apply(lower, diag, upper, c):
    y = diag * c
    y[1:] += lower[1:] * c[:-1]
    y[:-1] += upper[:-1] * c[1:]
    return y


def moving_run(N, X_of_t, c_init, r, D=D_DRIVE, T_end=T_DRIVE, nsteps=None, beta=BETA, rannacher=True):
    """The scheme of the module docstring from the cell values c_init at t = 0 to T_end."""
    xi_f = xi_grid(N, beta)
    dxi = np.diff(xi_f)
    nsteps = round(4 * N / 3) if nsteps is None else nsteps
    dt = T_end / nsteps
    c = np.asarray(c_init, float).copy()
    X0 = X_of_t(0.0)
    content0 = float(np.dot((L - X0) * dxi, c))
    Q_ox = 0.0
    V = 0.0
    for n in range(nsteps):
        subs = [(n * dt, dt / 2, 1.0), (n * dt + dt / 2, dt / 2, 1.0)] if (rannacher and n == 0) else [(n * dt, dt, 0.5)]
        for t, k, theta in subs:
            Xa, Xb = X_of_t(t), X_of_t(t + k)
            V = (Xb - Xa) / k
            la, da, ua, ga = _operator(Xa, V, xi_f, D, r)
            lb, db, ub, gb = _operator(Xb, V, xi_f, D, r)
            rhs = (L - Xa) * dxi / k * c
            if theta < 1:
                rhs += (1 - theta) * _apply(la, da, ua, c)
            new = thomas(-theta * lb, (L - Xb) * dxi / k - theta * db, -theta * ub, rhs)
            Q_ox += k * (theta * gb * new[0] + (1 - theta) * ga * c[0])
            c = new
    X = X_of_t(T_end)
    h0 = (L - X) * dxi[0]
    c_i = c[0] / (1 + (r - 1) * V * h0 / (2 * D))
    return MovingRun(xi_f, X, c, content0, float(np.dot((L - X) * dxi, c)), Q_ox, float(c_i))


# ------------------------------------------------------------------------------------------------ the problems
def predep_cells(xi_f, X0=0.0):
    """Exact cell averages of the predeposition erfc on the faces X0 + xi_f (L - X0) (week 7)."""
    return doping.predep_cell_averages(X0 + xi_f * (L - X0), S1)


def uniform_invariance(N):
    """B1(a): c = 1, r = 1, dry oxidation for 1 h."""
    return moving_run(N, X_dry, np.ones(N), 1.0)


def nitrogen_drivein(N):
    """B1(b): V = 0 (inert ambient) from the exact predeposition cell averages."""
    return moving_run(N, X_still, predep_cells(xi_grid(N)), segregation_ratio(M_BORON))


def dry_drivein(N, m=M_BORON):
    """B3: predeposition then 1 h of dry oxidation at 1100 C with segregation coefficient m."""
    return moving_run(N, X_dry, predep_cells(xi_grid(N), X_dry(0.0)), segregation_ratio(m))


def bare_start_drivein(N, t_grow, m=M_BORON, nsteps=1800):
    """dry_drivein starting from bare silicon: the first x_i = 25 nm of oxide grow at a constant rate during the first
    t_grow hours, on top of the Deal–Grove growth. They stand for the fast initial growth that x_i summarizes; how it
    runs in time is an assumption, so this shows the size of the effect of the starting condition."""
    X = lambda t: X_dry(t) + 0.44 * DRY.xi * min(1.0, t / t_grow)
    return moving_run(N, X, predep_cells(xi_grid(N)), segregation_ratio(m), nsteps=nsteps)


def similarity_profile(x, t, m=M_BORON, D=D_DRIVE):
    """c / C_B = 1 + A erfc(x / (2 sqrt(D t))) in the silicon ahead of X = alpha sqrt(t) (x from the original
    surface)."""
    _, _, A, _ = similarity_coefficients(ETA0, m)
    return 1 + A * erfc(np.asarray(x, float) / (2 * np.sqrt(D * t)))


def similarity_run(N, m=M_BORON, t0=T0_SIM):
    """B2: uniform grid, N steps over 1 h from the similarity profile at t0 (cell-centre values)."""
    xi_f = xi_grid(N, beta=0)
    X0 = X_similarity(0.0, t0)
    xc0 = X0 + 0.5 * (xi_f[:-1] + xi_f[1:]) * (L - X0)
    run = moving_run(N, lambda t: X_similarity(t, t0), similarity_profile(xc0, t0, m), segregation_ratio(m),
                     nsteps=N, beta=0)
    exact = similarity_profile(run.x_centres, t0 + T_DRIVE, m)
    return run, float(np.max(np.abs(run.c - exact)))


# ------------------------------------------------------------------------------------------------ outputs
def junction(run: MovingRun):
    """Depth (um, from the original surface) where c = C_B: ln c interpolated linearly between two centres."""
    return float(doping.junction_numeric(run.x_centres, run.c))


def dose_cm2(content):
    return CS * content * UM_TO_CM


def peak(run: MovingRun):
    """(max c x Cs in cm^-3, its depth below the interface in um), at the cell centre of the maximum."""
    j = int(np.argmax(run.c))
    return float(CS * run.c[j]), float(run.x_centres[j] - run.X)


def smith_junction():
    return float(doping.exact_junction())


def smith_surface():
    return float(CS * doping.drivein_surface())
