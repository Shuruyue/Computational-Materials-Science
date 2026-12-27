"""Week 11, Tasks 1–3 and 4(c): phase equilibria from the hand-written Gibbs energies (lecture notes §12.6–12.8).

Derivatives: G' by a complex step, Im G(x + ih)/h with h = 1e-20 (no cancellation); G'' by a central difference of G'
(h = 1e-5, less next to a pure element), used only in Jacobians. Chemical potentials mu_A = G - x G', mu_B = G + (1 - x) G'.

Global step: the lower convex hull of all phases sampled at x_i = i/M (monotone chain); a step between neighbouring
hull vertices wider than one spacing, or between vertices of different phases, is a two-phase region.
Local step: Newton on (x1, x2) with f1 = G1'(x1) - G2'(x2), f2 = mu_A1(x1) - mu_A2(x2) until both chemical-potential
differences are below 1e-9 J/mol, halving the step whenever it would leave (0, 1); a tie line is returned only if they
are below 1e-6 J/mol and, inside one phase, only if x1 and x2 differ; otherwise an error is raised. Three phases:
fsolve on (x_L, x_alpha, x_beta, T) with mu_A and mu_B equal in L–alpha and L–beta (divided by 1000).
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.optimize import brentq, fsolve, minimize_scalar

from tdb_gibbs import Phase

H_CS = 1e-20
H_FD = 1e-5


def dG(phase: Phase, x, T):
    return np.imag(phase.G(x + 1j * H_CS, T)) / H_CS


def d2G(phase: Phase, x, T, h=H_FD):
    h = min(h, x / 2, (1 - x) / 2)               # x - h and x + h must stay inside (0, 1), where ln x is defined
    return (dG(phase, x + h, T) - dG(phase, x - h, T)) / (2 * h)


def mu(phase: Phase, x, T):
    g, g1 = np.real(phase.G(x, T)), dG(phase, x, T)
    return g - x * g1, g + (1 - x) * g1


# ------------------------------------------------------------------------------------------------ convex hull
def lower_hull(px, py):
    hull = []
    for i in range(len(px)):
        while len(hull) >= 2:
            j, k = hull[-2], hull[-1]
            if (px[k] - px[j]) * (py[i] - py[j]) - (py[k] - py[j]) * (px[i] - px[j]) <= 0:
                hull.pop()
            else:
                break
        hull.append(i)
    return hull


def hull_gaps(phases: dict, T, M=2000):
    """Two-phase regions from the lower hull of all phases: [(x1, phase1, x2, phase2), ...]."""
    xs, gs, labels = [], [], []
    x = np.arange(1, M) / M
    for name, ph in phases.items():
        xs.append(x)
        gs.append(np.real(ph.G(x, T)))
        labels += [name] * len(x)
    xs, gs = np.concatenate(xs), np.concatenate(gs)
    labels = np.array(labels)
    order = np.lexsort((gs, xs))
    xs, gs, labels = xs[order], gs[order], labels[order]
    keep = np.r_[True, np.diff(xs) > 0]          # only the lowest phase at each x (else the last x adds a vertical step)
    xs, gs, labels = xs[keep], gs[keep], labels[keep]
    h = lower_hull(xs, gs)
    gaps = []
    for a, b in zip(h[:-1], h[1:]):
        if xs[b] - xs[a] > 1.5 / M or labels[a] != labels[b]:
            gaps.append((float(xs[a]), str(labels[a]), float(xs[b]), str(labels[b])))
    return gaps


# ------------------------------------------------------------------------------------------------ Newton
def two_phase(p1: Phase, p2: Phase, T, x1, x2, tol=1e-9, max_iter=50, accept=1e-6):
    """Newton for mu_A and mu_B equal in p1 at x1 and p2 at x2. Returns (x1, x2, steps, final |d mu|); |d mu| is below
    tol, or below accept when x no longer changes. Without a tie line at T, or from a start too far away, Newton runs to a
    pure element or stalls: that raises RuntimeError instead of returning a wrong tie line. So does |x1 - x2| < 1e-3 when
    p1 is p2: inside one phase x1 = x2 solves the equations at any composition (a gap is that narrow only within 3e-4 K of
    the critical point). Where stable and metastable solutions exist, the start decides: take it from the hull."""
    for it in range(1, max_iter + 1):
        g1a, g1b = dG(p1, x1, T), dG(p2, x2, T)
        g2a, g2b = d2G(p1, x1, T), d2G(p2, x2, T)
        muA1, muB1 = mu(p1, x1, T)
        muA2, muB2 = mu(p2, x2, T)
        f = np.array([g1a - g1b, muA1 - muA2])
        J = np.array([[g2a, -g2b], [-x1 * g2a, x2 * g2b]])
        try:
            dx = -np.linalg.solve(J, f)
        except np.linalg.LinAlgError:
            break
        if not np.all(np.isfinite(dx)):
            break
        lam = 1.0
        while not (0 < x1 + lam * dx[0] < 1 and 0 < x2 + lam * dx[1] < 1):
            lam /= 2
        x1, x2 = x1 + lam * dx[0], x2 + lam * dx[1]
        muA1, muB1 = mu(p1, x1, T)
        muA2, muB2 = mu(p2, x2, T)
        err = max(abs(muA1 - muA2), abs(muB1 - muB2))
        if p1 is p2 and err < accept and abs(x1 - x2) < 1e-3:
            break
        if err < tol:
            return float(x1), float(x2), it, err
        if np.max(np.abs(lam * dx)) < 1e-15:
            # converged to round-off in x: near x = 1, mu_A changes by about RT/(1 - x) per unit x, so one unit in the
            # last place of x (1e-16) is ~1e-8 J/mol at 1 - x = 5e-5 and 1e-9 J/mol cannot be resolved
            if err < accept:
                return float(x1), float(x2), it, err
            break
    raise RuntimeError(f"two-phase Newton did not converge (T = {T}, last x1 = {x1}, x2 = {x2})")


def tie_line(phases: dict, T, M=1000, pair=None):
    """Hull start + Newton for the (first) two-phase region; pair = (phase1, phase2) selects a region."""
    for x1, n1, x2, n2 in hull_gaps(phases, T, M):
        if pair is None or (n1, n2) == pair:
            return (n1, n2) + two_phase(phases[n1], phases[n2], T, x1, x2)
    return None


def continuation(p1: Phase, p2: Phase, temps, x1, x2):
    """Tie lines along a list of temperatures, each started from the previous solution."""
    out = []
    for T in temps:
        x1, x2, it, err = two_phase(p1, p2, T, x1, x2)
        out.append((T, x1, x2))
    return np.array(out)


def three_phase(pL: Phase, pa: Phase, pb: Phase, guess):
    """Eutectic: mu_A, mu_B equal in L–alpha and L–beta; unknowns (x_L, x_alpha, x_beta, T). Returns the solution and the
    four differences left (J/mol). From a guess too far away fsolve stays where it is: differences above 1e-6 J/mol raise
    RuntimeError."""
    def eqs(v):
        xL, xa, xb, T = v
        aL, bL = mu(pL, xL, T)
        aa, ba = mu(pa, xa, T)
        ab, bb = mu(pb, xb, T)
        return [(aL - aa) / 1000, (bL - ba) / 1000, (aL - ab) / 1000, (bL - bb) / 1000]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        sol, info, ier, msg = fsolve(eqs, guess, xtol=1e-14, full_output=True)
    resid = np.abs(np.array(eqs(sol))) * 1000
    if not resid.max() < 1e-6:
        raise RuntimeError(f"no three-phase point found from {guess}: chemical potentials differ by {resid.max():.1e} J/mol")
    return sol, resid


# ------------------------------------------------------------------------------------------------ miscibility gap
def spinodal_temperature(phase: Phase, x, lo=100.0, hi=1500.0):
    """T at which G''(x, T) = 0 (brentq in T)."""
    return brentq(lambda T: d2G(phase, x, T), lo, hi, xtol=1e-10)


def critical_point(phase: Phase, bounds=(0.4, 0.8)):
    res = minimize_scalar(lambda x: -spinodal_temperature(phase, x), bounds=bounds, method="bounded",
                          options={"xatol": 1e-8})
    return float(res.x), float(-res.fun)


def lever(x0, x1, x2):
    """Fraction of the x2 phase."""
    return (x0 - x1) / (x2 - x1)


def eutectic_with_shift(phases: dict, dL0: dict, guess=(0.73, 0.29, 0.985, 456)):
    """The Pb–Sn eutectic with L0 of some phases shifted (J/mol): {phase name: dL0}."""
    p = {k: ph.with_changes(dL0=dL0.get(k, 0.0)) for k, ph in phases.items()}
    sol, resid = three_phase(p["LIQUID"], p["FCC_A1"], p["BCT_A5"], guess)
    return sol
