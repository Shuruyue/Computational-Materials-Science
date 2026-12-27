"""Week 11: the pycalphad side — comparisons with the hand-written Gibbs energies and equilibria, and Task 4(a)(b)
(Cu–Mg, sublattices and an extrapolation trap; lecture notes §12.5, §12.9).

The three TDB files are read from the installed pycalphad package (tests/databases): COST507.tdb (Cu–Ni, Cu–Mg),
pbsn.tdb (Pb–Sn) and cumg.tdb (Cu–Mg: Liang et al., Calphad 22, 527 (1998), with the parameters of Coughanowr et al.,
Z. Metallkd. 82, 574 (1991); the system that chapter 9 of Lukas, Fries and Sundman's book works through). They are not
copied into this repository. pycalphad warnings are silenced so that no local path reaches the notebook output.
"""
from __future__ import annotations

import os
import warnings
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

warnings.filterwarnings("ignore")
import pycalphad  # noqa: E402
from pycalphad import Database, calculate, equilibrium, variables as v  # noqa: E402

P = 101325
CUMG_PHASES = ["LIQUID", "FCC_A1", "HCP_A3", "CU2MG", "CUMG2"]
COST507_CUMG_PHASES = ["LIQUID", "FCC_A1", "HCP_A3", "LAVES_C15", "CUMG2"]


def quiet(fn):
    """Run fn with warnings silenced (pycalphad's TDB parser warns with the local path of the file)."""
    def wrapper(*a, **k):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return fn(*a, **k)
    wrapper.__name__, wrapper.__doc__ = fn.__name__, fn.__doc__
    return wrapper


@lru_cache(maxsize=None)
@quiet
def database(name):
    return Database(os.path.join(os.path.dirname(pycalphad.__file__), "tests", "databases", name))


@quiet
def gm(dbname, comps, phase, temps, xs, substitutional=True):
    """pycalphad's GM at the given temperatures and mole fractions of the second component, shape (len(temps), len(xs)).
    Site fractions: [1 - x, x] for the liquid, [1 - x, x, 1] for a phase with a vacancy sublattice."""
    pts = np.array([[1 - x, x] for x in xs]) if substitutional else np.array([[1 - x, x, 1.0] for x in xs])
    res = calculate(database(dbname), comps, phase, T=list(temps), P=P, points=pts, N=1)
    return np.squeeze(res.GM.values).reshape(len(temps), len(xs))


def pure_melting_point(dbname, comps, solid, x, lo, hi):
    """T where pycalphad's GM of the liquid and of the solid are equal for the pure element x = 0 or x = 1."""
    def diff(T):
        return float(gm(dbname, comps, "LIQUID", [T], [x])[0, 0] - gm(dbname, comps, solid, [T], [x], substitutional=False)[0, 0])
    return brentq(diff, lo, hi, xtol=1e-9)


@quiet
def eq_point(dbname, comps, phases, element, x, T):
    """[(phase, x_element, phase fraction, site fractions), ...] of the stable phases."""
    eq = equilibrium(database(dbname), comps, phases, {v.X(element): x, v.T: T, v.P: P, v.N: 1})
    names = eq.Phase.values.squeeze()
    xe = eq.X.sel(component=element).values.squeeze()
    npf = eq.NP.values.squeeze()
    Y = eq.Y.values.squeeze()
    out = []
    for i, n in enumerate(np.atleast_1d(names)):
        if n:
            out.append((str(n), float(np.atleast_1d(xe)[i]), float(np.atleast_1d(npf)[i]), np.atleast_2d(Y)[i]))
    return out


def phase_fraction(dbname, comps, phases, element, x, T, name):
    return sum(f for n, _, f, _ in eq_point(dbname, comps, phases, element, x, T) if n == name)


def bisect(pred, lo, hi, tol=1e-3):
    """The temperature where pred changes from pred(lo) to pred(hi) (they must differ)."""
    plo = pred(lo)
    assert pred(hi) != plo
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if pred(mid) == plo:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def cumg_invariants(tol=1e-3):
    """The five invariant temperatures of cumg.tdb by bisection on a phase fraction (lecture notes §12.9). For the two
    compounds it is the temperature at which half of the alloy at the compound's composition is liquid; for Cu2Mg the
    true congruent maximum lies 0.01 K higher, at x_Mg = 0.334."""
    comps = ["CU", "MG", "VA"]
    liq = lambda x, T: phase_fraction("cumg.tdb", comps, CUMG_PHASES, "MG", x, T, "LIQUID")
    return {
        "L -> fcc + Cu2Mg (eutectic)": bisect(lambda T: liq(0.15, T) > 0, 950, 1050, tol),
        "Cu2Mg congruent melting": bisect(lambda T: liq(1 / 3, T) > 0.5, 1050, 1100, tol),
        "L -> Cu2Mg + CuMg2 (eutectic)": bisect(lambda T: liq(0.5, T) > 0, 800, 850, tol),
        "CuMg2 congruent melting": bisect(lambda T: liq(2 / 3, T) > 0.5, 825, 860, tol),
        "L -> CuMg2 + hcp (eutectic)": bisect(lambda T: liq(0.9, T) > 0, 740, 780, tol),
    }


@quiet
def cu2mg_fraction_curve(T0=1000, T1=3600, dT=20):
    """Phase fraction of CU2MG at x_Mg = 1/3 on a temperature grid (one equilibrium call)."""
    eq = equilibrium(database("cumg.tdb"), ["CU", "MG", "VA"], CUMG_PHASES,
                     {v.X("MG"): 1 / 3, v.T: (T0, T1 + dT / 2, dT), v.P: P, v.N: 1})
    T = eq.T.values
    names = eq.Phase.values.squeeze()
    npf = eq.NP.values.squeeze()
    frac = np.array([npf[i][names[i] == "CU2MG"].sum() for i in range(len(T))])
    return T, frac


def cost507_laves(T):
    """Stable phases of COST507 at x_Mg = 1/3. Its function for Mg ends at 3000 K, so T must stay below that."""
    assert T < 3000
    return eq_point("COST507.tdb", ["CU", "MG", "VA"], COST507_CUMG_PHASES, "MG", 1 / 3, T)


def cost507_laves_return(tol=1e-3):
    """The temperature from which LAVES_C15 is stable again in COST507 (x_Mg = 1/3)."""
    return bisect(lambda T: sum(f for n, _, f, _ in cost507_laves(T) if n == "LAVES_C15") > 0.5, 2700, 2900, tol)
