"""Week 11: Gibbs energies written by hand from the TDB files (lecture notes §0.1, §12.2–12.5).

Pb–Sn from pbsn.tdb (Ngai and Chang, Calphad 5, 267 (1981), TDB by Abe, Hashimoto and Sawada, NIMS 2011) and
Cu–Ni from COST507.tdb (an Mey, Calphad 16, 255 (1992)), both as shipped with pycalphad (read from the installed
package, not copied here); the pure-element functions are the SGTE values of Dinsdale. Every function is per mole of
atoms. R = 8.3145 J/(mol K), the value pycalphad uses. With it the two agree to round-off for Pb–Sn (2e-11 J/mol) and
to 3e-9 J/mol for Cu–Ni: pycalphad adds 1e-9 K to T_C against a division by zero, and with the same shift the
difference is 6e-11 J/mol.

SGTE functions are piecewise in T, G = a + bT + c T ln T + sum_n d_n T^n on [T_low, T_high); H, S and Cp follow
analytically: S = -dG/dT, H = G + TS, Cp = -T d2G/dT2. The phase functions accept complex compositions (np.log,
branches by the real part), so that G' can be taken with a complex step.

Magnetism (Inden–Hillert–Jarl): G_mag = RT ln(beta + 1) f(tau), tau = T/T_C, p = 0.28 for fcc; T_C and beta are
Redlich–Kister expansions in the composition and are divided by the antiferromagnetic factor -3 where negative.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

R_PYCALPHAD = 8.3145
R_CODATA = 8.314462618
M = {"CU": 63.546, "NI": 58.6934, "PB": 207.2, "SN": 118.71, "MG": 24.305}


# ------------------------------------------------------------------------------------------------ SGTE functions
@dataclass(frozen=True)
class Piece:
    """a + b T + c T ln T + sum d[n] T^n on [lo, hi)."""
    lo: float
    hi: float
    a: float
    b: float
    c: float = 0.0
    d: tuple = ()          # ((n, coefficient), ...)

    def G(self, T):
        g = self.a + self.b * T + self.c * T * np.log(T)
        for n, dn in self.d:
            g = g + dn * T**n
        return g

    def S(self, T):
        s = -self.b - self.c * (1 + np.log(T))
        for n, dn in self.d:
            s = s - n * dn * T ** (n - 1)
        return s

    def Cp(self, T):
        cp = -self.c
        for n, dn in self.d:
            cp = cp - n * (n - 1) * dn * T ** (n - 1)
        return cp


@dataclass(frozen=True)
class SGTE:
    pieces: tuple
    base: "SGTE | None" = None          # e.g. GPBLIQ = (its own pieces) + GHSERPB

    def _pick(self, T):
        for p in self.pieces:
            if T < p.hi:
                return p
        return self.pieces[-1]

    def _eval(self, T, what):
        T = float(np.real(T)) if np.ndim(T) == 0 else T
        if np.ndim(T) == 0:
            val = getattr(self._pick(T), what)(T)
        else:
            T = np.asarray(T, float)
            val = np.zeros_like(T)
            for i, t in enumerate(T):
                val[i] = getattr(self._pick(t), what)(t)
        if self.base is not None:
            val = val + self.base._eval(T, what)
        return val

    def G(self, T):
        return self._eval(T, "G")

    def S(self, T):
        return self._eval(T, "S")

    def H(self, T):
        return self.G(T) + np.asarray(T) * self.S(T)

    def Cp(self, T):
        return self._eval(T, "Cp")


# Cu–Ni (COST507.tdb)
GHSERCU = SGTE((Piece(298.15, 1357.77, -7770.458, 130.485235, -24.112392, ((2, -2.65684e-3), (3, 0.129223e-6), (-1, 52478))),
                Piece(1357.77, 3200.0, -13542.026, 183.803828, -31.38, ((-9, 364.167e27),))))
GCULIQ = SGTE((Piece(298.15, 1357.77, 5194.277, 120.973331, -24.112392,
                     ((2, -2.65684e-3), (3, 0.129223e-6), (-1, 52478), (7, -584.89e-23))),
               Piece(1357.77, 3200.0, -46.545, 173.881484, -31.38)))
GHSERNI = SGTE((Piece(298.15, 1728.0, -5179.159, 117.854, -22.096, ((2, -4.8407e-3),)),
                Piece(1728.0, 6000.0, -27840.655, 279.135, -43.10, ((-9, 1.12754e31),))))
GNILIQ = SGTE((Piece(298.15, 1728.0, 16414.686, -9.397, 0.0, ((7, -3.82318e-21),)),
               Piece(1728.0, 6000.0, 18290.88, -10.537, 0.0, ((-9, -1.12754e31),))), base=GHSERNI)

# Pb–Sn (pbsn.tdb)
GHSERPB = SGTE((Piece(298.15, 600.65, -7650.085, 101.715188, -24.5242231, ((2, -3.65895e-3), (3, -0.24395e-6))),
                Piece(600.65, 1200.0, -10531.115, 154.258155, -32.4913959, ((2, 1.54613e-3), (-9, 805.644e23))),
                Piece(1200.0, 5000.0, 4157.596, 53.154045, -18.9640637,
                      ((2, -2.882943e-3), (3, 0.098144e-6), (-1, -2696755), (-9, 805.644e23)))))
GPBLIQ = SGTE((Piece(298.15, 600.65, 4672.157, -7.750257, 0.0, ((7, -6.0144e-19),)),
               Piece(600.65, 5000.0, 4853.112, -8.066587, 0.0, ((-9, -8.05644e25),))), base=GHSERPB)
GPBBCT = SGTE((Piece(298.15, 5000.0, 489.0, 3.52),), base=GHSERPB)
GHSERSN = SGTE((Piece(100.0, 250.0, -7958.517, 122.750027, -25.858, ((2, 5.1185e-4), (3, -3.192767e-6), (-1, 18440))),
                Piece(250.0, 505.08, -5855.135, 65.427891, -15.961, ((2, -0.0188702), (3, 3.121167e-6), (-1, -61960))),
                Piece(505.08, 800.0, 2524.724, 3.989845, -8.2590486,
                      ((2, -0.016814429), (3, 2.623131e-6), (-1, -1081244), (-9, -1.2307e25))),
                Piece(800.0, 3000.0, -8256.959, 138.981456, -28.4512, ((-9, -1.2307e25),))))
GSNLIQ = SGTE((Piece(100.0, 505.06, 7104.222, -14.09088, 0.0, ((7, 1.49316649e-18),)),
               Piece(505.06, 3000.0, 6970.705, -13.813302, 0.0, ((-9, 1.24912e25),))), base=GHSERSN)
GSNFCC = SGTE((Piece(298.15, 3000.0, 4150.0, -5.2),), base=GHSERSN)


# ------------------------------------------------------------------------------------------------ magnetism
P_FCC = 0.28


def magnetic_D(p=P_FCC):
    return 518 / 1125 + 11692 / 15975 * (1 / p - 1)


def magnetic_f(tau, p=P_FCC):
    """Inden–Hillert–Jarl f(tau), branches chosen by the real part (complex tau allowed)."""
    D = magnetic_D(p)
    tau = np.asarray(tau)
    lo = 1 - (79 / (140 * p) / tau + 474 / 497 * (1 / p - 1) * (tau**3 / 6 + tau**9 / 135 + tau**15 / 600)) / D
    hi = -(tau**-5 / 10 + tau**-15 / 315 + tau**-25 / 1500) / D
    return np.where(np.real(tau) <= 1, lo, hi)


def magnetic_G(T, Tc, beta, R=R_PYCALPHAD, p=P_FCC, afm=-3.0):
    """RT ln(beta + 1) f(T/Tc), with Tc and beta divided by the antiferromagnetic factor where negative."""
    Tc = np.where(np.real(Tc) < 0, Tc / afm, Tc)
    beta = np.where(np.real(beta) < 0, beta / afm, beta)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):          # T / Tc is huge next to T_C(x) = 0
        g = R * T * np.log(beta + 1) * magnetic_f(T / Tc, p)
    return np.where(np.real(Tc) == 0, 0.0, g)


def magnetic_H(T, Tc, beta, R=R_PYCALPHAD, h=1e-20):
    """H_mag = G_mag - T dG_mag/dT with the temperature derivative by a complex step."""
    dG = np.imag(magnetic_G(T + 1j * h, Tc, beta, R)) / h
    return np.real(magnetic_G(T, Tc, beta, R)) - T * dG


# ------------------------------------------------------------------------------------------------ phases
def ideal(x, T, R):
    return R * T * ((1 - x) * np.log(1 - x) + x * np.log(x))


def rk(x, L):
    """x(1 - x) sum L_k (x_A - x_B)^k, the first-named constituent being A (x = x_B)."""
    s = (1 - x) - x
    return x * (1 - x) * sum(Lk * s**k for k, Lk in enumerate(L))


@dataclass
class Phase:
    """A binary substitutional phase: endmember functions, RK coefficients L_k(T), optional magnetism."""
    name: str
    ref_A: SGTE
    ref_B: SGTE
    L: tuple                               # functions of T
    magnetic: tuple | None = None          # (Tc(x), beta(x)) functions
    dL0: float = 0.0                       # added to L0 (sensitivity studies)
    mag_on: bool = True

    def excess(self, x, T):
        return rk(x, [f(T) + (self.dL0 if k == 0 else 0.0) for k, f in enumerate(self.L)])

    def Gmag(self, x, T, R=R_PYCALPHAD):
        if self.magnetic is None or not self.mag_on:
            return 0.0 * x
        return magnetic_G(T, self.magnetic[0](x), self.magnetic[1](x), R)

    def G(self, x, T, R=R_PYCALPHAD):
        x = np.asarray(x) if np.ndim(x) else x
        return ((1 - x) * self.ref_A.G(T) + x * self.ref_B.G(T) + ideal(x, T, R) + self.excess(x, T)
                + self.Gmag(x, T, R))

    def with_changes(self, **kw):
        d = dict(self.__dict__)
        d.update(kw)
        return Phase(**d)


# Pb–Sn, x = x_Sn
PBSN_LIQUID = Phase("LIQUID", GPBLIQ, GSNLIQ, (lambda T: 5125 + 1.46424 * T, lambda T: 293.82))
PBSN_FCC = Phase("FCC_A1", GHSERPB, GSNFCC, (lambda T: 5132.41 + 1.56312 * T,))
PBSN_BCT = Phase("BCT_A5", GPBBCT, GHSERSN, (lambda T: 17117.78 - 11.8066 * T,))
PBSN = {"LIQUID": PBSN_LIQUID, "FCC_A1": PBSN_FCC, "BCT_A5": PBSN_BCT}


# Cu–Ni, x = x_Ni
def cuni_Tc(x):
    return 633 * x + x * (1 - x) * (-935.5 - 594.9 * ((1 - x) - x))


def cuni_beta(x):
    s = (1 - x) - x
    return 0.52 * x + x * (1 - x) * (0.52 - 0.7316 * s - 0.3174 * s**2)


CUNI_LIQUID = Phase("LIQUID", GCULIQ, GNILIQ, (lambda T: 12048.61 + 1.29893 * T, lambda T: -1861.61 + 0.94201 * T))
CUNI_FCC = Phase("FCC_A1", GHSERCU, GHSERNI, (lambda T: 8047.72 + 3.42217 * T, lambda T: -2041.3 + 0.99714 * T),
                 magnetic=(cuni_Tc, cuni_beta))
CUNI = {"LIQUID": CUNI_LIQUID, "FCC_A1": CUNI_FCC}


# ------------------------------------------------------------------------------------------------ helpers
NI_MAGNETIC = (633.0, 0.52)            # T_C (K) and beta of fcc Ni


def melting_point(liquid: SGTE, solid: SGTE, lo, hi, magnetic=None):
    """T where G_liquid = G_solid, by brentq; returns (Tm, dH_fus, dS_fus) with dS_fus = S_liquid - S_solid from the
    analytic S of the pieces. magnetic = (T_C, beta) adds the magnetic term of the solid, which is part of G_solid:
    for Ni it is -1.69 J/mol at the melting point, far above T_C, and raises Tm by 0.167 K. A difference quotient is
    wrong here: Cu, Pb and Sn melt exactly at a break of their SGTE functions, where G_liquid - G_solid jumps by 1.5e-4
    to 8.5e-4 J/mol (rounded coefficients), so a central difference across the break mixes two pieces."""
    from scipy.optimize import brentq
    gm = (lambda T: 0.0) if magnetic is None else (lambda T: magnetic_G(T, *magnetic))
    dG = lambda T: liquid.G(T) - solid.G(T) - float(np.real(gm(T)))
    Tm = brentq(dG, lo, hi, xtol=1e-12, rtol=1e-15)
    dS = liquid.S(Tm) - solid.S(Tm) + float(np.imag(gm(Tm + 1e-20j))) / 1e-20       # S_mag = -dG_mag/dT
    return Tm, Tm * dS, dS


def wt_to_x(w, MA, MB):
    """Weight percent of B -> mole fraction of B."""
    return (w / MB) / (w / MB + (100 - w) / MA)


def x_to_wt(x, MA, MB):
    return 100 * x * MB / (x * MB + (1 - x) * MA)


def sublattice_x(y1, y2, a=2, c=1):
    """x_B on (A,B)_a(A,B)_c from the site fractions of B on each sublattice."""
    return (a * y1 + c * y2) / (a + c)


def sublattice_entropy(y1, y2, a=2, c=1, R=R_PYCALPHAD):
    """Configurational entropy per mole of atoms, y = fraction of B on each sublattice."""
    s = lambda y: y * np.log(y) + (1 - y) * np.log(1 - y)
    return -R * (a * s(y1) + c * s(y2)) / (a + c)
