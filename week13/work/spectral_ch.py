"""Week 13: the Cahn–Hilliard equation by the semi-implicit Fourier method (lecture notes §14.1–14.4).

c_t = M lap mu, mu = f'(c) - kappa lap c, on a periodic line or square, double well f = (c^2 - 1)^2/4, M = kappa = 1.
In Fourier space lap is multiplication by -k^2. The stiff linear term -M kappa k^4 c_hat is taken at the new time,
which is only a division because every k is on its own; the nonlinear f'(c) is evaluated point by point in real space at
the old time:
    c_hat <- [c_hat - dt M k^2 F(f'(c))] / (1 + dt M kappa k^4),        c = F^-1(c_hat),
two transforms per step. The state is c_hat. For k = 0 the step is c_hat <- (c_hat - 0) x 1, so the total amount does
not change at all. The stabilised form adds dt M A k^2 c_hat on both sides (left at the new time, right at the old one).

Grid(..., symbol="difference") replaces k^2 by the symbol of the three-point (five-point) Laplacian,
K^2 = (4/dx^2) sin^2(k dx/2) per direction, which is week 12's space discretization with this time stepping.
rfft keeps only the wave numbers n >= 0 of the last axis; every sum over k below counts the columns 0 < n < N/2 twice.
"""
from __future__ import annotations

import numpy as np

M_MOB = 1.0
KAPPA = 1.0
SIGMA = 2 * np.sqrt(2) / 3                     # energy per length of the flat tanh interface (week 12)


def f(c):
    return 0.25 * (c * c - 1) ** 2


def fprime(c):
    return c * (c * c - 1)


def abs2(z):
    return z.real**2 + z.imag**2


class Grid:
    """Periodic grid, N points per side, spacing dx, dim = 1 or 2; k2 is the symbol of -lap on the rfft half plane."""

    def __init__(self, N, dx=1.0, dim=2, symbol="spectral"):
        self.N, self.dx, self.dim, self.symbol = N, dx, dim, symbol
        self.L = N * dx
        self.cell = dx**dim
        self.points = N**dim
        self.area = self.points * self.cell
        k, kr = 2 * np.pi * np.fft.fftfreq(N, dx), 2 * np.pi * np.fft.rfftfreq(N, dx)
        one = {"spectral": lambda q: q * q, "difference": lambda q: (2 / dx * np.sin(q * dx / 2)) ** 2}[symbol]
        self.k2 = one(kr) if dim == 1 else one(k)[:, None] + one(kr)[None, :]
        self.kabs = kr if dim == 1 else np.sqrt(k[:, None] ** 2 + kr[None, :] ** 2)
        w = np.full(kr.size, 2.0)
        w[0] = 1.0
        if N % 2 == 0:
            w[-1] = 1.0
        self.weight = np.ascontiguousarray(np.broadcast_to(w, self.k2.shape))

    def forward(self, c):
        return np.fft.rfft(c) if self.dim == 1 else np.fft.rfft2(c)

    def inverse(self, ch):
        return np.fft.irfft(ch, n=self.N) if self.dim == 1 else np.fft.irfft2(ch, s=(self.N, self.N))

    def x(self, centred=False):
        return (np.arange(self.N) + (0.5 if centred else 0.0)) * self.dx

    def ksum(self, values):
        """Sum over all wave vectors of a quantity given on the rfft half plane."""
        return float(np.sum(self.weight * values))


class Stepper:
    """One semi-implicit step c_hat -> c_hat; the factors depend only on the grid, dt and A."""

    def __init__(self, grid, dt, A=0.0):
        k2 = grid.k2
        self.grid = grid
        self.explicit = dt * M_MOB * k2
        self.inverse_den = 1 / (1 + dt * M_MOB * (A * k2 + KAPPA * k2 * k2))
        self.keep = 1 + dt * M_MOB * A * k2 if A else None

    def __call__(self, ch):
        new = self.grid.forward(fprime(self.grid.inverse(ch)))
        new *= self.explicit
        np.subtract(ch if self.keep is None else self.keep * ch, new, out=new)
        new *= self.inverse_den
        return new

    def run(self, ch, nsteps):
        for _ in range(nsteps):
            ch = self(ch)
        return ch


def gradient_energy(ch, grid):
    """(kappa/2) int |grad c|^2 by Parseval: sum_j |grad c_j|^2 = (1/points) sum_k k^2 |c_hat|^2."""
    return 0.5 * KAPPA * grid.ksum(grid.k2 * abs2(ch)) * grid.cell / grid.points


def energy(ch, grid, c=None):
    c = grid.inverse(ch) if c is None else c
    return float(np.sum(f(c))) * grid.cell + gradient_energy(ch, grid)


def chemical_potential(ch, grid):
    return fprime(grid.inverse(ch)) + KAPPA * grid.inverse(grid.k2 * ch)


def noise_field(N, c0, seed, scale=0.01):
    """c0 + scale x standard normal numbers from default_rng(seed), then shifted so that the mean is c0."""
    c = c0 + scale * np.random.default_rng(seed).standard_normal((N, N))
    return c + (c0 - c.mean())


def two_interfaces(grid):
    """tanh((x - L/4)/sqrt 2) tanh((3L/4 - x)/sqrt 2) at the cell centres of a 1D grid."""
    x, L = grid.x(centred=True), grid.L
    return np.tanh((x - L / 4) / np.sqrt(2)) * np.tanh((3 * L / 4 - x) / np.sqrt(2))
