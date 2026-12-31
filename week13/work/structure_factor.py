"""Week 13: the structure factor and three characteristic lengths (lecture notes §14.5, §14.7).

S(k) = |c_hat|^2/N^2 averaged over the shell |k| = m dk, m = round(|k|/dk), dk = 2 pi/L, every rfft coefficient entering
with the number of wave vectors it stands for. The lengths:
    all k       L1 = 2 pi sum S / sum |k| S over every wave vector k != 0,
    truncated   the same sums over the wave vectors of the shells up to 2.5 times the peak: shell m enters with its
                average S and its number of wave vectors (about 2 pi m),
    energy      L_F = 2 sigma A / F, the period of the stripe pattern that has the same length of interface.
"""
from __future__ import annotations

import numpy as np

from spectral_ch import SIGMA, abs2

CUT = 2.5


class Shells:
    """Shell index of every rfft2 coefficient and the number of wave vectors per shell (k = 0 is shell 0)."""

    def __init__(self, grid):
        self.grid = grid
        self.dk = 2 * np.pi / grid.L
        self.index = np.rint(grid.kabs / self.dk).astype(int).ravel()
        self.count = np.bincount(self.index, weights=grid.weight.ravel())
        self.k = self.dk * np.arange(self.count.size)

    def average(self, ch):
        """S(k) per shell; shell 0 (the mean composition) is set to 0."""
        s = (self.grid.weight * abs2(ch)).ravel() / self.grid.points
        s[0] = 0.0
        return np.bincount(self.index, weights=s, minlength=self.count.size) / self.count


def peak(k, S):
    return float(k[1 + np.argmax(S[1:])])


def truncated_moment(k, S, count, cut=CUT):
    """First moment sum k S/sum S over the wave vectors of the shells with 0 < k <= cut x peak."""
    use = (k > 0) & (k <= cut * peak(k, S) * (1 + 1e-12))
    w = S[use] * count[use]
    return float(np.sum(k[use] * w) / np.sum(w))


def full_moment(ch, grid):
    """First moment over every wave vector except 0."""
    s = abs2(ch)
    s.flat[0] = 0.0
    return grid.ksum(grid.kabs * s) / grid.ksum(s)


def lengths(ch, grid, shells, F):
    """(L_F, truncated L1, L1 over all k) and S(k)."""
    S = shells.average(ch)
    return (2 * SIGMA * grid.area / F, 2 * np.pi / truncated_moment(shells.k, S, shells.count),
            2 * np.pi / full_moment(ch, grid)), S


def tail_share(k, S, count, cut=CUT):
    """Part of the numerator sum |k| S (over wave vectors) that comes from k > cut x peak."""
    q = k * S * count
    return float(np.sum(q[k > cut * peak(k, S) * (1 + 1e-12)]) / np.sum(q))
