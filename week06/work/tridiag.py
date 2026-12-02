"""Week 6: the Thomas algorithm for one system or for many systems at once (lecture notes §7.2).

ADI solves one tridiagonal system per grid line, all with the same matrix. Thomas is then vectorized over the
lines: the loop runs over the rows, and each step updates a whole row of right-hand sides with NumPy. For a single
long system (Task 4(c), up to 8000 unknowns and 8000 steps) the loops run on Python floats instead, with the pivots
of the fixed matrix computed once. No library linear solver is called (scipy.linalg.solve_banded appears only in
the tests, as a comparison).
"""
from __future__ import annotations

import numpy as np


class Tridiagonal:
    """A fixed tridiagonal matrix a_i x_{i-1} + b_i x_i + c_i x_{i+1} (a[0], c[-1] unused).

    The forward sweep factors c'_i = c_i / (b_i - a_i c'_{i-1}) and the pivots p_i = b_i - a_i c'_{i-1} depend only
    on the matrix and are computed once (lecture notes week 5 §0.1). solve(d) then does
        d'_i = (d_i - a_i d'_{i-1}) / p_i,   x_n = d'_n,   x_i = d'_i - c'_i x_{i+1}.
    d may be a vector (n,) or a block (n, m) of m right-hand sides, solved together along axis 0.
    """

    def __init__(self, a, b, c):
        a, b, c = (np.asarray(v, float) for v in (a, b, c))
        n = len(b)
        a = np.broadcast_to(a, (n,)).copy()
        c = np.broadcast_to(c, (n,)).copy()
        b = np.broadcast_to(b, (n,)).copy()
        cp = np.zeros(n)
        piv = np.zeros(n)
        piv[0] = b[0]
        cp[0] = c[0] / b[0] if n > 1 else 0.0
        for i in range(1, n):
            piv[i] = b[i] - a[i] * cp[i - 1]
            cp[i] = c[i] / piv[i] if i < n - 1 else 0.0
        self.n = n
        self.a, self.b, self.c = a, b, c
        self.cp, self.piv = cp, piv
        self._a, self._cp, self._piv = a.tolist(), cp.tolist(), piv.tolist()

    def solve(self, d) -> np.ndarray:
        d = np.asarray(d, float)
        if d.ndim == 1:
            return self._solve_vector(d)
        n = self.n
        dp = np.empty_like(d)
        dp[0] = d[0] / self.piv[0]
        for i in range(1, n):
            dp[i] = (d[i] - self.a[i] * dp[i - 1]) / self.piv[i]
        x = dp
        for i in range(n - 2, -1, -1):
            x[i] = dp[i] - self.cp[i] * x[i + 1]
        return x

    def _solve_vector(self, d):
        a, cp, piv, n = self._a, self._cp, self._piv, self.n
        d = d.tolist()
        dp = [0.0] * n
        dp[0] = d[0] / piv[0]
        for i in range(1, n):
            dp[i] = (d[i] - a[i] * dp[i - 1]) / piv[i]
        x = dp
        for i in range(n - 2, -1, -1):
            x[i] = dp[i] - cp[i] * x[i + 1]
        return np.array(x)

    def matvec(self, x) -> np.ndarray:
        """A x (along axis 0), for checks."""
        x = np.asarray(x, float)
        y = (self.b * x.T).T if x.ndim > 1 else self.b * x
        y = y.copy()
        y[1:] += (self.a[1:] * x[:-1].T).T if x.ndim > 1 else self.a[1:] * x[:-1]
        y[:-1] += (self.c[:-1] * x[1:].T).T if x.ndim > 1 else self.c[:-1] * x[1:]
        return y


def thomas(a, b, c, d) -> np.ndarray:
    """Solve one tridiagonal system (or a block of right-hand sides) with the Thomas algorithm."""
    return Tridiagonal(a, b, c).solve(d)
