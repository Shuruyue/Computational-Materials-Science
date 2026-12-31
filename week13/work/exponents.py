"""Week 13: fits of power laws to recorded lengths (lecture notes §0.4, §14.7)."""
from __future__ import annotations

import numpy as np


def window(t, t0, t1):
    t = np.asarray(t, float)
    return (t >= t0 * (1 - 1e-9)) & (t <= t1 * (1 + 1e-9))


def power_fit(t, L, t0, t1):
    """Slope of ln L against ln t over the records with t0 <= t <= t1."""
    use = window(t, t0, t1)
    return float(np.polyfit(np.log(np.asarray(t)[use]), np.log(np.asarray(L)[use]), 1)[0])


def line_fit(t, y, t0, t1):
    """(intercept, slope) of y against t over t0 <= t <= t1."""
    use = window(t, t0, t1)
    slope, intercept = np.polyfit(np.asarray(t)[use], np.asarray(y)[use], 1)
    return float(intercept), float(slope)


def local_exponents(t, L, centres, half_width=3**0.5):
    """Power fits in the windows centre/half_width <= t <= centre x half_width."""
    return np.array([power_fit(t, L, c / half_width, c * half_width) for c in centres])


def tail_slope(k, S, k0, k1):
    """Slope of ln S against ln k over k0 < k < k1."""
    use = (k > k0) & (k < k1)
    return float(np.polyfit(np.log(k[use]), np.log(S[use]), 1)[0])


def cubic_local_exponent(t, L0_cubed, K):
    """n_loc of L^3 = L0^3 + K t."""
    return K * t / (3 * (L0_cubed + K * t))
