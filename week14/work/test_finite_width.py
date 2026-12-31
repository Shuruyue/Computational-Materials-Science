"""The corrections for the finite width of the boundaries (Tasks 2 and 4, lecture notes §15.3, §15.6)."""
import numpy as np
import pytest
from scipy.integrate import quad

from finite_width import (AREA_OFFSET, CURVATURE_COEFFICIENT, circle_radius, junction_coefficient, junction_energy,
                          regular_shape)
from growth_statistics import local_rates, relative_rate
from run_growth import RUNS, SMALL_DX
from single_grains import radius_slope, shrinking_circle


def test_coefficients_of_the_circle():
    slope2 = lambda x: (1 / np.cosh(x / np.sqrt(2)) ** 2 / np.sqrt(2)) ** 2
    ratio = quad(lambda x: x * x * slope2(x), -40, 40, epsabs=1e-13)[0] / quad(slope2, -40, 40, epsabs=1e-13)[0]
    assert ratio == pytest.approx(CURVATURE_COEFFICIENT, rel=1e-11)
    assert quad(lambda x: x * x * np.sqrt(slope2(x)) / 2, -40, 40, epsabs=1e-13)[0] == pytest.approx(AREA_OFFSET, rel=1e-11)


def test_circle_against_the_expansion():
    t, R = shrinking_circle(16, 96, 0.05, 2.0, dx=0.5)
    theory = circle_radius(t, 16, 0.05)
    assert R[0] ** 2 - 16**2 == pytest.approx(AREA_OFFSET, rel=1e-3)
    assert np.max(np.abs(R - theory)[R > 0.3 * 16]) < 6e-3
    measured, expected = radius_slope(t, R, 16)[0], radius_slope(t, theory, 16)[0]
    assert measured == pytest.approx(expected, rel=2e-4) and measured / (-2 / 1.02) > 1.006       # the correction is 0.7 %
    assert np.isnan(circle_radius(130, 16)[0])


def test_energy_of_a_triple_junction():
    j, from_gradient, rate = junction_energy()
    assert rate < 1e-13 and j == pytest.approx(from_gradient, rel=2e-6) and j == pytest.approx(-0.641424, abs=2e-6)


def test_regular_shapes():
    assert regular_shape(5.9999) == pytest.approx(1.5 * np.sqrt(3), rel=1e-4) == regular_shape(6.0001)       # hexagon
    for n in (3, 4, 5, 7, 8, 10):
        turn = np.pi / 3 * (6 - n) / n                                # n circular arcs instead: nearly the same shape
        chord = 2 * np.sin(np.pi / n)
        segment = (chord / (2 * np.sin(turn / 2))) ** 2 / 2 * (turn - np.sin(turn))         # < 0: the arc bends inwards
        assert regular_shape(n) == pytest.approx(n / 2 * np.sin(2 * np.pi / n) + n * segment, rel=0.012)
    # b_n > 0 also for a growing grain: 8 x 0.641424/sqrt(3 g), g = 2.7260 with arcs for the sides
    assert junction_coefficient(8, -0.641424) == pytest.approx(1.7944, rel=5e-4)


def test_small_grains_against_the_junction_theory():
    j = junction_energy()[0]
    u, y = [], []
    for p in SMALL_DX[:2]:                                            # four sides, dx = 0.5
        r = RUNS.load(p)
        A, rate = local_rates(r["t"], r["area"], skip=0.7)
        u.append(A**-0.5), y.append(relative_rate(4, rate, p["dt"]) - 1)
    u, y = np.concatenate(u), np.concatenate(y)
    b, _ = np.linalg.lstsq(np.column_stack([u, u * u]), y, rcond=None)[0]
    assert b == pytest.approx(junction_coefficient(4, j), rel=0.02)
