"""Task 0 step 2 and Task 2 tests: harmonic faces, interfaces on faces, the time lag. Run: pytest -q"""
from fractions import Fraction

import numpy as np
import pytest

from fvm import centres, uniform_faces, widths
from timelag import (cell_D, discrete_time_lag, exact_bilayer, series_flux, steady, steady_errors_exact,
                     time_lag_bilayer, time_lag_bilayer_exact, time_lag_run, time_lag_single, two_cell_T)


def test_hand_values():
    th, ta = two_cell_T()
    assert th == pytest.approx(0.0198020, abs=5e-8)
    assert ta == pytest.approx(0.505)
    assert ta / th == pytest.approx(25.5025)
    assert series_flux() == pytest.approx(1 / 50.5)
    assert time_lag_single() == pytest.approx(1 / 6)
    assert time_lag_bilayer_exact() == Fraction(10601, 2424)
    assert time_lag_bilayer() == pytest.approx(10601 / 2424, rel=1e-15)
    assert time_lag_bilayer(0.5, 0.5, 0.01, 1.0) == pytest.approx(time_lag_bilayer())    # symmetric in the order
    f = uniform_faces(4)
    assert discrete_time_lag(1 - centres(f), widths(f), 1.0) == 1 / 6 + 1 / 192


def test_interface_cell_for_odd_N():
    """The middle cell of an odd N has its centre at 0.5 only up to round-off; it must still get D2."""
    for N in (11, 21, 41, 81):
        Dc = cell_D(uniform_faces(N))
        assert Dc[N // 2] == 0.01 and Dc[N // 2 - 1] == 1.0


def test_harmonic_mean_is_exact_with_the_interface_on_a_face():
    F = series_flux()
    for N in (10, 40):
        xc, c, Ff, _ = steady(N)
        assert np.abs(c - exact_bilayer(xc)).max() < 1e-13
        assert abs(Ff[-1] - F) / F < 1e-11


def test_arithmetic_mean_and_misaligned_interface_are_first_order():
    F = series_flux()
    e = [(steady(N, mean="arithmetic")[2][-1] - F) / F for N in (10, 20, 40)]
    assert e[0] == pytest.approx(0.10629, abs=5e-5)
    assert e[0] / e[1] == pytest.approx(2.1, abs=0.05) and e[1] / e[2] == pytest.approx(2.05, abs=0.05)
    m = [(steady(N)[2][-1] - F) / F for N in (11, 21, 41)]
    assert m[0] == pytest.approx(-0.0818, abs=5e-5)
    assert m[0] / m[1] == pytest.approx(1.83, abs=0.05)


def test_steady_errors_against_rational_arithmetic():
    """Both errors of Task 2(a), the interface on a face with arithmetic means and inside a cell with harmonic ones."""
    F = series_flux()
    for mean, Ns in (("arithmetic", (10, 20, 40, 80)), ("harmonic", (11, 21, 41, 81))):
        for N in Ns:
            xc, c, Ff, _ = steady(N, mean=mean)
            flux, largest = steady_errors_exact(N, mean)
            assert (Ff[-1] - F) / F == pytest.approx(float(flux), rel=1e-9)
            assert np.abs(c - exact_bilayer(xc)).max() == pytest.approx(float(largest), rel=1e-9)
    assert steady_errors_exact(10, "arithmetic")[1] == Fraction(882090, 9313109)
    assert steady_errors_exact(11)[0] == Fraction(-9, 110)
    assert steady_errors_exact(10) == (0, 0)                      # harmonic, the interface on a face: exact


def test_time_lag_single_layer_is_one_sixth_plus_h2_over_12():
    for N in (10, 20):
        tL, pred, Fh, _ = time_lag_run(N, False, 3.0, 1e-3)
        assert abs(tL - pred) < 1e-12
        assert tL == pytest.approx(1 / 6 + (1 / N) ** 2 / 12, abs=1e-12)
        assert Fh == pytest.approx(1.0, abs=1e-14)


def test_time_lag_bilayer():
    tL, pred, Fh, (t, Q) = time_lag_run(10, True, 400.0, 1e-2, keep_curve=True)
    assert tL == pytest.approx(4.455866, abs=5e-7)
    assert abs(tL - pred) < 1e-9
    # the late outflow is a straight line of slope F_h through t_L
    late = t > 300
    assert np.abs(Q[late] / Fh - (t[late] - tL)).max() < 1e-9
