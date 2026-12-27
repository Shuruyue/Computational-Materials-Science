"""Task 0 step 4 and Task 4 tests: predeposition, drive-in, junction depth, stretched grids. Run: pytest -q"""
import numpy as np
import pytest
from scipy.special import erfc

from doping import (BETA, CB, CS, D1_CM2, D2_CM2, Q_EXACT, S1, S2, drivein_convolution, drivein_profile,
                    drivein_surface, exact_junction, gauss_junction, gauss_surface, grid, int_erfc_tail,
                    junction_numeric, predep_cell_averages, predep_junction, two_step)


def test_hand_values():
    assert D1_CM2 == pytest.approx(4.41699e-15, rel=5e-6, abs=0)
    assert D2_CM2 == pytest.approx(1.59389e-13, rel=5e-6, abs=0)
    assert S1 * 1e3 == pytest.approx(28.1968, abs=5e-4)
    assert S2 * 1e3 == pytest.approx(239.541, abs=5e-4)
    assert Q_EXACT == pytest.approx(3.18167e14, rel=5e-6)
    assert BETA == pytest.approx(0.117712, abs=5e-7)
    assert predep_junction() * 1e3 == pytest.approx(176.14, abs=0.005)
    assert gauss_surface() == pytest.approx(7.49375e18, rel=5e-6)
    assert drivein_surface() * CS == pytest.approx(7.45943e18, rel=5e-6)
    assert gauss_junction() == pytest.approx(1.430991, abs=5e-7)
    assert exact_junction() == pytest.approx(1.437251, abs=5e-7)


def test_drivein_integral_against_the_image_convolution_and_its_limits():
    for x in (0.0, 0.5, 1.0):
        a, b = drivein_profile(x), drivein_convolution(x)
        assert abs(b - a) < 1e-14 * a
    assert drivein_profile(0.0) == pytest.approx(drivein_surface(), rel=1e-15)
    assert drivein_profile(0.0, S1, S1 / 3) == pytest.approx(2 / np.pi * np.arctan(3.0), rel=1e-14)
    assert drivein_surface(S1, 1e-6 * S1) == pytest.approx(1.0, abs=1e-6)                         # no drive-in: Cs
    small = drivein_profile(0.0, 1e-4 * S2, S2)                                                  # thin source: Gauss
    assert small == pytest.approx(2 * 1e-4 / np.pi, rel=1e-8)


def test_erfc_cell_averages():
    """J(z) = int_z^inf erfc; the cell averages integrate back to the dose 2s/sqrt(pi) and approach the point
    values with the h^2 c''/24 correction."""
    z = np.linspace(0, 5, 51)
    e = 1e-6
    dJ = (int_erfc_tail(z + e) - int_erfc_tail(z - e)) / (2 * e)
    assert dJ == pytest.approx(-erfc(z), abs=1e-9)
    faces, h, xc = grid(150)
    avg = predep_cell_averages(faces)
    assert np.dot(h, avg) == pytest.approx(2 * S1 / np.sqrt(np.pi), rel=1e-13)
    s = 2 * S1
    c2 = 4 / np.sqrt(np.pi) * (xc / s) * np.exp(-(xc / s) ** 2) / s**2          # (erfc(x/s))''
    assert np.abs(avg - erfc(xc / s) - h**2 * c2 / 24).max() < 1e-5


def test_two_step_on_the_stretched_grid():
    r = two_step(75)
    assert r["dose1"] / Q_EXACT - 1 == pytest.approx(-1.4326e-3, rel=5e-4)
    assert abs(r["dose1"] / r["flux_in"] - 1) < 1e-13             # dose = time integral of the surface flux
    assert abs(r["dose2"] / r["dose1"] - 1) < 1e-12              # drive-in conserves
    assert np.abs(r["u1"] - predep_cell_averages(r["faces"])).max() == pytest.approx(8.804e-4, rel=5e-4)
    err = np.abs(r["u2"] - drivein_profile(r["xc"])).max() / drivein_surface()
    assert err == pytest.approx(1.2000e-3, rel=5e-4)
    assert junction_numeric(r["xc"], r["u2"]) == pytest.approx(1.45206, abs=5e-6)


def test_drivein_needs_rannacher():
    """Without the backward-Euler start the surface error grows as the grid is refined."""
    s = [CS * two_step(N, rannacher_drive=False)["u2"][0] for N in (150, 300)]
    assert s[0] == pytest.approx(7.4945e18, rel=5e-5)
    assert s[1] > s[0] > drivein_surface() * CS
    assert CS * two_step(150)["u2"][0] == pytest.approx(7.4572e18, rel=5e-5)


def test_junction_interpolation_is_exact_for_a_gaussian():
    """ln c of a Gaussian is quadratic; on a fine grid the ln-linear interpolation finds C_B to O(h^2)."""
    x = np.linspace(0, 3, 3001)
    c0 = 1e19
    u = c0 / CS * np.exp(-x**2 / (4 * S2**2))
    xj = 2 * S2 * np.sqrt(np.log(c0 / CB))
    assert junction_numeric(x, u) == pytest.approx(xj, abs=1e-6)
