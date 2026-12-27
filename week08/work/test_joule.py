"""Task 0 step 6 and Task 4 tests: Joule heating of the copper line. Run: pytest -q"""
import numpy as np
import pytest

from joule import (HEAT_HALF, K_CU, K_LOWK, K_OX, Q, Q_SI, black_factor, convergence_table, corner_order,
                   heat_per_metre, one_d_estimate, richardson, solve_line)


def test_hand_values():
    assert Q_SI == pytest.approx(5.5e13)
    assert Q == pytest.approx(5.5e-5)
    assert heat_per_metre() == pytest.approx(27.5)
    assert one_d_estimate() == pytest.approx(9.821, abs=5e-4)
    assert HEAT_HALF == pytest.approx(1.375e-5)


def test_coarse_solutions():
    s1, s2 = solve_line(1), solve_line(2)
    assert (s1["dofs"], s2["dofs"]) == (63, 221)
    assert s1["tmax"] == pytest.approx(4.297655, abs=5e-7)
    assert s2["tmax"] == pytest.approx(4.408893, abs=5e-7)
    assert s1["cu_min"] == pytest.approx(4.275827, abs=5e-7)
    assert s1["argmax"][0] == 0.0                           # on the centre line
    assert s2["cu_max"] - s2["cu_min"] < 0.025              # copper nearly isothermal


def test_reaction_equals_the_heat_and_the_gradient_flux_is_first_order():
    g = {}
    for r in (1, 2, 4):
        s = solve_line(r)
        assert abs(s["reaction"] / HEAT_HALF - 1) < 1e-10
        g[r] = s["grad_flux"] / HEAT_HALF - 1
    assert g[1] == pytest.approx(-0.08012, abs=5e-6)
    assert g[2] / g[4] == pytest.approx(1.98, abs=0.02)


def test_corner_order_four_thirds_and_extrapolation():
    t = [solve_line(r)["tmax"] for r in (2, 4, 8, 16)]
    d, ratio, p = convergence_table(t)
    assert ratio == pytest.approx([2.498, 2.512], abs=1e-3)
    assert p[-1] == pytest.approx(4 / 3, abs=0.01)
    assert richardson(t[-1], t[-2]) == pytest.approx(4.4850, abs=2e-4)
    assert convergence_table([1.0, 1.5, 1.75])[2][0] == pytest.approx(1.0)     # differences 0.5, 0.25: order 1
    assert richardson(1.75, 1.5, p=1.0) == pytest.approx(2.0)


def test_order_of_a_corner_between_two_conductivities():
    """2s with s the root of the transmission condition: 4/3 for a perfect conductor, 2 (no singularity) for equal
    conductivities, 1.3386 for copper in SiO2, where the measured order also exceeds 4/3 on the finest grid."""
    assert corner_order(1e6) == pytest.approx(4 / 3, abs=2e-6)
    assert corner_order(1.0) == pytest.approx(2.0, abs=1e-12)
    assert corner_order(K_CU / K_OX) == pytest.approx(1.338586, abs=5e-7)
    s = corner_order(K_CU / K_OX) / 2
    phi = np.pi / 4                                       # continuity of T and of k dT/dphi on the boundary
    b = np.cos(s * phi) / np.cos(s * (np.pi - phi))
    assert K_CU * np.sin(s * phi) == pytest.approx(-K_OX * b * np.sin(s * (np.pi - phi)), rel=1e-9)


def test_low_k_and_black_factor():
    assert solve_line(8, K_LOWK)["tmax"] == pytest.approx(20.829, abs=5e-4)
    assert black_factor(4.485) == pytest.approx(1.153, abs=5e-4)
    assert black_factor(20.886) == pytest.approx(1.94, abs=5e-3)
    assert black_factor(0.0) == 1.0
