"""Task 4(c)(d) tests: the solidification boundary layer against Smith-Tiller-Rutter and Tiller. Run: pytest -q"""
import numpy as np
import pytest

from solidification import (C_ALLOY, D_LIQ, K_PART, V_FRONT, apply, operator, solidify, str_exact, tiller_steady,
                            tiller_transient, transient_length)


def test_exact_solution_limits():
    assert float(str_exact(0.0)) == pytest.approx(K_PART, abs=1e-15)
    assert float(str_exact(0.1)) == pytest.approx(1.0, abs=1e-12)
    assert float(str_exact(0.6e-3)) == pytest.approx(0.47036, abs=5e-6)
    # Tiller's approximation has the same start and the same end
    assert float(tiller_transient(0.0)) == pytest.approx(K_PART) and float(tiller_transient(0.1)) == pytest.approx(1.0)


def test_steady_state_satisfies_the_interface_condition():
    c0 = float(tiller_steady(0.0))
    slope = -V_FRONT / D_LIQ * C_ALLOY * (1 - K_PART) / K_PART               # c'(0) of the steady profile
    assert -D_LIQ * slope == pytest.approx(V_FRONT * (1 - K_PART) * c0, rel=1e-14)
    assert c0 == pytest.approx(C_ALLOY / K_PART, rel=1e-15)
    xs = np.array([1e-4 - 1e-7, 1e-4, 1e-4 + 1e-7])                          # D c'' + V c' = 0 inside
    c = tiller_steady(xs)
    assert D_LIQ * (c[2] - 2 * c[1] + c[0]) / 1e-14 + V_FRONT * (c[2] - c[0]) / 2e-7 == pytest.approx(0, abs=1e-6)


def test_discrete_residual_of_the_steady_profile():
    # A c + b for the steady Tiller profile: O(dx^2) inside; O(dx) on the interface row, D c3 dx/3 to leading order
    # with c3 the third derivative at the interface (the ghost row is first order locally, the solution second order)
    dx = 5e-6
    M = 4000
    op = operator(M, dx)
    x = np.linspace(0, 20e-3, M + 1)
    c = tiller_steady(x)
    res = apply(op, c[:-1].copy())
    res[-1] += op[3] * c[-1]
    c3 = -(V_FRONT / D_LIQ) ** 3 * C_ALLOY * (1 - K_PART) / K_PART
    assert res[0] == pytest.approx(D_LIQ * c3 * dx / 3, rel=0.01)
    scale = D_LIQ * C_ALLOY / (D_LIQ / V_FRONT) ** 2           # size of D c'' near the interface
    assert np.abs(res[1:]).max() / scale < 2e-4


def test_transient_lengths():
    assert transient_length() == pytest.approx(5.4901e-3, abs=5e-8)
    assert transient_length(exact=False) == pytest.approx(4.9578e-3, abs=5e-8)


def test_coarse_run_against_str():
    t, ci, x, c, _ = solidify(10e-6, 1.0)
    Cs = K_PART * ci / C_ALLOY
    err = np.abs(Cs - str_exact(V_FRONT * t))[t > 5].max()
    assert err == pytest.approx(1.3538e-3, rel=1e-3)
    assert ci[-1] == pytest.approx(11.7481, abs=5e-5)
    assert np.abs(c - tiller_steady(x)).max() == pytest.approx(0.0166, abs=5e-5)
