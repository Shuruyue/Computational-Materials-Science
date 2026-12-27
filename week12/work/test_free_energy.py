"""Free energies, interfaces and the common tangent (Task 0 steps 1, 2 and 6)."""
import numpy as np
import pytest

import free_energy as fe
from ch_explicit import chemical_potential


def test_double_well_values():
    assert fe.f1_dw(0.5) == pytest.approx(-0.375, abs=1e-15)
    np.testing.assert_allclose(fe.f2_dw([0, 0.5, 1, -1]), [-1, -0.25, 2, 2], atol=1e-15)
    assert fe.spinodal_dw() == pytest.approx(0.577350, abs=5e-7)
    assert fe.f2_dw(fe.spinodal_dw()) == pytest.approx(0, abs=1e-15)


def test_tanh_point():
    c = fe.tanh_profile(1.0)
    assert c == pytest.approx(0.608859, abs=5e-7)
    assert fe.f1_dw(c) == pytest.approx(-0.383149, abs=5e-7)
    assert fe.tanh_minus_kappa_cxx(1.0) == pytest.approx(-fe.f1_dw(c), abs=1e-15)


def test_tanh_discrete_residual_is_second_order():
    """mu = f'(c) - D2 c of the exact tanh is the truncation error of D2 alone: it falls by 4 per halving of dx."""
    res = []
    for N in (100, 200, 400, 800):
        x = np.linspace(-10, 10, N + 1)
        dx = x[1] - x[0]
        mu = chemical_potential(fe.tanh_profile(x), dx)
        res.append(np.max(np.abs(mu[2:-2])))
    ratios = np.array(res[:-1]) / np.array(res[1:])
    np.testing.assert_allclose(ratios, 4, rtol=0.01)


def test_double_well_sigma():
    assert fe.sigma_dw() == pytest.approx(2 * np.sqrt(2) / 3, rel=1e-13)
    assert fe.sigma_dw() == pytest.approx(0.942809, abs=5e-7)


def test_u_and_c_forms_agree():
    for th in (0.8, 0.9, 0.95):
        assert fe.f1_rs_u(0.1, th) == pytest.approx(fe.f1_rs_c(0.6, th), abs=1e-14)
        assert fe.f_rs_u(-0.2, th) == pytest.approx(fe.f_rs(0.3, th), abs=1e-15)


@pytest.mark.parametrize("theta, xb, fppb, sig", [(0.8, 0.14479411, 1.23027, 0.0823822),
                                                  (0.9, 0.23728524, 0.48645, 0.0303986),
                                                  (0.95, 0.31025740, 0.21965, 0.0109660)])
def test_regular_solution_binodal_and_sigma(theta, xb, fppb, sig):
    x = fe.binodal(theta)
    assert x == pytest.approx(xb, abs=5e-9)
    assert abs(fe.f1_rs_c(x, theta)) < 1e-14
    assert fe.f2_rs(0.5, theta) == pytest.approx(-2 * (1 - theta), abs=1e-15)
    assert fe.f2_rs(x, theta) == pytest.approx(fppb, abs=5e-6)
    assert fe.sigma_rs(theta) == pytest.approx(sig, abs=5e-8)
