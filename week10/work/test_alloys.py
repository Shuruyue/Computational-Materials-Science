"""Task 4 tests: InGaN and Au–Ni. Run: pytest -q"""
import pytest

from alloys import (AUNI_DIAGRAM, K0, OMEGA_INGAN, auni_coefficients, auni_regular_omega, binodal_T, ingan_Tc,
                    ingan_table, mean_field_omega_ratio, spinodal_T)
from regular_solution import Solution, binodal_symmetric, spinodal_regular, two_phase


def test_ingan():
    assert OMEGA_INGAN == pytest.approx(25020.3, abs=0.05)
    assert ingan_Tc() == pytest.approx(1504.63, abs=5e-3)
    table = dict((t, (b, s)) for t, b, s in ingan_table())
    assert table[800] == pytest.approx((0.09220, 0.23225), abs=5e-6)
    assert spinodal_T(OMEGA_INGAN, 0.25) == pytest.approx(1128.47, abs=5e-3)
    assert binodal_T(OMEGA_INGAN, 0.25) == pytest.approx(1369.57, abs=5e-3)
    T = binodal_T(OMEGA_INGAN, 0.15)
    assert binodal_symmetric(OMEGA_INGAN, T)[0] == pytest.approx(0.15, abs=1e-12)   # consistent inverses
    assert spinodal_regular(OMEGA_INGAN, spinodal_T(OMEGA_INGAN, 0.15))[0] == pytest.approx(0.15, abs=1e-12)
    assert table[800][1] < 0.25                    # x = 0.25 is inside the spinodal at 800 C
    assert ingan_Tc() - K0 == pytest.approx(1231.48, abs=5e-3)


def test_auni():
    L0, L1, x, T = auni_coefficients()
    assert (x, T) == pytest.approx((0.730, 1089.5), abs=1e-9)
    x1, x2, _ = two_phase(Solution([L0, L1], 500))
    assert (x1, x2) == pytest.approx((0.23838, 0.99300), abs=5e-6)
    au_600C = two_phase(Solution([L0, L1], 600 + K0))[0]
    assert au_600C == pytest.approx(0.45672, abs=5e-6) and au_600C > 2 * AUNI_DIAGRAM[600][0]    # a poor extrapolation
    assert auni_regular_omega() == pytest.approx(18117.2, abs=0.05)
    assert binodal_symmetric(auni_regular_omega(), 700)[0] == pytest.approx(0.06108, abs=5e-6)


def test_mean_field_omega():
    assert mean_field_omega_ratio() == pytest.approx(0.752, abs=5e-4)
