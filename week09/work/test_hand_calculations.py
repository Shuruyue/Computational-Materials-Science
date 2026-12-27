"""Task 0: the hand values of both options."""
import numpy as np
import pytest

import hand_calculations as hc
import segregation as sg


def test_thiele_numbers():
    phi = hc.thiele_modulus(10, 0.01)
    assert phi == pytest.approx(1.224745, abs=5e-7)
    assert np.cosh(phi) == pytest.approx(1.848565, abs=5e-7)
    assert hc.step_coverage(phi) == pytest.approx(0.540960, abs=5e-7)
    assert hc.effectiveness(phi) == pytest.approx(0.686713, abs=5e-7)
    assert phi * np.tanh(phi) == pytest.approx(1.030070, abs=5e-7)


def test_kinetic_theory():
    k = hc.kinetic_theory()
    assert k["vbar"] == pytest.approx(384.98, abs=5e-3)
    assert k["DK"] == pytest.approx(1.28326e-4, rel=5e-6)
    assert k["lam"] * 1e6 == pytest.approx(65.26, abs=5e-3)
    assert k["Kn"] == pytest.approx(65.3, abs=0.05)


def test_thiele_table_and_design_rule():
    s = np.array([1e-4, 1e-3, 1e-2, 1e-1])
    phi = hc.thiele_modulus(10, s)
    np.testing.assert_allclose(phi, [0.122474, 0.387298, 1.224745, 3.872983], atol=5e-7)
    np.testing.assert_allclose(hc.step_coverage(phi), [0.992547, 0.929418, 0.540960, 0.041574], atol=5e-7)
    np.testing.assert_allclose(hc.effectiveness(phi), [0.995030, 0.952828, 0.686713, 0.257976], atol=5e-7)
    np.testing.assert_allclose(hc.wall_biot(s), 0.375 * s, rtol=1e-15)
    for AR, ref in ((5, 5.8193e-3), (10, 1.4548e-3), (20, 3.6371e-4), (40, 9.0927e-5)):
        s09 = hc.s_for_coverage(AR)
        assert s09 == pytest.approx(ref, rel=1e-4)
        assert s09 == pytest.approx(hc.s_for_coverage_formula(AR), rel=1e-13)
        assert s09 * AR**2 == pytest.approx(0.14548, abs=5e-6)


def test_doping_and_oxidation_parameters():
    assert sg.doping.D1_CM2 == pytest.approx(4.41699e-15, rel=1e-5, abs=0)
    assert sg.doping.D2_CM2 == pytest.approx(1.59389e-13, rel=1e-5, abs=0)
    assert sg.S1 * 1e3 == pytest.approx(28.1968, abs=5e-5)
    assert sg.doping.S2 * 1e3 == pytest.approx(239.541, abs=5e-4)
    assert sg.Q0 == pytest.approx(3.18167e14, rel=2e-6)
    d = sg.DRY
    assert (d.B, d.BA, d.A, d.tau) == pytest.approx((0.0236174, 0.169323, 0.139482, 0.174110), abs=5e-7)
    assert d.x(1.0) == pytest.approx(0.110795, abs=5e-7)
    assert sg.X_dry(1.0) == pytest.approx(0.0377499, abs=5e-8)
    assert abs(sg.X_dry(0.0)) < 1e-17
    v_si, v_ox, ratio = hc.molar_volumes()
    assert (v_si, v_ox) == pytest.approx((12.059, 27.187), abs=5e-4)
    assert ratio == pytest.approx(0.4436, abs=5e-5)


def test_similarity_coefficients():
    assert sg.ALPHA == pytest.approx(0.067619, abs=5e-7)
    assert sg.D_DRIVE == pytest.approx(0.0573800, abs=5e-8)
    assert sg.ETA0 == pytest.approx(0.141143, abs=5e-7)
    r, g, A, ci = hc.similarity_coefficients(sg.ETA0, 0.3)
    assert (r, g, A, ci) == pytest.approx((7.575758, -1.645052, -0.695564, 0.414482), abs=5e-7)
    for m, ref in ((0.1, 0.176441), (1, 0.785289), (10, 1.199044)):
        assert hc.similarity_coefficients(sg.ETA0, m)[3] == pytest.approx(ref, abs=5e-7)
    r, g, A, ci = hc.similarity_coefficients(sg.ETA0, 1 / 0.44)
    assert abs(r - 1) < 1e-15 and abs(A) < 1e-15 and ci == pytest.approx(1, abs=1e-15)


def test_richardson():
    q = (1.418331, 1.416179, 1.415674)
    p = hc.observed_order(*q)
    assert p == pytest.approx(2.091, abs=5e-4)
    assert hc.richardson(q[1], q[2], 2) == pytest.approx(1.415506, abs=5e-7)
    assert hc.richardson(q[1], q[2], p) == pytest.approx(1.415520, abs=1.5e-6)   # 1.4155192 from the rounded inputs
    np.testing.assert_allclose(hc.orders([4.0, 1.0, 0.25]), [2, 2], rtol=1e-15)
