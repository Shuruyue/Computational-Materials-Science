"""Tasks A1 and A3: the one-dimensional trench."""
import json

import numpy as np
import pytest
from scipy.linalg import solve_banded

import thiele as th
from case_store import CaseStore
from hand_calculations import orders, thiele_modulus

PHI = thiele_modulus(10, 0.01)


def test_a1_second_order_against_cosh():
    errs = [th.uniform_trench(N, PHI)["max_err"] for N in (20, 40, 80, 160)]
    np.testing.assert_allclose(errs, [4.510e-4, 1.150e-4, 2.902e-5, 7.289e-6], rtol=5e-4)
    assert np.all(np.abs(orders(errs) - 2) < 0.035)


def test_a1_opening_flux_equals_reaction():
    for N, ref in ((20, 1.0295185), (40, 1.0299317), (80, 1.0300351), (160, 1.0300609)):
        r = th.uniform_trench(N, PHI)
        assert r["flux"] == pytest.approx(ref, abs=5e-8)
        assert abs(r["flux_minus_reaction"]) < 1e-12
    # the exact flux phi tanh phi is approached at second order, not reached
    e = [th.uniform_trench(N, PHI)["flux"] - PHI * np.tanh(PHI) for N in (80, 160)]
    assert e[0] / e[1] == pytest.approx(4, rel=1e-3)


@pytest.mark.parametrize("s, bottom, mean", [(1e-4, 0.99254659, 0.99502972), (1e-3, 0.92941799, 0.95282739),
                                             (1e-2, 0.54096146, 0.68670728), (1e-1, 0.04157842, 0.25795672)])
def test_a1_bottom_and_mean(s, bottom, mean):
    phi = thiele_modulus(10, s)
    r160, r80 = th.uniform_trench(160, phi), th.uniform_trench(80, phi)
    assert r160["bottom"] == pytest.approx(bottom, abs=5e-9)
    assert r160["mean"] == pytest.approx(mean, abs=5e-9)
    e80 = r80["bottom"] - th.exact_bottom_cell(phi, 80)
    e160 = r160["bottom"] - th.exact_bottom_cell(phi, 160)
    assert e80 / e160 == pytest.approx(4, abs=0.02)


def test_row_excess_thomas_matches_banded_solver():
    rng = np.random.default_rng(9)
    omega = rng.uniform(0.05, 1.0, 50)
    phi0 = 2.0
    c, K = th.solve_profile(omega, phi0)
    h = 1 / 50
    ab = np.zeros((3, 50))
    ab[0, 1:] = -K[1:-1]
    ab[1] = K[:-1] + K[1:] + phi0**2 * h
    ab[2, :-1] = -K[1:-1]
    rhs = np.zeros(50)
    rhs[0] = K[0]
    np.testing.assert_allclose(c, solve_banded((1, 1), ab, rhs), rtol=1e-13)
    assert th.opening_flux(c, K) == pytest.approx(phi0**2 * h * c.sum(), rel=1e-13)


def test_a3_threshold_and_void():
    a = th.fill(400, PHI, 1e-3)
    b = th.fill(400, PHI, 1e-4)
    assert (a.tau, a.void) == pytest.approx((1.029044, 0.554420), abs=5e-7)
    assert (b.tau, b.void) == pytest.approx((1.073047, 0.554418), abs=5e-7)
    assert a.omega.min() == pytest.approx(1e-3, rel=1e-9)


def test_a3_void_depends_on_phi0_only():
    """void_graded takes AR and s separately, so two trenches with the same AR sqrt(1.5 s) are two different runs."""
    a, b = th.void_graded(20, 1e-4, 100), th.void_graded(10, 4e-4, 100)
    assert a == pytest.approx(b, rel=1e-12)
    assert abs(a - th.void_graded(10, 1e-4, 100)) > 0.05               # AR = 10 with s = 1e-4 is another trench


def test_a3_void_against_the_second_solver():
    """The finite volumes extrapolated at first order and void_graded extrapolated at second order agree."""
    g = [th.void_graded(10, 0.01, n) for n in (50, 100, 200)]
    assert (g[0] - g[1]) / (g[1] - g[2]) == pytest.approx(4, abs=0.05)
    f = [th.fill(N, PHI, 1e-4).void for N in (100, 200)]
    assert g[2] + (g[2] - g[1]) / 3 == pytest.approx(0.5550446, abs=2e-7)
    assert 2 * f[1] - f[0] == pytest.approx(0.5550446, abs=2e-4)      # 3e-6 from it with N = 800 and 1600 (notebook)


def test_reacting_floor():
    """The closed form solves c'' = phi^2 c with c(0) = 1 and -c'(1) = 0.75 s AR c(1); no reaction gives 1/cosh phi."""
    s, AR = 0.01, 10
    sc = th.reacting_floor(PHI, s, AR)
    b = 0.75 * s * AR
    c = lambda z: sc * (np.cosh(PHI * (1 - z)) + b / PHI * np.sinh(PHI * (1 - z)))
    assert c(0.0) == pytest.approx(1.0, rel=1e-14, abs=0)
    assert -(c(1.0) - c(1 - 1e-7)) / 1e-7 == pytest.approx(b * sc, rel=1e-5)
    assert sc == pytest.approx(0.514463, abs=5e-7)
    assert th.reacting_floor(PHI, 0.0, AR) == pytest.approx(1 / np.cosh(PHI), rel=1e-15)


def test_case_store_round_trip(tmp_path):
    store = CaseStore(tmp_path / "cases.json", [th.__file__])
    first = store.get(dict(N=40, phi0=PHI, omega_min=1e-3, dtau=None), lambda: th.fill_summary(40, PHI, 1e-3))
    again = CaseStore(tmp_path / "cases.json", [th.__file__])
    calls = []
    second = again.get(dict(N=40, phi0=PHI, omega_min=1e-3, dtau=None), lambda: calls.append(1))
    assert not calls and again.loaded == 1 and second == first
    forced = CaseStore(tmp_path / "cases.json", [th.__file__], force=True)
    third = forced.get(dict(N=40, phi0=PHI, omega_min=1e-3, dtau=None), lambda: th.fill_summary(40, PHI, 1e-3))
    assert forced.computed == 1 and forced.loaded == 0 and third == first
    data = json.loads((tmp_path / "cases.json").read_text(encoding="utf-8"))
    data["code_sha256"] = "changed"
    (tmp_path / "cases.json").write_text(json.dumps(data), encoding="utf-8")
    assert CaseStore(tmp_path / "cases.json", [th.__file__]).cases == {}
