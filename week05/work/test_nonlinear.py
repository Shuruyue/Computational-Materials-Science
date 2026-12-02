"""Task 0 steps 3-4 and Task 3 tests: Picard and Newton, the conservative CN + Picard, the Boltzmann similarity
solution and the Boltzmann-Matano method. Run: pytest -q"""
import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import erfc

from implicit import log2_slopes, theta_method
from nonlinear import (D_exp10, Similarity, boltzmann_matano, face_D, flux_divergence, matano_D, matano_plane,
                       nonlinear_run, nonlinear_step, one_point_g, one_point_newton, one_point_picard,
                       one_point_residual, step_initial, total_amount, wrong_form_btcs)


@pytest.fixture(scope='module')
def sim():
    return Similarity(D_exp10, 1.0, 0.0, -12.0, 12.0)


@pytest.fixture(scope='module')
def couple_run():
    x = np.linspace(-10, 10, 201)
    return nonlinear_run(x, step_initial(x, 1.0, 0.0), D_exp10, 0.01, 1.0, 1.0, 0.0, snapshots=(0.25, 0.5, 1.0))


def test_one_point_picard_and_newton():
    p = one_point_picard()
    root = brentq(one_point_residual, 0, 1, xtol=1e-15)
    assert p[0] == pytest.approx(0.22329, abs=5e-6) and p[1] == pytest.approx(0.26585, abs=1e-5)
    assert len(p) == 18 and p[-1] == pytest.approx(root, abs=1e-12) and root == pytest.approx(0.2765279349, abs=1e-10)
    err = np.abs(p[:-1] - root)
    ratio = err[3:10] / err[2:9]
    h = 1e-6
    gprime = (one_point_g(root + h) - one_point_g(root - h)) / (2 * h)   # the slope of the iteration map
    assert ratio == pytest.approx(np.full(7, gprime), abs=2e-4) and gprime == pytest.approx(0.2025, abs=1e-4)
    nw = one_point_newton()
    assert 4 <= len(nw) <= 5 and abs(nw[3] - root) < 1e-12
    e = np.abs(nw[:3] - root)
    assert e[2] < 10 * e[1] ** 2 and e[1] < 10 * e[0] ** 2          # quadratic convergence


def test_flux_form_reduces_to_constant_D():
    # with D = const the flux form is the CN step of implicit.theta_method
    x = np.linspace(0, 10, 101)
    c0 = np.zeros(101)
    c0[0] = 1.0
    _, c_nl, _, _ = nonlinear_run(x, c0, lambda c: np.ones_like(c), 0.004, 1.0, 1.0, 0.0, half_steps=())
    _, c_th, _ = theta_method(100, 10.0, 0.004, 1.0, 0.5)
    assert np.abs(c_nl - c_th).max() < 1e-13


def test_face_D_and_lecture_exercise_6_6():
    Df = face_D(np.array([0.8, 0.4]), D_exp10)
    assert Df[0] == pytest.approx(10 ** -0.4, rel=1e-15) and Df[0] == pytest.approx(0.398, abs=5e-4)
    # arithmetic and harmonic means of the exercise
    a, b = D_exp10(0.8), D_exp10(0.4)
    assert (a + b) / 2 == pytest.approx(0.441, abs=5e-4) and 2 * a * b / (a + b) == pytest.approx(0.359, abs=5e-4)


def test_flux_divergence_sums_to_boundary_fluxes():
    rng = np.random.default_rng(2)
    c = rng.random(41)
    dx = 0.1
    Df = face_D(c, D_exp10)
    F = flux_divergence(c, Df, dx)
    J = Df * (c[1:] - c[:-1]) / dx
    assert np.sum(F) * dx == pytest.approx(J[-1] - J[0], abs=1e-12)


def test_similarity_constant_D_is_erfc():
    s = Similarity(lambda c: np.full(np.shape(c), 2.0), 1.0, 0.0, -14.0, 14.0)
    eta = np.linspace(-6, 6, 25)
    assert np.abs(s.f_s(eta) - 0.5 * erfc(eta / (2 * np.sqrt(2.0)))).max() < 1e-10


def test_similarity_values(sim):
    want = {-3: 0.992665, -2: 0.963880, -1: 0.868913, -0.5: 0.768015, 0: 0.600079, 0.5: 0.332533, 1: 0.063637}
    for eta, v in want.items():
        assert float(sim.f_s(eta)) == pytest.approx(v, abs=6e-7)
    assert float(sim.flux_s(0.0)) == pytest.approx(0.170246, abs=1e-6)
    assert sim.area_right() == pytest.approx(2 * float(sim.flux_s(0.0)), rel=1e-9)   # amount = 2 J sqrt(t)
    assert abs(sim.eta_df()) < 1e-13                                                  # Matano plane at eta = 0
    # the ODE residual at random points: -(eta/2) f' - (D f')' = 0
    s = np.linspace(-5, 3, 9)
    y = sim.sol.sol(s)
    dy = sim.sol.sol(s, 1)
    assert np.abs(-0.5 * s * y[1] / D_exp10(y[0]) - dy[1]).max() < 1e-8


def test_default_couple(couple_run, sim):
    x, c, snaps, info = couple_run
    e = c - sim.profile(x, 1.0)
    assert np.abs(e).max() == pytest.approx(8.403e-4, rel=1e-3) and x[np.abs(e).argmax()] == pytest.approx(0.7)
    assert e[np.abs(e).argmax()] < 0
    assert c[100] == pytest.approx(0.600190, abs=1e-6)
    assert info['solves'] == 579 and max(info['iters']) == 9 and np.mean(info['iters']) == pytest.approx(5.73, abs=5e-3)


def test_conservation_and_matano_plane(couple_run, sim):
    x, _, snaps, _ = couple_run
    c0 = step_initial(x, 1.0, 0.0)
    for t, want in ((0.25, 2.872e-3), (0.5, 1.613e-3), (1.0, 8.403e-4)):
        c = snaps[t]
        assert abs(total_amount(x, c) - total_amount(x, c0)) < 1e-12
        assert abs(matano_plane(x, c)) < 1e-12
        assert np.abs(c - sim.profile(x, t)).max() == pytest.approx(want, rel=1e-3)
        assert c[100] == pytest.approx(float(sim.f_s(0.0)), abs=5e-4)


def test_picard_converges_and_counts():
    x = np.linspace(-10, 10, 201)
    c = step_initial(x, 1.0, 0.0)
    new, k = nonlinear_step(c, D_exp10, 0.01, 0.1, 0.5, 1.0, 0.0, 'picard')
    # the converged step satisfies the nonlinear CN equation to the tolerance
    F_new = flux_divergence(new, face_D(new, D_exp10), 0.1)
    F_old = flux_divergence(c, face_D(c, D_exp10), 0.1)
    assert np.abs(new[1:-1] - c[1:-1] - 0.005 * (F_new + F_old)).max() < 1e-9 and k > 3


def test_time_orders_from_smooth_start(sim):
    x = np.linspace(-10, 10, 201)
    cs = sim.profile(x, 0.05)
    ref = nonlinear_run(x, cs, D_exp10, 0.95 / 1216, 0.95, 1.0, 0.0, half_steps=(), tol=1e-13, t0=0.05)[1]
    e = {m: [np.abs(nonlinear_run(x, cs, D_exp10, 0.95 / N, 0.95, 1.0, 0.0, mode=m, half_steps=(), t0=0.05)[1]
                    - ref).max() for N in (38, 76)] for m in ('lagged', 'picard', 'extrapolate')}
    assert log2_slopes(e['lagged'])[0] == pytest.approx(1.0, abs=0.05)
    assert log2_slopes(e['picard'])[0] == pytest.approx(2.0, abs=0.02)
    assert log2_slopes(e['extrapolate'])[0] == pytest.approx(2.0, abs=0.02)


def test_matano_on_erfc_lecture_6_9():
    for dx, d05 in ((0.1, 1.00125), (0.05, 1.00031)):
        x = np.linspace(-10, 10, round(20 / dx) + 1)
        D, xm = matano_D(x, 0.5 * erfc(x / 2), 1.0, [0.1, 0.5, 0.9])
        assert abs(xm) < 1e-15 and D[1] == pytest.approx(d05, abs=5e-6)
        assert D[1] == pytest.approx(1 + dx ** 2 / 8, abs=1e-6)       # leading error h^2/12 + h^2/24
        assert D[0] == pytest.approx(D[2], rel=1e-12)
    # hand check D = 4, c* = 1/2
    x = np.linspace(-20, 20, 4001)
    D, _ = matano_D(x, 0.5 * erfc(x / 4), 1.0, [0.5])
    assert D[0] == pytest.approx(4.0, rel=1e-5)


def test_matano_from_simulation_second_order():
    cst = np.array([0.1, 0.5, 0.9])
    rel = []
    for M, N in ((200, 100), (400, 200)):
        x = np.linspace(-10, 10, M + 1)
        c = nonlinear_run(x, step_initial(x, 1, 0), D_exp10, 1 / N, 1.0, 1.0, 0.0)[1]
        D, _ = matano_D(x, c, 1.0, cst)
        rel.append(D / D_exp10(cst) - 1)
    assert rel[0][0] == pytest.approx(0.0178, abs=5e-4) and abs(rel[0][1]) < 1e-3
    assert rel[0][0] / rel[1][0] == pytest.approx(4.0, abs=0.1)


def test_boltzmann_matano_semi_infinite_origin():
    # D = 1, c = erfc(x/2) on x > 0 with the origin at the surface
    x = np.linspace(0, 20, 2001)
    Dj, xm, I, slope = boltzmann_matano(x, erfc(x / 2), 1.0, x_M=0.0)
    assert xm == 0.0 and np.nanmax(np.abs(Dj[1:400] - 1)) < 1e-4


def test_wrong_form_loses_mass(sim):
    x = np.linspace(-10, 10, 201)
    c0 = step_initial(x, 1.0, 0.0)
    cw = wrong_form_btcs(x, c0, D_exp10, 1 / 4000, 1.0, 1.0, 0.0)
    assert np.abs(cw - sim.profile(x, 1.0)).max() == pytest.approx(0.265, abs=5e-3)
    assert cw[100] == pytest.approx(0.344, abs=2e-3)
    assert total_amount(x, cw) - total_amount(x, c0) == pytest.approx(-0.477, abs=3e-3)
