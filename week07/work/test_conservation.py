"""Task 1 tests: conservative finite volumes against the non-conservative difference scheme. Run: pytest -q"""
import numpy as np
import pytest

from conservation import (BETA, F_EXACT, D, column_sums, exact_steady, fdn_matrix, fdn_steady, fdn_transient,
                          fv_initial, fv_problem, fv_steady, fv_transient, left_null_vector, predicted_final_value,
                          trapezoid_weights)


def test_exact_solution():
    assert F_EXACT == pytest.approx(4.651687, abs=5e-7)
    x = np.linspace(0, 1, 11)
    e = 1e-6
    flux = -D(x) * (exact_steady(x + e) - exact_steady(x - e)) / (2 * e)
    assert flux == pytest.approx(F_EXACT, rel=1e-8)          # D c' is constant
    assert exact_steady(0.0) == pytest.approx(1) and abs(exact_steady(1.0)) < 1e-16


def test_fv_steady_flux_is_the_same_on_every_face_and_second_order():
    errs = []
    for N, err, ferr in ((10, 2.081e-2, -1.731e-2), (20, 5.934e-3, -4.395e-3), (160, 1.031e-4, -6.903e-5)):
        xc, c, F, _ = fv_steady(N)
        assert (F.max() - F.min()) / F_EXACT < 1e-13
        assert np.abs(c - exact_steady(xc)).max() == pytest.approx(err, rel=5e-4)
        assert (F[0] - F_EXACT) / F_EXACT == pytest.approx(ferr, rel=5e-4)
        errs.append(np.abs(c - exact_steady(xc)).max())
    assert errs[0] / errs[1] == pytest.approx(3.5, abs=0.1)     # second order, the coefficient still settling


def test_fdn_steady_is_second_order_but_its_flux_varies():
    x, c, F = fdn_steady(10)
    assert np.abs(c - exact_steady(x)).max() == pytest.approx(6.205e-3, rel=5e-4)
    assert (F.max() - F.min()) / F_EXACT == pytest.approx(7.452e-2, rel=5e-4)
    x, c, F = fdn_steady(160)
    assert (F.max() - F.min()) / F_EXACT == pytest.approx(3.160e-4, rel=5e-4)


def test_fv_column_sums_vanish_fdn_column_sums_match_the_formula():
    """FV: every column of A sums to 0 (zero-flux ends), so sum h c is the conserved quantity. FD-N: the weighted
    column sums are h e^{beta x_k}(2 cosh(beta h) - 2 - beta h sinh(beta h))/h^2 inside, about -beta^4 h^3 D / 12."""
    prob, _ = fv_problem(20, dirichlet=False)
    A = np.array([prob.apply_A(e) for e in np.eye(20)]).T
    assert np.abs(A.sum(axis=0)).max() < 1e-12
    N = 20
    h = 1 / N
    xk = np.arange(N + 1) / N
    cs = column_sums(N)
    formula = h * np.exp(BETA * xk) * (2 * np.cosh(BETA * h) - 2 - BETA * h * np.sinh(BETA * h)) / h**2
    assert cs[2:-2] == pytest.approx(formula[2:-2], rel=1e-9)
    assert cs[N // 2] / (-BETA**4 * h**2 * D(0.5) / 12 * h) == pytest.approx(1, abs=0.03)


def test_fv_transient_conserves():
    for N in (10, 80):
        t0, t1, _ = fv_transient(N)
        assert abs(t1 - t0) < 1e-10
    assert np.dot(np.full(10, 0.1), fv_initial(10)) == pytest.approx(1, abs=1e-15)


def test_fdn_drift_and_the_left_null_vector():
    t0, t1, c = fdn_transient(10)
    assert t0 == pytest.approx(1, abs=1e-15)
    assert t1 - t0 == pytest.approx(5.868e-3, rel=5e-4)
    assert predicted_final_value(10) == pytest.approx(1.0058684606, abs=5e-11)
    assert abs(t1 - predicted_final_value(10)) < 1e-9
    _, t1b, _ = fdn_transient(10, dt=2.5e-4)                # independent of the time step
    assert abs(t1b - t1) < 1e-10
    l = left_null_vector(20)
    assert np.abs(l @ fdn_matrix(20)).max() < 1e-10 * np.abs(fdn_matrix(20)).max()
    assert not np.allclose(l / l.sum(), trapezoid_weights(20))   # not the trapezoid weights


def test_fdn_drift_is_second_order():
    d = [fdn_transient(N)[1] - 1 for N in (20, 40)]
    assert d[0] / d[1] == pytest.approx(3.92, abs=0.02)
