"""Task 0 step 2 and Task 2 tests: ghost points, the slab series, the square bar and quenching. Run: pytest -q"""
import numpy as np
import pytest

from quench import (ALPHA, MEDIA, TIME_SCALE, apply_operator, biot, lumped_Fo, one_sided_surface, product_solution,
                    robin_ghost, robin_row, slab_cn, slab_coeffs, slab_operator, slab_roots, slab_series, square_adi,
                    time_to_target, to_celsius)

BI = 5 / 6


def test_ghost_point_hand_values():
    assert robin_ghost(0.60, 0.56, BI, 0.1) == pytest.approx(0.506667, abs=5e-7)
    assert robin_row(0.60, 0.56, BI, 0.1) == pytest.approx(-0.013333, abs=5e-7)
    assert one_sided_surface(0.60, BI, 0.1) == pytest.approx(0.553846, abs=5e-7)


def test_roots_and_series():
    lam = slab_roots(BI, 50)
    assert lam[:3] == pytest.approx([0.803575, 3.383107, 6.412417], abs=5e-7)
    assert np.abs(np.sin(lam) - BI * np.cos(lam) / lam).max() < 1e-13       # lambda tan lambda = Bi without the poles
    assert np.all((lam > np.pi * np.arange(50)) & (lam < np.pi * np.arange(50) + np.pi / 2))
    # the eigenfunctions are orthogonal on [0, 1] and C_n is the projection of theta = 1
    x = np.linspace(0, 1, 20001)
    w = np.full(x.size, 1 / 20000)
    w[0] = w[-1] = 0.5 / 20000
    phi = np.cos(np.multiply.outer(lam[:4], x))
    G = (phi * w) @ phi.T
    assert np.abs(G - np.diag(np.diag(G))).max() < 1e-8
    assert slab_coeffs(lam[:4]) == pytest.approx((phi * w).sum(1) / np.diag(G), rel=1e-7)
    want = {0.1: (0.994133, 0.760401), 0.5: (0.799442, 0.555643), 1.0: (0.579164, 0.402022)}
    for Fo, (c, s) in want.items():
        assert slab_series([0.0, 1.0], Fo, BI) == pytest.approx([c, s], abs=5e-7)


def test_series_satisfies_robin_condition():
    lam = slab_roots(BI, 200)
    e = 1e-6
    th = lambda x: slab_series(x, 0.3, BI, lam=lam)
    slope = (th(1 + e) - th(1 - e)) / (2 * e)
    assert slope == pytest.approx(-BI * th(1.0), rel=1e-6)


def test_product_solution_values():
    P = product_solution(np.array([0.0, 1.0]), np.array([0.0, 1.0]), 0.5, BI)
    assert P[0, 0] == pytest.approx(0.639108, abs=5e-7)
    assert P[1, 0] == pytest.approx(0.444205, abs=5e-7) and P[1, 1] == pytest.approx(0.308740, abs=5e-7)


def test_operator_rows():
    sub, main, sup = slab_operator(10, BI, 0.1, 'ghost')
    assert sup[0] == 2 and main[0] == -2 and sub[-1] == 2 and main[-1] == pytest.approx(-(2 + 2 * BI * 0.1))
    v = np.linspace(1, 0.5, 11)
    Lv = apply_operator((sub, main, sup), v)
    assert Lv[-1] == pytest.approx(robin_row(v[-2], v[-1], BI, 0.1)) and Lv[0] == pytest.approx(2 * v[1] - 2 * v[0])


def test_ghost_second_order_one_sided_first_order():
    eg, eo = [], []
    for M in (10, 20, 40):
        x, th = slab_cn(M, BI, 0.5, 2000, 'ghost')
        eg.append(np.abs(th - slab_series(x, 0.5, BI)).max())
        x, th = slab_cn(M, BI, 0.5, 2000, 'one-sided')
        eo.append(np.abs(th - slab_series(x, 0.5, BI)).max())
    assert eg == pytest.approx([1.9430e-4, 4.8586e-5, 1.2151e-5], rel=1e-4)
    assert eo == pytest.approx([1.6286e-2, 8.0639e-3, 4.0133e-3], rel=1e-4)
    assert eo[0] / eg[0] == pytest.approx(83.8, abs=0.1)


def test_square_adi_against_product():
    for M, want in ((10, 3.1075e-4), (20, 7.7723e-5)):
        x, U = square_adi(M, BI, 0.5, 400)
        assert np.abs(U - product_solution(x, x, 0.5, BI)).max() == pytest.approx(want, rel=1e-4)
    assert U[0, 0] == pytest.approx(0.639186, abs=5e-7) and U[-1, -1] == pytest.approx(0.308733, abs=5e-7)
    assert np.abs(U - U.T).max() < 1e-14                                    # x and y are equivalent


def test_quench_numbers():
    assert ALPHA == pytest.approx(6.4103e-6, rel=1e-4) and TIME_SCALE == pytest.approx(97.5, abs=1e-9)
    h, Ti = MEDIA['oil']
    assert biot(h) == pytest.approx(5 / 6)
    assert time_to_target(h, Ti, 'slab') * TIME_SCALE == pytest.approx(87.15, abs=0.01)
    Fo = time_to_target(h, Ti, 'square')
    assert Fo * TIME_SCALE == pytest.approx(51.03, abs=0.01) and Fo == pytest.approx(0.5234, abs=1e-4)
    assert lumped_Fo(h, Ti) * TIME_SCALE == pytest.approx(27.94, abs=0.01)
    h, Ti = MEDIA['air']
    assert time_to_target(h, Ti) * TIME_SCALE == pytest.approx(556.51, abs=0.01)
    assert lumped_Fo(h, Ti) * TIME_SCALE / (time_to_target(h, Ti) * TIME_SCALE) - 1 == pytest.approx(-0.042, abs=1e-3)
    assert to_celsius(1.0, 60) == 850 and to_celsius(0.0, 60) == 60
