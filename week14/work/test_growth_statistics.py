"""What is read off the runs: rates by the number of sides, local rates, the two-phase theory (Tasks 3 and 4)."""
import numpy as np
import pytest

from growth_statistics import (RATE, identities, local_rates, ojk_length, rates_by_sides, relative_rate, rows_without,
                               von_neumann_fit)
from single_grains import velocity_factor


def test_rates_by_sides():
    # two runs with grains that follow dA/dt = 1.1 (n - 6) + 0.2 exactly; the entries before t = 200 are wrong on purpose
    runs = []
    for shift in (0, 1):
        rows = [[k, n, 30 + n, (30 + n) * 10 * (1.1 * (n - 6) + 0.2 + (k < 20)), (30 + n) * (10 * (1.1 * (n - 6) + 0.2)) ** 2,
                 (30 + n) * 0.05] for k in range(40) for n in range(4 + shift, 9)]
        runs.append(dict(t=2 + 10.0 * np.arange(41), sides_table=np.array(rows)))
    table = rates_by_sides(runs, t_min=200)
    assert list(table["n"]) == [4, 5, 6, 7, 8] and list(table["count"]) == [20 * 34, 40 * 35, 40 * 36, 40 * 37, 40 * 38]
    np.testing.assert_allclose(table["rate"], 1.1 * (table["n"] - 6) + 0.2, atol=1e-12)
    assert np.all(table["error"] < 1e-6) and table["inverse_root"] == pytest.approx(0.05)
    assert von_neumann_fit(table) == pytest.approx((1.1, 0.2)) and von_neumann_fit(table, 1000) == pytest.approx((1.1, 0.2))
    assert rates_by_sides(runs, 200, 300)["count"].sum() < table["count"].sum()
    both = [[0, 4, 3, -60, 1250, 0.3], [0, 5, 2, -20, 202, 0.1], [1, 4, 1, -20, 400, 0.05]]
    np.testing.assert_allclose(rows_without(both, [[0, 4, 1, -15, 225, 0.05], both[2]]), [[0, 4, 2, -45, 1025, 0.25], both[1]])


def test_standard_errors_from_blocks():
    # five-sided grains: 1000 runs of 8 intervals, 4 grains followed in each; the rates of a block of two intervals share a
    # random part of variance 1, every entry has one of variance 4 of its own
    rng = np.random.default_rng(4)
    dA = 10 * (np.repeat(rng.standard_normal((1000, 4)), 2, axis=1)[:, :, None] + 2 * rng.standard_normal((1000, 8, 4)) - 1)
    rows = [np.array([[k, 5, 4, q.sum(), (q**2).sum(), 4 * 0.1] for k, q in enumerate(run)]) for run in dA]
    table = rates_by_sides([dict(t=200 + 10.0 * np.arange(9), sides_table=r) for r in rows], 200, block=20)
    assert table["rate"][0] == pytest.approx(dA.mean() / 10) and table["count"][0] == 32000
    assert table["independent"][0] == pytest.approx(np.sqrt(5 / 32000), rel=0.02)
    assert table["error"][0] == pytest.approx(np.sqrt((1 + 4 / 8) / 4000), rel=0.05)
    assert np.isnan(rates_by_sides([dict(t=200 + 10.0 * np.arange(9), sides_table=rows[0])], 200)["error"][0])
    # blocks with 1 and 3 entries by hand: rate -7/4, block sums -1 and -6 are 3/4 off, error sqrt(2 (9/16 + 9/16))/4
    unequal = dict(t=200 + 10.0 * np.arange(3), sides_table=np.array([[0, 5, 1, -10, 100, 0.1], [1, 5, 3, -60, 1200, 0.3]]))
    assert rates_by_sides([unequal], 200, block=10)["error"][0] == pytest.approx(0.375)


def test_line_against_the_number_of_sides():
    table = dict(n=np.array([4, 5, 7, 8]), count=np.array([100, 300, 200, 10]), rate=np.array([-2.3, -1.0, 1.2, 99.0]))
    x, w = table["n"][:3] - 6.0, table["count"][:3]                        # n = 8 has too few entries
    slope = (np.sum(w * x * table["rate"][:3]) * w.sum() - np.sum(w * x) * np.sum(w * table["rate"][:3])) / (np.sum(w * x * x) * w.sum() - np.sum(w * x) ** 2)
    assert von_neumann_fit(table)[0] == pytest.approx(slope, rel=1e-12)


def test_local_rates_of_a_known_curve():
    t = np.linspace(0, 100, 201)
    A, rate = local_rates(t, 400 - 2 * t - 0.005 * t**2)
    assert A[0] < 320 and np.allclose(rate, -np.sqrt(4 + 0.02 * (400 - A)), rtol=1e-12)
    assert relative_rate(4, -2 * RATE * velocity_factor(0.25), 0.25) == pytest.approx(1)


def test_ojk_length_is_that_of_a_diffusing_noise():
    N, Dt, rng = 512, 20.0, np.random.default_rng(1)                      # D = 1/2, so t = 40
    k = 2 * np.pi * np.fft.fftfreq(N)
    smooth = np.exp(-Dt * (k[:, None] ** 2 + k[None, : N // 2 + 1] ** 2))
    maps = (np.fft.irfft2(smooth * np.fft.rfft2(rng.standard_normal((N, N))), s=(N, N)) for _ in range(24))
    crossings = np.mean([np.mean(m * np.roll(m, 1, axis=axis) < 0) for m in maps for axis in (0, 1)])
    assert 2 / (np.pi / 2 * crossings) == pytest.approx(float(ojk_length(2 * Dt)), rel=0.015)  # length/area = pi/2 crossings
    assert ojk_length(100, 0.1) / ojk_length(100) == pytest.approx(np.sqrt(1 / 1.04))


def test_identities():
    a = np.zeros((20, 20), int)
    a[:, 10:] = 1
    a[5:10, :5] = 2
    b = np.where(np.arange(20) < 12, 1, 0) * np.ones((20, 1), int)        # 2 is gone, 0 and 1 have changed places
    assert [list(i) for i in identities([a, b, 1 - b])] == [[0, 1, 2], [1, 0], [0, 1]]
