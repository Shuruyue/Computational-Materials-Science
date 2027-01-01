"""The velocities of the corners and what they add to dA/dt (Task 4, lecture notes §15.6)."""
import numpy as np
import pytest

from allen_cahn import Grid, Stepper, grain_force
from corner_motion import (AREA_CLASSES, area_rates, corner_velocities, corners, gradient, interpolation, measure,
                           network_run, rows_by_size, three_directions)
from finite_width import SIGMA_GB, junction_coefficient, junction_energy
from grains import colour_two_rings, label_periodic, neighbour_sets, sides, voronoi
from growth_runs import polycrystal_run, start
from growth_statistics import RATE, corner_excess
from run_corners import CASES, NETWORK, RUNS, SYMMETRIC, case_name
from run_growth import LARGE_SEPARATE
from run_growth import RUNS as GROWTH
from single_grains import velocity_factor
from test_grains import bricks


def test_interpolation_is_exact_for_degree_five():
    u, c = np.array([-0.7, 0.0, 0.3, 1.0, 1.6]), np.array([1.0, -2.0, 0.5, 3.0, -0.4, 0.2])
    polynomial = np.polynomial.Polynomial(c)
    np.testing.assert_allclose(interpolation(u) @ polynomial(np.arange(-2.0, 4.0)), polynomial(u), rtol=1e-11)


def test_gradient_of_waves():
    i, j = np.meshgrid(np.arange(32), np.arange(32), indexing="ij")
    phase, slow = 2 * np.pi * (3 * i - 5 * j) / 32, 2 * np.pi * j / 32
    eta = np.stack([np.sin(phase), np.cos(slow)])
    d_i, d_j = gradient(eta)
    np.testing.assert_allclose(d_i, [2 * np.pi * 3 / 32 * np.cos(phase), 0 * slow], atol=1e-13)
    np.testing.assert_allclose(d_j, [-2 * np.pi * 5 / 32 * np.cos(phase), -2 * np.pi / 32 * np.sin(slow)], atol=1e-13)


def test_corners_of_a_brick_wall():
    wall = bricks(shift=4, width=8)                                    # 16 bricks with six neighbours each
    i, j, three = corners(wall)
    assert len(three) == 2 * 16 and np.all(np.bincount(three.ravel()) == 6) and np.all(np.diff(three, axis=1) > 0)
    around = [set(wall[np.ix_([a, (a + 1) % 32], [b, (b + 1) % 32])].ravel()) for a, b in zip(i, j)]
    assert around == [set(t) for t in three.tolist()]


def test_three_directions():
    given, best = np.deg2rad([[[10, 125, 255], [10, 255, 125]], [[10, 130, 250], [10, 250, 130]]])      # both orders
    vectors, expected = (np.stack([np.cos(angle), np.sin(angle)], axis=-1) for angle in (given, best))
    np.testing.assert_allclose(three_directions(vectors * [[[2], [1], [3]]]), expected, atol=1e-12)


def moving_network(shift):
    """Four grains at rest, straight boundaries and 120 degrees at 8 corners, before and after a shift."""
    grid = Grid(48)
    wall = np.repeat(np.repeat(bricks(shift=4, height=8, width=8, N=16), 3, axis=0), 3, axis=1)          # 2 x 2 bricks
    eh = Stepper(grid, 0.25, grain_force).run(start(grid, wall, 4), 800)
    k = 2 * np.pi * np.fft.fftfreq(48)
    move = np.exp(-1j * (k[:, None] * shift[0] + k[None, :25] * shift[1]))
    return grid.inverse(eh), grid.inverse(eh * move)


def test_corners_of_a_network_that_moves_as_a_whole():
    before, after = moving_network((0.03, -0.05))
    labels = label_periodic(np.argmax(after, axis=0))
    colour = np.argmax(after, axis=0).ravel()[np.unique(labels, return_index=True)[1]]
    three, U, e, found = corner_velocities(before, after, 0.25, labels, colour)
    assert len(three) == 8 and found.all()
    np.testing.assert_allclose(U, np.tile([0.12, -0.2], (8, 1)), atol=1e-4)
    np.testing.assert_allclose(e.sum(axis=1), 0, atol=1e-14)
    for corner, grains in enumerate(three):                            # e points into its grain
        i, j, _ = corners(labels)
        for k, g in enumerate(grains):
            at = np.rint([i[corner] + 0.5, j[corner] + 0.5] + 5 * e[corner, k]).astype(int) % 48
            assert labels[tuple(at)] == g
    A, rate = area_rates(before, after, 0.25, labels, colour)
    assert A.sum() == pytest.approx(48**2) and np.max(np.abs(rate)) < 1e-3


def test_areas_of_grains_that_share_an_order_parameter():
    grid, cells = Grid(96), voronoi(96, 30, 4)
    colour, _ = colour_two_rings(neighbour_sets(cells), 16, 1)
    runs = []
    for c, p in ((colour, 16), (np.arange(30), 30)):
        step = Stepper(grid, 0.25, grain_force)
        eh = step.run(start(grid, c[cells], p), 40)
        before, after = grid.inverse(eh), grid.inverse(step(eh))
        labels = label_periodic(np.argmax(after, axis=0))
        first = np.unique(labels, return_index=True)[1]
        own = np.argmax(after, axis=0).ravel()[first]
        later = [grid.inverse(step.run(eh, k)) for k in (4, 5)]
        q = [*area_rates(before, after, 0.25, labels, own), area_rates(*later, 0.25, labels, own)[0]]
        runs.append([v[np.argsort(first)] for v in q])
    (A, rate, A_later), (A_own, rate_own, _) = runs
    np.testing.assert_allclose(A_later - A, rate, atol=0.05)                                  # one unit of time later
    np.testing.assert_allclose(A, A_own, atol=0.02)
    np.testing.assert_allclose(rate, rate_own, atol=2e-3)
    assert A.sum() == pytest.approx(96**2, abs=0.01) and rate.sum() == pytest.approx(0, abs=1e-3)   # cut off at `reach`


def test_step_correction_of_the_junction_term():
    # kappa lap eta at the new time adds dt kappa |grad eta_t|^2 to the loss |eta_t|^2: 1 + 0.4 dt for a boundary, and
    # 1 + dt j2/j for a junction, j2 from int |grad grad eta|^2 in the same way as j from int |grad eta|^2
    N, dx = 96, 0.5
    grid = Grid(N, dx)
    x, L = grid.x(centred=True), grid.L
    X, Y = np.meshgrid(x, x, indexing="ij")
    row = (Y > L / 2).astype(int)
    eh = Stepper(grid, 0.5, grain_force).run(start(grid, 2 * row + ((X + row * L / 4) % L > L / 2), 4), 1500)
    first, second = (grid.ksum(grid.k2**m * np.sum(np.abs(eh) ** 2, axis=0)) * grid.cell / grid.points for m in (1, 2))
    length = (2 + np.sqrt(3)) * L
    j, j2 = (first / SIGMA_GB - length) / 16, (second / SIGMA_GB - 0.4 * length) / 16
    assert j == pytest.approx(junction_energy()[0], rel=1e-4)
    assert (1 + 0.25 * j2 / j) * velocity_factor(0.25) == pytest.approx(1.004, abs=1e-3)


@pytest.mark.parametrize("p", SYMMETRIC, ids=case_name)
def test_symmetric_grains(p):
    r, n, j = RUNS.load(p), p["n_sides"], junction_energy()[0]
    law = RATE * velocity_factor(p["dt"]) * (n - 6)
    A, measured, calculated = r["area"], r["rate"] / law - 1, 2 / np.sqrt(3) * j * r["S"] / law
    np.testing.assert_allclose(np.gradient(A, r["t"])[5:-5], r["rate"][5:-5], rtol=0.02)
    large, small = (A > 200) & (A < 400), A < 25
    rest = measured - calculated                                       # of the excess: 5 % at 200-400 cells
    assert np.max(np.abs(rest[large])) < 0.01 and 0 < np.mean(rest[large]) < 0.005 and np.mean(rest[small]) > 0.04
    np.testing.assert_allclose(calculated[large], junction_coefficient(n, j) / np.sqrt(A[large]), rtol=0.15)


def test_the_network_run_is_a_polycrystal_run():
    records, arrays = network_run(96, 60, 16, 2, 0.25, 42, reassign_every=5, t_min=10, per_block=2)
    other, _ = polycrystal_run(96, 60, 16, 2, 0.25, 42, reassign_every=5)
    assert all(records[k] == other[k] for k in ("t", "number", "F")) and sum(other["moved"]) > 0
    assert records["entries"] == arrays["n"].size == np.count_nonzero(arrays["usable"]) + records["not_usable"]
    S = np.bincount(arrays["grains"].ravel(), weights=arrays["part"].ravel(), minlength=records["entries"])
    np.testing.assert_allclose(arrays["S"], S, atol=1e-6)
    for name, size in (("by_neighbour", "smallest"), ("by_own_size", "A")):
        rows, use = np.array(records[name]), arrays["usable"]
        assert rows[:, 3].sum() == use.sum() and set(rows[:, 0]) == {0, 1}
        low = (rows[:, 1] == 5) & (rows[:, 2] == AREA_CLASSES.index(100))
        mine = use & (arrays["n"] == 5) & (arrays[size] >= 100) & (arrays[size] < 150)
        assert rows[low, 3].sum() == mine.sum() > 0
        assert rows[low, 4].sum() == pytest.approx(arrays["rate"][mine].sum(), rel=1e-5)


def test_the_stored_network_runs_are_the_large_boxes_of_task_4():
    for p, q in zip(NETWORK, LARGE_SEPARATE):
        new, old = RUNS.load(p), GROWTH.load(q)
        np.testing.assert_array_equal(new["number"], old["number"])
        np.testing.assert_allclose(new["F"], old["F"], rtol=1e-10)


def test_measure_leaves_out_grains_without_all_their_corners(monkeypatch):
    grid, cells = Grid(96), voronoi(96, 30, 4)
    colour, _ = colour_two_rings(neighbour_sets(cells), 16, 1)
    eh, step = start(grid, colour[cells], 16), Stepper(grid, 0.25, grain_force)
    eh = step.run(eh, 40)
    states = grid.inverse(eh), grid.inverse(step(eh))
    q, at = measure(*states, 0.25)
    labels = label_periodic(np.argmax(states[1], axis=0))
    near = neighbour_sets(labels)
    np.testing.assert_array_equal(q["n"], sides(labels))
    count = np.bincount(corners(labels)[2].ravel(), minlength=q["n"].size)
    assert np.all(count[q["usable"]] == q["n"][q["usable"]]) and q["usable"].mean() > 0.8
    assert all(s == min(q["A"][k] for k in h) for s, h in zip(q["smallest"], near))
    np.testing.assert_allclose(at["part"].sum(axis=1), 0, atol=1e-14)                   # a corner only passes area on
    assert q["S"][3] == pytest.approx(at["part"][at["grains"] == 3].sum())
    checkerboard = np.add.outer(2 * (np.arange(48) // 24), np.arange(48) // 24)               # four grains at a point
    eh = start(Grid(48), checkerboard, 4)
    assert not measure(Grid(48).inverse(eh), Grid(48).inverse(eh), 0.25)[0]["usable"].any()

    def one_not_found(*args):
        three, U, e, found = corner_velocities(*args)
        return three, U, e, found & (np.arange(len(three)) != 7)
    monkeypatch.setattr("corner_motion.corner_velocities", one_not_found)
    lost = q["usable"] & ~measure(*states, 0.25)[0]["usable"]
    assert set(np.flatnonzero(lost)) == set(at["grains"][7]) & set(np.flatnonzero(q["usable"])) != set()


def test_corner_excess_of_made_up_grains():
    # dA/dt = law (1 + 0.1) with S chosen so that the corners explain 0.07 of it, for n = 7 and 9; the rest is noise
    j, dt, rng, c = -0.64, 0.25, np.random.default_rng(1), 2 / np.sqrt(3) * -0.64
    runs = []
    for _ in range(2):
        block, n = np.repeat(np.arange(10), 200), rng.choice([5, 7, 9], 2000)
        law = RATE * velocity_factor(dt) * (n - 6)
        noise = 0.02 * rng.standard_normal(2000)
        rows = rows_by_size(block, n, np.full(2000, 60.0), np.full(2000, 400.0), law * 1.1 + noise, 0.07 * law / c)
        runs.append(dict(by_neighbour=np.array(rows)))
    q = corner_excess(runs, (7, 9), (AREA_CLASSES.index(50),), j, dt, {7: 1.0, 9: 3.0})
    assert q["count"] == sum(r["by_neighbour"][np.isin(r["by_neighbour"][:, 1], (7, 9)), 3].sum() for r in runs)
    assert q["measured"] == pytest.approx(0.1, abs=3e-3) and q["corners"] == pytest.approx(0.07, rel=1e-6)
    assert q["rest"] == pytest.approx(q["measured"] - q["corners"]) and 1e-4 < q["rest_error"] < 1e-3
    left = 0.03 * RATE / 1.1 * np.array([1, 3])
    assert q["rms_rest"] == pytest.approx(np.sqrt(0.02**2 + np.mean(left**2)), rel=0.05)
    seven, nine = (sum(r["by_neighbour"][r["by_neighbour"][:, 1] == m, 3].sum() for r in runs) for m in (7, 9))
    assert q["regular"] == pytest.approx((1 * seven + 3 * 3 * nine) / (seven + 3 * nine) * 400**-0.5)
    with np.errstate(all="raise"):
        assert np.isnan(corner_excess(runs, (8,), (0,), j, dt, {8: 1.0})["rest"])                     # no such grain


def test_every_stored_case_belongs_to_the_present_code():
    assert len({case_name(p) for p in CASES}) == len(CASES) == 4
    assert all(RUNS.current(p) for p in CASES)
