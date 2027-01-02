"""The velocities of the corners and what they add to dA/dt (Task 4, lecture notes §15.6)."""
import numpy as np
import pytest

from allen_cahn import Grid, Stepper, grain_force
from corner_motion import (AREA_CLASSES, DISTANCE_CLASSES, REMAINS, area_rates, corner_velocities, corners, gradient,
                           interpolation, measure, network_run, rows_by_class, three_directions)
from finite_width import SIGMA_GB, junction_coefficient, junction_energy
from grains import colour_two_rings, label_periodic, neighbour_sets, sides, voronoi
from growth_runs import polycrystal_run, start
from growth_statistics import RATE, corner_excess, corner_shares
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
    three, U, e, found, place = corner_velocities(before, after, 0.25, labels, colour)
    assert len(three) == 8 and found.all()
    np.testing.assert_allclose(U, np.tile([0.12, -0.2], (8, 1)), atol=1e-4)
    np.testing.assert_allclose(e.sum(axis=1), 0, atol=1e-14)
    for corner, grains in enumerate(three):                            # e points into its grain
        for k, g in enumerate(grains):
            assert labels[tuple(np.rint(place[corner] + 5 * e[corner, k]).astype(int) % 48)] == g
    first, last = (corner_velocities(eta, eta, 0.25, labels, colour)[4] for eta in (before, after))      # to 0.001 points
    np.testing.assert_allclose((last - first + 24) % 48 - 24, np.tile([0.03, -0.05], (8, 1)), atol=2e-3)
    np.testing.assert_allclose((place - first + 24) % 48 - 24, np.tile([0.015, -0.025], (8, 1)), atol=2e-3)
    A, rate, remains = area_rates(before, after, 0.25, labels, colour)
    assert A.sum() == pytest.approx(48**2) and np.max(np.abs(rate)) < 1e-3
    assert 0 < np.max(remains) < REMAINS / 100                         # only the ends of the boundaries beyond `reach`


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
        q = [*area_rates(before, after, 0.25, labels, own)[:2], area_rates(*later, 0.25, labels, own)[0]]
        runs.append([v[np.argsort(first)] for v in q])
    (A, rate, A_later), (A_own, rate_own, _) = runs
    np.testing.assert_allclose(A_later - A, rate, atol=0.05)                                  # one unit of time later
    np.testing.assert_allclose(A, A_own, atol=0.02)
    np.testing.assert_allclose(rate, rate_own, atol=2e-3)
    assert A.sum() == pytest.approx(96**2, abs=0.01) and rate.sum() == pytest.approx(0, abs=1e-3)   # cut off at `reach`


def test_remains_of_a_vanished_grain():
    # the third order parameter is nowhere the largest: what it takes of the two grains belongs to none of the map. It lies
    # on their boundary, the larger part in the first grain
    i, j = np.meshgrid(np.arange(32), np.arange(32), indexing="ij")
    bump = np.exp(-((i - 14) ** 2 + (j - 20) ** 2) / 6)
    before, after = (np.stack([i < 16, i >= 16, height * bump]).astype(float) for height in (0.6, 0.4))
    labels = np.argmax(after, axis=0)
    first, last = (np.bincount(labels.ravel(), weights=((height * bump) ** 2 / (1 + (height * bump) ** 2)).ravel())
                   for height in (0.6, 0.4))
    A, rate, remains = area_rates(before, after, 0.25, labels, np.arange(2))
    np.testing.assert_allclose(remains, (first + last) / 2, atol=1e-4)
    np.testing.assert_allclose(rate, (first - last) / 0.25, rtol=1e-9)
    assert last[0] > 2 * last[1] > 0.2 and A.sum() + remains.sum() == pytest.approx(1024)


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
    use, five, lost = arrays["usable"], arrays["usable"] & (arrays["n"] == 5), arrays["remains"] > REMAINS
    A, rate, S = (arrays[k].astype(float) for k in ("A", "rate", "S"))
    terms = np.stack([rate, S, rate**2, rate * S, S**2, A**-0.5], axis=1)
    tables = {name: np.array(records[name]) for name in ("by_neighbour", "by_distance", "by_own_size", "by_corner", "left_out")}
    for name, size, edges, low, high in (("by_neighbour", "smallest", AREA_CLASSES, 100, 150),
                                         ("by_own_size", "A", AREA_CLASSES, 100, 150),
                                         ("by_distance", "distance", DISTANCE_CLASSES, 3, 4)):
        rows, keep = tables[name], five if name == "by_own_size" else five & ~lost
        assert rows[:, 3].sum() == use.sum() and set(rows[:, 0]) == {0, 1}
        for number, mine in ((edges.index(low), keep & (arrays[size] >= low) & (arrays[size] < high)), (-1, five & ~keep)):
            own = (rows[:, 1] == 5) & (rows[:, 2] == number)
            assert rows[own, 3].sum() == mine.sum() and (mine.any() or name == "by_own_size")
            np.testing.assert_allclose(rows[own, 4:].sum(axis=0), terms[mine].sum(axis=0), rtol=1e-5)
    assert tables["left_out"][:, 3].sum() == records["not_usable"] > 0
    assert tables["left_out"][:, 4].sum() == pytest.approx(arrays["rate"][~use].sum(), rel=1e-5)
    # at each corner of a grain, the smaller one of the two others
    g = arrays["grains"]
    other = np.min(np.where(np.eye(3, dtype=bool), np.inf, A[g][:, None, :]), axis=2)
    rows, at = tables["by_corner"], five[g] & (other >= 100) & (other < 150)
    own = (rows[:, 1] == 5) & (rows[:, 2] == AREA_CLASSES.index(100))
    assert rows[own, 3].sum() == at.sum() > 0 and rows[own, 4].sum() == pytest.approx(arrays["part"][at].sum(), rel=1e-5)
    assert rows[own, 5].sum() == pytest.approx(np.sum(A[g][at] ** -0.5), rel=1e-5)
    # all corners together are the part of the corners in dA/dt
    runs, b, n = [tables], {4: 1.0, 5: 0.5, 7: 2.0}, (4, 5, 7)
    small, large, every = (corner_shares(runs, n, k, -0.64, 0.25, b) for k in (range(5), range(5, 11), range(11)))
    whole = corner_excess(runs, n, range(11), -0.64, 0.25, b, table="by_own_size")
    np.testing.assert_allclose(every, [1, whole["corners"], whole["regular"]], rtol=1e-6)
    np.testing.assert_allclose(np.add(small, large), every, rtol=1e-12)
    assert 0 < small[0] < 1


def test_the_stored_network_runs_are_the_large_boxes_of_task_4():
    for p, q in zip(NETWORK, LARGE_SEPARATE):
        new, old = RUNS.load(p), GROWTH.load(q)
        np.testing.assert_array_equal(new["number"], old["number"])
        np.testing.assert_allclose(new["F"], old["F"], rtol=1e-10)


def test_what_the_velocities_of_the_corners_leave_over():
    # 7 to 10 sides: little where the corners are at least 4 grid points apart and no grain has just vanished
    runs, j = [RUNS.load(p) for p in NETWORK], junction_energy()[0]
    apart, close, lost = (corner_excess(runs, (7, 8, 9, 10), k, j, 0.25, table="by_distance") for k in (range(4, 8), range(4), (-1,)))
    assert apart["count"] > 2 * (close["count"] + lost["count"])
    assert apart["measured"] > 0.06 and abs(apart["rest"]) < 0.005 and apart["rms_rest"] < 0.2 * apart["rms"]
    assert close["rest"] > 0.04 and lost["rest"] > 0.15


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
    apart = np.abs(at["place"][:, None] - at["place"])
    apart = np.hypot(*np.moveaxis(np.minimum(apart, 96 - apart), -1, 0)) + np.diag(np.full(len(apart), np.inf))
    of_grain = [np.any(at["grains"] == g, axis=1) for g in range(q["n"].size)]
    np.testing.assert_allclose(q["distance"], [apart[own].min() if own.any() else np.inf for own in of_grain], rtol=1e-12)
    for shift in ((0, 24), (24, 0), (48, 48)):                                     # also across the edges of the box
        moved = measure(*(np.roll(eta, shift, (1, 2)) for eta in states), 0.25)[0]
        np.testing.assert_allclose(np.sort(moved["distance"]), np.sort(q["distance"]), rtol=1e-9)
    assert q["A"].sum() + q["remains"].sum() == pytest.approx(96**2)
    assert q["S"][3] == pytest.approx(at["part"][at["grains"] == 3].sum())
    checkerboard = np.add.outer(2 * (np.arange(48) // 24), np.arange(48) // 24)               # four grains at a point
    eh = start(Grid(48), checkerboard, 4)
    assert not measure(Grid(48).inverse(eh), Grid(48).inverse(eh), 0.25)[0]["usable"].any()

    def one_not_found(*args):
        three, U, e, found, place = corner_velocities(*args)
        return three, U, e, found & (np.arange(len(three)) != 7), place
    monkeypatch.setattr("corner_motion.corner_velocities", one_not_found)
    lost = q["usable"] & ~measure(*states, 0.25)[0]["usable"]
    assert set(np.flatnonzero(lost)) == set(at["grains"][7]) & set(np.flatnonzero(q["usable"])) != set()


def made_up_rows(block, n, rate, S, A):
    terms = rate, S, rate**2, rate * S, S**2, np.full(n.size, A**-0.5)
    return np.array(rows_by_class(block, n, np.full(n.size, AREA_CLASSES.index(50)), *terms))


def test_corner_excess_of_made_up_grains():
    # dA/dt = law (1 + 0.1) with S chosen so that the corners explain 0.07 of it, for n = 7 and 9; the rest is noise
    j, dt, rng, c = -0.64, 0.25, np.random.default_rng(1), 2 / np.sqrt(3) * -0.64
    runs = []
    for _ in range(2):
        block, n = np.repeat(np.arange(10), 200), rng.choice([5, 7, 9], 2000)
        law = RATE * velocity_factor(dt) * (n - 6)
        noise = 0.02 * rng.standard_normal(2000)
        runs.append(dict(by_neighbour=made_up_rows(block, n, law * 1.1 + noise, 0.07 * law / c, 400.0)))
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


def test_standard_errors_of_corner_excess():
    # six blocks in each of two runs, the same grains in every block: their mean is known, and so is its standard error
    j, dt, c, rng, n = -0.64, 0.25, 2 / np.sqrt(3) * -0.64, np.random.default_rng(2), np.tile([5, 8], 30)
    law = RATE * velocity_factor(dt) * (n - 6)
    excess, corner = rng.normal(0.1, 0.02, (2, 6, 2)), rng.normal(0.07, 0.01, (2, 6, 2))        # run, block, sides 5 or 8
    runs = [dict(by_neighbour=np.concatenate([made_up_rows(np.full(60, k), n, law * (1 + m[n // 8]), law * s[n // 8] / c, 400.0)
                                              for k, (m, s) in enumerate(zip(of_run, its_corners))]))
            for of_run, its_corners in zip(excess, corner)]
    for sides, weight in (((5,), (1, 0)), ((8,), (0, 1)), ((5, 8), (1 / 3, 2 / 3))):                        # |n - 6| is 1 and 2
        q = corner_excess(runs, sides, (AREA_CLASSES.index(50),), j, dt)
        for name, known in (("measured", excess), ("corners", corner), ("rest", excess - corner)):
            means = (known @ weight).ravel()
            assert q[name] == pytest.approx(means.mean(), rel=1e-6)
            assert q[name + "_error"] == pytest.approx(means.std(ddof=1) / np.sqrt(12), rel=1e-5)
    one = [dict(by_neighbour=runs[0]["by_neighbour"][runs[0]["by_neighbour"][:, 0] == 0])]
    assert np.isnan(corner_excess(one, (5, 8), (AREA_CLASSES.index(50),), j, dt)["rest_error"])


def test_every_stored_case_belongs_to_the_present_code():
    assert len({case_name(p) for p in CASES}) == len(CASES) == 4
    assert all(RUNS.current(p) for p in CASES)
