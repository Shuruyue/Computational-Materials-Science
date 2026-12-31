"""Voronoi grains, colours, periodic labels, sides and tracking (Task 4, lecture notes §15.5–15.6)."""
import numpy as np
import pytest

from allen_cahn import Grid, energy, f_grains
from grains import (areas, colour_greedy, colour_two_rings, contact_pairs, covering_range, follow, label_periodic,
                    neighbour_sets, separate_colours, sides, voronoi)
from growth_runs import start


def bricks(shift=8, height=8, width=16, N=32):
    """A brick wall: 8 grains, each with six different neighbours."""
    y, x = np.meshgrid(np.arange(N), np.arange(N))
    row = y // height
    return row * (N // width) + ((x + shift * (row % 2)) % N) // width


def test_labels_across_the_periodic_edges():
    c = np.zeros((20, 20), int)
    c[8:12, 18:] = c[8:12, :3] = 1                                   # across the edge of the second axis
    c[18:, 3:6] = c[:3, 3:6] = 2                                     # across the edge of the first axis
    c[:2, :2] = c[-2:, -2:] = c[:2, -2:] = c[-2:, :2] = 3            # around the corner
    labels = label_periodic(c)
    assert labels.max() == 3 and sorted(areas(labels)) == [15, 16, 20, 349]
    assert len({labels[0, 0], labels[-1, -1], labels[0, -1], labels[-1, 0]}) == 1


def test_labels_do_not_depend_on_where_the_box_is_cut():
    cells = voronoi(64, 30, 5)
    colour, _ = colour_two_rings(neighbour_sets(cells), 16, 0)
    labels = label_periodic(colour[cells])
    moved = label_periodic(np.roll(colour[cells], (17, 40), axis=(0, 1)))
    same = np.unique(np.roll(labels, (17, 40), axis=(0, 1)) * 10000 + moved)
    assert same.size == labels.max() + 1 == moved.max() + 1
    assert areas(labels).sum() == 64 * 64


def test_grains_that_touch_at_a_corner_are_two():
    c = np.zeros((12, 12), int)
    c[3:5, 3:5] = c[5:7, 5:7] = 1
    assert label_periodic(c).max() == 2


def test_voronoi_is_the_nearest_periodic_seed():
    cells = voronoi(40, 12, 3)
    seeds = np.random.default_rng(3).random((12, 2)) * 40
    for i, j in ((0, 0), (39, 39), (13, 27), (39, 0)):
        d = np.abs(seeds - [i, j])
        assert cells[i, j] == np.argmin(np.sum(np.minimum(d, 40 - d) ** 2, axis=1))
    with pytest.raises(ValueError):
        voronoi(8, 60, 0)


def test_colours():
    cells = voronoi(384, 700, 1)
    near = neighbour_sets(cells)
    a, b = contact_pairs(cells)
    two_rings, fallback = colour_two_rings(near, 16, 1001)
    greedy = colour_greedy(near)
    assert not np.any(two_rings[a] == two_rings[b]) and not np.any(greedy[a] == greedy[b])
    second = sum(any(two_rings[k] == two_rings[g] for h in near[g] for k in near[h] if k != g) for g in range(700))
    assert fallback <= second <= 4 * fallback and second < 20              # the few grains without a free colour
    assert np.unique(two_rings).size == 16 and greedy.max() + 1 <= 7
    with pytest.raises(ValueError):
        colour_two_rings(near, 4, 0)


def test_sides_of_a_brick_wall():
    wall = bricks()
    assert wall.max() == 7 and list(sides(wall)) == [6 - 1] * 8           # left and right neighbour are the same brick
    wide = bricks(shift=4, width=8)                                        # four bricks per row: six different neighbours
    assert wide.max() == 15 and list(sides(wide)) == [6] * 16


def test_follow():
    before = np.zeros((60, 60), int)
    before[10:30, 10:30] = 1                                               # shrinks by one row
    before[10:30, 40:50] = 2                                               # disappears into 3
    before[30:40, 40:50] = 3
    before[50:56, 50:56] = 4                                               # below min_area
    after = np.zeros((60, 60), int)
    after[10:29, 10:30] = 1
    after[10:40, 40:50] = 2
    after[50:55, 50:56] = 3
    n, dA, A, merged = follow(before, after)
    assert merged == 1                                                     # grain 3, the smaller part of the new grain 2
    assert (sorted(zip(A.tolist(), n.tolist(), dA.tolist()))) == [(400, 1, -20)]
    n, dA, A, merged = follow(before, before)
    assert merged == 0 and not dA.any() and sorted(A) == [100, 200, 400, 60 * 60 - 736]
    after = before.copy()
    after[10:17, 10:30] = 0                                                # grain 1 keeps 65 % of its cells
    assert 400 not in follow(before, after)[2] and 400 in follow(before, after, min_overlap=0.6)[2]


def test_covering_range():
    at = np.zeros(12, bool)
    at[[10, 11, 0, 1]] = True                                              # across the periodic edge, with a hole
    at[11] = False
    assert covering_range(at, 0).tolist() == [10, 11, 0, 1] and covering_range(at, 2).tolist() == [8, 9, 10, 11, 0, 1, 2, 3]
    assert sorted(covering_range(at, 5)) == list(range(12)) and sorted(covering_range(~at, 0)) == list(range(2, 12))
    assert covering_range(np.arange(12) == 4, 1).tolist() == [3, 4, 5]


def test_separate_colours():
    grid, cells = Grid(128), voronoi(128, 78, 3)
    near = neighbour_sets(cells)
    colour = colour_greedy(near)                                           # few colours: many equal ones in the second ring
    eta = np.zeros((20, 128, 128))
    eta[: colour.max() + 1] = grid.inverse(start(grid, colour[cells], int(colour.max()) + 1))
    before, labels = eta.copy(), label_periodic(np.argmax(eta, axis=0))
    moved, stuck = separate_colours(eta, np.random.default_rng(0))
    assert moved > 20 and stuck == 0
    np.testing.assert_allclose(eta.sum(axis=0), before.sum(axis=0), atol=1e-15)
    new = np.argmax(eta, axis=0)
    np.testing.assert_array_equal(label_periodic(new)[labels == 0], label_periodic(new)[labels == 0][0])
    same = np.unique(labels * 1000 + label_periodic(new))
    assert same.size == labels.max() + 1 == label_periodic(new).max() + 1  # the grains are the same
    colour, near = new.ravel()[np.unique(labels, return_index=True)[1]], neighbour_sets(labels)
    assert not any(colour[g] == colour[k] for g in range(len(near)) for h in near[g] for k in near[h] | {h} if k != g)
    F = [energy(grid.forward(e), grid, f_grains, e) for e in (before, eta)]
    assert F[1] == pytest.approx(F[0], rel=5e-3) and separate_colours(eta, np.random.default_rng(0)) == (0, 0)
