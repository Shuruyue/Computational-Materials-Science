"""The drivers of the long runs and the stored results (Tasks 3 and 4, lecture notes §15.4–15.6)."""
import numpy as np
import pytest

import run_circles
from allen_cahn import Grid, Stepper, energy, f_grains, grain_force
from grains import areas, colour_two_rings, follow, label_periodic, neighbour_sets, sides, voronoi
from growth_runs import LARGE, polycrystal_run, small_grains_map, small_grains_run, two_phase_run
from run_growth import CASES, RUNS, case_name
from single_grains import velocity_factor
from spectral_ch import SIGMA, noise_field                          # week 13


def test_two_phase_records_against_the_same_run_by_hand():
    records, fields = two_phase_run(64, 3, 0.1, 30, keep_fields=True)
    g = Grid(64)
    e = Stepper(g, 0.1).run(g.forward(noise_field(64, 0.0, 3)), 100)
    phi, i = g.inverse(e), records["t"].index(10.0)
    assert records["t"][:20] == list(range(1, 21)) and records["t"][-1] == 30 and list(fields) == ["10", "30"]
    assert records["F"][i] == energy(e, g) and records["L_energy"][i] == pytest.approx(2 * SIGMA * 64**2 / energy(e, g))
    assert records["mean_phi"][i] == phi.mean() and np.all(np.diff(records["F"]) < 0)
    np.testing.assert_array_equal(fields["10"], phi.astype(np.float32))


def test_polycrystal_records_against_the_same_run_by_hand():
    records, arrays = polycrystal_run(96, 40, 16, 2, 0.25, 22, keep_labels=True)
    assert records["t"] == [2, 12, 22] and records["number"][0] == 40 and records["colours"] <= 16
    cells = voronoi(96, 40, 2)
    colour, _ = colour_two_rings(neighbour_sets(cells), 16, 1002)
    g = Grid(96)
    e = g.forward((colour[cells] == np.arange(16)[:, None, None]).astype(float))
    e = Stepper(g, 0.25, grain_force).run(Stepper(g, 0.05, grain_force).run(e, 40), 40)
    eta = g.inverse(e)
    labels = label_periodic(np.argmax(eta, axis=0))
    np.testing.assert_array_equal(arrays["labels"][1], labels)
    assert records["F"][1] == energy(e, g, f_grains)
    assert records["mean_sides"][1] == sides(labels).mean() and records["sd_sides"][1] == sides(labels).std()
    n, dA, A, merged = follow(arrays["labels"][1], arrays["labels"][2])
    rows = [r for r in records["sides_table"] if r[0] == 1]
    assert sum(r[2] for r in rows) == n.size and records["merged"][1] == merged
    for _, m, count, total, squares, root in rows:
        use = n == m
        assert (count, total, squares) == (use.sum(), dA[use].sum(), (dA[use] ** 2).sum())
        assert root == pytest.approx(np.sum((A[use] + dA[use] / 2) ** -0.5), rel=1e-13)
    assert sum(r[2] for r in records["sides_table_large"] if r[0] == 1) == np.count_nonzero(A > LARGE) > 0
    assert np.all(np.diff(records["F"]) < 0) and max(records["eta_max"]) < 1.001
    with pytest.raises(ValueError):
        polycrystal_run(96, 40, 16, 2, 0.25, 2, colouring="other")


def test_reassigned_grains_grow_like_grains_with_an_order_parameter_each():
    # with these cells the 16 colours do merge if the changes of colour are left out
    runs = [polycrystal_run(80, 35, p, 1, 0.25, 202, keep_labels=True, **how) for p, how in
            ((35, dict(colouring="one each")), (16, dict(reassign_every=5)), (16, {}), (16, dict(colouring="greedy")))]
    (own, a), (reassigned, b), (kept, _), (greedy, _) = runs
    assert own["colours"] == 35 and own["moved"] == [] and sum(reassigned["moved"]) > 0 == sum(reassigned["merged"])
    assert len(reassigned["moved"]) == 2 * len(reassigned["merged"]) == 40 and sum(kept["merged"]) > 0
    assert own["number"] == reassigned["number"] and own["number"][-1] > greedy["number"][-1] and sum(greedy["merged"]) > 0
    np.testing.assert_allclose(reassigned["F"], own["F"], rtol=2e-3)
    for x, y in zip(a["labels"], b["labels"]):
        overlap = np.unique(x.astype(int) * 1000 + y, return_counts=True)[1]
        assert np.sort(overlap)[-int(x.max() + 1):].sum() > 0.995 * x.size


@pytest.mark.parametrize("n_sides, N, number", [(4, 96, 4), (3, 160, 8)])
def test_small_grains(n_sides, N, number):
    colours, count = small_grains_map(Grid(N), n_sides, 16)
    labels = label_periodic(colours)
    small = [i for i in range(labels.max() + 1) if colours[labels == i][0] == 4]
    assert count == number == len(small) and labels.max() + 1 == number + 4
    assert all(sides(labels)[i] == n_sides for i in small) and len(set(areas(labels)[small])) == 1
    records, _ = small_grains_run(n_sides, N, 1.0, 16, 0.25)
    t, A = np.array(records["t"]), np.array(records["area"])
    use = (A < 0.9 * A[0]) & (A > 0.3 * A[0])
    rate = np.polyfit(t[use], A[use], 1)[0] / (np.pi / 3 * (n_sides - 6) * velocity_factor(0.25))
    assert 1.02 < rate < 1.06                                       # von Neumann–Mullins + O(width/size)
    assert np.max(np.abs(np.array(records["counted"]) - A)) < 15


def test_every_stored_case_belongs_to_the_present_code():
    assert len({run_circles.case_name(p) for p in run_circles.CASES}) == 21
    assert all(np.all(np.diff(run_circles.RUNS.load(p)["R"]) < 0) for p in run_circles.CASES)
    assert len({case_name(p) for p in CASES}) == len(CASES)
    for p in CASES:
        if "reassign_every" in p:                                 # the steps between two changes of colour come out even
            assert (p["reassign_every"] / p["dt"]).is_integer() and (10 / p["reassign_every"]).is_integer()
        r = RUNS.load(p)
        if p["kind"] == "small_grains":
            assert np.all(np.diff(r["area"]) < 0)
        else:
            assert np.all(np.diff(r["F"]) < 0)
