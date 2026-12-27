"""Task A2: the cross-section resolved with scikit-fem."""
import numpy as np
import pytest

import trench2d as t2
from hand_calculations import thiele_modulus
from thiele import reacting_floor


@pytest.mark.parametrize("s, wall, centre, maxdiff, ratio", [(0.01, 0.540615, 0.541629, 1.078e-3, 0.999211),
                                                             (0.1, 0.041987, 0.042778, 8.699e-3, 0.995044)])
def test_coarsest_mesh(s, wall, centre, maxdiff, ratio):
    r = t2.trench(4, 40, s)
    assert r["bottom_wall"] == pytest.approx(wall, abs=5e-7)
    assert r["bottom_centre"] == pytest.approx(centre, abs=5e-7)
    assert r["max_wall_vs_1d"] == pytest.approx(maxdiff, abs=5e-7)
    assert r["inflow_ratio"] == pytest.approx(ratio, abs=5e-7)


def test_inflow_is_the_wall_reaction_and_estimates():
    r = t2.trench(16, 160, 0.01)
    assert r["inflow"] == pytest.approx(r["wall_reaction"], rel=1e-11)
    cross = (r["bottom_centre"] - r["bottom_wall"]) / r["bottom_wall"]
    assert cross == pytest.approx(t2.cross_section_estimate(0.01), rel=1e-3)
    assert r["bottom_wall"] / r["sc_1d"] - 1 == pytest.approx(t2.wall_vs_1d_estimate(0.01), rel=5e-3)


def test_reacting_floor_against_the_one_dimensional_model():
    """With the floor reacting the bottom value drops by 4.9%, as in the 1D closed form, and the inflow is still the
    reaction of all the reacting surface."""
    r = t2.trench(16, 160, 0.01, floor=True)
    assert r["inflow"] == pytest.approx(r["wall_reaction"], rel=1e-11)
    assert r["bottom_wall"] == pytest.approx(reacting_floor(thiele_modulus(10, 0.01), 0.01, 10), rel=1e-3)
    assert r["bottom_wall"] / t2.trench(16, 160, 0.01)["bottom_wall"] == pytest.approx(0.951, abs=5e-4)


def test_no_reaction_gives_one_everywhere():
    r = t2.trench(4, 40, 0.0)
    np.testing.assert_allclose(r["c_wall"], 1.0, atol=1e-13)
    assert r["inflow"] < 1e-12
