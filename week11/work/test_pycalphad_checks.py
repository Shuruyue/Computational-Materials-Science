"""Task 4(a)(b) tests: Cu–Mg with pycalphad — sublattice site fractions and the Laves revival. Run: pytest -q"""
import pytest

from pycalphad_checks import (CUMG_PHASES, bisect, cost507_laves, cost507_laves_return, cu2mg_fraction_curve,
                              cumg_invariants, eq_point, phase_fraction)


def test_cu2mg_site_fractions_at_1000K():
    (name, x, f, Y), = eq_point("cumg.tdb", ["CU", "MG", "VA"], CUMG_PHASES, "MG", 0.3333, 1000)
    assert name == "CU2MG" and f == pytest.approx(1.0)
    assert Y[:4] == pytest.approx([0.998683, 0.001317, 0.002734, 0.997266], abs=5e-7)
    assert (2 * Y[1] + Y[3]) / 3 == pytest.approx(0.3333, abs=1e-9)        # x from the site fractions
    (name, x, f, Y), = eq_point("cumg.tdb", ["CU", "MG", "VA"], CUMG_PHASES, "MG", 1 / 3, 1000)
    assert (Y[1], Y[2]) == pytest.approx((0.0013418, 0.0026836), abs=5e-7)
    assert Y[2] == pytest.approx(2 * Y[1], rel=1e-6)                       # stoichiometric: as many Mg on the Cu sites as Cu on the Mg sites
    rich_cu = {n: Y for n, xx, ff, Y in eq_point("cumg.tdb", ["CU", "MG", "VA"], CUMG_PHASES, "MG", 0.30, 1000)}
    assert rich_cu["CU2MG"][2] == pytest.approx(0.0122, abs=5e-5)          # extra Cu on the Mg sublattice


def test_congruent_melting_and_revival():
    cu = lambda T: phase_fraction("cumg.tdb", ["CU", "MG", "VA"], CUMG_PHASES, "MG", 1 / 3, T, "CU2MG") > 0.5
    assert bisect(cu, 1050, 1100, 1e-2) == pytest.approx(1070.64, abs=0.02)
    assert bisect(cu, 2700, 2900, 1e-2) == pytest.approx(2836.21, abs=0.02)
    assert [n for n, *_ in cost507_laves(2700)] == ["LIQUID"] and [n for n, *_ in cost507_laves(2990)] == ["LAVES_C15"]
    assert cost507_laves_return(1e-2) == pytest.approx(2832.60, abs=0.02)


def test_invariants_and_fraction_curve():
    T = list(cumg_invariants(0.02).values())
    assert T == pytest.approx([992.02, 1070.64, 824.49, 840.81, 759.59], abs=0.03)
    temps, frac = cu2mg_fraction_curve(1000, 3000, 100)
    assert (frac[temps < 1070] == pytest.approx(1)) and (frac[temps > 2850] > 0.9).all()
    assert (frac[(temps > 1071) & (temps < 2836)] == 0).all()


def test_bisect():
    assert bisect(lambda T: T > 3.3, 0, 10, 1e-9) == pytest.approx(3.3, abs=1e-9)
