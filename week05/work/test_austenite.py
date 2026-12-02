"""Task 4 tests: Wells-Mehl D(C), the steel diffusion couple, layer analysis and carburizing with D(C). Run: pytest -q"""
import numpy as np
import pytest
from scipy.special import erfc

from austenite import (C_BASE, CASE, EXPF, HOUR, D_carbon, carbon_for, case_time, constant, couple,
                       couple_reference, ftcs_limit, layers, matano_layers, noisy, semi_infinite,
                       similarity_case_time, single_stage, two_stage, wells_mehl)
from carburizing import two_stage_exact_time
from diffusion import depth_interp
from nonlinear import matano_D


@pytest.fixture(scope='module')
def steel_couple():
    return couple()


def test_wells_mehl_linear_fit():
    assert EXPF == pytest.approx(1.4539e-6, rel=1e-4)
    want = {0.1: 1.105e-11, 0.2: 1.192e-11, 0.4: 1.367e-11, 0.7: 1.628e-11, 1.0: 1.890e-11}
    for C, D in want.items():
        assert float(D_carbon(C)) == pytest.approx(D, rel=5e-4)
    assert float(D_carbon(1.0) / D_carbon(0.1)) == pytest.approx(0.13 / 0.076, rel=1e-14)
    assert carbon_for(wells_mehl(925)) == pytest.approx(0.05 / 0.06, rel=1e-12)
    assert float(D_carbon(0.5)) == pytest.approx(1.454e-11, rel=5e-4)          # hand exercise 6.10


def test_couple_against_similarity(steel_couple):
    x, c, info = steel_couple
    ref = couple_reference()
    assert np.abs(c - ref.profile(x, 10 * HOUR)).max() < 1e-5
    assert c[400] == pytest.approx(float(ref.f_s(0.0)), abs=1e-6) and c[400] == pytest.approx(0.571352, abs=1e-6)
    assert np.interp(-1e-3, x, c) == pytest.approx(0.8484, abs=5e-5) and np.interp(1e-3, x, c) == pytest.approx(0.2499, abs=5e-5)
    assert float(D_carbon(1.0)) * 60 / (20e-6) ** 2 == pytest.approx(2.835, abs=5e-4)
    lim, n = ftcs_limit(20e-6, float(D_carbon(1.0)), 10 * HOUR)
    assert lim == pytest.approx(10.58, abs=5e-3) and n == 3403


def test_layer_analysis(steel_couple):
    x, c, _ = steel_couple
    xl = np.linspace(-4e-3, 4e-3, 81)
    cl = layers(x, c, xl)
    cst = np.array([0.15, 0.5, 0.95])
    D, _ = matano_layers(xl, cl, 10 * HOUR, cst)
    assert np.all(np.abs(D / D_carbon(cst) - 1) < 0.01)
    Dn, _ = matano_layers(xl, noisy(cl, 2026), 10 * HOUR, cst)
    assert Dn / D_carbon(cst) == pytest.approx([0.357, 1.170, 0.753], abs=5e-4)
    Ds, _ = matano_layers(xl, noisy(cl, 2026), 10 * HOUR, cst, smooth=True)
    assert Ds / D_carbon(cst) == pytest.approx([0.513, 0.973, 0.746], abs=5e-4)
    # noise of a central-difference slope: sigma / (sqrt(2) h), lecture notes §0.5
    rng = np.random.default_rng(0)
    e = 0.01 * rng.standard_normal((4000, 81))
    s = np.gradient(e, 0.1, axis=1)[:, 1:-1]
    assert s.std() == pytest.approx(0.01 / (np.sqrt(2) * 0.1), rel=0.02)


def test_case_times():
    assert similarity_case_time(1.00) / HOUR == pytest.approx(6.4481, abs=5e-5)
    assert similarity_case_time(0.80) / HOUR == pytest.approx(9.4647, abs=5e-5)
    assert case_time(1e-3, wells_mehl(925), 1.0, C_BASE, CASE) / HOUR == pytest.approx(6.0160, abs=5e-5)
    assert case_time(1e-3, float(D_carbon(0.7)), 1.0, C_BASE, CASE) / HOUR == pytest.approx(6.4457, abs=5e-5)
    # constant D: the similarity solution is the erfc solution
    s = semi_infinite(1.0, Dfun=constant(float(D_carbon(0.7))))
    xi = np.linspace(0, 2e-3, 21)
    t = 5 * HOUR
    exact = C_BASE + (1 - C_BASE) * erfc(xi / (2 * np.sqrt(float(D_carbon(0.7)) * t)))
    # the only difference is the far boundary f(10) = C0, about (Cs - C0) erfc(10/(2 sqrt(1.628))) = 2e-8
    assert np.abs(s.profile(xi, t) - exact).max() < 3e-8


def test_single_stage_cn():
    t = similarity_case_time(1.00)
    s = single_stage(1.00, t)
    ref = semi_infinite(1.00)
    assert s['N'] == 387
    assert np.abs(s['c'] - ref.profile(s['x'], t)).max() < 5e-6
    assert depth_interp(s['x'], s['c'], CASE) == pytest.approx(1e-3, abs=1e-8)
    D, _ = matano_D(s['x'], s['c'], t, [0.3, 0.6, 0.9], x_M=0.0)
    assert np.all(np.abs(D / D_carbon([0.3, 0.6, 0.9]) - 1) < 1e-4)


def test_two_stage_constant_D_matches_superposition():
    D = wells_mehl(925)
    r = two_stage(constant(D))
    exact = two_stage_exact_time(D, 1.10, 0.80, 3 * HOUR)
    assert abs(r['t'] - exact) < 1.0                                          # within a second
    assert r['d_boost'] == pytest.approx(0.749e-3, abs=5e-7)


def test_two_stage_DC():
    r = two_stage(D_carbon)
    assert r['t'] / HOUR == pytest.approx(6.9495, abs=5e-5) and r['d_boost'] == pytest.approx(0.730e-3, abs=5e-7)
    cst = np.array([0.4, 0.8])
    D, _ = matano_D(r['x'], r['final'], r['t_final'], cst, x_M=0.0)
    assert D / D_carbon(cst) == pytest.approx([1.198, 1.421], abs=2e-3)       # the method's assumptions fail
