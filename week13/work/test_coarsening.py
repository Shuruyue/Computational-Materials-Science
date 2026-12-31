"""Structure factor, lengths, records, fits and the stored runs (Tasks 3 and 4, lecture notes §14.5–14.7)."""
import numpy as np
import pytest

from coarsening import COLUMNS, S_TIMES, coarsening_run, record_times
from exponents import cubic_local_exponent, line_fit, local_exponents, power_fit, tail_slope, window
from run_coarsening import CASES, RUNS, case_name
from solver_checks import stripes
from spectral_ch import Grid, Stepper, energy, noise_field
from stored_runs import StoredRuns
from structure_factor import Shells, full_moment, lengths, peak, tail_share, truncated_moment


def test_shell_average_against_a_loop_over_every_wave_vector():
    g = Grid(16, 0.5)
    c = np.random.default_rng(3).standard_normal((16, 16))
    c -= c.mean()
    s = np.abs(np.fft.fft2(c)) ** 2 / 256
    m = np.array([0, 1, 2, 3, 4, 5, 6, 7, -8, -7, -6, -5, -4, -3, -2, -1])
    shells, sums, counts = Shells(g), np.zeros(12), np.zeros(12)
    k_sum = 0.0
    for i in range(16):
        for j in range(16):
            r = np.hypot(m[i], m[j])
            sums[round(r)] += s[i, j]
            counts[round(r)] += 1
            k_sum += shells.dk * r * s[i, j]
    np.testing.assert_array_equal(shells.count, counts)
    np.testing.assert_allclose(shells.average(g.forward(c))[1:], (sums / counts)[1:], rtol=1e-12)
    assert full_moment(g.forward(c), g) == pytest.approx(k_sum / s.sum(), rel=1e-12)


def test_lengths_of_stripes_and_of_one_wave():
    g, ch = stripes()
    (L_F, L_truncated, L_all), S = lengths(ch, g, Shells(g), energy(ch, g))
    assert L_F == pytest.approx(64, rel=1e-7) and L_truncated == pytest.approx(64, rel=1e-12)
    assert 0.55 < L_all / 64 < 0.95                                        # the harmonics 3, 5, ... shorten the full moment
    g = Grid(64)
    wave = np.cos(2 * np.pi / 64 * (3 * g.x()[:, None] + 4 * g.x()[None, :]))
    shells = Shells(g)
    S = shells.average(g.forward(wave))
    assert peak(shells.k, S) == pytest.approx(5 * shells.dk) and np.count_nonzero(S > 1e-12) == 1
    assert 2 * np.pi / truncated_moment(shells.k, S, shells.count) == pytest.approx(64 / 5, rel=1e-13)
    assert tail_share(shells.k, S, shells.count) < 1e-15


def test_moments_of_a_known_structure_factor():
    k, count = np.arange(9.0), np.array([1, 4, 8, 16, 16, 28, 28, 32, 40.0])
    S = np.array([0, 1, 5, 2, 1, 1, 1, 1, 1.0])                              # peak at 2, cut at 5
    top, bottom = np.sum((k * S * count)[1:6]), np.sum((S * count)[1:6])
    assert truncated_moment(k, S, count) == pytest.approx(top / bottom, rel=1e-14)
    assert tail_share(k, S, count) == pytest.approx(np.sum((k * S * count)[6:]) / np.sum(k * S * count), rel=1e-14)


def test_record_times():
    t = record_times(0.5, 1e4)
    assert len(t) == 162 and t[:100] == list(range(1, 101)) and t[-1] == 1e4
    assert set(S_TIMES) <= set(t) and np.allclose(np.mod(t, 0.5), 0)
    longer = record_times(0.5, 2e4)
    assert longer[:-1][:160] == t[:160] and longer[-1] == 2e4


def test_records_of_a_run_against_the_same_run_by_hand():
    records, fields = coarsening_run(32, 0.1, 7, 0.5, 120.0, field_times=(110.0, 120.0))
    assert list(records)[: len(COLUMNS)] == list(COLUMNS) and list(fields) == ["120"] and records["mean_mode_change"] == 0
    g = Grid(32)
    ch = Stepper(g, 0.05).run(g.forward(noise_field(32, 0.1, 7)), 2000)
    i = records["t"].index(100.0)
    assert records["F"][i] == energy(ch, g) and records["c_max"][i] == g.inverse(ch).max()
    ch = Stepper(g, 0.5).run(ch, 40)
    assert records["F"][-1] == energy(ch, g)
    np.testing.assert_array_equal(fields["120"], g.inverse(ch).astype(np.float32))
    np.testing.assert_array_equal(records["S"]["100"], Shells(g).average(Stepper(g, 0.05).run(g.forward(noise_field(32, 0.1, 7)), 2000)))
    changed, _ = coarsening_run(32, 0.1, 7, 0.5, 20.0, perturbation=1e-10)
    assert 0 < abs(changed["F"][-1] / records["F"][19] - 1) < 1e-7
    c = noise_field(32, 0.1, 7) + 1e-10 * np.random.default_rng(1007).standard_normal((32, 32))
    assert changed["F"][-1] == energy(Stepper(g, 0.05).run(g.forward(c + (0.1 - c.mean())), 400), g)


def test_fits():
    t = np.geomspace(10, 1e4, 60)
    inside = (t > 100) & (t < 5000)                                        # wrong values outside the window do not matter
    assert power_fit(t, np.where(inside, 3 * t**0.31, t), 100, 5000) == pytest.approx(0.31, rel=1e-12)
    assert line_fit(t, np.where(inside, 7 + 2.5 * t, 0), 100, 5000) == pytest.approx((7, 2.5), rel=1e-9)
    assert window([99, 100, 300, 5000, 5001], 100, 5000).tolist() == [False, True, True, True, False]
    np.testing.assert_allclose(local_exponents(t, t**0.4, [50, 500]), 0.4, rtol=1e-12)
    assert tail_slope(t, t**-3.0, 100, 1000) == pytest.approx(-3, rel=1e-12)
    L = np.cbrt(2000 + 20 * t)
    i = 30
    numeric = np.log(np.cbrt(2000 + 20 * t[i] * 1.001) / np.cbrt(2000 + 20 * t[i] / 1.001)) / (2 * np.log(1.001))
    assert cubic_local_exponent(t[i], 2000, 20) == pytest.approx(numeric, rel=1e-6) and L[i] > L[i - 1]


def _square(x, shift=0):                                                    # the "simulation" of the next test
    return dict(value=x * x + shift, history=[1, 2.5]), dict(field=np.full(3, x, dtype=np.float32))


def test_stored_runs(tmp_path):
    code = tmp_path / "code.py"
    code.write_text("version = 1\n", encoding="utf-8")
    runs = StoredRuns(tmp_path, ["code.py"], lambda p: f"case_{p['x']}", _square, "run.py")
    with pytest.raises(FileNotFoundError):
        runs.load(dict(x=3))
    assert runs.compute(dict(x=3))[0] == "case_3" and runs.current(dict(x=3))
    r = runs.load(dict(x=3))
    assert r["value"] == 9 and list(r["history"]) == [1, 2.5] and runs.load_arrays(dict(x=3))["field"].tolist() == [3, 3, 3]
    with pytest.raises(ValueError):                                         # other parameters under the same name
        runs.load(dict(x=3, shift=1))
    code.write_text("version = 2\n", encoding="utf-8")                      # other code
    assert not runs.current(dict(x=3)) and runs.load_arrays(dict(x=4)) is None


def test_every_stored_case_belongs_to_the_present_code():
    assert len({case_name(p) for p in CASES}) == len(CASES) == 32
    for p in CASES:
        r = RUNS.load(p)
        assert r["t"][-1] == p["T_end"] and np.all(np.diff(r["F"]) < 0) and r["mean_mode_change"] == 0
