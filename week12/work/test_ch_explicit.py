"""The explicit scheme: energy, stability runs and the regular solution (Tasks 1(c), 3, 4)."""
import numpy as np
import pytest

import free_energy as fe
import linear_stability as ls
from ch_explicit import (L_MAIN, N_MAIN, double_well_interface, energy, grid, noise, noise_peaks, noise_run,
                         positive_regions, regular_equilibrium, relax, run, single_mode_rate, stability_run,
                         structure_peak)

X, DX = grid(N_MAIN, L_MAIN)


def test_energy_falls_and_mass_is_kept():
    c = noise(N_MAIN, 12, 1e-3)
    F, m = [energy(c, DX)], [np.sum(c)]
    for _ in range(20):                                   # to t = 40, inside the k_max window
        c = run(c, 400, 0.005, DX)
        F.append(energy(c, DX))
        m.append(np.sum(c))
    assert np.all(np.diff(F) < 0)
    assert max(abs(v - m[0]) for v in m) * DX < 1e-13
    assert F[0] == pytest.approx(35.5434, abs=5e-5)
    assert structure_peak(c) == 16 and positive_regions(c) == 15
    assert abs(noise(N_MAIN, 5, 1.0).mean()) < 1e-15


def test_noise_run_records():
    """The records of noise_run against the same run made by hand: times, energy, peak, mass and snapshots."""
    h = noise_run(T_end=3.0, snap_times=(0, 2))
    c = [noise(N_MAIN, 12, 1e-3)]
    for _ in range(3):
        c.append(run(c[-1], 200, 0.005, DX))
    np.testing.assert_allclose(h.t, [0, 1, 2, 3], rtol=1e-14)
    np.testing.assert_array_equal(h.F, [energy(v, DX) for v in c])
    assert list(h.peak_m) == [structure_peak(v) for v in c] and list(h.regions) == [positive_regions(v) for v in c]
    np.testing.assert_array_equal(h.max_abs, [np.abs(v).max() for v in c])
    assert np.abs(h.mass_drift).max() < 1e-15 and sorted(h.snapshots) == [0, 2]
    np.testing.assert_array_equal(h.snapshots[2], c[2])
    # runs stepped together do not mix, and the peaks of both seeds move between t = 8 and 16
    pair = run(np.array([noise(N_MAIN, s, 1e-3) for s in (12, 3)]), 600, 0.005, DX)
    np.testing.assert_array_equal(pair, [c[3], run(noise(N_MAIN, 3, 1e-3), 600, 0.005, DX)])
    assert list(noise_peaks([12, 3], 8.0)) == [13, 20] and list(noise_peaks([12, 3], 16.0)) == [16, 15]


def test_energy_of_a_tanh_interface():
    """Half of the interface energy is the gradient term: the exact tanh carries sigma = 2 sqrt(2)/3, up to O(dx^2)."""
    x, dx = grid(4096, 40, centred=True)
    c = np.tanh((x - 10) / np.sqrt(2)) * np.tanh((30 - x) / np.sqrt(2))
    assert energy(c, dx) == pytest.approx(2 * fe.sigma_dw_exact(), rel=1e-5)
    assert np.sum(fe.f_dw(c)) * dx == pytest.approx(fe.sigma_dw_exact(), rel=1e-5)


def test_energy_of_a_uniform_state():
    assert energy(np.full(64, 0.3), 0.5) == pytest.approx(64 * 0.5 * fe.f_dw(0.3), rel=1e-15)


def test_stability_limit_on_both_sides():
    c = noise(N_MAIN, 3, 1e-8)
    stable = stability_run(c, 0.0128, 2000, DX)
    unstable = stability_run(c, 0.0130, 2000, DX)
    assert stable.blow_up_step is None and stable.amp[-1] < 1e-20
    assert unstable.blow_up_step == 1116


def test_relaxed_interface_second_order():
    L = 40
    out = []
    for N in (80, 160):
        x, dx = grid(N, L, centred=True)
        c0 = np.tanh((x - L / 4) / np.sqrt(2)) * np.tanh((3 * L / 4 - x) / np.sqrt(2))
        dt = 0.9 * ls.dt_critical(2, dx)
        n = round(20 / dt)
        c, F, smu = relax(c0, dt, dx, (n,))[n]
        out.append(F - 2 * fe.sigma_dw_exact())
    assert out[0] / out[1] == pytest.approx(4, abs=0.1)
    assert out[0] == pytest.approx(-7.992e-3, abs=2e-6)      # -7.9916e-3 at t = 100


def test_task_4b_driver():
    """The stored Task 4(b) run on its coarsest grid: the change from the tanh, F - 2 sigma and the spread of mu."""
    r = double_well_interface(80)
    assert r["dt"] == pytest.approx(0.9 * ls.dt_critical(2, 0.5)) and [n * r["dt"] for n in r["steps"]] == pytest.approx([50, 100], abs=r["dt"])
    assert r["max_change"][1] == pytest.approx(7.353e-3, rel=5e-4)
    assert r["F_minus_2sigma"][1] == pytest.approx(-7.992e-3, rel=5e-4)
    assert r["std_mu"][1] < 3e-6 < r["std_mu"][0]


def test_task_4d_driver():
    """regular_equilibrium on a coarse grid (dx = 1): both plateaus at the binodal, mu uniform, the mass kept, and the
    excess energy 2 sigma up to an error about 4 times that of the stored run with dx = 0.5 (-3.12e-4)."""
    r = regular_equilibrium(0.8, 60, 60.0, 1500.0)
    assert r["xb"] == pytest.approx(0.14479411, abs=5e-9)
    assert abs(r["plateau_minus_xb"]) < 1e-6 and r["other_plateau"] == pytest.approx(r["plateau_minus_xb"], abs=1e-12)
    assert r["two_sigma"] == pytest.approx(2 * 0.0823822, abs=1e-7)
    assert r["std_mu"] < 1e-10 and abs(r["mass_change"]) < 1e-11
    assert r["excess_minus_2sigma"] / -3.12e-4 == pytest.approx(4.09, abs=0.02)


def test_regular_solution_u_form_rate():
    th = 0.9
    km = np.sqrt(1 - th)
    L = 8 * 2 * np.pi / km
    x, dx = grid(256, L)
    dt = 0.5 * ls.dt_critical(fe.f2_rs(fe.binodal(th), th), dx)
    n = 4000
    r = single_mode_rate(8, 1e-10, dt, n, 256, L, lambda u: fe.f1_rs_u(u, th), 0.0)
    assert abs(r - ls.predicted_rate(km, fe.f2_rs(0.5, th), dx, dt)) < 1e-13
