"""Week 13: one spinodal-decomposition run from noise with its records (Tasks 3 and 4, lecture notes §14.5–14.7).

dt_early up to t = 100, while the pattern forms and an error in the growth rate moves the interfaces, then dt. Records at
t = 1, 2, ..., 100, at 60 times spread evenly in ln t over 100-10^4 (and on at the same spacing if the run is longer),
rounded to whole steps, and at the times where S(k) is kept.
"""
from __future__ import annotations

import numpy as np

from spectral_ch import Grid, Stepper, energy, noise_field
from structure_factor import Shells, lengths

T_EARLY = 100.0
S_TIMES = (10, 20, 30, 50, 100, 300, 1000, 3000, 10000)
COLUMNS = ("t", "L_energy", "L_truncated", "L_all_k", "F", "drift", "c_min", "c_max")


def record_times(dt, T_end):
    ratio = 100 ** (1 / 59)
    late = T_EARLY * ratio ** np.arange(0, 1 + int(np.log(T_end / T_EARLY) / np.log(ratio) + 1e-9))
    late = np.append(late, T_end)
    times = set(range(1, int(T_EARLY) + 1)) | {float(np.rint(t / dt) * dt) for t in late} | set(S_TIMES)
    return sorted(float(t) for t in times if t <= T_end)


def coarsening_run(N, c0, seed, dt, T_end, dt_early=0.05, perturbation=0.0, field_times=()):
    """Returns (records, fields): lists of plain numbers, and {time: c as float32} for the times asked for.

    perturbation adds that much extra noise (another seed) to the initial state, to see how far a difference spreads.
    """
    grid = Grid(N)
    shells = Shells(grid)
    c = noise_field(N, c0, seed)
    if perturbation:
        c += perturbation * np.random.default_rng(seed + 1000).standard_normal((N, N))
        c += c0 - c.mean()
    ch = grid.forward(c)
    total0, mean0 = float(np.sum(c)), complex(ch[0, 0])
    early, late = Stepper(grid, dt_early), Stepper(grid, dt)
    rows, S_kept, fields = [], {}, {}
    t_done = 0.0
    for t in record_times(dt, T_end):
        stepper, h = (early, dt_early) if t <= T_EARLY else (late, dt)
        ch = stepper.run(ch, round((t - t_done) / h))
        t_done = t
        c = grid.inverse(ch)
        F = energy(ch, grid, c)
        (L_F, L_trunc, L_all), S = lengths(ch, grid, shells, F)
        rows.append((t, L_F, L_trunc, L_all, F, float(np.sum(c)) - total0, float(c.min()), float(c.max())))
        if t in S_TIMES:
            S_kept[f"{t:g}"] = S.tolist()
        if t in field_times:
            fields[f"{t:g}"] = c.astype(np.float32)
    if not np.all(np.isfinite(ch)):
        raise FloatingPointError("the run overflowed")
    records = {name: [row[i] for row in rows] for i, name in enumerate(COLUMNS)}
    records.update(S=S_kept, mean_mode_change=abs(complex(ch[0, 0]) - mean0))
    return records, fields
