"""Week 14: the long runs, two-phase coarsening (Task 3), polycrystals with and without mergers of grains of one colour
(Task 4) and small grains with 3 or 4 sides (lecture notes §15.4–15.6).

small_grains_run is a von Neumann–Mullins test without random numbers. Large grains fill the periodic box, as a 2 x 2
checkerboard (four grains meet at each of 4 points) or as a 2 x 2 brick wall (three meet at each of 8 points), and a
small grain sits on every meeting point. The small grains then have four or three sides, are equal by symmetry, and
should lose the area (pi/3) L kappa (6 - n) per unit time, whatever their size.
"""
from __future__ import annotations

import numpy as np

from allen_cahn import Grid, Stepper, energy, f_grains, grain_force
from grains import (areas, colour_greedy, colour_two_rings, follow, label_periodic, neighbour_sets, separate_colours,
                    sides, voronoi)
from spectral_ch import SIGMA, noise_field                  # week 13 (allen_cahn has put its folder on the path)

SNAPSHOTS = (10, 30, 100, 300, 1000)
DT_SMOOTH, SMOOTH_STEPS = 0.05, 40                          # sharp start -> diffuse boundaries, up to t = 2
LARGE = 250                                                 # cells: such a grain keeps 80 % of them over 10 time units


def two_phase_run(N, seed, dt, T_end, keep_fields=False):
    """Task 3: the double well from noise. Records at t = 1 ... 20, at 50 times even in ln t over 20-1000 and at the
    snapshot times."""
    grid = Grid(N)
    step = Stepper(grid, dt)
    eh = grid.forward(noise_field(N, 0.0, seed))
    late = np.rint(np.geomspace(20, 1000, 50) / dt) * dt
    times = sorted({float(t) for t in range(1, 21)} | {round(float(t), 6) for t in late} | {float(t) for t in SNAPSHOTS})
    rows, fields, done = [], {}, 0
    for t in (t for t in times if t <= T_end):
        n = round(t / dt)
        eh = step.run(eh, n - done)
        done = n
        phi = grid.inverse(eh)
        F = energy(eh, grid, field=phi)
        rows.append((t, 2 * SIGMA * grid.area / F, F, float(phi.mean()), float(np.abs(phi).max())))
        if keep_fields and t in SNAPSHOTS:
            fields[f"{t:g}"] = phi.astype(np.float32)
    names = ("t", "L_energy", "F", "mean_phi", "max_abs")
    return {k: [row[i] for row in rows] for i, k in enumerate(names)}, fields


def start(grid, colours, p):
    """eta_i = 1 where the colour is i, 0 elsewhere, after the smoothing steps."""
    eh = grid.forward((colours == np.arange(p)[:, None, None]).astype(float))
    return Stepper(grid, DT_SMOOTH, grain_force).run(eh, SMOOTH_STEPS)


def table_rows(k, n_sides, dA, A):
    """[k, n, count, sum dA, sum dA^2, sum (A + dA/2)^(-1/2)] for every number of sides n; A, dA are whole grid cells."""
    rows = []
    for n in np.unique(n_sides):
        use = n_sides == n
        rows.append([k, int(n), int(np.count_nonzero(use)), int(dA[use].sum()), int((dA[use] ** 2).sum()),
                     float(((A[use] + dA[use] / 2) ** -0.5).sum())])
    return rows


def polycrystal_run(N, n, p, seed, dt, T_end, colouring="two rings", reassign_every=0.0, keep_labels=False, every=10.0):
    """Task 4: n Voronoi grains on N x N, p order parameters; a record every `every` time units from t = 2.

    colouring: "two rings" (the assignment), "greedy" (the control run) or "one each" (p = n: no two grains share an
    order parameter). With reassign_every > 0 the grains get other order parameters during the run, after every so many
    time units, wherever two of the same colour come near each other.
    `sides_table` has the rows of table_rows for the grains followed over each interval k -> k + 1, `sides_table_large`
    the same for the grains with more than LARGE cells, to which the 80 % rule of `follow` never applies.
    """
    grid = Grid(N)
    cells = voronoi(N, n, seed)
    neighbours = neighbour_sets(cells)
    fallback = 0
    if colouring == "two rings":
        colour, fallback = colour_two_rings(neighbours, p, seed + 1000)
    elif colouring == "greedy":
        colour = colour_greedy(neighbours)
        p = int(colour.max()) + 1                                          # the other order parameters would stay 0
    elif colouring == "one each":
        colour, p = np.arange(n), n
    else:
        raise ValueError(colouring)
    eh = start(grid, colour[cells], p)
    step, rng = Stepper(grid, dt, grain_force), np.random.default_rng(seed + 2000)
    per, parts = round(every / dt), round(every / reassign_every) if reassign_every else 1
    rows, table, table_large, merged, moved, stuck, maps = [], [], [], [], [], [], []
    t, before = SMOOTH_STEPS * DT_SMOOTH, None
    while True:
        eta = grid.inverse(eh)
        labels = label_periodic(np.argmax(eta, axis=0))
        n_all = sides(labels)
        rows.append((t, n_all.size, energy(eh, grid, f_grains, eta), float(eta.max()),
                     float(np.sum(eta) / grid.points), float(n_all.mean()), float(n_all.std())))
        if before is not None:
            n_sides, dA, A, joined = follow(before, labels)
            large = A > LARGE
            merged.append(joined)
            table += table_rows(len(rows) - 2, n_sides, dA, A)
            table_large += table_rows(len(rows) - 2, n_sides[large], dA[large], A[large])
        if keep_labels:
            maps.append(labels.astype(np.int16))
        before = labels
        if t + every > T_end + 1e-9:
            break
        for _ in range(parts):
            if reassign_every:
                eta = grid.inverse(eh)
                changed, no_colour = separate_colours(eta, rng)
                moved.append(changed)
                stuck.append(no_colour)
                eh = grid.forward(eta) if changed else eh
            eh = step.run(eh, per // parts)
        t += per * dt
    names = ("t", "number", "F", "eta_max", "mean_sum_eta", "mean_sides", "sd_sides")
    records = {k: [row[i] for row in rows] for i, k in enumerate(names)}
    records.update(sides_table=table, sides_table_large=table_large, merged=merged, moved=moved, stuck=stuck,
                   colours=int(np.unique(colour).size), fallback=fallback)
    return records, {"labels": np.stack(maps)} if keep_labels else {}


def small_grains_map(grid, n_sides, R0):
    """Colours of the start: large grains 0-3, small grains of radius R0 with colour 4; and how many small ones."""
    x, L = grid.x(centred=True), grid.L
    X, Y = np.meshgrid(x, x, indexing="ij")
    row = (Y > L / 2).astype(int)
    if n_sides == 4:
        colours, spacing = 2 * row + (X > L / 2), L / 2
    elif n_sides == 3:
        colours, spacing = 2 * row + ((X + row * L / 4) % L > L / 2), L / 4
    else:
        raise ValueError(n_sides)

    def distance(v, period):                                              # to the nearest multiple of period
        return np.abs((v + period / 2) % period - period / 2)

    colours[np.hypot(distance(X, spacing), distance(Y, L / 2)) < R0] = 4
    return colours, 8 if n_sides == 3 else 4


def small_grains_run(n_sides, N, dx, R0, dt, every=10.0, stop=0.2):
    """Area of one small grain against time, until it is `stop` of the first record: `area` from the smooth fraction
    eta_5^2/sum_j eta_j^2, `counted` from the grid points where eta_5 is the largest."""
    grid = Grid(N, dx)
    colours, number = small_grains_map(grid, n_sides, R0)
    eh = start(grid, colours, 5)
    step, per = Stepper(grid, dt, grain_force), round(every / dt)
    t, rows = SMOOTH_STEPS * DT_SMOOTH, []
    while not rows or rows[-1][1] > stop * rows[0][1]:
        if rows:
            eh = step.run(eh, per)
            t += per * dt
        eta = grid.inverse(eh)
        e2 = eta * eta
        rows.append((t, float(np.sum(e2[4] / np.sum(e2, axis=0))) * grid.cell / number,
                     float(np.count_nonzero(np.argmax(eta, axis=0) == 4)) * grid.cell / number))
    return {k: [row[i] for row in rows] for i, k in enumerate(("t", "area", "counted"))}, {}
