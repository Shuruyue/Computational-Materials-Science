"""Week 14: how fast the corners of the grains move, and what that adds to dA/dt (Task 4, lecture notes §15.6).

finite_width.py gives the effect of the junctions for a regular grain that keeps its shape: its own size then sets the
velocity of its corners. In a polycrystal a corner belongs to three grains and moves as all three of them require. The
balance of forces at a junction holds for any velocity, and its sum over the corners of a grain is

    dA/dt = (pi/3) L kappa (n - 6) + (2/sqrt 3) j S,        S = sum over the corners of U . e,

with U the velocity of a corner and e the unit vector from it into the grain. The three e of a corner are 120 degrees
apart, as in the junction at rest, so what one grain gains by the motion of a corner the other two lose. The time step
divides the first term by 1 + 0.4 dt and leaves the second one as it is (to 0.5 % at dt = 0.25, see the test). Both
dA/dt and S are measured here from two successive states of a run, for every grain. Lengths are in grid points (dx = 1).
"""
from __future__ import annotations

import time

import numpy as np
from scipy import fft, ndimage

from allen_cahn import Grid, Stepper, energy, f_grains, grain_force
from grains import colour_two_rings, label_periodic, neighbour_sets, separate_colours, sides, voronoi
from growth_runs import DT_SMOOTH, SMOOTH_STEPS, small_grains_map, start

AROUND = np.arange(-2, 4)                                   # six grid points around the interval from 0 to 1
TO_POWERS = np.linalg.inv(np.vander(AROUND, increasing=True).astype(float))
AREA_CLASSES = (0, 25, 50, 75, 100, 150, 200, 300, 400, 600, 800)                          # lower ends, in cells


def interpolation(u):
    """Weights of the six points AROUND for the value at u, from the polynomial of degree 5 through them."""
    return u[:, None] ** np.arange(6) @ TO_POWERS


def gradient(eta):
    """The two derivatives of a stack of periodic fields, from their Fourier modes."""
    N, eh = eta.shape[1], fft.rfft2(eta, workers=4)
    k = 2j * np.pi * np.fft.fftfreq(N)
    k[N // 2] = 0                                                                 # the mode +-pi has no derivative here
    return [fft.irfft2(factor * eh, s=(N, N), workers=4) for factor in (k[:, None], k[None, : N // 2 + 1])]


def corners(labels):
    """(i, j, the three grains) of every square of grid points (i, i + 1) x (j, j + 1) that lies in three grains."""
    four = np.stack([np.roll(labels, (-a, -b), (0, 1)) for a in (0, 1) for b in (0, 1)], axis=-1).reshape(-1, 4)
    four.sort(axis=1)
    new = np.diff(four, axis=1) != 0
    at = np.flatnonzero(new.sum(axis=1) == 2)
    first = np.column_stack([np.ones(at.size, bool), new[at]])                              # one entry of each grain
    return at // labels.shape[1], at % labels.shape[1], four[at][first].reshape(-1, 3)


def three_directions(v):
    """Three unit vectors 120 degrees apart, turned to fit the directions of the three vectors of each corner best."""
    z = v[..., 0] + 1j * v[..., 1]
    z /= np.abs(z)
    order = np.sign((z[:, 1] * z[:, 0].conj()).imag)[:, None]                           # counterclockwise or clockwise
    turn = np.exp(2j * np.pi / 3 * order * np.arange(3))
    mean = np.sum(z / turn, axis=1, keepdims=True)
    z = turn * mean / np.abs(mean)
    return np.stack([z.real, z.imag], axis=-1)


def corner_velocities(before, after, dt, labels, colour):
    """(the three grains, U, e into each of them, found) of every corner, halfway between two states.

    A corner is the point where the three order parameters are equal, found between the grid points by Newton's method.
    They stay equal at the moving corner: d(eta_a - eta_b)/dt + U . grad(eta_a - eta_b) = 0 for both differences. e is
    the direction in which the order parameter of the grain grows against the mean of the three, see three_directions.
    """
    i, j, three = corners(labels)
    rows, cols = (i[:, None] + AROUND) % labels.shape[0], (j[:, None] + AROUND) % labels.shape[1]
    at = colour[three][:, :, None, None], rows[:, None, :, None], cols[:, None, None, :]
    middle = (before + after) / 2
    fields = np.stack([middle[at], (after[at] - before[at]) / dt, *(slope[at] for slope in gradient(middle))])
    fields -= fields.mean(axis=2, keepdims=True)                             # (4 fields, corner, grain, 6, 6), sum 0
    x = np.full((i.size, 2), 0.5)
    for _ in range(20):
        eta, rate, *slopes = np.einsum("fmkab,ma,mb->fmk", fields, interpolation(x[:, 0]), interpolation(x[:, 1]))
        slopes = np.stack(slopes, axis=-1)
        inverse = np.linalg.inv(slopes[:, :2])                               # two grains are enough, the third follows
        shift = np.einsum("mab,mb->ma", inverse, eta[:, :2])
        x = np.clip(x - shift, -1, 2)
    U = -np.einsum("mab,mb->ma", inverse, rate[:, :2])
    return three, U, three_directions(slopes), np.hypot(*shift.T) < 1e-8


def area_rates(before, after, dt, labels, colour, reach=6):
    """(area, dA/dt) of every grain from the smooth fractions eta_i^2/sum_j eta_j^2 of two states.

    Grains that share an order parameter: a point belongs to the nearest of them, if that is at most `reach` away.
    """
    wide = np.pad(labels, reach + 1, mode="wrap")
    inside = (slice(reach + 1, -reach - 1),) * 2
    area = np.zeros((2, colour.size))
    total = [np.sum(eta * eta, axis=0) for eta in (before, after)]
    for c in np.unique(colour):
        distance, (i, j) = ndimage.distance_transform_edt(colour[wide] != c, return_indices=True)
        near = distance[inside] <= reach
        grain = wide[i, j][inside][near]
        for a, eta, s in zip(area, (before, after), total):
            a += np.bincount(grain, weights=(eta[c] ** 2 / s)[near], minlength=colour.size)
    return area.mean(axis=0), (area[1] - area[0]) / dt


def measure(before, after, dt):
    """(values of every grain, values of every corner).

    Grains: sides n, area A, dA/dt, S, area of the smallest neighbour, and whether all this is usable, that is, whether
    every side ends in two corners that were found. Corners: the three grains and U . e for each of them.
    """
    largest = np.argmax(after, axis=0)
    labels = label_periodic(largest)
    colour = largest.ravel()[np.unique(labels, return_index=True)[1]]
    A, rate = area_rates(before, after, dt, labels, colour)
    three, U, e, found = corner_velocities(before, after, dt, labels, colour)
    part = np.einsum("mc,mkc->mk", U, e)
    S = np.bincount(three.ravel(), weights=part.ravel(), minlength=A.size)
    n = sides(labels)
    usable = np.bincount(three.ravel(), minlength=A.size) == n
    usable[three[~found]] = False
    smallest = np.array([min(A[list(near)], default=np.inf) for near in neighbour_sets(labels)])
    return dict(n=n, A=A, rate=rate, S=S, smallest=smallest, usable=usable), dict(grains=three, part=part)


# ------------------------------------------------------------------------------------------------ runs
def rows_by_size(block, n, size, A, rate, S):
    """[block, n, class of size, count, sums of dA/dt, S, (dA/dt)^2, S dA/dt, S^2 and A^(-1/2)], see AREA_CLASSES."""
    size_class = np.searchsorted(AREA_CLASSES, size, side="right") - 1
    terms = np.stack([rate, S, rate**2, rate * S, S**2, A**-0.5])
    rows = []
    for key in np.unique(np.stack([block, n, size_class], axis=1), axis=0):
        use = (block == key[0]) & (n == key[1]) & (size_class == key[2])
        rows.append([*key.tolist(), int(use.sum()), *(float(f"{v:.8g}") for v in terms[:, use].sum(axis=1))])
    return rows


def network_run(N, n, p, seed, dt, T_end, reassign_every, t_min=200.0, every=10.0, per_block=10):
    """growth_runs.polycrystal_run without mergers once more, step for step, with `measure` in the last step before
    every change of order parameters from t_min on.

    Records t, number of grains and energy, to compare the two runs, and rows_by_size by the area of the smallest
    neighbour and by the own area, in blocks of per_block records. The arrays hold the values of every grain and of
    every corner; `grains` of a corner are rows of the table of grains.
    """
    grid = Grid(N)
    cells = voronoi(N, n, seed)
    colour, _ = colour_two_rings(neighbour_sets(cells), p, seed + 1000)
    eh, step, rng = start(grid, colour[cells], p), Stepper(grid, dt, grain_force), np.random.default_rng(seed + 2000)
    steps, parts = round(reassign_every / dt), round(every / reassign_every)
    t, records, measured, corner_table, began = SMOOTH_STEPS * DT_SMOOTH, [], [], [], time.perf_counter()
    while True:
        eta = grid.inverse(eh)
        records.append((t, int(label_periodic(np.argmax(eta, axis=0)).max()) + 1, energy(eh, grid, f_grains, eta)))
        if t + every > T_end + 1e-9:
            break
        for _ in range(parts):
            eta = grid.inverse(eh)
            eh = grid.forward(eta) if separate_colours(eta, rng)[0] else eh
            if t < t_min:
                eh = step.run(eh, steps)
                continue
            eh = step.run(eh, steps - 1)
            before = grid.inverse(eh)
            eh = step(eh)
            q, at_corners = measure(before, grid.inverse(eh), dt)
            corner_table.append(at_corners | dict(grains=at_corners["grains"] + sum(m["n"].size for m in measured)))
            measured.append(q | dict(record=np.full(q["n"].size, len(records) - 1)))
        t += every
        if len(records) % 5 == 0:
            left = (time.perf_counter() - began) * (T_end - t) / t
            print(f"  seed {seed}: t = {t:.0f} of {T_end}, about {left / 60:.0f} min left", flush=True)
    arrays = {k: np.concatenate([q[k] for q in table]) for table in (measured, corner_table) for k in table[0]}
    use = arrays["usable"]
    record, n_sides, A, rate, S, smallest = (arrays[k][use] for k in ("record", "n", "A", "rate", "S", "smallest"))
    block = (record - record.min()) // per_block
    out = {name: [r[i] for r in records] for i, name in enumerate(("t", "number", "F"))}
    out.update(by_neighbour=rows_by_size(block, n_sides, smallest, A, rate, S),
               by_own_size=rows_by_size(block, n_sides, A, A, rate, S),
               entries=int(use.size), not_usable=int(np.count_nonzero(~use)))
    kinds = dict(n=np.int8, record=np.int16, usable=bool, grains=np.int32)
    return out, {k: v.astype(kinds.get(k, np.float32)) for k, v in arrays.items()}


def symmetric_run(n_sides, N, R0, dt, every=1.0):
    """growth_runs.small_grains_run until the small grains are gone, with `measure`: means over these equal grains."""
    grid = Grid(N)
    colours, number = small_grains_map(grid, n_sides, R0)
    eh, step = start(grid, colours, 5), Stepper(grid, dt, grain_force)
    rows, t = [], SMOOTH_STEPS * DT_SMOOTH
    while True:
        eh = step.run(eh, round(every / dt) - 1)
        before = grid.inverse(eh)
        eh = step(eh)
        t += every
        q, _ = measure(before, grid.inverse(eh), dt)
        small = np.argsort(q["A"])[:number]
        if q["n"].size != number + 4 or not q["usable"][small].all():
            return {k: [r[i] for r in rows] for i, k in enumerate(("t", "area", "rate", "S"))}, {}
        rows.append((t - dt / 2, *(float(q[k][small].mean()) for k in ("A", "rate", "S"))))
