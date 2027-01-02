"""Week 14: what is read off the stored runs: mean grain area, dA/dt against the number of sides and with the part of the
corners, local rates (lecture notes §15.3, §15.4, §15.6)."""
from __future__ import annotations

import numpy as np

from allen_cahn import KAPPA, L_KIN
from single_grains import velocity_factor

RATE = np.pi / 3 * L_KIN * KAPPA                 # von Neumann–Mullins: dA/dt = RATE (n - 6)
OJK_SLOPE = 32 * L_KIN * KAPPA                   # L_F^2 = 64 D t with D = L kappa (d - 1)/d, see ojk_length


def ojk_length(t, dt=0.0):
    """L_F of a two-phase pattern in 2D after Ohta, Jasnow and Kawasaki, an approximate theory without free parameters.

    The interfaces are the zeros of a Gaussian field that diffuses with D = L kappa (d - 1)/d; its correlation is
    exp(-r^2/(8 D t)), so the zeros have the length 1/(4 sqrt(D t)) per area and L_F is twice the inverse. A finite
    time step slows the interfaces by velocity_factor(dt).
    """
    return np.sqrt(OJK_SLOPE * velocity_factor(dt) * np.asarray(t, float))


def rates_by_sides(runs, t_min=200.0, t_max=np.inf, table="sides_table", block=100.0):
    """Mean dA/dt of the followed grains against their number of sides, all runs together.

    Uses the rows of growth_runs.table_rows (A is the area in the middle of the interval) whose interval starts at
    t_min <= t < t_max. Returns arrays n, count, rate, standard error, mean A^(-1/2) and `independent`, the standard
    error if all entries were independent. They are not: a grain is followed over many intervals, and neighbours
    exchange area. So the standard error is taken from the scatter of the sums over blocks of `block` time units of each
    run (nan with one block).
    """
    rows = []
    for i, r in enumerate(runs):
        start, every = r["t"][r[table][:, 0].astype(int)], r["t"][1] - r["t"][0]
        use = (start >= t_min) & (start < t_max)
        q = r[table][use]
        in_block = 1e6 * i + (start[use] - t_min) // block
        rows.append(np.column_stack([q[:, 1], q[:, 2], q[:, 3] / every, q[:, 4] / every**2, q[:, 5], in_block]))
    rows = np.concatenate(rows)
    n = np.unique(rows[:, 0]).astype(int)
    count, total, squares, root = (np.array([rows[rows[:, 0] == m, c].sum() for m in n]) for c in (1, 2, 3, 4))
    rate, error = total / count, np.full(n.size, np.nan)
    for j, m in enumerate(n):
        own = rows[rows[:, 0] == m]
        number = np.unique(own[:, 5], return_inverse=True)[1]
        off = np.bincount(number, weights=own[:, 2] - rate[j] * own[:, 1])                # block sum - rate x entries
        if off.size > 1:
            error[j] = np.sqrt(np.sum(off**2) * off.size / (off.size - 1)) / count[j]
    variance = np.maximum(squares / count - rate**2, 0)
    return dict(n=n, count=count.astype(int), rate=rate, error=error, inverse_root=root / count,
                independent=np.sqrt(variance / count))


def rows_without(table, part):
    """The rows of growth_runs.table_rows for the grains of `table` that are not in `part`, a table of some of them."""
    rows = np.array(table, float)
    row = {(k, n): i for i, (k, n) in enumerate(rows[:, :2].tolist())}
    for k, n, *sums in np.asarray(part, float).tolist():
        rows[row[k, n], 2:] -= sums
    return rows[rows[:, 2] > 0]


def von_neumann_fit(table, min_count=20):
    """(slope, intercept) of dA/dt against n - 6 over all followed grains with an n that occurs at least min_count times."""
    use = table["count"] >= min_count
    slope, intercept = np.polyfit(table["n"][use] - 6, table["rate"][use], 1, w=np.sqrt(table["count"][use]))
    return float(slope), float(intercept)


def local_rates(t, A, parts=16, skip=0.8):
    """(A, dA/dt) from lines through windows of 1/8 of the records, once A has fallen to `skip` of its first value (by
    then the start, a circle put on a meeting point, has taken its shape)."""
    w = max(2, len(t) // parts)
    centre = np.arange(w, len(t) - w)
    rate = np.array([np.polyfit(t[i - w : i + w + 1], A[i - w : i + w + 1], 1)[0] for i in centre])
    keep = A[centre] < skip * A[0]
    return A[centre][keep], rate[keep]


def relative_rate(n_sides, rate, dt):
    """dA/dt divided by RATE (n - 6) and by the factor of the time step: 1 for sharp boundaries."""
    return rate / (RATE * (n_sides - 6) * velocity_factor(dt))


@np.errstate(invalid="ignore")                                                     # nan when there is no such grain
def corner_excess(runs, n, classes, j, dt, b=None, table="by_neighbour"):
    """Excess of dA/dt over the step law, relative to it, for all grains with a number of sides in `n` (not 6) and a
    class in `classes` together; from one of the first three tables of corner_motion.network_rows.

    `measured`; `corners`, calculated with the measured velocities of the corners, (2/sqrt 3) j S; `rest`, the
    difference. The standard errors come from the scatter between the blocks of the runs, as in rates_by_sides (nan with
    one block); a change with time adds to this scatter, so those of `measured` and `corners`, which fall, are rather too
    large. Grain by grain: `rms` of the excess in cells per unit of time, and `rms_rest` after subtracting the calculated
    part. With the coefficients b[n] of finite_width.junction_coefficient also `regular`, calculated from the areas alone.
    """
    rows = np.concatenate([np.column_stack([np.full(len(r[table]), i), r[table]]) for i, r in enumerate(runs)])
    rows = rows[np.isin(rows[:, 2], n) & np.isin(rows[:, 3], classes)]
    run, block, sides, _, count, rate, S, rate2, rate_S, S2, inverse_root = rows.T
    law, c = RATE * velocity_factor(dt) * (sides - 6), 2 / np.sqrt(3) * j
    norm, sign = np.abs(law) * count, np.sign(law)
    out = dict(count=int(count.sum()))
    number = np.unique(1e6 * run + block, return_inverse=True)[1]
    for name, total in (("measured", rate - law * count), ("corners", c * S), ("rest", rate - law * count - c * S)):
        out[name] = np.sum(sign * total) / norm.sum()
        off = np.bincount(number, weights=sign * total - out[name] * norm)
        blocks = off.size if off.size > 1 else np.nan
        out[name + "_error"] = np.sqrt(np.sum(off**2) * blocks / (blocks - 1)) / norm.sum()
    square = rate2 - 2 * law * rate + law**2 * count                                      # (dA/dt - law)^2
    product = c * (rate_S - law * S)
    out.update(rms=np.sqrt(square.sum() / count.sum()),
               rms_rest=np.sqrt((square - 2 * product + c**2 * S2).sum() / count.sum()))
    if b is not None:
        out["regular"] = np.sum(np.abs(law) * [b[int(m)] for m in sides] * inverse_root) / norm.sum()
    return out


@np.errstate(invalid="ignore")
def corner_shares(runs, n, classes, j, dt, b):
    """What the corners whose smaller other grain has a class in `classes` add to `corners` and `regular` of corner_excess:
    (their share of all corners of the grains with a number of sides in `n`, measured velocities, regular grains)."""
    _, sides, kind, count, part, inverse_root = np.concatenate([r["by_corner"] for r in runs]).T
    of_n, use = np.isin(sides, n), np.isin(sides, n) & np.isin(kind, classes)
    law = RATE * velocity_factor(dt) * (sides - 6)
    norm = np.sum((np.abs(law) * count / sides)[of_n])                                # a grain has as many corners as sides
    regular = np.abs(law) / sides * np.array([b.get(int(m), np.nan) for m in sides]) * inverse_root
    return (count[use].sum() / count[of_n].sum(), np.sum((np.sign(law) * 2 / np.sqrt(3) * j * part)[use]) / norm,
            regular[use].sum() / norm)


def identities(maps):
    """For each label map, the grain of the first map that each of its grains comes from (the one it overlaps most, map
    by map), so that a grain can keep its colour in a figure."""
    origin = [np.arange(int(maps[0].max()) + 1)]
    for before, after in zip(maps[:-1], maps[1:]):
        nb = int(after.max()) + 1
        code, overlap = np.unique(before.ravel().astype(np.int64) * nb + after.ravel(), return_counts=True)
        order, parent = np.argsort(overlap, kind="stable"), np.zeros(nb, int)
        parent[(code % nb)[order]] = (code // nb)[order]                    # the largest overlap is written last
        origin.append(origin[-1][parent])
    return origin
