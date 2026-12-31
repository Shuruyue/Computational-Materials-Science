"""Week 14: polycrystals on a periodic grid: Voronoi grains, colours, labels, sides and tracking (lecture notes §15.5–15.6).

A colour is the index i of the order parameter that is largest at a point; a grain is a connected region of one colour
(neighbours up, down, left and right, across the periodic edges too). Two grains of the same colour that touch are one
grain: there is no boundary between them. Good colours at the start only delay this, because the neighbours change;
separate_colours prevents it during a run.
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree


def voronoi(N, n, seed):
    """Label map (0 ... n-1) of the periodic Voronoi cells of n uniform random points on an N x N grid."""
    points = np.random.default_rng(seed).random((n, 2)) * N
    x = np.arange(N, dtype=float)
    where = np.stack(np.meshgrid(x, x, indexing="ij"), axis=-1).reshape(-1, 2)
    owner = cKDTree(points, boxsize=N).query(where)[1].reshape(N, N)
    if np.unique(owner).size != n:
        raise ValueError("a Voronoi cell contains no grid point: use fewer grains or a finer grid")
    return owner


def contact_pairs(labels):
    """The pairs (a, b), a < b, of labels that share an edge of the grid, each pair once."""
    pairs = []
    for axis in (0, 1):
        a, b = labels.ravel(), np.roll(labels, -1, axis=axis).ravel()
        differ = a != b
        pairs.append(np.stack([np.minimum(a, b)[differ], np.maximum(a, b)[differ]]))
    pairs = np.concatenate(pairs, axis=1).astype(np.int64)
    n = int(labels.max()) + 1
    code = np.unique(pairs[0] * n + pairs[1])
    return code // n, code % n


def neighbour_sets(labels):
    out = [set() for _ in range(int(labels.max()) + 1)]
    for a, b in zip(*contact_pairs(labels)):
        out[a].add(int(b))
        out[b].add(int(a))
    return out


# ------------------------------------------------------------------------------------------------ colours
def colour_two_rings(neighbours, p, seed):
    """In random order, each grain takes a random colour that neither its neighbours nor their neighbours have; if there
    is none, one that its neighbours do not have. Returns (colours, number of grains of the second kind)."""
    rng = np.random.default_rng(seed)
    colour = np.full(len(neighbours), -1)
    fallback = 0
    for g in rng.permutation(len(neighbours)):
        ring1 = {colour[h] for h in neighbours[g]}
        ring2 = {colour[k] for h in neighbours[g] for k in neighbours[h] if k != g}
        free = [c for c in range(p) if c not in ring1 and c not in ring2]
        if not free:
            fallback += 1
            free = [c for c in range(p) if c not in ring1]
        if not free:
            raise ValueError(f"{p} colours are not enough for the neighbours of a grain")
        colour[g] = rng.choice(free)
    return colour, fallback


def colour_greedy(neighbours):
    """From the grain with the most neighbours down, the smallest colour that no neighbour has (the control run)."""
    colour = np.full(len(neighbours), -1)
    for g in sorted(range(len(neighbours)), key=lambda g: (-len(neighbours[g]), g)):
        used = {colour[h] for h in neighbours[g]}
        colour[g] = next(c for c in range(len(used) + 1) if c not in used)
    return colour


# ------------------------------------------------------------------------------------------------ grains of a colour map
def label_periodic(colours):
    """Connected regions of equal colour on the periodic grid, numbered 0, 1, ...

    ndimage.label finds the regions of each colour inside the box; a union–find then joins those that touch across the
    two pairs of opposite edges.
    """
    labels = np.empty(colours.shape, dtype=np.int64)
    count = 0
    for c in np.unique(colours):
        found, n = ndimage.label(colours == c)
        inside = found > 0
        labels[inside] = found[inside] - 1 + count
        count += n
    parent = np.arange(count)

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for first, last, cf, cl in ((labels[0], labels[-1], colours[0], colours[-1]),
                                (labels[:, 0], labels[:, -1], colours[:, 0], colours[:, -1])):
        for a, b in {(int(i), int(j)) for i, j in zip(first[cf == cl], last[cf == cl])}:
            ra, rb = root(a), root(b)
            parent[max(ra, rb)] = min(ra, rb)
    roots = np.array([root(a) for a in range(count)])
    return np.unique(roots, return_inverse=True)[1][labels]


def areas(labels):
    return np.bincount(labels.ravel())


def sides(labels):
    """Number of different grains that each grain touches."""
    a, b = contact_pairs(labels)
    n = int(labels.max()) + 1
    return np.bincount(a, minlength=n) + np.bincount(b, minlength=n)


def follow(before, after, min_area=50, min_overlap=0.8, min_merged=20):
    """Follow the grains from one label map to the next.

    Returns (sides, area change, area before) of every grain larger than min_area whose best partner has it as best
    partner too, covers more than min_overlap of it and has the same number of sides; and the number of merged grains:
    larger than min_merged, covered by more than min_overlap, but not the best partner of the grain that covers them.
    """
    na, nb = int(before.max()) + 1, int(after.max()) + 1
    code, overlap = np.unique(before.ravel().astype(np.int64) * nb + after.ravel(), return_counts=True)
    a, b = code // nb, code % nb
    best_b, best_a, most_a, most_b = np.zeros(na, int), np.zeros(nb, int), np.zeros(na, int), np.zeros(nb, int)
    order = np.argsort(overlap, kind="stable")                         # the largest overlap is written last
    best_b[a[order]], most_a[a[order]] = b[order], overlap[order]
    best_a[b[order]], most_b[b[order]] = a[order], overlap[order]
    area_a, area_b, n_a, n_b = areas(before), areas(after), sides(before), sides(after)
    grain = np.arange(na)
    covered = most_a > min_overlap * area_a
    mutual = best_a[best_b] == grain
    use = covered & mutual & (area_a > min_area) & (n_a == n_b[best_b])
    merged = covered & ~mutual & (area_a > min_merged)
    return n_a[use], (area_b[best_b] - area_a)[use], area_a[use], int(np.count_nonzero(merged))


# ------------------------------------------------------------------------------------------------ grains without mergers
def covering_range(occupied, margin):
    """The shortest run of periodic indices that holds every True of `occupied`, `margin` longer at both ends."""
    N, at = occupied.size, np.flatnonzero(occupied)
    gaps = np.diff(np.append(at, at[0] + N))
    widest = int(np.argmax(gaps))
    first, length = int(at[(widest + 1) % at.size]), N - int(gaps[widest]) + 1
    return (first - margin + np.arange(min(length + 2 * margin, N))) % N


def separate_colours(eta, rng, reach=12):
    """Give grains another order parameter before they can meet a grain of their own colour; changes eta in place.

    Two grains can only meet after they have been neighbours of the same grain. From the smallest grain up, every grain
    that has its own colour among the neighbours of its neighbours gets a random one that none of them has: the values of
    its order parameter, at the points at most `reach` away from it and nearer to it than to any other grain of the old
    colour, move to the new one. Returns the number of grains moved and the number for which no colour was free.
    """
    colours = np.argmax(eta, axis=0)
    labels = label_periodic(colours)
    near = neighbour_sets(labels)
    colour = colours.ravel()[np.unique(labels, return_index=True)[1]]
    moved = stuck = 0
    for g in np.argsort(areas(labels), kind="stable"):
        taken = {int(colour[k]) for h in near[g] for k in near[h] | {h} if k != g}
        if colour[g] not in taken:
            continue
        free = [c for c in range(len(eta)) if c not in taken]
        if not free:
            stuck += 1
            continue
        old, new = colour[g], rng.choice(free)
        rows, cols = (covering_range(np.any(labels == g, axis=other), 2 * reach) for other in (1, 0))
        inside = labels[np.ix_(rows, cols)]
        same = (colour[inside] == old) & (inside != g)
        distance = ndimage.distance_transform_edt(inside != g)
        piece = distance <= reach
        if same.any():
            piece &= distance < ndimage.distance_transform_edt(~same)
        i, j = np.nonzero(piece)
        eta[new, rows[i], cols[j]] += eta[old, rows[i], cols[j]]
        eta[old, rows[i], cols[j]] = 0
        colour[g] = new
        moved += 1
    return moved, stuck
