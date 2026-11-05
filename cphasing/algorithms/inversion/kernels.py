"""Optional Numba acceleration with vectorized NumPy equivalents.

Sequential reductions preserve the prototype's addition order. NumPy is the
default in installations without Numba; there is no Python loop over cells.
"""
import numpy as np


def _sum(values):
    return float(np.cumsum(values)[-1]) if len(values) else 0.0


def cell_contributions(p, ca, cb, counts, exposure, f, logf, step):
    ix = np.minimum((np.abs(p[ca] - p[cb]) / step).astype(np.int64), len(f) - 1)
    return counts * logf[ix] - exposure * f[ix]


def score_positions(positions, cell_a, cell_b, counts, exposure, f, logf, step):
    return _sum(cell_contributions(positions, cell_a, cell_b, counts, exposure, f, logf, step))


def inversion_score(old_values, newp, ca, cb, owners, counts, exposure, f,
                    logf, step, order, a, b, offsets, incident,
                    cell_owners=None, scratch=None):
    inside = np.zeros(len(order), dtype=bool)
    inside[order[a:b + 1]] = True
    selected = (order[a:b + 1] if b - a + 1 <= len(order) // 2
                else np.concatenate((order[:a], order[b + 1:])))
    if not len(selected):
        return _sum(old_values), 0
    cells = np.concatenate([incident[offsets[n]:offsets[n + 1]] for n in selected])
    if cell_owners is None:
        keep = inside[owners[ca[cells]]] != inside[owners[cb[cells]]]
    else:
        owner_a, owner_b = cell_owners
        keep = inside[owner_a[cells]] != inside[owner_b[cells]]
    cells = cells[keep]
    if scratch is None:
        values = old_values.copy()
    else:
        values = scratch
        np.copyto(values, old_values)
    values[cells] = cell_contributions(newp, ca[cells], cb[cells], counts[cells],
                                       exposure[cells], f, logf, step)
    # The worker owns this buffer. Preserve the sequential reference addition
    # order, including unchanged cells; a delta sum would alter rounding/ties.
    np.cumsum(values, out=values)
    return (float(values[-1]) if len(values) else 0.0), len(cells)


def endpoint_graph(n, owners, centers, lengths, cell_a, cell_b, counts,
                   exposure, windows, f, logf, step, background):
    graph = np.zeros((2 * n, 2 * n))
    a, b = owners[cell_a], owners[cell_b]
    for sa in range(2):
        dx = centers[cell_a] if sa == 0 else lengths[a] - centers[cell_a]
        for sb in range(2):
            dy = centers[cell_b] if sb == 0 else lengths[b] - centers[cell_b]
            keep = (dx <= windows[2 * a + sa]) & (dy <= windows[2 * b + sb])
            ix = np.minimum(((dx[keep] + dy[keep] + 100) / step).astype(np.int64), len(f) - 1)
            value = (counts[keep] * (logf[ix] - np.log(background))
                     - exposure[keep] * (f[ix] - background))
            x, y = 2 * a[keep] + sa, 2 * b[keep] + sb
            np.add.at(graph, (x, y), value)
            np.add.at(graph, (y, x), value)
    return graph


def conditional_score(positions, ca, cb, counts, exposure, pair_ids,
                      pair_counts, f, logf, step):
    ix = np.minimum((np.abs(positions[ca] - positions[cb]) / step).astype(np.int64), len(f) - 1)
    z = np.zeros(len(pair_counts))
    np.add.at(z, pair_ids, exposure * f[ix])
    total = _sum(counts * logf[ix])
    # Preserve the scalar subtraction order, including its initial value.
    keep = pair_counts > 0
    return _sum(np.r_[total, -pair_counts[keep] * np.log(np.maximum(z[keep], 1e-300))])


def conditional_graph(n, owners, centers, lengths, ca, cb, counts, exposure, f, logf, step):
    observed, expected, mass, flat = [np.zeros((2 * n, 2 * n)) for _ in range(4)]
    a, b = owners[ca], owners[cb]
    for sa in range(2):
        dx = centers[ca] if sa == 0 else lengths[a] - centers[ca]
        for sb in range(2):
            dy = centers[cb] if sb == 0 else lengths[b] - centers[cb]
            ix = np.minimum(((dx + dy + 100) / step).astype(np.int64), len(f) - 1)
            index = (2 * a + sa, 2 * b + sb)
            for target, values in ((observed, counts * logf[ix]),
                                   (expected, exposure * f[ix]),
                                   (mass, counts), (flat, exposure)):
                np.add.at(target, index, values)
    graph = np.zeros_like(observed)
    x, y = np.nonzero(np.triu(mass > 0, 1))
    value = observed[x, y] - mass[x, y] * np.log(np.maximum(expected[x, y] / flat[x, y], 1e-300))
    graph[x, y] = value
    graph[y, x] = value
    return graph


try:
    from numba import njit
    BACKEND = "numba"
except ImportError:
    BACKEND = "numpy"

    def njit(function):
        return globals()[function.__name__]
