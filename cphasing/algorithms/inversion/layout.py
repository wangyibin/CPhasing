"""Signed layouts and indivisible component blocks; no experiment inputs."""
import numpy as np

GAP = 100
SCALES = np.array([250000., 2000000., 10000000.])

def layout(order, signs, lengths):
    starts = np.zeros(len(order), dtype=float)
    starts[order] = np.r_[0, np.cumsum(lengths[order[:-1]] + GAP)]
    rank = np.empty(len(order), dtype=np.int32)
    rank[order] = np.arange(len(order))
    return starts, rank


def positions(order, signs, lengths, u, x):
    starts, _ = layout(order, signs, lengths)
    return starts[u] + np.where(signs[u] > 0, x, lengths[u] - x)


def penalty(distance):
    distance = np.asarray(distance)
    distance = distance.astype(np.result_type(distance.dtype, SCALES.dtype), copy=False)
    # Match the three-column mean's addition order without an N x 3 array.
    result = np.log1p(distance / SCALES[0])
    for scale in SCALES[1:]:
        result += np.log1p(distance / scale)
    return result / len(SCALES)


def reverse(order, signs, a, b):
    order, signs = order.copy(), signs.copy()
    ids = order[a:b + 1].copy()
    order[a:b + 1] = ids[::-1]
    signs[ids] *= -1
    return order, signs


def edge(a, sa, b, sb):
    return min((int(a), int(sa), int(b), int(sb)),
               (int(b), -int(sb), int(a), -int(sa)))


def adjacency(order, signs):
    return {edge(a, signs[a], b, signs[b]) for a, b in zip(order[:-1], order[1:])}


def atomize(components, seed, protected):
    """Contract only preserved gapless chains. Atom signs are relative to the seed."""
    order, signs = seed
    chunks = [[]]
    for rank, component in enumerate(order):
        if rank and edge(order[rank-1], signs[order[rank-1]], component, signs[component]) not in protected:
            chunks.append([])
        chunks[-1].append(int(component))
    lengths = np.array([c["length"] for c in components], dtype=np.int64)
    atom_of = np.zeros(len(components), dtype=np.int32)
    offsets = np.zeros(len(components), dtype=np.int64)
    atom_lengths = []
    for a, chunk in enumerate(chunks):
        cursor = 0
        for component in chunk:
            atom_of[component], offsets[component] = a, cursor
            cursor += lengths[component] + 100
        atom_lengths.append(cursor - 100)
    return {"chunks": chunks, "atom_of": atom_of, "offsets": offsets, "lengths": np.array(atom_lengths),
            "component_lengths": lengths, "component_signs": signs.copy()}


def remap(data, atoms):
    result = {k: v.copy() for k, v in data.items()}
    for node, point in (("u", "x"), ("v", "y")):
        c = data[node]
        result[point] = atoms["offsets"][c] + np.where(atoms["component_signs"][c] > 0,
            data[point], atoms["component_lengths"][c] - data[point])
        result[node] = atoms["atom_of"][c]
    return result


def expand(layout, atoms):
    order, signs = layout
    output = []
    component_signs = atoms["component_signs"].copy()
    for a in order:
        chunk = atoms["chunks"][a]
        output.extend(chunk if signs[a] > 0 else chunk[::-1])
        component_signs[chunk] *= signs[a]
    return np.array(output, dtype=np.int32), component_signs


