"""Conservative original-contig constraints for second-round partitioning."""

from collections import defaultdict
from itertools import product
import math


MIN_SIMILARITY = 0.95
MIN_SHARED_FRACTION = 0.30


def reliable_pairs(rows, min_similarity=MIN_SIMILARITY):
    """Read seven-column prune records, deduplicating reciprocal evidence.

    A short repeat match must not act as a hard chromosome constraint. Require
    a type-0 call, high similarity, and shared minimizers covering at least 30%
    of the smaller considered-minimizer denominator. Different slices of one
    source contig are never conflicting alleles. The strongest fragment match
    supplies each original pair's weight; reciprocal rows do not double it.
    """
    result = {}
    threshold = max(MIN_SIMILARITY, min_similarity)
    for a, b, mz1, mz2, shared, similarity, kind in rows:
        mz1, mz2, shared = float(mz1), float(mz2), float(shared)
        similarity = float(similarity)
        if not all(math.isfinite(x) for x in (mz1, mz2, shared, similarity)):
            continue
        # PruneTable stores similarity as float32; preserve the threshold's
        # boundary when comparing worker frames with the original text table.
        below_similarity = similarity < threshold and not math.isclose(
            similarity, threshold, rel_tol=1e-7)
        if (int(kind) != 0 or below_similarity or min(mz1, mz2) <= 0
                or shared / min(mz1, mz2) < MIN_SHARED_FRACTION):
            continue
        a, b = str(a).split('|')[0], str(b).split('|')[0]
        if a != b:
            key = tuple(sorted((a, b)))
            result[key] = max(result.get(key, 0), shared)
    return result


def pairs_from_frame(frame, names, min_similarity=MIN_SIMILARITY):
    if frame is None or frame.empty:
        return {}
    columns = ['contig1', 'contig2', 'mz1', 'mz2', 'mzShared', 'similarity', 'type']
    rows = frame[columns].itertuples(index=False, name=None)
    return reliable_pairs(((names[int(a)], names[int(b)], *values)
                           for a, b, *values in rows), min_similarity)


def pairs_from_file(path, min_similarity=MIN_SIMILARITY):
    with open(path) as stream:
        def rows():
            for number, line in enumerate(stream, 1):
                if not line.strip() or line.startswith('#'):
                    continue
                fields = line.split()
                if len(fields) != 7:
                    raise ValueError(f"Malformed prune table {path}:{number}: expected 7 columns")
                yield fields
        return reliable_pairs(rows(), min_similarity)


def original_owners(clusters, names, sizes):
    """Match merge_split's largest-assigned-length rule, including tie order."""
    support = defaultdict(lambda: defaultdict(int))
    for group, members in enumerate(clusters):
        for index in members:
            support[str(names[index]).split('|')[0]][group] += sizes[index]
    return {name: max(weights, key=weights.get) for name, weights in support.items()}


def internal_pairs(owners, pairs):
    return {pair: weight for pair, weight in pairs.items()
            if pair[0] in owners and pair[1] in owners
            and owners[pair[0]] == owners[pair[1]]}


def conflict_score(clusters, names, sizes, pairs):
    conflicts = internal_pairs(original_owners(clusters, names, sizes), pairs)
    return len(conflicts), sum(conflicts.values())


def expand_pairs(pairs, names):
    """Protect all slices, so a merge cannot bypass a source-level conflict."""
    indices = defaultdict(list)
    for index, name in enumerate(names):
        indices[str(name).split('|')[0]].append(index)
    return {(a, b) for left, right in pairs
            for a, b in product(indices[left], indices[right])}
