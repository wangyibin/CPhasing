"""Conservative review of a first-round partition using separate evidence layers."""
from collections import defaultdict
from itertools import combinations
from math import isqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import ArpackNoConvergence, eigsh
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
from threadpoolctl import threadpool_limits


def pair_buckets(i, j):
    """Give a contig pair the same fold in both directions and both layers."""
    x = (np.minimum(i, j).astype(np.uint64) << np.uint64(32)) + np.maximum(i, j).astype(np.uint64) + np.uint64(17)
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    return ((x ^ (x >> np.uint64(31))) % 5).astype(np.int8)


def folds(graph):
    edges = graph.tocoo()
    bucket = pair_buckets(edges.row, edges.col)
    result = []
    for index in range(5):
        take = bucket == index
        result.append(sparse.csr_matrix((edges.data[take], (edges.row[take], edges.col[take])), shape=graph.shape))
    return result


def concordant(contact, allele):
    """Compare observed allelic contact to 99 permutations within degree strata."""
    edges = sparse.triu(allele, k=1).tocoo()
    if edges.nnz == 0 or contact.nnz == 0:
        return False
    contact = contact.log1p()

    def bins(values):
        return np.searchsorted(np.unique(np.quantile(values, [.25, .5, .75])), values)

    strata = 4 * bins(np.asarray(contact.sum(axis=1)).ravel()) + bins(allele.getnnz(axis=1))
    blocks = [np.flatnonzero(strata == v) for v in np.unique(strata)]

    def score(permutation):
        i, j = permutation[edges.row], permutation[edges.col]
        keep = pair_buckets(i, j) < 3
        if not keep.any():
            return np.nan
        return np.average(np.asarray(contact[i[keep], j[keep]]).ravel(), weights=edges.data[keep])

    perm = np.arange(contact.shape[0])
    observed = score(perm)
    rng = np.random.default_rng(17)
    for _ in range(99):
        for block in blocks:
            perm[block] = rng.permutation(block)
        if not score(perm) < observed:
            return False
    return True


def normalize(graph):
    degree = np.asarray(graph.sum(axis=1)).ravel()
    if not degree.any():
        return graph
    scale = sparse.diags(1 / np.sqrt(degree + np.median(degree[degree > 0])))
    return scale @ graph @ scale


def modularity(graph, labels):
    edges = graph.tocoo()
    total = edges.data.sum()
    if total <= 0:
        return np.nan
    shares = np.bincount(labels[edges.row], weights=edges.data) / total
    return edges.data[labels[edges.row] == labels[edges.col]].sum() / total - shares @ shares


def candidates(layers, base, target):
    graph = normalize(layers[0].log1p()) + normalize(layers[1])
    active = np.flatnonzero(graph.getnnz(axis=1))
    count = len(np.unique(base))
    # Include the baseline neighbourhood as well as a spectral gap candidate.
    limit = target or max(count + 1, min(30, isqrt(len(active))))
    dim = min(limit + int(not target), len(active) - 1)
    if dim < 2:
        return {}
    graph = graph[active][:, active]
    values, vectors = eigsh(graph, k=dim, which="LA", tol=1e-7,
                            v0=np.random.default_rng(193).normal(size=len(active)))
    order = np.argsort(-values)
    vectors = vectors[:, order]
    counts = {target} if target else {count - 1, count, count + 1, 1 + int(np.argmax(-np.diff(values[order])))}
    output = {}
    for k in sorted(counts):
        if not 2 <= k <= dim:
            continue
        embedding = vectors[:, :k]
        norms = np.linalg.norm(embedding, axis=1, keepdims=True)
        labels = KMeans(n_clusters=k, n_init=10, random_state=193).fit_predict(embedding / np.maximum(norms, 1e-12))
        if len(np.unique(labels)) != k:
            continue
        # Keep unsupported members with their baseline peers. Abstain if those
        # peers have no majority destination in this fold.
        assignment = np.full(len(base), -1)
        assignment[active] = labels
        missing = assignment < 0
        for old in np.unique(base[missing]):
            votes = np.bincount(labels[base[active] == old], minlength=k)
            if 2 * votes.max() > votes.sum():
                assignment[missing & (base == old)] = votes.argmax()
        if np.all(assignment >= 0):
            output[k] = assignment
    return output


def affinity(graph, labels, k):
    membership = sparse.csr_matrix((np.ones(len(labels)), (np.arange(len(labels)), labels)), shape=(len(labels), k))
    block = (membership.T @ graph @ membership).toarray()
    if block.sum():
        block /= block.sum()
    share = block.sum(axis=1)
    return 2 * (block - np.outer(share, share))


def split_merge(train, valid, base):
    """Validate the proposed split and the disjoint merge separately."""
    k = len(np.unique(base))
    affinities = [affinity(g, base, k) for g in train]
    joins = [(min(m[i, j] for m in affinities), i, j) for i, j in combinations(range(k), 2)]
    joins = sorted((item for item in joins if item[0] > 0), reverse=True)
    best = 0.
    action = None
    for old in range(k):
        join = next((item for item in joins if old not in item[1:]), None)
        nodes = np.flatnonzero(base == old)
        if join is None or len(nodes) < 4:
            continue
        subgraphs = [g[nodes][:, nodes] for g in train]
        active = np.flatnonzero((subgraphs[0] + subgraphs[1]).getnnz(axis=1))
        if len(active) < 4 or any(g.nnz == 0 for g in subgraphs):
            continue
        subgraphs = [g[active][:, active] for g in subgraphs]
        side = candidates(subgraphs, np.zeros(len(active), dtype=int), 2).get(2)
        if side is None or np.bincount(side).min() < 2:
            continue
        tmp = base.copy()
        tmp[nodes[active[side == np.bincount(side).argmin()]]] = k
        score = min(join[0], *(-affinity(g, tmp, k+1)[old, k] for g in train))
        if score > best:
            best = score
            action = (tmp, old, *join[1:])
    if action is not None:
        tmp, old, i, j = action
        if all(-affinity(g, tmp, k+1)[old, k] > 1e-10 and affinity(g, base, k)[i, j] > 1e-10 for g in valid):
            tmp[tmp == j] = i
            tmp[tmp == k] = j
            return tmp
    return None


def select_partition(contact, allele, base, target):
    parts = [folds(g) for g in (contact, allele)]
    train = [sum(layer[:3]) for layer in parts]
    if not concordant(*train):
        return base, "insufficient agreement between the two layers"
    pool = defaultdict(list)
    scores = defaultdict(list)
    for fold in range(3):
        training = [sum(g for i, g in enumerate(layer[:4]) if i != fold) for layer in parts]
        validation = [layer[fold] for layer in parts]
        for k, labels in candidates(training, base, target).items():
            pool[k].append(labels)
            scores[k].extend(modularity(g, labels) - modularity(g, base) for g in validation)

    supported = {}
    for k, proposals in pool.items():
        gains = np.asarray(scores[k])
        if len(proposals) != 3 or not np.isfinite(gains).all() or gains.min() <= 1e-10:
            continue
        agreement = np.array([[adjusted_rand_score(a, b) for b in proposals] for a in proposals])
        if agreement.min() >= .95:
            supported[k] = proposals[agreement.sum(axis=1).argmax()]
    chosen = None
    if supported:
        # Changing K requires a consistent preference across both layers and
        # all folds, not just a small increase in one aggregate score.
        winners = [k for k in supported if all(
            np.all(np.asarray(scores[k]) > np.asarray(scores[other]) + 1e-10)
            for other in supported if other != k)]
        if not winners:
            return base, f"ambiguous supported group counts {sorted(supported)}"
        chosen = supported[winners[0]]
    method = "global"
    if chosen is None and (not target or len(np.unique(base)) == target):
        chosen = split_merge(train, [layer[3] for layer in parts], base)
        method = "split-merge"
    if chosen is None:
        return base, "no stable validated candidate"
    gains = [modularity(layer[4], chosen) - modularity(layer[4], base) for layer in parts]
    if not all(gain > 1e-10 for gain in gains):
        return base, "final held-out pairs do not support the candidate"
    return chosen, f"{method}, K={len(np.unique(chosen))}, held-out gains {gains[0]:.4g}, {gains[1]:.4g}"


def sample_contact(graph, budget, rng):
    """Sample upper-triangle CSR entries without materializing a large COO copy."""
    graph = graph.tocsr(copy=False)
    positions = np.sort(rng.choice(graph.nnz, size=budget, replace=False))
    rows = np.searchsorted(graph.indptr, positions, side="right") - 1
    cols = graph.indices[positions]
    keep = rows < cols
    upper = sparse.csr_matrix((graph.data[positions[keep]], (rows[keep], cols[keep])), shape=graph.shape)
    return upper + upper.T


def review_partition(contact, table, groups, vertices, lengths, target, min_length, split):
    """Project assigned bins onto intact contigs and lift accepted labels back to bins."""
    nodes = [v for group in groups for v in group]
    if len(nodes) < 4 or target == 1:
        return groups, "insufficient nodes or single requested group"
    if max(len(groups), target or 0) > 256:
        return groups, "review exceeds group workspace budget"
    labels = np.repeat(np.arange(len(groups)), [len(group) for group in groups])
    names = np.asarray(vertices)[nodes]
    if split:
        names = [name.rsplit("|", 1)[0] for name in names]
    _, unit = np.unique(names, return_inverse=True)
    n = unit.max() + 1
    base = np.empty(n, dtype=int)
    base[unit] = labels
    if not np.array_equal(base[unit], labels):
        return groups, "existing split contig assigned to multiple groups"
    # Relinking may empty an intermediate group; affinity matrices use dense IDs.
    _, base = np.unique(base, return_inverse=True)
    if n * max(32, len(groups)+2, target or 0) > 12_000_000:
        return groups, "review exceeds spectral workspace budget"
    # Bound the extra fold/validation allocations on dense production datasets.
    # Sampling uses only entry positions and never consults the baseline labels.
    sampled = []
    rng = np.random.default_rng(193)
    if contact.nnz > 8_000_000:
        contact = sample_contact(contact, 2_000_000, rng)
        sampled.append("contact")
    if len(table) > 8_000_000:
        table = table.iloc[np.sort(rng.choice(len(table), 2_000_000, replace=False))]
        sampled.append("allele")
    projection = sparse.csr_matrix((np.ones(len(nodes)), (nodes, unit)), shape=(contact.shape[0], n))
    c = (projection.T @ contact @ projection).tocsr()
    c.setdiag(0)
    c.eliminate_zeros()
    # Reciprocal allele-table rows encode the same overlap; count each pair once.
    index = np.full(contact.shape[0], -1, dtype=int)
    index[nodes] = unit
    left, right = index[table[1].to_numpy(dtype=int)], index[table[2].to_numpy(dtype=int)]
    product = table['mz1'].to_numpy(dtype=float) * table['mz2'].to_numpy(dtype=float)
    weight = table['mzShared'].to_numpy(dtype=float) / np.sqrt(np.maximum(product, 1))
    valid = (left >= 0) & (right >= 0) & (left != right) & (product > 0) & np.isfinite(weight) & (weight > 0)
    if not valid.any() or not c.nnz:
        return groups, "no informative inter-contig pairs"
    i, j = np.minimum(left[valid], right[valid]), np.maximum(left[valid], right[valid])
    order = np.lexsort((-weight[valid], j, i))
    i, j, w = i[order], j[order], weight[valid][order]
    unique = np.r_[True, (i[1:] != i[:-1]) | (j[1:] != j[:-1])]
    a = sparse.csr_matrix((w[unique], (i[unique], j[unique])), shape=(n, n))
    try:
        with threadpool_limits(limits=1):
            chosen, reason = select_partition(c, a + a.T, base, target)
    except (ArpackNoConvergence, np.linalg.LinAlgError) as exc:
        return groups, f"spectral solver did not converge ({type(exc).__name__})"
    if sampled:
        reason += f" (sampled {' and '.join(sampled)} evidence)"
    if chosen is base:
        return groups, reason
    output = [[] for _ in range(chosen.max()+1)]
    for node, label in zip(nodes, chosen[unit]):
        output[label].append(node)
    sizes = [sum(lengths[v] for v in group) for group in output]
    if min(sizes) < min_length:
        return groups, "candidate below minimum scaffold length"
    return [output[i] for i in sorted(range(len(output)), key=lambda i: -sizes[i])], reason
