"""Joint collapsed-copy grouping before scaffolding.

Scores and default thresholds reproduce the POJ joint-rescue experiment.
Original placements and each source's copy inventory are fixed. Contact splits
are both used for selection; these provisional groups are not a phase posterior.
"""

from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, replace
from itertools import combinations
import csv
import json
import logging
import math
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

logger = logging.getLogger(__name__)


def family(group):
    stem, separator, number = group.rpartition("g")
    if not separator or not stem or not number.isdigit():
        raise ValueError(
            f"Joint rescue needs phased group names such as Chr01g1; got {group!r}. "
            "Use phased clusters or disable joint grouping with --no-joint-rescue."
        )
    return stem


@dataclass(frozen=True)
class Parameters:
    neighbors: int = 5
    relative_edge: float = 0.1
    min_fit_contact: float = 3.0
    min_block_bp: int = 2_000_000
    min_group_bp: int = 10_000_000
    min_contigs: int = 3
    min_internal_contact: float = 5.0
    max_cross_density: float = 0.1
    max_bridge_ratio: float = 0.5
    min_merge_ratio: float = 0.2
    connectivity: str = "strict"


@dataclass
class Block:
    key: str
    donor: str
    nodes: tuple
    bp: int
    metrics: dict
    status: str


def constrained_components(nodes, edges, conflicts):
    """Greedy maximum-affinity forest with component-wide cannot-link checks."""
    nodes = sorted(nodes)
    bundles = {n: {n} for n in nodes}
    owner = {n: n for n in nodes}
    accepted = []
    for score, a, b in sorted(edges, key=lambda e: (-e[0], e[1], e[2])):
        left, right = owner[a], owner[b]
        if left == right:
            continue
        x, y = bundles[left], bundles[right]
        if any(conflicts.get(n, set()) & y for n in x):
            continue
        keep, drop = sorted((left, right))
        bundles[keep] |= bundles.pop(drop)
        for n in bundles[keep]:
            owner[n] = keep
        accepted.append((score, a, b))
    return [tuple(sorted(ns)) for _, ns in sorted(bundles.items())], accepted


def reciprocal_edges(nodes, contact, weight, params):
    """Unique-source edges, independent of input order; exclude self contacts."""
    n = len(nodes)
    eligible = np.asarray(weight, float).copy()
    eligible[np.asarray(contact) < params.min_fit_contact] = 0.0
    np.fill_diagonal(eligible, 0.0)
    neighbor_sets = []
    for i in range(n):
        order = sorted(range(n), key=lambda j: (-eligible[i, j], nodes[j]))
        best = max(eligible[i], default=0.0)
        neighbor_sets.append({j for j in order[:params.neighbors]
                              if eligible[i, j] > 0 and eligible[i, j] >= params.relative_edge * best})
    return [(float(eligible[i, j]), nodes[i], nodes[j]) for i in range(n)
            for j in sorted(neighbor_sets[i]) if i < j and i in neighbor_sets[j]]


class ContactEvidence:
    def __init__(self, names, sizes, matrices, exposure, conflicts):
        self.names = list(names)
        if len(set(self.names)) != len(self.names) or not self.names:
            raise ValueError("Joint-rescue evidence needs distinct, nonempty source names")
        if any(n not in sizes or sizes[n] <= 0 for n in self.names):
            raise ValueError("Joint-rescue evidence has missing or nonpositive contig lengths")
        self.index = {n: i for i, n in enumerate(names)}
        self.sizes = sizes
        self.matrices = matrices
        length = np.array([sizes[n] for n in names], float)
        self.exposure = {}
        for split in ("fit", "heldout"):
            values = np.asarray(exposure[split], float)
            matrix = matrices[split]
            if (matrix.shape != (len(names), len(names))
                    or values.shape != (len(names),)
                    or not np.all(np.isfinite(values)) or np.any(values < 0)
                    or not np.all(np.isfinite(matrix.data)) or np.any(matrix.data < 0)):
                raise ValueError(f"Invalid joint-rescue {split} contacts or exposure")
            self.exposure[split] = values + 0.1 * values.sum() / length.sum() * length
        self.conflicts = conflicts

    def ids(self, nodes):
        return np.array([self.index[n] for n in nodes], dtype=int)

    def contact(self, left, right, split):
        return self.matrices[split][self.ids(left)][:, self.ids(right)].toarray()

    def normalized(self, left, right, split):
        counts = self.contact(left, right, split)
        expo = self.exposure[split]
        denominator = np.sqrt(expo[self.ids(left), None] * expo[None, self.ids(right)])
        return np.divide(counts, denominator, out=np.zeros_like(counts, dtype=float), where=denominator > 0)

    def components(self, nodes, params):
        nodes = sorted(nodes)
        if not nodes:
            return [], []
        counts = self.contact(nodes, nodes, "fit")
        weights = self.normalized(nodes, nodes, "fit")
        # A masked allele edge must not consume a nearest-neighbor slot.
        local = {n: i for i, n in enumerate(nodes)}
        for a in nodes:
            for b in self.conflicts.get(a, set()):
                if b in local:
                    weights[local[a], local[b]] = 0.0
        edges = reciprocal_edges(nodes, counts, weights, params)
        components, _ = constrained_components(nodes, edges, self.conflicts)
        owner = {n: i for i, component in enumerate(components) for n in component}
        # Preserve all discovery edges inside a compatible component. A spanning
        # forest is an arbitrary subset: losing one tree edge in heldout reads
        # does not imply disconnection when another discovery edge still joins it.
        supported = [(s, a, b) for s, a, b in edges if owner[a] == owner[b]]
        if params.connectivity == "core":
            # Partition a fit component into repeatedly observed contact cores.
            # Unsupported leaves remain singleton proposals, not deleted copies.
            heldout = self.contact(nodes, nodes, "heldout")
            supported = [(s, a, b) for s, a, b in supported
                         if heldout[local[a], local[b]] > 0]
            components, _ = constrained_components(nodes, supported, self.conflicts)
        return components, supported

    def assess(self, nodes, anchors, edges, params):
        metrics = {}
        reasons = []
        if len(nodes) < params.min_contigs:
            reasons.append("too_few_contigs")
        if sum(self.sizes[n] for n in nodes) < params.min_block_bp:
            reasons.append("short_block")
        if not anchors:
            reasons.append("no_existing_backbone")
        ids, aid = self.ids(nodes), self.ids(anchors)
        for split in ("fit", "heldout"):
            within = self.contact(nodes, nodes, split)
            np.fill_diagonal(within, 0.0)
            cross = self.contact(nodes, anchors, split)
            exp = self.exposure[split]
            exposure_internal = float(exp[ids].sum() ** 2 - np.square(exp[ids]).sum())
            internal = float(within.sum() / 2)
            density = float(within.sum() / exposure_internal) if exposure_internal > 0 else 0.0
            exposure_cross = float(exp[ids].sum() * exp[aid].sum())
            cross_density = float(cross.sum() / exposure_cross) if exposure_cross > 0 else 0.0
            cross_ratio = cross_density / density if density > 0 else float("inf")
            normalized = self.normalized(nodes, nodes, split)
            np.fill_diagonal(normalized, 0.0)
            within_max = float(normalized.max()) if normalized.size else 0.0
            cross_norm = self.normalized(nodes, anchors, split)
            cross_max = float(cross_norm.max()) if cross_norm.size else 0.0
            bridge = cross_max / within_max if within_max > 0 else float("inf")
            metrics.update({f"{split}_internal_contact": internal,
                            f"{split}_cross_density_ratio": cross_ratio,
                            f"{split}_bridge_ratio": bridge})
            if internal < params.min_internal_contact:
                reasons.append(split + "_low_contact")
            if cross_ratio > params.max_cross_density:
                reasons.append(split + "_backbone_density")
            if bridge > params.max_bridge_ratio:
                reasons.append(split + "_backbone_bridge")
        # Retain the fixed discovery graph; heldout edges cannot propose a new topology.
        local = {n: i for i, n in enumerate(nodes)}
        heldout_graph = np.zeros((len(nodes), len(nodes)), dtype=bool)
        heldout = self.contact(nodes, nodes, "heldout")
        for _, a, b in edges:
            if a in local and b in local and heldout[local[a], local[b]] > 0:
                heldout_graph[local[a], local[b]] = True
                heldout_graph[local[b], local[a]] = True
        components = connected_components(heldout_graph, directed=False, return_labels=False) if nodes else 0
        metrics["heldout_components"] = int(components)
        if components != 1:
            reasons.append("heldout_disconnected")
        return metrics, sorted(set(reasons))

    def discover(self, original, proposals, params):
        result = []
        for group in sorted(proposals):
            anchors = sorted(original.get(group, []))
            extra = sorted(set(proposals[group]) - set(anchors))
            components, edges = self.components(extra, params)
            for i, nodes in enumerate(components, 1):
                metrics, reasons = self.assess(nodes, anchors, edges, params)
                result.append(Block(f"{group}.b{i}", group, nodes,
                                    sum(self.sizes[n] for n in nodes), metrics,
                                    ";".join(reasons) if reasons else "candidate"))
        return result


def validate_group_limit(groups, max_groups):
    """The cap counts groups within each family, independently of contig CN."""
    if max_groups < 0:
        raise ValueError("Joint-rescue max groups must be nonnegative; use 0 for automatic grouping")
    if max_groups:
        counts = Counter(family(group) for group in groups)
        for fam, count in sorted(counts.items()):
            if count > max_groups:
                raise ValueError(
                    f"Joint-rescue input already has {count} groups in {fam}, exceeding "
                    f"--joint-rescue-max-groups {max_groups}. Repartition the input or use "
                    "--joint-rescue-max-groups 0; original groups cannot be dropped or merged automatically."
                )


def allocate(original, proposals, bundles, sizes, params, max_groups=0):
    validate_group_limit(proposals, max_groups)
    result = {g: list(ns) for g, ns in proposals.items()}
    inventory = Counter(n for ns in proposals.values() for n in ns)
    if not all(set(ns) <= set(proposals.get(g, [])) for g, ns in original.items()):
        raise ValueError("Rescue proposal inventory removed an original member")
    assignment = {(n, g): g for g, ns in proposals.items() for n in ns}
    decisions = []
    counters = defaultdict(int)
    group_counts = Counter(family(group) for group in result)
    for group in result:
        counters[family(group)] = max(counters[family(group)], int(group.rsplit("g", 1)[1]))
    for bundle in sorted(bundles, key=lambda bs: min(b.key for b in bs)):
        members = [(n, b.donor) for b in bundle for n in b.nodes]
        total_bp = sum(sizes[n] for n, _ in members)
        accepted = total_bp >= params.min_group_bp and len(members) >= params.min_contigs
        fam = family(bundle[0].donor)
        limited = accepted and max_groups > 0 and group_counts[fam] >= max_groups
        status = "retained_small_bundle"
        group = ""
        if accepted:
            if any(family(b.donor) != fam for b in bundle):
                raise ValueError("Cross-family bundle")
            if len({n for n, _ in members}) != len(members):
                raise ValueError("A bundle collapses two distinct source copies")
            if any(n in original.get(donor, []) for n, donor in members):
                raise ValueError("Attempt to move an original member")
        if limited:
            status = "retained_group_limit"
        elif accepted:
            counters[fam] += 1
            group = f"{fam}g{counters[fam]}"
            group_counts[fam] += 1
            result[group] = sorted(n for n, _ in members)
            for n, donor in members:
                if n in original.get(donor, []):
                    raise ValueError("Attempt to move an original member")
                result[donor].remove(n)
                assignment[n, donor] = group
            status = "new_candidate_group"
        decisions.append({"new_group": group, "blocks": ";".join(b.key for b in bundle),
                          "contigs": len(members), "length_bp": total_bp,
                          "status": status})
    if Counter(n for ns in result.values() for n in ns) != inventory:
        raise AssertionError("Copy inventory changed")
    if not all(set(ns) <= set(result[g]) for g, ns in original.items()):
        raise AssertionError("Original membership changed")
    validate_group_limit(result, max_groups)
    return result, assignment, decisions



@dataclass(frozen=True)
class JointParameters:
    background_quantile: float = 0.75
    within_fold: float = 4.0
    min_fit_cross: float = 5.0
    min_heldout_cross: float = 2.0
    ambiguity_fraction: float = 0.05
    solver_seconds: float = 30.0


def background_rates(evidence, groups, multiplicity, quantile):
    """Aggregate each original source once per background group, before fitting."""
    labels = sorted(groups)
    rows, cols, data = [], [], []
    for j, group in enumerate(labels):
        for node in groups[group]:
            rows.append(evidence.index[node])
            cols.append(j)
            data.append(1.0 / multiplicity.get(node, 1))
    mapping = coo_matrix((data, (rows, cols)), shape=(len(evidence.names), len(labels))).tocsr()
    samples = defaultdict(lambda: defaultdict(list))
    details = []
    for split in ("fit", "heldout"):
        contact = (mapping.T @ evidence.matrices[split] @ mapping).toarray()
        exposure = np.asarray(mapping.T @ evidence.exposure[split]).ravel()
        for i, left in enumerate(labels):
            for j in range(i+1, len(labels)):
                right = labels[j]
                if family(left) != family(right):
                    continue
                denominator = exposure[i] * exposure[j]
                if denominator <= 0:
                    continue
                density = float(contact[i, j] / denominator)
                samples[family(left)][split].append(density)
                details.append(dict(family=family(left), left=left, right=right, split=split,
                                    weighted_contacts=float(contact[i, j]), density=density))
    background = {fam: {split: float(np.quantile(values[split], quantile))
                       for split in ("fit", "heldout")} for fam, values in samples.items()}
    return background, details


def pair_evidence(evidence, blocks, reference_groups, parameters):
    """Batch scores; candidate placement decisions never feed back into scoring."""
    multiplicity = Counter(n for b in blocks for n in b.nodes)
    background, bg_rows = background_rates(evidence, reference_groups, multiplicity,
                                          parameters.background_quantile)
    scores, forbidden, audit = {}, set(), []
    for left, right in combinations(sorted(blocks, key=lambda b: b.key), 2):
        if family(left.donor) != family(right.donor):
            continue
        pair = (left.key, right.key)
        x, y = set(left.nodes), set(right.nodes)
        repeated = x & y
        alleles = {tuple(sorted((u, v))) for u in x for v in evidence.conflicts.get(u, set()) & y}
        reason = []
        if repeated:
            reason.append("same_source_copy_competition")
        if alleles:
            reason.append("strong_allele_conflict")
        row = dict(left=left.key, right=right.key, family=family(left.donor),
                   shared_source_contigs=len(repeated), strong_allele_pairs=len(alleles),
                   hard_constraint=";".join(reason))
        if reason:
            forbidden.add(pair)
            scores[pair] = 0.0
            row["gain"] = 0.0
            audit.append(row)
            continue
        gains = []
        counts = {}
        for split, fraction in (("fit", .8), ("heldout", .2)):
            weights_x = np.array([1.0/multiplicity[n] for n in left.nodes])
            weights_y = np.array([1.0/multiplicity[n] for n in right.nodes])
            contact = evidence.contact(left.nodes, right.nodes, split)
            observed = float(weights_x @ contact @ weights_y)
            counts[split] = observed
            exp = evidence.exposure[split]
            exposure = float(weights_x @ exp[evidence.ids(left.nodes)]) * float(
                weights_y @ exp[evidence.ids(right.nodes)])
            bg = background.get(family(left.donor), {}).get(split, 0.0)
            expected = bg * exposure
            gain = (observed * math.log(parameters.within_fold)
                    - (parameters.within_fold-1) * expected) / fraction
            # No estimable background means no evidence-based merge proposal.
            if bg <= 0:
                gain = 0.0
            gains.append(gain)
            row.update({split+"_cross_contact": observed, split+"_background_expected": expected,
                        split+"_enrichment": observed/expected if expected > 0 else None,
                        split+"_gain": gain})
        value = min(gains)
        if counts["fit"] < parameters.min_fit_cross or counts["heldout"] < parameters.min_heldout_cross:
            value = min(value, 0.0)
        scores[pair] = value
        row["gain"] = value
        audit.append(row)
    return scores, forbidden, audit, background, bg_rows, multiplicity


class PartitionProblem:
    """Correlation clustering: binary co-membership with triangle constraints."""

    def __init__(self, names, scores, forbidden, seconds=30):
        self.names = sorted(names)
        if len(self.names) > 60:
            raise ValueError(
                "Joint rescue found more than 60 candidate blocks in one family; "
                "the exact solver limit was exceeded. Proposals are retained; "
                "omit --joint-rescue to use the original assignment."
            )
        self.pairs = list(combinations(self.names, 2))
        self.index = {p: i for i, p in enumerate(self.pairs)}
        self.weights = np.array([scores.get(p, 0.0) for p in self.pairs], float)
        self.forbidden = {tuple(sorted(p)) for p in forbidden}
        self.seconds = seconds
        rows, cols, values = [], [], []
        count = 0
        for a, b, c in combinations(self.names, 3):
            triangle = [self.index[a, b], self.index[a, c], self.index[b, c]]
            for negative in range(3):
                for j, column in enumerate(triangle):
                    rows.append(count)
                    cols.append(column)
                    values.append(-1.0 if j == negative else 1.0)
                count += 1
        matrix = coo_matrix((values, (rows, cols)), shape=(count, len(self.pairs))).tocsc()
        self.constraints = LinearConstraint(matrix, np.full(count, -np.inf), np.ones(count))

    def solve(self, force=None):
        if not self.pairs:
            return [[n] for n in self.names], {}, 0.0
        if force is None and not np.any(self.weights > 0):
            return [[n] for n in self.names], dict.fromkeys(self.pairs, 0), 0.0
        lower, upper = np.zeros(len(self.pairs)), np.ones(len(self.pairs))
        for pair in self.forbidden:
            if pair in self.index:
                upper[self.index[pair]] = 0.0
        if force is not None:
            pair, value = force
            index = self.index[tuple(sorted(pair))]
            if value > upper[index]:
                return None
            lower[index] = upper[index] = value
        scale = max(1.0, float(np.abs(self.weights).max()))
        solution = milp(-self.weights/scale, integrality=np.ones(len(self.pairs)),
                        bounds=Bounds(lower, upper), constraints=self.constraints,
                        options={"time_limit": self.seconds, "mip_rel_gap": 1e-9})
        if solution.status == 2:
            return None
        if solution.status != 0 or solution.x is None:
            raise RuntimeError(f"Joint partition did not reach optimum: {solution.message}")
        values = np.rint(solution.x).astype(int)
        if not np.allclose(values, solution.x, atol=1e-6):
            raise RuntimeError("Nonintegral joint partition returned by solver")
        chosen = dict(zip(self.pairs, values.tolist()))
        owner = {n: n for n in self.names}
        for (a, b), joined in chosen.items():
            if joined:
                keep, drop = sorted((owner[a], owner[b]))
                owner = {n: keep if root == drop else root for n, root in owner.items()}
        bundles = defaultdict(list)
        for n in self.names:
            bundles[owner[n]].append(n)
        result = [v for _, v in sorted(bundles.items())]
        # Independently check the equivalence relation and all cannot-links.
        assert all(joined == int(owner[a] == owner[b]) for (a, b), joined in chosen.items())
        assert not any(owner[a] == owner[b] for a, b in self.forbidden if a in owner and b in owner)
        return result, chosen, float(self.weights @ values)


def joint_partition(blocks, scores, forbidden, parameters, alternatives=True):
    grouped = defaultdict(list)
    by_key = {b.key: b for b in blocks}
    for block in blocks:
        grouped[family(block.donor)].append(block.key)
    bundles, objective_rows, competition = [], [], []
    for fam, names in sorted(grouped.items()):
        problem = PartitionProblem(names, scores, forbidden, parameters.solver_seconds)
        solved = problem.solve()
        if solved is None:
            raise RuntimeError("All-singleton partition should always be feasible")
        parts, selected, objective = solved
        bundles.extend([[by_key[k] for k in part] for part in parts])
        objective_rows.append(dict(family=fam, blocks=len(names), provisional_components=len(parts),
                                   objective=objective, optimal=True))
        if not alternatives:
            continue
        for pair, value in selected.items():
            if pair in problem.forbidden:
                continue
            counterfactual = problem.solve((pair, 1-value))
            if counterfactual is None:
                continue
            alt_parts, _, alt_objective = counterfactual
            gap = max(0.0, objective-alt_objective)
            magnitude = sum(abs(w) for p, w in zip(problem.pairs, problem.weights)
                            if set(p) & set(pair))
            relative = float(gap/max(magnitude, 1e-12))
            competition.append(dict(family=fam, left=pair[0], right=pair[1], selected_together=bool(value),
                                    optimum=objective, alternative=alt_objective, gap=gap,
                                    relative_gap=relative, ambiguous=bool(relative < parameters.ambiguity_fraction),
                                    alternative_components="|".join(";".join(p) for p in alt_parts)))
    return bundles, objective_rows, competition


def propose_joint(evidence, original, proposals, reference_groups, parameters, alternatives=False,
                  max_groups=0):
    validate_groups(original, evidence.sizes)
    validate_groups(proposals, evidence.sizes)
    validate_group_limit(proposals, max_groups)
    if set(original) != set(proposals):
        raise ValueError("Joint rescue must receive the same original and proposed group names")
    discovery = replace(Parameters(), connectivity="core")
    blocks = evidence.discover(original, proposals, discovery)
    eligible = [b for b in blocks if b.status == "candidate"]
    scores, forbidden, pairs, background, bg_rows, multiplicity = pair_evidence(
        evidence, eligible, reference_groups, parameters)
    bundles, objectives, competition = joint_partition(eligible, scores, forbidden, parameters, alternatives)
    result, assignment, decisions = allocate(original, proposals, bundles, evidence.sizes, discovery,
                                             max_groups=max_groups)
    return dict(groups=result, assignment=assignment, decisions=decisions, blocks=blocks,
                eligible=eligible, pairs=pairs, background=background, background_pairs=bg_rows,
                objectives=objectives, competition=competition, multiplicity=multiplicity)


def validate_groups(groups, sizes):
    if not groups:
        raise ValueError("Joint rescue needs at least one phased cluster")
    for group, nodes in groups.items():
        family(group)
        if len(nodes) != len(set(nodes)):
            raise ValueError(f"Repeated source contig within joint-rescue group {group}")
        missing = [n for n in nodes if n not in sizes]
        if missing:
            raise ValueError(f"Unknown contig in joint-rescue group {group}: {missing[0]}")


def write_clusters(path, groups):
    with Path(path).open("w") as stream:
        for group, nodes in groups.items():
            print(group, len(nodes), " ".join(nodes), sep="\t", file=stream)


def write_table(path, rows, empty_fields):
    fields = list(dict.fromkeys(k for row in rows for k in row)) or empty_fields
    with Path(path).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def apply_joint_rescue(original, proposals, evidence, copy_numbers, output_dir, max_groups=0):
    """Finalize rescue proposals without dropping copies or moving anchors."""
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    # Preserve the proposal inventory even if exact optimization cannot finish.
    write_clusters(destination / "proposals.clusters.txt", proposals)
    write_clusters(destination / "original.clusters.txt", original)
    inventory = Counter(n for ns in proposals.values() for n in ns)
    original_inventory = Counter(n for ns in original.values() for n in ns)
    for n, count in inventory.items():
        budget = max(original_inventory[n], copy_numbers.get(n, 1))
        if not np.isfinite(budget) or count > budget:
            raise ValueError(f"Rescue proposal for {n} has {count} copies, exceeding CN {budget}")
    parameters = JointParameters()
    result = propose_joint(evidence, original, proposals, original, parameters, alternatives=True,
                            max_groups=max_groups)
    final, assignment = result["groups"], result["assignment"]
    blocks = {(n, b.donor): b for b in result["blocks"] for n in b.nodes}
    decisions = {k: r["status"] for r in result["decisions"] for k in r["blocks"].split(";")}
    ledger = []
    for group, nodes in proposals.items():
        for n in nodes:
            new = assignment[n, group]
            block = blocks.get((n, group))
            status = ("original" if n in original[group] else
                      "moved_to_candidate_group" if new != group else "retained_rescue_proposal")
            ledger.append(dict(copy_id=f"{n}@{group}", contig=n, old_group=group, new_group=new,
                               length_bp=evidence.sizes[n], status=status,
                               block=block.key if block else "",
                               reason=decisions.get(block.key, block.status) if block else "original"))
    write_clusters(destination / "final.clusters.txt", final)
    write_table(destination / "copy_ledger.tsv", ledger, ["copy_id", "contig", "old_group", "new_group"])
    for name, rows, empty in [
        ("group_decisions", result["decisions"], ["new_group", "blocks", "status"]),
        ("pair_scores", result["pairs"], ["left", "right", "gain"]),
        ("copy_competition", result["competition"], ["left", "right", "ambiguous"]),
        ("solver_objectives", result["objectives"], ["family", "objective", "optimal"]),
        ("background_pairs", result["background_pairs"], ["family", "left", "right", "split", "density"]),
    ]:
        write_table(destination / f"{name}.tsv", rows, empty)
    write_table(destination / "block_decisions.tsv", [
        dict(block=b.key, donor=b.donor, contigs=len(b.nodes), length_bp=b.bp, status=b.status, **b.metrics)
        for b in result["blocks"]
    ], ["block", "donor", "contigs", "length_bp", "status"])
    moved = [r for r in ledger if r["old_group"] != r["new_group"]]
    summary = dict(algorithm="joint-rescue-v1", parameters=asdict(parameters),
                   discovery_parameters=asdict(replace(Parameters(), connectivity="core")),
                   original_groups=len(original), trial_groups=len(final),
                   new_candidate_groups=len(final)-len(original), candidate_blocks=len(result["eligible"]),
                   trial_copy_count=sum(inventory.values()), unique_contigs=len(inventory),
                   extra_copy_count=sum(v-1 for v in inventory.values()),
                   moved_copy_count=len(moved), moved_copy_bp=sum(r["length_bp"] for r in moved),
                   ambiguous_pair_decisions=sum(r["ambiguous"] for r in result["competition"]),
                   all_copies_preserved=True, original_members_preserved=True, cn_bounds_satisfied=True,
                   max_groups_per_family=max_groups,
                   group_counts=dict(sorted(Counter(family(group) for group in final).items())),
                   group_limit_retained_bundles=sum(r["status"] == "retained_group_limit" for r in result["decisions"]),
                   all_partitions_optimal=all(r["optimal"] for r in result["objectives"]),
                   background=result["background"],
                   limitations=["Provisional groups, not confirmed chromosome or haplotype identities",
                                "Both molecule splits enter discovery and optimization",
                                "Original groups and the proposal copy inventory remain fixed"])
    (destination / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    logger.info("Joint rescue: %d candidate blocks -> %d new groups; preserved all %d copies (%d ambiguous decisions)",
                summary["candidate_blocks"], summary["new_candidate_groups"], summary["trial_copy_count"],
                summary["ambiguous_pair_decisions"])
    if summary["group_limit_retained_bundles"]:
        logger.info("Joint-rescue group cap %d: retained %d candidate bundles at their proposal placements",
                    max_groups, summary["group_limit_retained_bundles"])
    return final


