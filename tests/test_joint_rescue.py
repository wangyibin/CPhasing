"""Joint rescue grouping, conservation and competing-copy regression tests."""

from collections import Counter
from dataclasses import replace
import json
from itertools import combinations

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from cphasing.collapse_joint import (
    Block, ContactEvidence, Parameters, JointParameters, PartitionProblem,
    allocate, apply_joint_rescue, constrained_components, joint_partition,
    pair_evidence, propose_joint,
)


def evidence(cross=0.1, conflict=False):
    names = [f"n{i}" for i in range(8)]
    matrix = np.full((8, 8), cross, dtype=float)
    matrix[:4, :4] = matrix[4:, 4:] = 100.0
    np.fill_diagonal(matrix, 0.0)
    conflicts = {"n4": {"n5"}, "n5": {"n4"}} if conflict else {}
    sizes = dict.fromkeys(names, 3_000_000)
    return ContactEvidence(names, sizes,
                           {"fit": csr_matrix(matrix), "heldout": csr_matrix(matrix * 0.25)},
                           {"fit": np.full(8, 1000), "heldout": np.full(8, 250)}, conflicts)



def test_disconnected_copy_block_gets_group_without_order_information():
    e = evidence()
    old = {"Chr01g1": e.names[:4]}
    proposed = {"Chr01g1": e.names}
    blocks = e.discover(old, proposed, Parameters())
    assert len(blocks) == 1 and blocks[0].status == "candidate"
    result, assignment, decisions = allocate(old, proposed, [[blocks[0]]], e.sizes, Parameters())
    assert result["Chr01g1"] == e.names[:4]
    assert result["Chr01g2"] == e.names[4:]
    assert decisions[0]["status"] == "new_candidate_group"
    assert all(assignment[n, "Chr01g1"] == "Chr01g2" for n in e.names[4:])



def test_missing_arm_with_strong_backbone_bridge_stays_in_existing_group():
    e = evidence()
    for split, scale in (("fit", 1), ("heldout", 0.25)):
        m = e.matrices[split].toarray()
        m[3, 4] = m[4, 3] = 100 * scale
        e.matrices[split] = csr_matrix(m)
    blocks = e.discover({"Chr01g1": e.names[:4]}, {"Chr01g1": e.names}, Parameters())
    # Mean cross density is still low. The local link veto prevents this split.
    assert blocks[0].metrics["fit_cross_density_ratio"] < 0.1
    assert "fit_backbone_bridge" in blocks[0].status



def test_heldout_rejects_discovery_only_support():
    e = evidence()
    e.matrices["heldout"] = csr_matrix((8, 8), dtype=float)
    block = e.discover({"Chr01g1": e.names[:4]}, {"Chr01g1": e.names}, Parameters())[0]
    assert "heldout_disconnected" in block.status
    assert "heldout_low_contact" in block.status



def test_alternative_discovery_edge_preserves_heldout_connectivity():
    e = evidence()
    heldout = e.matrices["heldout"].toarray()
    # Fit contains a clique; the greedy forest is a star centered on n4. The
    # heldout cycle remains connected despite loss of its n4-n6 star edge.
    heldout[4, 6] = heldout[6, 4] = 0
    e.matrices["heldout"] = csr_matrix(heldout)
    block = e.discover({"Chr01g1": e.names[:4]}, {"Chr01g1": e.names}, Parameters())[0]
    assert block.status == "candidate"
    assert block.metrics["heldout_components"] == 1



def test_contact_core_leaves_unsupported_copy_in_original_destination():
    e = evidence()
    heldout = e.matrices["heldout"].toarray()
    heldout[7, :] = heldout[:, 7] = 0
    e.matrices["heldout"] = csr_matrix(heldout)
    original = {"Chr01g1": e.names[:4]}
    proposed = {"Chr01g1": e.names}
    p = replace(Parameters(), connectivity="core", min_group_bp=8_000_000)
    blocks = e.discover(original, proposed, p)
    accepted = [b for b in blocks if b.status == "candidate"]
    assert len(accepted) == 1 and accepted[0].nodes == tuple(e.names[4:7])
    result, _, _ = allocate(original, proposed, [accepted], e.sizes, p)
    assert "n7" in result["Chr01g1"]
    assert Counter(n for ns in result.values() for n in ns) == Counter(e.names)



def test_conflict_is_checked_across_whole_component():
    conflicts = {"a": {"c"}, "c": {"a"}}
    bundles, _ = constrained_components(["a", "b", "c"], [(3, "a", "b"), (2, "b", "c")], conflicts)
    assert bundles == [("a", "b"), ("c",)]



def test_small_and_uncertain_copies_are_preserved_and_inputs_unchanged():
    old = {"Chr01g1": ["a"], "Chr01g2": ["x", "y"]}
    proposed = {"Chr01g1": ["a", "x", "y"], "Chr01g2": ["x", "y"]}
    block = Block("a", "Chr01g1", ("x", "y"), 2, {}, "candidate")
    output, _, decisions = allocate(old, proposed, [[block]], dict.fromkeys("axy", 1), Parameters())
    assert output == proposed and proposed["Chr01g1"] == ["a", "x", "y"]
    assert decisions[0]["status"] == "retained_small_bundle"
    assert Counter(n for ns in output.values() for n in ns) == Counter(a=1, x=2, y=2)



def test_input_order_does_not_change_discovery():
    e = evidence()
    a = e.discover({"Chr01g1": e.names[:4]}, {"Chr01g1": e.names}, Parameters())
    b = e.discover({"Chr01g1": list(reversed(e.names[:4]))},
                   {"Chr01g1": list(reversed(e.names))}, Parameters())
    assert [(x.nodes, x.status, x.metrics) for x in a] == [(x.nodes, x.status, x.metrics) for x in b]



def test_no_rescue_proposals_means_no_groups_and_originals_cannot_move():
    e = evidence()
    old = {"Chr01g1": e.names}
    assert e.discover(old, old, Parameters()) == []
    block = Block("b", "Chr01g1", tuple(e.names), 24_000_000, {}, "candidate")
    with pytest.raises(ValueError, match="original member"):
        allocate(old, old, [[block]], e.sizes, Parameters())



def normalized_groups(groups):
    return {frozenset(g) for g in groups}



def test_joint_solution_beats_greedy_strongest_edge():
    scores = {("a", "b"): 10, ("a", "c"): 9, ("b", "d"): 9}
    forbidden = {("a", "d"), ("b", "c"), ("c", "d")}
    problem = PartitionProblem("abcd", scores, forbidden)
    groups, _, objective = problem.solve()
    assert normalized_groups(groups) == {frozenset("ac"), frozenset("bd")}
    assert objective == 18
    assert problem.solve((("a", "b"), 1))[2] == 10



def test_transitivity_prevents_inconsistent_pair_selection():
    problem = PartitionProblem("abc", {("a", "b"): 10, ("b", "c"): 10, ("a", "c"): -30}, set())
    groups, selected, objective = problem.solve()
    assert objective == 10 and len(groups) == 2
    assert not (selected["a", "b"] and selected["b", "c"])



def test_negative_unsupported_pairs_prevent_chain_merge():
    scores = {p: -100 for p in combinations("abcd", 2)}
    scores.update({("a", "b"): 10, ("b", "c"): 1, ("c", "d"): 10})
    groups, _, objective = PartitionProblem("abcd", scores, set()).solve()
    assert normalized_groups(groups) == {frozenset("ab"), frozenset("cd")}
    assert objective == 20



def test_equal_copy_competition_is_reported_as_ambiguous():
    blocks = [Block(n, "Chr01g1", (n,), 1, {}, "candidate") for n in "abc"]
    _, objectives, alternatives = joint_partition(
        blocks, {("a", "b"): 5, ("a", "c"): 5}, {("b", "c")}, JointParameters())
    assert objectives[0]["objective"] == 5
    assert alternatives and all(r["ambiguous"] and r["gap"] == 0 for r in alternatives)
    json.dumps(alternatives)



def test_forbidden_copies_and_alleles_remain_separate_after_transitivity():
    scores = {p: 10 for p in combinations("abcd", 2)}
    forbidden = {("a", "c"), ("b", "d")}
    _, selected, _ = PartitionProblem("abcd", scores, forbidden).solve()
    assert all(selected[p] == 0 for p in forbidden)



def test_source_evidence_is_shared_not_multiplied_by_copy_instances():
    names = [f"n{i}" for i in range(8)]
    matrix = np.full((8, 8), .1)
    matrix[:4, :4] = matrix[4:, 4:] = 100
    np.fill_diagonal(matrix, 0)
    e = ContactEvidence(names, dict.fromkeys(names, 1),
                        {"fit": csr_matrix(matrix), "heldout": csr_matrix(matrix*.25)},
                        {"fit": np.full(8, 1000), "heldout": np.full(8, 250)}, {})
    blocks = [Block("a", "Chr01g1", tuple(names[:3]), 3, {}, "candidate"),
              Block("b", "Chr01g2", tuple(names[:3]), 3, {}, "candidate"),
              Block("c", "Chr01g1", (names[3],), 1, {}, "candidate")]
    _, forbidden, rows, _, _, multiplicity = pair_evidence(
        e, blocks, {"Chr01g1": names[:4], "Chr01g2": names[4:]}, JointParameters())
    assert ("a", "b") in forbidden
    assert multiplicity[names[0]] == 2
    assert sum(r.get("fit_cross_contact", 0) for r in rows) == 300
    assert sum(r.get("heldout_cross_contact", 0) for r in rows) == 75



def test_input_order_does_not_change_unique_optimum():
    scores = {("a", "b"): 10, ("a", "c"): 9, ("b", "d"): 9}
    forbidden = {("a", "d"), ("b", "c"), ("c", "d")}
    a = PartitionProblem("abcd", scores, forbidden).solve()
    b = PartitionProblem("dcba", dict(reversed(list(scores.items()))), forbidden).solve()
    assert a == b



def test_empty_singleton_and_impossible_force_are_explicit():
    assert PartitionProblem([], {}, set()).solve() == ([], {}, 0.0)
    assert PartitionProblem(["a"], {}, set()).solve() == ([["a"]], {}, 0.0)
    problem = PartitionProblem("ab", {("a", "b"): 100}, {("a", "b")})
    assert len(problem.solve()[0]) == 2
    assert problem.solve((("a", "b"), 1)) is None


def test_zero_information_never_creates_arbitrary_groups():
    parts, selected, score = PartitionProblem("abcd", {}, set()).solve()
    assert parts == [[n] for n in "abcd"] and not any(selected.values()) and score == 0


def test_apply_preserves_inventory_originals_and_writes_copy_audit(tmp_path):
    e = evidence()
    original = {"Chr01g1": e.names[:4], "Chr01g2": e.names[4:]}
    proposals = {"Chr01g1": e.names[:], "Chr01g2": e.names[4:]}
    output = apply_joint_rescue(original, proposals, e, dict.fromkeys(e.names, 2), tmp_path)
    assert output["Chr01g1"] == original["Chr01g1"]
    assert output["Chr01g2"] == output["Chr01g3"] == original["Chr01g2"]
    assert Counter(n for ns in output.values() for n in ns) == Counter(n for ns in proposals.values() for n in ns)
    assert proposals["Chr01g1"] == e.names
    state = json.loads((tmp_path / "summary.json").read_text())
    assert state["new_candidate_groups"] == 1 and state["all_copies_preserved"]
    assert len((tmp_path / "copy_ledger.tsv").read_text().splitlines()) == 13


def test_apply_fails_on_cn_overflow_without_exporting_final_clusters(tmp_path):
    e = evidence()
    original = {"Chr01g1": e.names[:4], "Chr01g2": e.names[4:]}
    proposals = {"Chr01g1": e.names[:], "Chr01g2": e.names[4:]}
    with pytest.raises(ValueError, match="exceeding CN"):
        apply_joint_rescue(original, proposals, e, {}, tmp_path)
    assert (tmp_path / "proposals.clusters.txt").is_file()
    assert not (tmp_path / "final.clusters.txt").exists()


def test_joint_rescue_rejects_unphased_names_and_unknown_members():
    e = evidence()
    with pytest.raises(ValueError, match="phased group names.*--no-joint-rescue"):
        propose_joint(e, {"Chr01": e.names}, {"Chr01": e.names}, {}, JointParameters())
    with pytest.raises(ValueError, match="Unknown contig"):
        propose_joint(e, {"Chr01g1": ["missing"]}, {"Chr01g1": ["missing"]}, {}, JointParameters())


@pytest.mark.parametrize("max_groups,expected_count", [(0, 5), (4, 4), (12, 5)])
def test_group_limit_preserves_copies_and_anchors(tmp_path, max_groups, expected_count):
    e = evidence()
    original = {"Chr01g1": e.names[:4], "Chr01g2": [e.names[4]],
                "Chr01g3": [e.names[5]], "Chr01g4": e.names[6:]}
    proposals = {g: list(ns) for g, ns in original.items()}
    proposals["Chr01g1"] = e.names[:]
    final = apply_joint_rescue(original, proposals, e, dict.fromkeys(e.names, 2), tmp_path,
                                max_groups=max_groups)
    assert len(final) == expected_count
    assert Counter(n for ns in final.values() for n in ns) == Counter(n for ns in proposals.values() for n in ns)
    assert all(set(ns) <= set(final[g]) for g, ns in original.items())
    summary = json.loads((tmp_path / "summary.json").read_text())
    assert summary["max_groups_per_family"] == max_groups
    assert summary["group_counts"] == {"Chr01": expected_count}
    assert summary["group_limit_retained_bundles"] == int(max_groups == 4)
    if max_groups == 4:
        assert final == proposals
        assert "retained_group_limit" in (tmp_path / "copy_ledger.tsv").read_text()
        assert "retained_group_limit" in (tmp_path / "group_decisions.tsv").read_text()


def test_group_limit_counts_each_family_and_preserves_overflow_bundles():
    original = {"Chr01g1": ["a"], "Chr01g2": ["b"], "Chr01g3": ["c"],
                "Chr02g1": ["d"], "Chr02g2": ["e"], "Chr02g3": ["f"]}
    proposals = {g: list(ns) for g, ns in original.items()}
    bundles = []
    sizes = dict.fromkeys("abcdefxyz", 12_000_000)
    for fam in ("Chr01", "Chr02"):
        for i, name in enumerate("xyz"):
            donor = fam + "g1"
            proposals[donor].append(name)
            bundles.append([Block(f"{donor}.b{i}", donor, (name,), sizes[name], {}, "candidate")])
    final, assignment, decisions = allocate(original, proposals, bundles, sizes,
                                            Parameters(min_contigs=1), max_groups=4)
    counts = Counter(g.rsplit("g", 1)[0] for g in final)
    assert counts == {"Chr01": 4, "Chr02": 4}
    assert Counter(r["status"] for r in decisions) == {"new_candidate_group": 2, "retained_group_limit": 4}
    for fam in ("Chr01", "Chr02"):
        assert final[fam + "g4"] == ["x"]
        assert assignment["y", fam + "g1"] == fam + "g1"
    assert Counter(n for ns in final.values() for n in ns) == Counter(n for ns in proposals.values() for n in ns)


def test_limit_checks_actual_group_count_not_the_highest_group_suffix():
    original = {"Chr01g1": ["a"], "Chr01g9": ["b"]}
    proposals = {"Chr01g1": ["a", "x"], "Chr01g9": ["b"]}
    block = Block("b", "Chr01g1", ("x",), 12_000_000, {}, "candidate")
    final, _, _ = allocate(original, proposals, [[block]], dict.fromkeys("abx", 12_000_000),
                           Parameters(min_contigs=1), max_groups=3)
    assert len(final) == 3 and final["Chr01g10"] == ["x"]


def test_existing_groups_above_cap_are_not_silently_discarded_or_merged(tmp_path):
    e = evidence()
    original = {f"Chr01g{i+1}": [name] for i, name in enumerate(e.names[:5])}
    with pytest.raises(ValueError, match="already has 5 groups.*max-groups 4"):
        apply_joint_rescue(original, original, e, {}, tmp_path, max_groups=4)
    assert not (tmp_path / "final.clusters.txt").exists()
    assert (tmp_path / "original.clusters.txt").exists()
    with pytest.raises(ValueError, match="nonnegative"):
        allocate(original, original, [], e.sizes, Parameters(), max_groups=-1)



