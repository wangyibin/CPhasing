import os
from pathlib import Path
from threading import Event
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from joblib import Parallel, delayed

from cphasing import cli as cli_module
from cphasing import collapse as collapse_module
from cphasing.algorithms import hypergraph as hypergraph_module
from cphasing._threads import PolarsLimitedLokyBackend
from cphasing.collapse import CollapsedRescue
from cphasing.core import ClusterTable


@pytest.mark.parametrize("include_lengths", [True, False])
def test_rescue_stat_table_orders_chromosomes_and_groups_numerically(include_lengths):
    groups = {
        "Chr01g9": ["a"],
        "Chr2g1": ["b"],
        "Chr10g1": ["c"],
        "Chr01g13": ["a", "c"],
        "Chr01g12": ["b"],
    }
    clusters = ClusterTable.from_dict(groups)
    sizes = pd.DataFrame({"length": {"a": 100, "b": 200, "c": 300}})

    table = clusters.get_stat_table(sizes if include_lengths else None)

    assert list(table.columns[0].cells) == [
        "Chr01g9", "Chr01g12", "Chr01g13", "Chr2g1", "Chr10g1", "Total",
    ]
    assert list(table.columns[1].cells) == ["1", "1", "2", "1", "1", "6"]
    if include_lengths:
        assert list(table.columns[2].cells) == ["100", "200", "400", "200", "300", "1,200"]
    assert list(clusters.data) == list(groups)


@pytest.mark.parametrize(
    "own_contacts,other_contacts,cn,only_unplaced,expected_groups",
    [
        (10, 40, 2, False, {"Chr1g1", "Chr1g2"}),
        (80, 40, 2, False, {"Chr1g1", "Chr1g2"}),
        (10, 40, 3, False, {"Chr1g1", "Chr1g2", "Chr1g3"}),
        (2000, 1, 2, False, {"Chr1g1"}),
        (10, 40, 1, False, {"Chr1g1"}),
        (10, 40, 2, True, {"Chr1g1"}),
    ],
)
def test_rescue_preserves_placement_and_adds_missing_copies(
    tmp_path, monkeypatch, caplog, own_contacts, other_contacts,
    cn, only_unplaced, expected_groups,
):
    monkeypatch.chdir(tmp_path)
    caplog.set_level("DEBUG", logger="cphasing.collapse")
    names = ["collapsed", "a", "b", "c"]
    rows, cols = [], []
    for target, contacts in [(1, own_contacts), (2, other_contacts), (3, 5)]:
        for _ in range(contacts):
            edge = len(cols) // 2
            rows.extend([0, target])
            cols.extend([edge, edge])
    sizes = dict.fromkeys(names, 1000)
    edges = hypergraph_module.HyperEdges(
        idx=dict(zip(names, range(len(names)))),
        row=np.array(rows), col=np.array(cols),
        count=np.ones(len(rows), dtype=np.uint32),
        contigsizes=sizes, mapq=np.array([], dtype=np.int8),
    )
    clusters = ClusterTable.from_dict({
        "Chr1g1": ["collapsed", "a"],
        "Chr1g2": ["b"],
        "Chr1g3": ["c"],
    })
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges),
        clustertable=clusters, alleletable=None,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame(
            {"depth": [20], "CN": [cn]}, index=["collapsed"]
        ),
        min_contacts=1, min_cis_weight=0, min_weight=0.1,
        only_unplaced_rescue=only_unplaced, threads=1,
    )
    rescue.filter_hypergraph()
    rescue.rescue()

    assert clusters.data["Chr1g1"] == ["collapsed", "a"]
    assert {g for g, members in clusters.data.items() if "collapsed" in members} == expected_groups
    assert clusters.data["Chr1g2"].count("b") == 1
    assert clusters.data["Chr1g3"].count("c") == 1
    assert all(members.count("collapsed") <= 1 for members in clusters.data.values())
    assert "re-assigned" not in caplog.text
    assert len((tmp_path / "collapsed.rescue.contigs.list").read_text().splitlines()) == len(expected_groups) - 1


@pytest.mark.parametrize("min_weight", [0., 2.])
@pytest.mark.parametrize("dtype", [np.float32, np.int32])
def test_candidate_clique_matches_full_weighted_rows(dtype, min_weight):
    from scipy.sparse import csr_matrix

    # Unsorted incidence, a duplicate endpoint, an explicit zero, and an
    # empty last row exercise column selection as well as float32 scaling.
    H = csr_matrix((np.array([2, 1, 0, 4, 1, 2, 2, 3, 5, 4], dtype=dtype),
                    np.array([5, 1, 0, 2, 2, 4, 1, 5, 2, 1]),
                    [0, 3, 3, 6, 9, 10, 10]), shape=(6, 8))
    before = H.copy()
    full = hypergraph_module.HyperGraph.clique_expansion_init(H, min_weight=min_weight)
    for first_candidate in (0, 2, 5, 6):
        actual = collapse_module._candidate_clique(H, first_candidate, min_weight)
        assert actual.shape == (6 - first_candidate, 6) and actual.dtype == np.float32
        np.testing.assert_array_equal(actual.toarray(), full[first_candidate:].toarray())
    for name in ("data", "indices", "indptr"):
        np.testing.assert_array_equal(getattr(H, name), getattr(before, name))


def test_candidate_pruning_preserves_directed_targets():
    edges = [np.array([1, 4, 5, 4]), np.array([4, 3, 4, 5])]
    rows, cols = collapse_module._candidate_mask(edges, 4)
    np.testing.assert_array_equal(rows, [0, 1, 0])
    np.testing.assert_array_equal(cols, [3, 4, 5])
    assert collapse_module._candidate_mask(edges, 6) is None
    assert collapse_module._candidate_mask(None, 0) is None


@pytest.mark.parametrize("second_group", ["Chr1g2", "Chr2g1"])
def test_pre_rescue_updates_membership_before_scoring_next_candidate(
    tmp_path, monkeypatch, second_group,
):
    monkeypatch.chdir(tmp_path)
    names = ["a", "b", "first", "next"]
    sizes = {"a": 1000, "b": 1000, "first": 2000, "next": 1000}
    rows, cols = [], []
    # "first" belongs with a. "next" has no direct contact with a, but
    # strongly supports the newly rescued "first" over its weak b contact.
    # A stale group/family cache would incorrectly place "next" with b.
    for first, second, contacts in [(0, 2, 10), (2, 3, 50), (1, 3, 1)]:
        for _ in range(contacts):
            edge = len(cols) // 2
            rows.extend([first, second])
            cols.extend([edge, edge])
    edges = hypergraph_module.HyperEdges(
        idx=dict(zip(names, range(len(names)))), row=np.array(rows), col=np.array(cols),
        count=np.ones(len(rows), dtype=np.uint32), contigsizes=sizes, mapq=[],
    )
    clusters = ClusterTable.from_dict({"Chr1g1": ["a"], second_group: ["b"]})
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=None,
        contigsizes=pd.DataFrame({"length": sizes}),
        # Reverse input order: the longer candidate must still be handled first.
        collapsed_contigs=pd.DataFrame({"depth": [20, 20], "CN": [1, 1]},
                                       index=["next", "first"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, threads=1,
    )
    rescue.filter_hypergraph()
    rescue.rescue()

    assert clusters.data == {"Chr1g1": ["a", "first", "next"], second_group: ["b"]}
    assert (tmp_path / "collapsed.rescue.contigs.list").read_text() == ""


@pytest.mark.parametrize("partial_sizes", [False, True])
@pytest.mark.parametrize("conflict", [False, True])
def test_copy_scoring_updates_membership_after_placement(
    tmp_path, monkeypatch, caplog, partial_sizes, conflict,
):
    monkeypatch.chdir(tmp_path)
    caplog.set_level("DEBUG", logger="cphasing.collapse")
    sizes = {"first": 1, "second": 2, "target": 0, "mate": 1, "other": 2, "filled": 3, "missing": 1}
    ids = {name: i for i, name in enumerate(sizes)}
    rows, cols = [], []
    for a, b, count in [("first", "second", 50), ("first", "target", 5), ("first", "other", 9),
                        ("second", "other", 2), ("mate", "target", 1), ("other", "missing", 1),
                        ("filled", "other", 1)]:
        for _ in range(count):
            edge = len(cols) // 2
            rows.extend((ids[a], ids[b]))
            cols.extend((edge, edge))
    edges = hypergraph_module.HyperEdges(
        idx=ids, row=np.array(rows), col=np.array(cols), count=np.ones(len(rows), dtype=np.uint32),
        contigsizes=sizes, mapq=[],
    )
    clusters = ClusterTable.from_dict({
        "Chr1g1": ["first", "second", "filled"], "Chr1g2": ["target", "mate"],
        "Chr1g3": ["other", "missing"], "Chr1g4": ["unlinked"],
    })
    lengths = pd.DataFrame({"length": sizes})
    if partial_sizes:
        # Group 2 keeps integer lengths and fills zero with 1. Promoting the
        # whole family to float would fill with 1.5 and send "first" to group 3.
        lengths = lengths.drop(index="missing")
    alleles = None
    if conflict:
        # Both target groups conflict equally, so the fallback breaks the tie by score.
        alleles = SimpleNamespace(data=pd.DataFrame({1: ["first", "first"], 2: ["mate", "missing"],
                                                     "similarity": [1.0, 1.0]}))
        monkeypatch.setattr(CollapsedRescue, "_run_single_kprune_static", staticmethod(lambda *args: None))
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=alleles,
        contigsizes=lengths, collapsed_contigs=pd.DataFrame(
            {"depth": [20, 20, 10], "CN": [2, 2, 1]}, index=["first", "second", "filled"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, disable_conflict_check=False, threads=1,
    )
    rescue.filter_hypergraph()
    rescue.rescue()

    # Strict strong-conflict blocking: full-length 1.0 similarity allelic
    # conflicts must not be forcibly placed into Chr1g2/Chr1g3.
    assert "[Fallback] Rescued first" not in caplog.text
    if conflict:
        assert "Skipped 1 copy placement(s) for first due to strong allelic conflict" in caplog.text
        assert clusters.data == {
            "Chr1g1": ["first", "second", "filled"], "Chr1g2": ["target", "mate"],
            "Chr1g3": ["other", "missing"], "Chr1g4": ["unlinked"],
        }
    else:
        assert clusters.data == {
            "Chr1g1": ["first", "second", "filled"], "Chr1g2": ["target", "mate", "first", "second"],
            "Chr1g3": ["other", "missing"], "Chr1g4": ["unlinked"],
        }


def test_rescue_blocks_small_collapsed_conflicting_with_large_backbone(tmp_path, monkeypatch):
    """Regression: total_overlap_for_j accumulation must block small contig vs large backbone."""
    monkeypatch.chdir(tmp_path)
    sizes = {"small_c": 100, "big_backbone": 1000, "anchor2": 100}
    ids = {name: i for i, name in enumerate(sizes)}
    rows, cols = [], []
    for a, b, count in [("small_c", "big_backbone", 20), ("small_c", "anchor2", 15)]:
        for _ in range(count):
            edge = len(cols) // 2
            rows.extend((ids[a], ids[b]))
            cols.extend((edge, edge))
    edges = hypergraph_module.HyperEdges(
        idx=ids, row=np.array(rows), col=np.array(cols), count=np.ones(len(rows), dtype=np.uint32),
        contigsizes=sizes, mapq=[],
    )
    clusters = ClusterTable.from_dict({
        "Chr1g1": ["big_backbone"], "Chr1g2": ["anchor2", "small_c"],
    })
    alleles = SimpleNamespace(data=pd.DataFrame({1: ["small_c"], 2: ["big_backbone"], "similarity": [0.99]}))
    monkeypatch.setattr(CollapsedRescue, "_run_single_kprune_static", staticmethod(lambda *args: None))
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=alleles,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20], "CN": [2]}, index=["small_c"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, disable_conflict_check=False, threads=1,
    )
    rescue.filter_hypergraph()
    rescue.rescue()
    assert clusters.data["Chr1g1"] == ["big_backbone"]
    assert clusters.data["Chr1g2"] == ["anchor2", "small_c"]


def test_prerescue_uses_first_family_prior_local_scoring_and_conflict_check(tmp_path, monkeypatch):
    """Unplaced collapsed contigs use Round-1 prior + top-k local scoring and respect allelic conflicts."""
    monkeypatch.chdir(tmp_path)
    sizes = {"u_short": 10000}
    for i in range(60):
        sizes[f"f1_g1_{i}"] = 10000
        sizes[f"f1_g2_{i}"] = 10000
        sizes[f"f2_g1_{i}"] = 10000
    sizes["f1_g1_0"] = 1000000  # large backbone contig in Chr1g1 conflicting with u_short
    ids = {name: i for i, name in enumerate(sizes)}
    rows, cols = [], []
    # Give u_short strong local contact to one contig in Chr1g1 (conflicting) and Chr1g2 (clean),
    # diluted below 0.01 under a 60-contig whole-group mean, plus noise contacts to Chr2g1.
    for target, count in [("f1_g1_1", 5), ("f1_g2_0", 4), ("f2_g1_0", 1)]:
        for _ in range(count):
            edge = len(cols) // 2
            rows.extend((ids["u_short"], ids[target]))
            cols.extend((edge, edge))
    # Keep all backbone contigs connected inside their own groups so min_contacts=1 keeps them.
    for grp_prefix in ("f1_g1_", "f1_g2_", "f2_g1_"):
        for i in range(1, 60):
            edge = len(cols) // 2
            rows.extend((ids[f"{grp_prefix}0"], ids[f"{grp_prefix}{i}"]))
            cols.extend((edge, edge))
    edges = hypergraph_module.HyperEdges(
        idx=ids, row=np.array(rows), col=np.array(cols), count=np.ones(len(rows), dtype=np.uint32),
        contigsizes=sizes, mapq=[],
    )
    clusters = ClusterTable.from_dict({
        "Chr1g1": [f"f1_g1_{i}" for i in range(60)],
        "Chr1g2": [f"f1_g2_{i}" for i in range(60)],
        "Chr2g1": [f"f2_g1_{i}" for i in range(60)],
        "Chr2g2": [],
    })
    first_clusters = ClusterTable.from_dict({
        "Chr1": ["u_short"] + [f"f1_g1_{i}" for i in range(60)] + [f"f1_g2_{i}" for i in range(60)],
        "Chr2": [f"f2_g1_{i}" for i in range(60)],
    })
    alleles = SimpleNamespace(data=pd.DataFrame({1: ["u_short"], 2: ["f1_g1_0"], "similarity": [0.99]}))
    monkeypatch.setattr(CollapsedRescue, "_run_single_kprune_static", staticmethod(lambda *args: None))
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=alleles,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20], "CN": [1]}, index=["u_short"]),
        min_contacts=1, min_cis_weight=0, min_weight=2.0, disable_conflict_check=False,
        threads=1, first_clusters=first_clusters,
    )
    rescue.filter_hypergraph()
    rescue.rescue()
    # Chr1g1 is skipped due to allelic conflict with f1_g1_0; u_short lands cleanly in Chr1g2.
    assert "u_short" not in clusters.data["Chr1g1"]
    assert "u_short" in clusters.data["Chr1g2"]


@pytest.mark.parametrize("scipy_only", [False, True])
def test_prepared_family_matrices_match_serial_csr(monkeypatch, scipy_only):
    from scipy.sparse import csr_matrix

    if scipy_only:
        monkeypatch.setattr(hypergraph_module, "HAS_MKL", False)
        monkeypatch.setattr(collapse_module, "mkl_set_num_threads_local", None)
    names = ["shared", "a", "b", "c", "d"]
    vertices = {name: i for i, name in enumerate(names)}
    incidence = csr_matrix(np.array([
        [1, 1, 0, 1], [1, 0, 1, 0], [0, 1, 1, 0], [1, 0, 0, 1], [0, 0, 1, 1],
    ], dtype=np.float32))
    families = {
        "Z": [["shared", "a", "absent"], ["b", "shared"]],
        "single": [["d"]],
        "A": [["c", "shared"], ["d"]],
    }
    pairs = [("a", "shared"), ("shared", "c"), ("absent", "b"), ("b", "d")]
    allele_table = pd.DataFrame({1: [a for a, _ in pairs], 2: [b for _, b in pairs], "similarity": .95})
    rescue = object.__new__(CollapsedRescue)
    rescue.H, rescue.HG = incidence, hypergraph_module.HyperGraph
    rescue.threads, rescue.alleletable = 4, SimpleNamespace(data=allele_table)

    seen = []
    for family, groups, prepared in rescue._prepared_family_matrices(families, vertices):
        seen.append(family)
        if family == "single":
            assert prepared is None
            continue
        contigs = dict.fromkeys(c for group in groups for c in group)
        kept = [c for c in contigs if c in vertices]
        lookup = {c: i for i, c in enumerate(kept)}
        row, col = zip(*[(lookup[a], lookup[b]) for a, b in pairs if a in lookup and b in lookup])
        subgraph = hypergraph_module.extract_incidence_matrix2(incidence, [vertices[c] for c in kept])[0]
        expected = hypergraph_module.HyperGraph.clique_expansion_init(
            subgraph, P_allelic_idx=[list(row), list(col)], allelic_factor=0,
        )
        actual = prepared[-1]
        assert actual.shape == expected.shape
        for field in ("indptr", "indices", "data"):
            actual_values = getattr(actual, field)
            expected_values = getattr(expected, field)
            assert actual_values.dtype == expected_values.dtype
            assert actual_values.tobytes() == expected_values.tobytes()
    assert seen == list(families)


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("scipy_only", [False, True])
def test_shared_copy_uses_original_family_order(tmp_path, monkeypatch, threads, scipy_only):
    """The first family gets the last copy even if the second matrix finishes first."""
    monkeypatch.chdir(tmp_path)
    if scipy_only:
        monkeypatch.setattr(hypergraph_module, "HAS_MKL", False)
        monkeypatch.setattr(collapse_module, "mkl_set_num_threads_local", None)
    groups = {
        "Zg1": ["shared", "z1"], "Zg2": ["z2"], "Middleg1": ["solo"],
        "Ag1": ["shared", "a1"], "Ag2": ["a2", "a3"],
    }
    names = list(dict.fromkeys(c for members in groups.values() for c in members))
    vertices = {name: i for i, name in enumerate(names)}
    sizes = dict.fromkeys(names, 1000)
    rows, cols = [], []
    for name in names[1:]:
        for _ in range(12):
            edge = len(cols) // 2
            rows.extend((vertices["shared"], vertices[name]))
            cols.extend((edge, edge))
    edges = hypergraph_module.HyperEdges(
        idx=vertices, row=np.array(rows), col=np.array(cols),
        count=np.ones(len(rows), dtype=np.uint32), contigsizes=sizes, mapq=[],
    )
    clusters = ClusterTable.from_dict({key: list(value) for key, value in groups.items()})
    graph = hypergraph_module.HyperGraph(edges)
    rescue = CollapsedRescue(
        HG=graph, clustertable=clusters, contigsizes=pd.DataFrame({"length": sizes}), alleletable=None,
        collapsed_contigs=pd.DataFrame({"depth": [20], "CN": [3]}, index=["shared"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, threads=threads,
    )
    rescue.filter_hypergraph()
    original = graph.clique_expansion_init
    second_finished = Event()
    finish_order = []

    def build_family_matrix(matrix, **kwargs):
        if threads > 1 and matrix.shape[0] == 3:
            assert second_finished.wait(timeout=10), "Expected the two family matrix builds to overlap"
        result = original(matrix, **kwargs)
        finish_order.append(matrix.shape[0])
        if matrix.shape[0] == 4:
            second_finished.set()
        return result

    monkeypatch.setattr(graph, "clique_expansion_init", build_family_matrix)
    rescue.rescue()
    assert finish_order == ([3, 4] if threads == 1 else [4, 3])
    expected = {**groups, "Zg2": ["z2", "shared"]}
    assert list(clusters.data.items()) == list(expected.items())


class EmptyHyperGraph:
    nodes = np.array([], dtype=object)

    @staticmethod
    def incidence_matrix(min_contacts):
        return np.empty((0, 0))


@pytest.mark.parametrize("cn,fixed,expected", [(2, False, {"linkg2", "linkg7"}),
                                               (3, False, {"linkg2", "linkg7", "linkg11"}),
                                               (4, True, {"linkg2", "linkg7"})])
def test_preplaced_copies_share_one_vertex_and_obey_total_cn(tmp_path, monkeypatch, cn, fixed, expected):
    monkeypatch.chdir(tmp_path)
    names = ["shared", "a", "b", "c", "d"]
    rows, cols = [], []
    for i, contacts in enumerate((30, 20, 40, 10), 1):
        for _ in range(contacts):
            edge = len(cols) // 2
            rows.extend([0, i])
            cols.extend([edge, edge])
    sizes = dict.fromkeys(names, 1000)
    edges = hypergraph_module.HyperEdges(
        idx=dict(zip(names, range(len(names)))), row=np.array(rows), col=np.array(cols),
        count=np.ones(len(rows), dtype=np.uint32), contigsizes=sizes, mapq=[])
    groups = {"linkg2": ["shared", "a"], "linkg7": ["shared", "b"],
              "linkg11": ["c"], "linkg20": ["d"]}
    clusters = ClusterTable.from_dict(groups)
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=None,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20], "CN": [cn]}, index=["shared"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, threads=1,
        fixed_assignments={"shared": ["linkg2", "linkg7"]} if fixed else None)
    rescue.filter_hypergraph()
    rescue.rescue()
    assert clusters.data.keys() == groups.keys()
    assert {g for g, nodes in clusters.data.items() if "shared" in nodes} == expected
    assert all(nodes.count("shared") <= 1 for nodes in clusters.data.values())


@pytest.mark.parametrize("already_placed", [True, False])
def test_rescue_cannot_add_alleles_to_protected_targets(tmp_path, monkeypatch, already_placed):
    from scipy.sparse import csr_matrix
    from cphasing.collapse import ContactEvidence

    monkeypatch.chdir(tmp_path)
    names = ["fixed", "a", "mate", "b"]
    rows, cols = [], []
    for first, second, contacts in [(0, 1, 30), (2, 0, 50), (2, 1, 40), (2, 3, 10)]:
        for _ in range(contacts):
            edge = len(cols) // 2
            rows.extend([first, second])
            cols.extend([edge, edge])
    sizes = dict.fromkeys(names, 1000)
    edges = hypergraph_module.HyperEdges(
        idx=dict(zip(names, range(len(names)))), row=np.array(rows), col=np.array(cols),
        count=np.ones(len(rows), dtype=np.uint32), contigsizes=sizes, mapq=[])
    groups = {"linkg2": ["fixed", "a"], "linkg7": ["b"] + (["mate"] if already_placed else [])}
    clusters = ClusterTable.from_dict(groups)
    evidence = ContactEvidence(names, sizes, {s: csr_matrix(np.ones((4, 4))) for s in ("fit", "heldout")},
                               {s: np.ones(4) for s in ("fit", "heldout")},
                               {"fixed": {"mate"}, "mate": {"fixed"}})
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=None,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20], "CN": [2]}, index=["mate"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, threads=1,
        disable_conflict_check=True, joint_evidence=evidence,
        fixed_assignments={"fixed": ["linkg2"]})
    rescue.filter_hypergraph()
    rescue.rescue()
    assert "mate" not in clusters.data["linkg2"]
    assert "mate" in clusters.data["linkg7"]


def test_single_haplotype_families_keep_names_and_do_not_rescue_across_families(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    sizes = {"a": 1000, "b": 1000}
    edges = hypergraph_module.HyperEdges(idx={"a": 0, "b": 1}, row=np.array([0, 1]),
                                          col=np.array([0, 0]), count=np.ones(2), contigsizes=sizes, mapq=[])
    groups = {"alphag7": ["a"], "betag9": ["b"]}
    clusters = ClusterTable.from_dict(groups)
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=None,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20], "CN": [2]}, index=["a"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, threads=1)
    rescue.filter_hypergraph()
    rescue.rescue()
    assert clusters.data == groups


@pytest.mark.parametrize("min_contacts,min_cis_weight", [(5, 0), (1, 10)])
@pytest.mark.parametrize("unphased", [False, True])
def test_rescue_preserves_members_excluded_from_rescue_graph(
    tmp_path, monkeypatch, min_contacts, min_cis_weight, unphased,
):
    monkeypatch.chdir(tmp_path)
    names = ["weak", "collapsed", "a", "b", "c", "isolated", "unplaced"]
    rows, cols = [], []
    for first, second, contacts in [(0, 2, 1), (1, 2, 30), (1, 3, 20),
                                     (1, 4, 15), (2, 3, 100), (6, 2, 1)]:
        for _ in range(contacts):
            edge = len(cols) // 2
            rows.extend([first, second])
            cols.extend([edge, edge])
    sizes = dict.fromkeys(names, 1000)
    edges = hypergraph_module.HyperEdges(
        idx=dict(zip(names, range(len(names)))), row=np.array(rows), col=np.array(cols),
        count=np.ones(len(rows), dtype=np.uint32), contigsizes=sizes,
        mapq=np.array([], dtype=np.int8),
    )
    group_names = [f"Chr{i}" if unphased else f"Chr1g{i}" for i in range(1, 5)]
    original = dict(zip(group_names, [["weak", "collapsed", "a"], ["b"], ["c"], ["isolated"]]))
    clusters = ClusterTable.from_dict({name: list(members) for name, members in original.items()})
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=None,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20, 30], "CN": [2, 3]},
                                       index=["weak", "collapsed"]),
        min_contacts=min_contacts, min_cis_weight=min_cis_weight,
        min_weight=0.1, threads=1,
    )
    rescue.filter_hypergraph()
    assert "weak" not in rescue.vertices_idx
    assert "isolated" not in rescue.vertices_idx
    rescue.rescue()

    for group, members in original.items():
        assert clusters.data[group][:len(members)] == members
    assert {g for g, members in clusters.data.items() if "weak" in members} == {group_names[0]}
    assert {g for g, members in clusters.data.items() if "collapsed" in members} == set(group_names[:3])
    assert all("unplaced" not in members for members in clusters.data.values())
    assert (tmp_path / "collapsed.rescue.contigs.list").read_text().splitlines() == [
        "collapsed\tcollapsed_d2", "collapsed\tcollapsed_d3",
    ]


class EmptyClusterTable:
    data = {}


@pytest.mark.parametrize("threads", [1, 2])
def test_rescue_kprune_uses_current_stage_paths_with_reused_workers(
    tmp_path, monkeypatch, threads,
):
    previous_stage = tmp_path / "2.prepare"
    current_stage = tmp_path / "3.hyperpartition"
    previous_stage.mkdir()
    current_stage.mkdir()
    monkeypatch.chdir(current_stage)
    names = ["a", "b", "c", "d"]
    sizes = dict.fromkeys(names, 1000)
    edges = hypergraph_module.HyperEdges(
        idx=dict(zip(names, range(len(names)))), row=np.arange(4),
        col=np.array([0, 0, 1, 1]), count=np.ones(4),
        contigsizes=sizes, mapq=[],
    )
    groups = {"Chr1g1": ["a"], "Chr1g2": ["b"],
              "Chr2g1": ["c"], "Chr2g2": ["d"]}
    clusters = ClusterTable.from_dict(groups)
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters,
        alleletable=SimpleNamespace(data=pd.DataFrame(
            {1: ["a", "c"], 2: ["b", "d"], "similarity": [.99, .99]})),
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"CN": [1, 1]}, index=["a", "c"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, threads=threads,
    )
    original_worker = CollapsedRescue._run_single_kprune_static

    def fake_kprune(command, log):
        # Exercise real worker input writes and log creation without running Rust.
        for name in (command[2], command[3], command[8]):
            assert Path(name).is_file()
        Path(command[4]).write_text("")  # A valid result with no pruned contacts.
        Path(log).write_text(str(Path.cwd()))
        return 0

    def run_worker(*args):
        # Cloudpickle can give the saved function its own globals dictionary.
        with patch.dict(original_worker.__globals__, run_cmd=fake_kprune):
            return original_worker(*args)

    monkeypatch.setattr(CollapsedRescue, "_run_single_kprune_static", staticmethod(run_worker))
    # Reuse workers started in an earlier stage after the parent changes directory.
    monkeypatch.chdir(previous_stage)
    with Parallel(n_jobs=threads, backend=PolarsLimitedLokyBackend(),
                  initializer=os.chdir, initargs=(str(previous_stage),)) as workers:
        assert workers(delayed(os.getcwd)() for _ in range(threads)) == [str(previous_stage)] * threads
        monkeypatch.chdir(current_stage)
        monkeypatch.setattr(collapse_module, "Parallel", lambda **kwargs: workers)
        rescue.rescue()

    expected_cwd = current_stage if threads == 1 else previous_stage
    for family in ("Chr1", "Chr2"):
        assert (current_stage / "logs" / f"collapsed.kprune.{family}.log").read_text() == str(expected_cwd)
    assert ClusterTable(current_stage / "collapsed.rescue.clusters.txt").data == groups
    assert not (current_stage / "collapsed_kprune_workdir").exists()
    assert list(previous_stage.iterdir()) == []


def test_rescue_rejects_non_positive_threads(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    with pytest.raises(ValueError, match="threads must be greater than or equal to 1"):
        CollapsedRescue(
            HG=EmptyHyperGraph(),
            clustertable=EmptyClusterTable(),
            alleletable=None,
            contigsizes=pd.DataFrame({"length": []}),
            collapsed_contigs=pd.DataFrame({"CN": []}),
            threads=0,
        )


def test_rescue_rejects_cluster_table_without_groups(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    rescue = CollapsedRescue(
        HG=EmptyHyperGraph(),
        clustertable=EmptyClusterTable(),
        alleletable=None,
        contigsizes=pd.DataFrame({"length": []}),
        collapsed_contigs=pd.DataFrame({"CN": []}),
        threads=1,
    )

    with pytest.raises(ValueError, match="cluster table contains no groups"):
        rescue.rescue()

    assert not (tmp_path / "collapsed_kprune_workdir").exists()


def test_rescue_cli_rejects_non_positive_threads(tmp_path):
    inputs = []
    for name in ("graph.hg", "contigsizes", "clusters.txt", "collapsed.tsv"):
        path = tmp_path / name
        path.write_text("")
        inputs.append(str(path))

    result = CliRunner().invoke(
        cli_module.rescue,
        [*inputs, "--threads", "0"],
    )

    assert result.exit_code == 2
    assert "0 is not in the range x>=1" in result.output


def test_rescue_cli_forwards_threads(tmp_path, monkeypatch):
    captured = {}

    class EncodedHyperGraph:
        @staticmethod
        def to_numpy():
            return None

    class FakeHyperGraph:
        def __init__(self, edges, min_quality):
            self.edges = edges
            self.min_quality = min_quality

    class FakeCollapsedRescue:
        def __init__(self, **kwargs):
            captured.update(kwargs)

        @staticmethod
        def filter_hypergraph():
            return None

        @staticmethod
        def rescue():
            return None

    hypergraph = tmp_path / "graph.hg"
    contigsizes = tmp_path / "contigsizes"
    clusters = tmp_path / "clusters.txt"
    collapsed = tmp_path / "collapsed.tsv"
    hypergraph.write_bytes(b"placeholder")
    contigsizes.write_text("ctg1\t100\n")
    clusters.write_text("Chr1g1\t1\tctg1\n")
    collapsed.write_text("ctg1\t20\t2\n")

    monkeypatch.setattr("msgspec.msgpack.decode", lambda *args, **kwargs: EncodedHyperGraph())
    monkeypatch.setattr(hypergraph_module, "HyperGraph", FakeHyperGraph)
    monkeypatch.setattr(collapse_module, "CollapsedRescue", FakeCollapsedRescue)

    cli_module.rescue.callback(
        hypergraph=str(hypergraph),
        contigsizes=str(contigsizes),
        clustertable=str(clusters),
        collapsed_contigs=str(collapsed),
        pairs=False,
        porec=False,
        ploidy=2,
        min_quality=1,
        alleletable=None,
        allelic_similarity=0.85,
        min_contacts=5,
        min_weight=2,
        min_cis_weight=20,
        only_rescue_unplaced=False,
        disable_conflict_check=False,
        use_cn=False,
        cn_offset=0,
        threads=7,
        joint_rescue=False,
    )

    assert captured["threads"] == 7


def test_rescue_uses_cn_info_without_rescaling_hypergraph(tmp_path, monkeypatch):
    captured = {}

    class EncodedHyperGraph:
        count = np.array([1, 1], dtype=np.uint32)

        @staticmethod
        def to_numpy():
            return None

    class FakeExtractor:
        def __init__(self, *args, **kwargs):
            self.edges = EncodedHyperGraph()

    class FakeHyperGraph:
        def __init__(self, edges, min_quality):
            np.testing.assert_array_equal(edges.count, [1, 1])

    class FakeCollapsedRescue:
        def __init__(self, **kwargs):
            captured.update(kwargs)

        filter_hypergraph = staticmethod(lambda: None)
        rescue = staticmethod(lambda: None)

    pairs = tmp_path / "input.pairs.pqs"
    pairs.mkdir()
    (pairs / "cn.info").write_text("ctg1\t2\n")
    contigsizes = tmp_path / "contigsizes"
    clusters = tmp_path / "clusters.txt"
    collapsed = tmp_path / "collapsed.tsv"
    contigsizes.write_text("ctg1\t100\n")
    clusters.write_text("Chr1g1\t1\tctg1\n")
    collapsed.write_text("ctg1\t20\t1\n")

    monkeypatch.setattr("cphasing.utilities.needs_cache_rebuild", lambda *args: True)
    monkeypatch.setattr("cphasing.hypergraph.Extractor", FakeExtractor)
    monkeypatch.setattr(hypergraph_module, "HyperGraph", FakeHyperGraph)
    monkeypatch.setattr(collapse_module, "CollapsedRescue", FakeCollapsedRescue)

    cli_module.rescue.callback(
        hypergraph=str(pairs),
        contigsizes=str(contigsizes),
        clustertable=str(clusters),
        collapsed_contigs=str(collapsed),
        pairs=True,
        porec=False,
        ploidy=4,
        min_quality=1,
        alleletable=None,
        allelic_similarity=0.85,
        min_contacts=5,
        min_weight=2,
        min_cis_weight=20,
        only_rescue_unplaced=False,
        disable_conflict_check=False,
        use_cn=True,
        cn_offset=0,
        threads=1,
        joint_rescue=False,
    )

    assert captured["collapsed_contigs"].loc["ctg1", "CN"] == 2


def test_joint_finalizer_runs_before_cluster_and_duplicate_export(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    names = ["collapsed", "a", "b"]
    rows, cols = [], []
    for target, contacts in [(1, 10), (2, 40)]:
        for _ in range(contacts):
            edge = len(cols) // 2
            rows.extend([0, target])
            cols.extend([edge, edge])
    sizes = dict.fromkeys(names, 1000)
    edges = hypergraph_module.HyperEdges(
        idx=dict(zip(names, range(len(names)))), row=np.array(rows), col=np.array(cols),
        count=np.ones(len(rows), dtype=np.uint32), contigsizes=sizes, mapq=np.array([], dtype=np.int8))
    original = {"Chr1g1": ["collapsed", "a"], "Chr1g2": ["b"]}
    clusters = ClusterTable.from_dict({g: list(ns) for g, ns in original.items()})
    marker = object()

    def finalize(anchors, proposals, evidence, cn, output_dir, max_groups=0):
        assert anchors == original and evidence is marker and cn == {"collapsed": 2}
        assert max_groups == 3
        assert "collapsed" in proposals["Chr1g2"]
        proposals["Chr1g2"].remove("collapsed")
        proposals["Chr1g3"] = ["collapsed"]
        return proposals

    monkeypatch.setattr("cphasing.collapse.apply_joint_rescue", finalize)
    rescue = CollapsedRescue(HG=hypergraph_module.HyperGraph(edges), clustertable=clusters,
        alleletable=None, contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20], "CN": [2]}, index=["collapsed"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, threads=1, joint_evidence=marker,
        joint_max_groups=3)
    rescue.filter_hypergraph()
    rescue.rescue()
    assert clusters.data["Chr1g2"] == ["b"] and clusters.data["Chr1g3"] == ["collapsed"]
    assert ClusterTable("collapsed.rescue.clusters.txt").data == clusters.data
    assert (tmp_path / "collapsed.rescue.contigs.list").read_text().splitlines() == ["collapsed\tcollapsed_d2"]


def test_rescue_allows_low_coverage_repeat_blocks_true_and_tiled_conflicts(tmp_path, monkeypatch):
    """Real minimizer coverage (mzShared/mz) distinguishes small local repeats from >50% alleles."""
    monkeypatch.chdir(tmp_path)
    sizes = {
        "rep_coll": 1000, "full_coll": 1000,
        "a1": 1000, "b_rep": 5000, "b_full": 5000, "b_anchor": 1000,
        "c_tile1": 1000, "c_tile2": 1000,
    }
    ids = {name: i for i, name in enumerate(sizes)}
    rows, cols = [], []
    # Keep all contigs linked inside Chr1g1..g3 and give both collapsed contigs contacts to Chr1g2/Chr1g3
    for a, b, count in [
        ("rep_coll", "a1", 25), ("rep_coll", "b_anchor", 30), ("rep_coll", "c_tile1", 5),
        ("full_coll", "a1", 25), ("full_coll", "b_anchor", 30), ("full_coll", "c_tile1", 20),
        ("b_rep", "b_anchor", 10), ("b_full", "b_anchor", 10), ("c_tile1", "c_tile2", 10),
    ]:
        for _ in range(count):
            edge = len(cols) // 2
            rows.extend((ids[a], ids[b]))
            cols.extend((edge, edge))
    edges = hypergraph_module.HyperEdges(
        idx=ids, row=np.array(rows), col=np.array(cols), count=np.ones(len(rows), dtype=np.uint32),
        contigsizes=sizes, mapq=[],
    )
    clusters = ClusterTable.from_dict({
        "Chr1g1": ["a1", "rep_coll", "full_coll"],
        "Chr1g2": ["b_rep", "b_full", "b_anchor"],
        "Chr1g3": ["c_tile1", "c_tile2"],
    })
    # rep_coll vs b_rep: sim=0.96, but only 600/10000 = 6% minimizer coverage -> MUST NOT block!
    # full_coll vs b_full: sim=0.96, 6000/10000 = 60% -> MUST block!
    # full_coll vs c_tile1 & c_tile2: 35% + 25% = 60% tiled coverage -> MUST block!
    # Also verify <5% noise hits across many contigs do not accumulate in _check_allelic_conflict.
    alleles = SimpleNamespace(data=pd.DataFrame({
        1: ["rep_coll", "full_coll", "full_coll", "full_coll"],
        2: ["b_rep", "b_full", "c_tile1", "c_tile2"],
        "mz1": [10000, 10000, 10000, 10000],
        "mz2": [50000, 50000, 10000, 10000],
        "mzShared": [600, 6000, 3500, 2500],
        "similarity": [0.96, 0.96, 0.96, 0.96],
    }))
    monkeypatch.setattr(CollapsedRescue, "_run_single_kprune_static", staticmethod(lambda *args: None))
    rescue = CollapsedRescue(
        HG=hypergraph_module.HyperGraph(edges), clustertable=clusters, alleletable=alleles,
        contigsizes=pd.DataFrame({"length": sizes}),
        collapsed_contigs=pd.DataFrame({"depth": [20, 20], "CN": [2, 2]}, index=["rep_coll", "full_coll"]),
        min_contacts=1, min_cis_weight=0, min_weight=.1, disable_conflict_check=False, threads=1,
    )
    rescue.filter_hypergraph()
    rescue.rescue()

    assert "rep_coll" in clusters.data["Chr1g2"]
    assert "full_coll" not in clusters.data["Chr1g2"]
    assert "full_coll" not in clusters.data["Chr1g3"]

    tiny_alleles = {f"m{i}": (0.98, 0.03, 0.03) for i in range(25)}
    has_conflict, cov_sum = CollapsedRescue._check_allelic_conflict(
        1000, list(tiny_alleles.keys()), tiny_alleles, lambda _: 1000.0, 0.85
    )
    assert not has_conflict
    assert cov_sum == 0.0

