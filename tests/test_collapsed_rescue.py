import os
from pathlib import Path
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
