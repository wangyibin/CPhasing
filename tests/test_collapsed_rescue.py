import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from cphasing import cli as cli_module
from cphasing import collapse as collapse_module
from cphasing.algorithms import hypergraph as hypergraph_module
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


class EmptyHyperGraph:
    nodes = np.array([], dtype=object)

    @staticmethod
    def incidence_matrix(min_contacts):
        return np.empty((0, 0))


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

    monkeypatch.setattr("cphasing.collapse_joint.apply_joint_rescue", finalize)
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
