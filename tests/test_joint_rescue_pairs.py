import json
from collections import Counter
from pathlib import Path
from threading import Lock

import numpy as np
import polars as pl
import pytest

from cphasing.collapse import (
    PAIRS_RECIPE, RECIPE, prepare_evidence, prepare_evidence_and_hypergraph, split_ids,
)


def make_pairs(path, *, with_mapq=True, id_column="read_idx", empty=False):
    path.mkdir()
    sizes = dict.fromkeys("abc", 10_000_000)
    frame = pl.DataFrame(dict(
        chrom1=list("abaabaab"), chrom2=list("baccacbb"),
        pos1=[100, 100, 100, 100, 100, 5_000_000, 100, 100],
        pos2=[200]*8, strand1=["+"]*8, strand2=["-"]*8,
        mapq=[60, 60, 0, 255, 20, 60, 1, 5],
    )).with_columns(pl.col("chrom1", "chrom2").cast(pl.Categorical))
    if id_column:
        # Legacy IDs can be strings, duplicated, or local to each shard.
        frame = frame.with_columns(pl.Series(id_column, [str(i % 4) for i in range(8)]))
    if not with_mapq:
        frame = frame.drop("mapq")
    if empty:
        frame = frame.head(0)
    for quality in ("q0", "q1"):
        (path / quality).mkdir()
        for name, chunk in zip(("2", "10"), (frame.head(4), frame.slice(4))):
            if quality == "q1" and with_mapq:
                chunk = chunk.filter(pl.col("mapq") >= 1)
            if quality == "q1" and not with_mapq:
                continue  # Legacy archives can leave q1 empty without MAPQ.
            chunk.write_parquet(path / quality / f"{name}.parquet")
    columns = [c for c in frame.columns if c != id_column] + ["read_idx"]
    (path / "_metadata").write_text(repr(dict(
        is_pqs=True, format="pairs", is_with_mapq=with_mapq, columns=columns, schema={},
    )))
    (path / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in sizes.items()))
    return sizes, frame


def count_reads(monkeypatch):
    reads, lock = Counter(), Lock()
    original = pl.read_parquet

    def read(path, *args, **kwargs):
        with lock:
            reads[Path(path)] += 1
        return original(path, *args, **kwargs)

    monkeypatch.setattr(pl, "read_parquet", read)
    return reads


@pytest.mark.parametrize("with_mapq", [False, True])
def test_input_only_contigs_keep_zero_pair_evidence(tmp_path, with_mapq):
    source = tmp_path / "input.pairs.pqs"
    sizes, _ = make_pairs(source, with_mapq=with_mapq)
    baseline = prepare_evidence(source, sizes, None, tmp_path / "baseline")
    sizes = dict(sizes, unaligned=1000)
    evidence = prepare_evidence(source, sizes, None, tmp_path / "joint")
    assert set(evidence.names) == set(sizes)
    index = evidence.index["unaligned"]
    for split in ("fit", "heldout"):
        assert evidence.matrices[split].getrow(index).nnz == 0
        assert evidence.matrices[split].getcol(index).nnz == 0
        assert evidence.raw_exposure[split][index] == 0
        np.testing.assert_array_equal(evidence.contact(baseline.names, baseline.names, split),
                                      baseline.matrices[split].toarray())


@pytest.mark.parametrize("with_mapq", [True, False])
@pytest.mark.parametrize("id_column", ["read_idx", "read_id", None])
def test_pair_weights_exposure_and_stable_split(tmp_path, with_mapq, id_column):
    source = tmp_path / "input.pairs.pqs"
    sizes, frame = make_pairs(source, with_mapq=with_mapq, id_column=id_column)
    evidence = prepare_evidence(source, sizes, None, tmp_path / "joint")
    expected = {split: np.zeros((3, 3)) for split in ("fit", "heldout")}
    exposure = {split: np.zeros(3, dtype=int) for split in expected}
    records = frame.filter(pl.col("mapq") >= 1) if with_mapq else frame
    index = {n: i for i, n in enumerate(sizes)}
    retained = observations = 0
    for ordinal, row in enumerate(records.iter_rows(named=True)):
        if with_mapq and row["mapq"] == 255:
            continue
        retained += 1
        split = "heldout" if split_ids([ordinal])[0] else "fit"
        a, b = index[row["chrom1"]], index[row["chrom2"]]
        exposure[split][list({a, b})] += 1
        if a != b:
            expected[split][a, b] += 1
            expected[split][b, a] += 1
            observations += 1
    metadata = json.loads((tmp_path / "joint/evidence/metadata.json").read_text())
    for split in expected:
        np.testing.assert_array_equal(evidence.matrices[split].toarray(), expected[split])
        np.testing.assert_array_equal(metadata["exposure"][split], exposure[split])
    manifest = json.loads((tmp_path / "joint/evidence/manifest.json").read_text())
    assert manifest["contact_recipe"] == PAIRS_RECIPE
    assert manifest["statistics"] == dict(source_pairs=len(records), retained_pairs=retained,
                                          undirected_observations=observations)


def edge_records(edges):
    return sorted(zip(edges.col, edges.row, edges.count,
                      edges.mapq if len(edges.mapq) else [None]*len(edges.col)))


@pytest.mark.parametrize("quality", [0, 1, 10])
@pytest.mark.parametrize("threads", [1, 2])
def test_shared_pair_loader_reads_once_and_preserves_graph_filters(tmp_path, monkeypatch, quality, threads):
    from cphasing.hypergraph import Extractor

    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.pairs.pqs"
    sizes, _ = make_pairs(source)
    idx = {n: i for i, n in enumerate(sizes)}
    original = Extractor(source, idx, sizes, min_quality=quality, threads=1).edges
    reference = prepare_evidence(source, sizes, None, tmp_path / "reference")
    reads = count_reads(monkeypatch)
    evidence, graph = prepare_evidence_and_hypergraph(
        source, sizes, None, tmp_path / "joint", idx, min_quality=quality, threads=threads)
    assert edge_records(graph) == edge_records(original)
    for split in ("fit", "heldout"):
        assert (reference.matrices[split] != evidence.matrices[split]).nnz == 0
    expected = {p: 1 for p in (source / "q1").glob("*.parquet")}
    if quality == 0:
        expected.update({p: 1 for p in (source / "q0").glob("*.parquet")})
    assert reads == expected


def test_pairs_without_mapq_use_q0_and_do_not_invent_quality(tmp_path, monkeypatch):
    from cphasing.hypergraph import Extractor

    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.pairs.pqs"
    sizes, _ = make_pairs(source, with_mapq=False, id_column=None)
    idx = {n: i for i, n in enumerate(sizes)}
    original = Extractor(source, idx, sizes, min_quality=10, threads=1).edges
    reads = count_reads(monkeypatch)
    evidence, graph = prepare_evidence_and_hypergraph(
        source, sizes, None, tmp_path / "joint", idx, min_quality=10, threads=2)
    assert len(graph.mapq) == 0
    assert edge_records(graph) == edge_records(original)
    assert reads == {p: 1 for p in (source / "q0").glob("*.parquet")}
    assert sum(m.nnz for m in evidence.matrices.values()) > 0


@pytest.mark.parametrize("evidence_cached", [False, True])
def test_pairs_cli_reuses_cached_graph(tmp_path, monkeypatch, evidence_cached):
    from click.testing import CliRunner
    from cphasing import cli, collapse
    from cphasing.hypergraph import Extractor

    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.pairs.pqs"
    sizes, _ = make_pairs(source)
    Extractor(source, {n: i for i, n in enumerate(sizes)}, sizes, threads=1).save("input.pairs.q1.hg")
    if evidence_cached:
        prepare_evidence(source, sizes, None, "collapsed.rescue.joint")
    Path("clusters.txt").write_text("Chr1g1\t1\ta\n")
    Path("collapsed.tsv").write_text("a\t20\t2\n")
    monkeypatch.setattr("cphasing.utilities.needs_cache_rebuild", lambda *a: False)
    monkeypatch.setattr("cphasing.hypergraph.Extractor", lambda *a, **k: pytest.fail("Unexpected graph rebuild"))
    monkeypatch.setattr(collapse.CollapsedRescue, "filter_hypergraph", lambda self: None)
    monkeypatch.setattr(collapse.CollapsedRescue, "rescue", lambda self: None)
    reads = count_reads(monkeypatch)
    result = CliRunner().invoke(cli.rescue, [str(source), str(source / "_contigsizes"),
                                             "clusters.txt", "collapsed.tsv", "--pairs",
        *(["--joint-rescue-evidence", "collapsed.rescue.joint/evidence"] if evidence_cached else [])])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert reads == ({} if evidence_cached else {p: 1 for p in (source / "q1").glob("*.parquet")})
    if not evidence_cached:
        assert not (tmp_path / "collapsed.rescue.joint/evidence").exists()
        audit = json.loads((tmp_path / "collapsed.rescue.joint/evidence_source.json").read_text())
        assert audit["storage"] == "memory"



@pytest.mark.parametrize("flags,enabled", [([], True), (["--joint-rescue"], True), (["--no-joint-rescue"], False)])
def test_pairs_cli_defaults_to_joint_and_can_disable(tmp_path, monkeypatch, flags, enabled):
    from click.testing import CliRunner
    from cphasing import cli, collapse
    from cphasing.collapse import ContactEvidence

    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.pairs.pqs"
    make_pairs(source)
    Path("clusters.txt").write_text("Chr1g1\t1\ta\n")
    Path("collapsed.tsv").write_text("a\t20\t2\n")
    captured = {}

    class Rescue:
        def __init__(self, **kwargs):
            captured.update(kwargs)
        def filter_hypergraph(self):
            pass
        def rescue(self):
            pass

    monkeypatch.setattr("cphasing.utilities.needs_cache_rebuild", lambda *a: True)
    monkeypatch.setattr(collapse, "CollapsedRescue", Rescue)
    reads = count_reads(monkeypatch)
    result = CliRunner().invoke(cli.rescue, [str(source), str(source / "_contigsizes"),
        "clusters.txt", "collapsed.tsv", "--pairs", "-t", "1", *flags])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert isinstance(captured["joint_evidence"], ContactEvidence) == enabled
    if enabled:
        assert reads == {p: 1 for p in (source / "q1").glob("*.parquet")}


def test_pairs_cache_is_reused_and_cannot_masquerade_as_porec(tmp_path, monkeypatch):
    source = tmp_path / "input.pairs.pqs"
    sizes, _ = make_pairs(source)
    prepare_evidence(source, sizes, None, tmp_path / "joint")
    monkeypatch.setattr(pl, "read_parquet", lambda *a, **k: pytest.fail("Unexpected reread"))
    prepare_evidence(source, sizes, None, tmp_path / "joint")
    manifest_path = tmp_path / "joint/evidence/manifest.json"
    manifest = json.loads(manifest_path.read_text())
    manifest["contact_recipe"] = RECIPE
    manifest_path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="Unrecognized.*recipe"):
        prepare_evidence(source, sizes, None, tmp_path / "joint")


def test_empty_pairs_shards(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.pairs.pqs"
    sizes, _ = make_pairs(source, empty=True)
    evidence, graph = prepare_evidence_and_hypergraph(
        source, sizes, None, tmp_path / "joint", {n: i for i, n in enumerate(sizes)}, threads=1)
    assert len(graph.row) == 0
    assert all(matrix.nnz == 0 for matrix in evidence.matrices.values())
