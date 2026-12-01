import json
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np
import polars as pl
from polars.testing import assert_frame_equal, assert_series_equal
import pytest
from scipy.sparse import coo_matrix, csc_matrix, csr_matrix, triu

from cphasing.collapse import (
    COLUMNS, RescueTimings, _previous_read_end, _strict_upper_csr, clean, load_conflicts, mark_ids, molecule_incidence, prepare_evidence,
    prepare_evidence_and_hypergraph, project_molecules, split_ids, validate_source,
)


def make_pqs(path, *, scope="global", complete=True, frames=None):
    path.mkdir()
    sizes = {"a": 3_000_000, "b": 3_000_000, "c": 3_000_000}
    if frames is None:
        frames = [pl.DataFrame(dict(
            read_idx=[0, 0, 0, 1, 1, 1], chrom=["a", "b", "c", "a", "a", "b"],
            start=[0, 0, 0, 0, 100, 0], end=[90, 90, 90, 90, 190, 90],
            read_start=[0, 100, 200, 0, 100, 200], read_end=[90, 190, 290, 90, 190, 290],
            mapping_quality=[60]*6, filter_reason=["pass"]*6,
        ))]
    for quality in ("q0", "q1"):
        (path / quality).mkdir()
        for i, frame in enumerate(frames):
            frame.with_columns(pl.col("chrom").cast(pl.Categorical)).write_parquet(path / quality / f"{i}.parquet")
    (path / "_metadata").write_text(repr(dict(
        is_pqs=True, format="concat", is_with_mapq=True, complete_groups=complete,
        read_idx_scope=scope, columns=COLUMNS, schema={},
    )))
    (path / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in sizes.items()))
    return sizes


def test_whole_molecule_counts_unique_contigs_and_fractional_edges(tmp_path):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source)
    e = prepare_evidence(source, sizes, None, tmp_path / "joint")
    total = (e.matrices["fit"] + e.matrices["heldout"]).toarray()
    np.testing.assert_allclose(total, [[0, 1.5, .5], [1.5, 0, .5], [.5, .5, 0]])
    metadata = json.loads((tmp_path / "joint/evidence/metadata.json").read_text())
    np.testing.assert_array_equal(np.array(metadata["exposure"]["fit"])+metadata["exposure"]["heldout"], [2, 2, 1])
    assert split_ids(np.array([0, 1])).tolist() == [True, True]
    assert (tmp_path / "joint/evidence_source.json").is_file()


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("reverse", [False, True])
def test_reassignment_windows_keep_complete_molecules_and_deduplicate_sources(tmp_path, reverse, threads):
    from cphasing.collapse import reassignment_windows

    rows = []
    def alignment(read, node, start, read_start, quality=60, reason="pass"):
        rows.append(dict(read_idx=read, chrom=node, start=start, end=start+90,
                         read_start=read_start, read_end=read_start+90,
                         mapping_quality=quality, filter_reason=reason))
    # Several fragments in the same source window / anchor contribute only once.
    for node, start, read_start in [("a", 0, 0), ("a", 200, 100),
                                   ("b", 0, 200), ("b", 200, 300)]:
        alignment(0, node, start, read_start)
    rows.append(dict(rows[-1]))  # Exact repeated alignment is also deduplicated.
    alignment(1, "a", 20000, 0)
    alignment(1, "b", 0, 100)
    alignment(1, "c", 0, 150)  # Non-anchor overlap must reject the whole molecule.
    alignment(2, "a", 9960, 0)  # midpoint 10005 -> window 1
    alignment(2, "b", 0, 100)
    alignment(3, "a", 30000, 0, quality=255)
    alignment(3, "b", 0, 100)
    alignment(4, "a", 30000, 0)
    alignment(4, "b", 0, 100, reason="fail")
    alignment(4, "c", 0, 200)
    alignment(5, "a", 30000, 0)
    alignment(5, "b", 0, 100, quality=0)
    alignment(5, "c", 0, 200)
    alignment(6, "a", 3000490, 0)  # Invalid midpoint shares the terminal partial bin.
    alignment(6, "a", 3000200, 100)
    alignment(6, "b", 0, 200)
    source = tmp_path / "windows.concat.pqs"
    ordered = rows[::-1] if reverse else rows
    sizes = make_pqs(source, frames=[pl.DataFrame([r for r in ordered if r["read_idx"] % 2 == i])
                                     for i in range(2)])
    sizes["a"] = 3000500
    (source / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in sizes.items()))
    counts = reassignment_windows(source, sizes, ["a"], {"a": "self", "b": "target"},
                                  ["self", "target"], threads=threads)["a"]
    assert counts[0, 1] == counts[1, 1] == 1
    assert counts[300, 1] == 1
    assert counts.sum() == 3
    assert counts[:, 0].sum() == 0


def incidence_frame(rows, read_dtype=pl.UInt64, chrom_dtype=pl.String):
    return pl.DataFrame(rows, schema={"read_idx": read_dtype, "chrom": chrom_dtype,
                                      "mapping_quality": pl.UInt8}, orient="row")


@pytest.mark.parametrize("lazy_lookup", [False, True])
def test_molecule_incidence_preserves_ids_and_binary_csr(lazy_lookup):
    index = {"third": 2, "left": 0, "unused": 3, "right": 1}
    lookup = pl.DataFrame({"chrom": list(index), "chrom_idx": list(index.values())})
    large = 2**63 + 7
    rows = [(large, "third", 1), (2, "right", 55), (large, "left", 15),
            (large, "third", 60), (2, "third", 60), (50, "left", 4)]
    H, ids = molecule_incidence(incidence_frame(rows), index, dict.fromkeys(index, 100),
                                lookup.lazy() if lazy_lookup else lookup)
    assert ids.dtype == np.uint64 and ids.tolist() == [2, 50, large]
    assert H.format == "csr" and H.has_canonical_format and H.shape == (4, 3)
    assert H.dtype == np.float32
    np.testing.assert_array_equal(H.indptr, [0, 2, 3, 5, 5])
    np.testing.assert_array_equal(H.indices, [1, 2, 0, 0, 2])
    np.testing.assert_array_equal(H.data, np.ones(5, dtype=np.float32))


@pytest.mark.parametrize("all_rejected", [False, True])
def test_molecule_incidence_order_counts_distinct_contigs(all_rejected):
    index = {f"ctg{i}": i for i in range(51)}
    rows = [(30, name, 60) for name in index]
    if not all_rejected:
        rows += [(10, f"ctg{i}", 60) for i in range(50)] + [(20, "ctg3", 1)] * 60
    frame = incidence_frame(rows[::-1], read_dtype=pl.UInt32, chrom_dtype=pl.Categorical)
    H, ids = molecule_incidence(frame, index, dict.fromkeys(index, 100), None)
    assert ids.dtype == np.uint32 and ids.tolist() == ([] if all_rejected else [10, 20])
    assert H.shape == (len(index), len(ids))
    assert H.getnnz(axis=0).tolist() == ([] if all_rejected else [50, 1])


def test_molecule_incidence_preserves_typed_empty_input():
    index = {"z": 0, "x": 1}
    frame = incidence_frame([], read_dtype=pl.UInt32, chrom_dtype=pl.Categorical)
    H, ids = molecule_incidence(frame, index, dict.fromkeys(index, 100), None)
    assert H.shape == (2, 0) and H.nnz == 0 and H.dtype == np.float32
    assert len(ids) == 0 and ids.dtype == np.uint32


def test_molecule_incidence_builds_categorical_lookup():
    frame = incidence_frame([(8, "a", 10), (8, "b", 15), (7, "b", 20)], chrom_dtype=pl.Categorical)
    H, ids = molecule_incidence(frame, {"a": 1, "b": 0}, {"a": 100, "b": 100}, None)
    assert ids.tolist() == [7, 8] and H.toarray().tolist() == [[1, 1], [0, 1]]


def test_molecule_incidence_rejects_unknown_contig():
    with pytest.raises(ValueError, match="Unknown source contig in joint-rescue PQS evidence"):
        molecule_incidence(incidence_frame([(2, "missing", 60)]), {"known": 0}, {"known": 100}, None)


@pytest.mark.parametrize("reverse", [False, True])
def test_shared_loader_and_clique_match_explicit_joint_pairs(tmp_path, monkeypatch, reverse):
    from cphasing import collapse

    names = [f"ctg{i:02}" for i in range(50)]
    molecules = {2: [names[0]] * 2, 6: names[:2], 17: [names[0], *names[:3]],
                 1001: names[:7], 1002: names[1:4], 1003: names[2:5], 250003: names}
    rows = [dict(read_idx=read, chrom=name, start=i*100, end=i*100+90,
                 read_start=i*100, read_end=i*100+90, mapping_quality=60,
                 filter_reason="pass")
            for read, contigs in molecules.items() for i, name in enumerate(contigs)]
    frame = pl.DataFrame(rows[::-1] if reverse else rows)
    source = tmp_path / "input.concat.pqs"
    make_pqs(source, frames=[frame])
    sizes = dict.fromkeys(names, 3_000_000)
    (source / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in sizes.items()))
    idx = {name: i for i, name in enumerate(names)}
    mapping = pl.DataFrame({"chrom": names, "chrom_idx": range(len(names))})
    H, ids = molecule_incidence(clean(frame)[0], idx, sizes, mapping)
    assert np.all(H.data == 1)
    assert H.shape == (50, len(molecules))
    assert ids.tolist() == sorted(molecules)
    assert not np.array_equal(split_ids(ids), split_ids(np.arange(len(ids))))

    calls = Counter()

    def build_incidence(*args, **kwargs):
        calls["incidence"] += 1
        matrix, read_ids = molecule_incidence(*args, **kwargs)
        np.testing.assert_array_equal(read_ids, ids)
        for field in ("indptr", "indices", "data"):
            np.testing.assert_array_equal(getattr(matrix, field), getattr(H, field))
        return matrix, read_ids

    def project(H, timings=None):
        calls["projected_molecules"] += H.shape[1]
        assert np.all(H.data == 1)
        return project_molecules(H, timings)

    monkeypatch.setattr(collapse, "molecule_incidence", build_incidence)
    monkeypatch.setattr(collapse, "project_molecules", project)
    evidence = prepare_evidence(source, sizes, None, tmp_path / "joint")
    metadata = json.loads((tmp_path / "joint/evidence/metadata.json").read_text())
    expected = {split: np.zeros((50, 50)) for split in ("fit", "heldout")}
    exposure = {split: np.zeros(50, dtype=int) for split in expected}
    observations = 0
    for read, contigs in molecules.items():
        nodes = sorted({idx[name] for name in contigs})
        split = "heldout" if split_ids([read])[0] else "fit"
        exposure[split][nodes] += 1
        for a, b in combinations(nodes, 2):
            expected[split][a, b] += 1 / (len(nodes)-1)
            expected[split][b, a] += 1 / (len(nodes)-1)
            observations += 1
    for split in expected:
        assert evidence.matrices[split].dtype == np.float64
        np.testing.assert_allclose(evidence.matrices[split].toarray(), expected[split], rtol=0, atol=1e-14)
        np.testing.assert_array_equal(metadata["exposure"][split], exposure[split])
    stats = json.loads((tmp_path / "joint/evidence/manifest.json").read_text())["statistics"]
    assert stats == dict(source_molecules=len(molecules), overlap_rejections=0,
                         undirected_observations=observations)
    assert calls == {"incidence": 1, "projected_molecules": len(molecules)}


@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.int64])
@pytest.mark.parametrize("format", ["csr", "csc", "coo"])
def test_strict_upper_matches_triu_with_empty_rows_unsorted_duplicates_and_zeros(dtype, format):
    # Empty leading, middle and trailing rows; repeated columns; explicit zero.
    source = csr_matrix((np.array([3, 0, 7, -3, 2, 5, 9, 4, -4], dtype=dtype),
                         np.array([5, 4, 0, 5, 1, 6, 3, 6, 6]),
                         np.array([0, 0, 5, 5, 9, 9, 9])), shape=(6, 7)).asformat(format)
    before = source.copy()
    expected = triu(source, k=1, format="csr")
    actual = _strict_upper_csr(source)
    assert actual.format == "csr" and actual.dtype == expected.dtype
    assert actual.shape == expected.shape and actual.has_canonical_format
    for name in ("indptr", "indices", "data"):
        np.testing.assert_array_equal(getattr(actual, name), getattr(expected, name))
    np.testing.assert_array_equal(source.toarray(), before.toarray())
    assert np.any(actual.data == 0)  # Do not silently drop explicit zeros.


@pytest.mark.parametrize("shape", [(0, 0), (0, 3), (3, 0), (5, 5)])
def test_strict_upper_preserves_empty_shapes(shape):
    source = csr_matrix(shape, dtype=np.float32)
    actual = _strict_upper_csr(source)
    expected = triu(source, k=1, format="csr")
    assert actual.shape == expected.shape and actual.dtype == expected.dtype
    for name in ("indptr", "indices", "data"):
        np.testing.assert_array_equal(getattr(actual, name), getattr(expected, name))


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_strict_upper_matches_random_nonsymmetric_counts_and_does_not_mutate_input(dtype):
    rng = np.random.default_rng(3107)
    source = coo_matrix((rng.integers(0, 100, 5000).astype(dtype),
                         (rng.integers(0, 83, 5000), rng.integers(0, 97, 5000))), shape=(83, 97)).tocsr()
    before = source.copy()
    expected = triu(source, k=1, format="csr")
    actual = _strict_upper_csr(source)
    for name in ("indptr", "indices", "data"):
        np.testing.assert_array_equal(getattr(actual, name), getattr(expected, name))
        np.testing.assert_array_equal(getattr(source, name), getattr(before, name))
    actual.data[:] = -1
    np.testing.assert_array_equal(source.data, before.data)


def test_strict_upper_preserves_large_column_indices():
    source = csr_matrix((np.array([1., 2., 3.], dtype=np.float32),
                         np.array([2**32, 0, 2**32+1], dtype=np.int64),
                         np.array([0, 2, 3], dtype=np.int64)), shape=(2, 2**32+2))
    expected = triu(source, k=1, format="csr")
    actual = _strict_upper_csr(source)
    for name in ("indptr", "indices", "data"):
        np.testing.assert_array_equal(getattr(actual, name), getattr(expected, name))


@pytest.mark.parametrize("incidence", ["binary", "weighted", "noncanonical"])
def test_joint_projection_matches_full_clique_by_degree_exactly(incidence):
    from cphasing.algorithms.hypergraph import HyperGraph

    rng = np.random.default_rng(93)
    H = csc_matrix((rng.random((37, 91)) < .15).astype(np.float32))
    if incidence == "weighted":
        H.data[::3] = .25
        H.data[1::7] = -1
    elif incidence == "noncanonical":
        H = csc_matrix((np.array([1., 1., 1., 0., 2., 1., 1.]),
                        np.array([3, 1, 1, 2, 3, 0, 2]), [0, 4, 4, 7]), shape=(5, 3))
    before = H.copy()
    degrees = np.diff(H.indptr)
    expected = csr_matrix((H.shape[0], H.shape[0]), dtype=np.float64)
    for degree in np.unique(degrees[degrees >= 2]):
        counts = HyperGraph.clique_expansion_init(H[:, degrees == degree], min_weight=0, use_high_order=False)
        upper = triu(counts, k=1, format="csr").astype(np.float64)
        upper.data /= int(degree) - 1
        expected += upper
    actual = project_molecules(H)
    assert actual.dtype == expected.dtype == np.float64
    for name in ("indptr", "indices", "data"):
        np.testing.assert_array_equal(getattr(actual, name), getattr(expected, name))
        np.testing.assert_array_equal(getattr(H, name), getattr(before, name))


@pytest.mark.parametrize("weighted", [False, True])
def test_joint_projection_uses_clique_scipy_fallback(monkeypatch, weighted):
    from cphasing import collapse
    from cphasing.algorithms import hypergraph

    H = np.ones((4, 2))
    if weighted:
        H[0, 0] = 1.5
    else:
        monkeypatch.setattr(collapse, "_MAX_DIRECT_PAIRS", 1)
    calls = []

    def unavailable(left, right):
        calls.append((left.shape, right.shape))
        raise RuntimeError("MKL unavailable")

    monkeypatch.setattr(hypergraph, "HAS_MKL", True)
    monkeypatch.setattr(hypergraph, "dot_product_mkl", unavailable, raising=False)
    result = project_molecules(csr_matrix(H))
    np.testing.assert_array_equal(result.toarray(), np.triu((H @ H.T) / 3, k=1))
    assert calls == [((4, 2), (2, 4))]


@pytest.mark.parametrize("columns", [0, 1])
def test_joint_projection_has_no_contacts_for_empty_or_singleton_reads(columns):
    H = csr_matrix(np.ones((1, columns)))
    result = project_molecules(H)
    assert result.shape == (1, 1) and result.nnz == 0 and result.dtype == np.float64


def test_joint_loader_rejects_unknown_contigs(tmp_path):
    source = tmp_path / "input.concat.pqs"
    sizes = make_pqs(source)
    shard = source / "q1/0.parquet"
    frame = pl.read_parquet(shard).with_columns(pl.col("chrom").cast(pl.String).replace("c", "unknown"))
    frame.write_parquet(shard)
    with pytest.raises(ValueError, match="Unknown source contig"):
        prepare_evidence(source, sizes, None, tmp_path / "joint")


def test_rescue_timing_distinguishes_worker_elapsed_from_wall_time(tmp_path):
    timings = RescueTimings()
    timings.main_thread = 1
    timings.events = [("read", 2, 0., 3.), ("read", 3, 1., 4.), ("sort", 2, 3., 5.)]
    timings.write(tmp_path / "timing.json", hypergraph_wall_seconds=5.)
    report = json.loads((tmp_path / "timing.json").read_text())
    assert report["stages"]["read"] == dict(calls=2, elapsed_sum_seconds=6.,
        elapsed_max_seconds=3., active_wall_seconds=4., worker_elapsed_seconds=6.)
    assert report["stages"]["sort"]["active_wall_seconds"] == 2.
    assert report["sections"]["hypergraph_wall_seconds"] == 5.


@pytest.mark.parametrize("min_quality", [0, 1])
def test_rescue_timing_is_optional_and_preserves_evidence_and_graph(tmp_path, monkeypatch, min_quality):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CPHASING_RESCUE_TIMING", raising=False)
    source = tmp_path / "input.concat.pqs"
    sizes = filtered_fixture(source)
    idx = dict(zip(sizes, range(len(sizes))))
    plain, plain_edges = prepare_evidence_and_hypergraph(
        source, sizes, None, tmp_path / "plain", idx, min_quality=min_quality, threads=2)
    assert not (tmp_path / "plain/rescue_timing.json").exists()
    monkeypatch.setenv("CPHASING_RESCUE_TIMING", "1")
    reads = count_parquet_reads(monkeypatch)
    timed, timed_edges = prepare_evidence_and_hypergraph(
        source, sizes, None, tmp_path / "timed", idx, min_quality=min_quality, threads=2)
    assert edge_records(timed_edges) == edge_records(plain_edges)
    for split in ("fit", "heldout"):
        assert (plain.matrices[split] != timed.matrices[split]).nnz == 0
    assert (tmp_path / "plain/evidence/metadata.json").read_bytes() == (tmp_path / "timed/evidence/metadata.json").read_bytes()
    report = json.loads((tmp_path / "timed/rescue_timing.json").read_text())
    assert report["sections"]["mode"] == "shared_build"
    assert report["sections"]["pqs_shards"] == 2
    assert report["sections"]["shared_build_wall_seconds"] >= report["sections"]["hypergraph_wall_seconds"] > 0
    assert report["stages"]["parquet_read"]["calls"] == (4 if min_quality == 0 else 2)
    assert all(count == 1 for count in reads.values())
    for stage in ("quality_filter", "alignment_deduplicate", "molecule_order_filter", "read_coordinate_sort",
                  "overlap_window", "overlap_find_bad", "overlap_exclude", "joint_contig_aggregation",
                  "incidence_build", "ordinary_filter_aggregate"):
        assert report["stages"][stage]["calls"] == 2
    assert report["stages"]["ordinary_graph_assemble"]["calls"] == 1
    projection_calls = report["stages"]["clique_expansion"]["calls"]
    assert projection_calls > 0
    for stage in ("projection_upper_triangle", "projection_cast_float64",
                  "projection_weight", "projection_accumulate"):
        assert report["stages"][stage]["calls"] == projection_calls
    assert "projection_weight_reduce" not in report["stages"]
    assert all(row["elapsed_sum_seconds"] >= row["active_wall_seconds"] >= 0 for row in report["stages"].values())


def test_deduplication_and_overlapping_read_rejection():
    data = dict(read_idx=[1, 1, 1, 2, 2], chrom=["a", "a", "b", "a", "c"],
                start=[0, 0, 0, 0, 0], end=[100]*5,
                read_start=[0, 0, 110, 0, 50], read_end=[100, 100, 210, 100, 150],
                mapping_quality=[60]*5, filter_reason=["pass"]*5)
    frame, rejected = clean(pl.DataFrame(data))
    assert rejected == 1 and frame.height == 2
    assert frame["read_idx"].unique().to_list() == [1]


def reference_previous_read_end(frame):
    return frame.select(
        pl.col("read_end").cum_max().shift(1).over("read_idx").alias("previous_end")).to_series()


@pytest.mark.parametrize("ids,ends,dtype", [
    ([3, 3, 3, 3, 8, 8], [100, 500, 200, 700, 2, 1], pl.UInt32),
    ([3, 3, 8, 8], [0, 0, 0, 0], pl.UInt32),
    ([3], [5], pl.UInt32),
    ([], [], pl.UInt32),
    ([3, 3, 8, 8], [2**53+1, 2**53+3, 7, 6], pl.Int64),
    ([3, 3, 8, 8], [2**63-1, 2**63-2, 7, 6], pl.UInt64),
    ([3, 3], [2**64-1, 2**64-2], pl.UInt64),
    ([3, 3, 8, 8], [2**64-1, 2**64-2, 7, 6], pl.UInt64),
    ([3, 3, 8, 8], [-5, -9, 7, 6], pl.Int64),
    ([3, 3, 3, 8, 8], [100, None, 200, 7, 6], pl.UInt32),
    ([None, None, 8, 8], [100, 90, 7, 6], pl.UInt32),
    ([3, 3, 8, 8], [1.5, 1.25, 7., 6.], pl.Float64),
    (["a", "a", "b", "b"], [100, 90, 7, 6], pl.UInt32),
])
def test_previous_read_end_matches_original_window(ids, ends, dtype):
    frame = pl.DataFrame({"read_idx": ids, "read_end": pl.Series(ends, dtype=dtype)})
    assert_series_equal(_previous_read_end(frame), reference_previous_read_end(frame))


@pytest.mark.parametrize("dtype", [pl.UInt16, pl.UInt32, pl.UInt64, pl.Int64])
def test_previous_read_end_matches_original_window_for_random_molecules(dtype):
    rng = np.random.default_rng(165)
    ids = np.repeat(np.arange(600, dtype=np.uint64)*100003, rng.integers(1, 51, size=600))
    starts = rng.integers(0, 50_000, size=len(ids))
    frame = pl.DataFrame(dict(read_idx=ids, read_start=starts,
        read_end=starts+rng.integers(0, 10_000, size=len(ids)))).with_columns(pl.col("read_end").cast(dtype))
    frame = frame.sample(fraction=1., shuffle=True, seed=77).sort(["read_idx", "read_start", "read_end"])
    assert_series_equal(_previous_read_end(frame), reference_previous_read_end(frame))


def test_clean_preserves_overlap_boundary_nested_intervals_and_other_filters(monkeypatch):
    from cphasing import collapse

    molecules = {
        1: [(0, 100), (90, 180)],  # Exactly 10 bp is allowed.
        2: [(0, 100), (89, 180)],  # 11 bp rejects the whole molecule.
        3: [(0, 1000), (100, 150), (200, 250)],
        4: [(0, 100), (90, 92), (95, 96), (99, 200)],  # Keep the prefix max, not just the previous end.
        5: [(10_000, 10_100), (10_200, 10_300)],
        6: [(0, 10), (20, 30)],  # No carry from the preceding read.
        7: [(i*100, i*100+90) for i in range(50)],
        8: [(i*100, i*100+90) for i in range(51)],
        9: [(0, 100)],
        10: [(0, 100), (110, 200)],
        11: [(0, 100), (110, 200)],
        12: [(0, 100), (110, 200)],
    }
    rows = [dict(read_idx=read, chrom="ab"[i % 2], start=i*100, end=i*100+90,
                 read_start=start, read_end=end, mapping_quality={10: 0, 11: 255}.get(read, 60),
                 filter_reason="fail" if read == 12 else "pass")
            for read, intervals in molecules.items() for i, (start, end) in enumerate(intervals)]
    # Duplicate removal must precede the 2–50 alignment count filter.
    rows += [rows[0].copy(), next(row.copy() for row in rows if row["read_idx"] == 9)]
    frame = pl.DataFrame(rows).sample(fraction=1., shuffle=True, seed=29)
    actual, rejected = clean(frame)
    monkeypatch.setattr(collapse, "_previous_read_end", reference_previous_read_end)
    expected, expected_rejected = clean(frame)
    assert rejected == expected_rejected == 2
    assert sorted(actual["read_idx"].unique().to_list()) == [1, 4, 5, 6, 7]
    assert_frame_equal(actual, expected)


def test_molecule_split_is_invariant_to_input_order():
    ids = np.arange(100)
    np.testing.assert_array_equal(split_ids(ids), split_ids(ids[::-1])[::-1])
    assert 10 < int(split_ids(ids).sum()) < 35


def test_complete_global_read_ids_are_checked_across_shards():
    seen = mark_ids(np.zeros(0, dtype=np.uint8), [1, 1, 8])
    with pytest.raises(ValueError, match="multiple PQS shards"):
        mark_ids(seen, [8, 10])
    with pytest.raises(ValueError, match="bitmap limit"):
        mark_ids(seen, [1_000_000_001])


@pytest.mark.parametrize("scope,complete", [("shard", True), ("global", False)])
def test_unsupported_molecule_metadata_is_rejected(tmp_path, scope, complete):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source, scope=scope, complete=complete)
    with pytest.raises(ValueError, match="complete_groups=True"):
        validate_source(source, sizes)


def test_legacy_pqs_without_read_coordinates_explains_opt_out(tmp_path):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source)
    metadata = dict(is_pqs=True, format="concat", is_with_mapq=True,
                    complete_groups=True, read_idx_scope="global")
    (source / "_metadata").write_text(repr(metadata))
    for quality in ("q0", "q1"):
        shard = source / quality / "0.parquet"
        pl.read_parquet(shard).drop("read_start", "read_end").write_parquet(shard)
    with pytest.raises(ValueError, match="lacks molecule columns.*read_end.*read_start.*--no-joint-rescue"):
        prepare_evidence(source, sizes, None, tmp_path / "output")
    assert not (tmp_path / "output").exists()


def test_cache_reuse_checks_source_and_checksums(tmp_path, monkeypatch):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source)
    first = prepare_evidence(source, sizes, None, tmp_path / "first")
    cache = tmp_path / "first/evidence"
    monkeypatch.setattr("cphasing.collapse.build_cache", lambda *a: pytest.fail("Unexpected cache rebuild"))
    second = prepare_evidence(source, sizes, None, tmp_path / "second", cache)
    assert (first.matrices["heldout"] != second.matrices["heldout"]).nnz == 0
    with (cache / "metadata.json").open("a") as stream:
        stream.write(" ")
    with pytest.raises(ValueError, match="checksum mismatch"):
        prepare_evidence(source, sizes, None, tmp_path / "third", cache)


def test_cache_rejects_changed_source_even_with_same_names(tmp_path):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source)
    prepare_evidence(source, sizes, None, tmp_path / "first")
    other = tmp_path / "other.concat.pqs"
    make_pqs(other)
    with pytest.raises(ValueError, match="different source shard"):
        prepare_evidence(other, sizes, None, tmp_path / "second", tmp_path / "first/evidence")


@pytest.mark.parametrize("input_only", [False, True])
def test_source_sizes_must_match_before_building(tmp_path, input_only):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source)
    if input_only:
        sizes["unaligned"] = 1000
    sizes["a"] += 1
    with pytest.raises(ValueError, match="contig sizes differ"):
        prepare_evidence(source, sizes, None, tmp_path / "output")
    assert not (tmp_path / "output").exists()


@pytest.mark.parametrize("shared", [False, True])
def test_input_only_contigs_keep_zero_evidence(tmp_path, caplog, shared):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source)
    baseline = prepare_evidence(source, sizes, None, tmp_path / "baseline")
    sizes = dict(sizes, unaligned=1000)
    if shared:
        evidence, graph = prepare_evidence_and_hypergraph(
            source, sizes, None, tmp_path / "joint", {n: i for i, n in enumerate(sizes)}, threads=2)
        assert set(graph.idx) == set(sizes)
    else:
        evidence = prepare_evidence(source, sizes, None, tmp_path / "joint")
    assert set(evidence.names) == set(sizes)
    index = evidence.index["unaligned"]
    for split in ("fit", "heldout"):
        assert evidence.matrices[split].getrow(index).nnz == 0
        assert evidence.matrices[split].getcol(index).nnz == 0
        assert evidence.raw_exposure[split][index] == 0
        np.testing.assert_array_equal(evidence.contact(baseline.names, baseline.names, split),
                                      baseline.matrices[split].toarray())
    assert "1 contigs absent from PQS" in caplog.text
    cached = prepare_evidence(source, sizes, None, tmp_path / "cached", tmp_path / "joint/evidence")
    assert cached.names == evidence.names
    for split in ("fit", "heldout"):
        assert (cached.matrices[split] != evidence.matrices[split]).nnz == 0


@pytest.mark.parametrize("shared", [False, True])
def test_corrected_pqs_retains_parent_alignments_for_whole_molecule_checks(tmp_path, shared):
    source = tmp_path / "corrected.concat.pqs"
    rows = []
    for read in (0, 1):
        for chrom, offset in [("a:1-1500000", 0), ("b", 100), ("a", 200 if read == 0 else 150)]:
            rows.append(dict(read_idx=read, chrom=chrom, start=0, end=90,
                             read_start=offset, read_end=offset+90,
                             mapping_quality=60, filter_reason="pass"))
    # A molecule containing only retired-parent alignments contributes no evidence.
    for offset in (0, 100):
        rows.append(dict(read_idx=2, chrom="a", start=offset, end=offset+90,
                         read_start=offset, read_end=offset+90,
                         mapping_quality=60, filter_reason="pass"))
    source_sizes = make_pqs(source, frames=[pl.DataFrame(rows)])
    source_sizes.update({"a:1-1500000": 1500000, "a:1500001-3000000": 1500000})
    (source / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in source_sizes.items()))
    sizes = {n: s for n, s in source_sizes.items() if n != "a"}
    if shared:
        evidence, graph = prepare_evidence_and_hypergraph(
            source, sizes, None, tmp_path / "joint", {n: i for i, n in enumerate(sizes)}, threads=2)
        assert set(graph.idx) == set(sizes)
    else:
        evidence = prepare_evidence(source, sizes, None, tmp_path / "joint")
    total = evidence.matrices["fit"] + evidence.matrices["heldout"]
    assert set(evidence.names) == set(sizes)
    assert total[evidence.index["a:1-1500000"], evidence.index["b"]] == 1
    assert total.sum() == 2
    manifest = json.loads((tmp_path / "joint/evidence/manifest.json").read_text())
    assert manifest["statistics"]["overlap_rejections"] == 1
    cached = prepare_evidence(source, sizes, None, tmp_path / "cached", tmp_path / "joint/evidence")
    assert cached.names == evidence.names
    assert (cached.matrices["heldout"] != evidence.matrices["heldout"]).nnz == 0
    # The retired-parent overlap must also reject the read in window evidence.
    from cphasing.collapse import reassignment_windows
    windows = reassignment_windows(source, sizes, ["a:1-1500000"], {"b": "target"}, ["target"])
    assert windows["a:1-1500000"].sum() == 1


@pytest.mark.parametrize("fragments", [
    {}, {"a:1-1500000": 1500000},
    {"a:1-1499999": 1499999, "a:1500001-3000000": 1500000},
    {"a:1-1500001": 1500001, "a:1500001-3000000": 1500000},
    {"a:1-1500000": 1499999, "a:1500001-3000000": 1500000},
])
def test_unmatched_source_parents_are_still_rejected(tmp_path, fragments):
    source = tmp_path / "corrected.concat.pqs"
    source_sizes = make_pqs(source)
    source_sizes.update(fragments)
    (source / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in source_sizes.items()))
    sizes = {n: s for n, s in source_sizes.items() if n != "a"}
    sizes["unaligned"] = 1000
    with pytest.raises(ValueError, match="contig sizes differ"):
        prepare_evidence(source, sizes, None, tmp_path / "joint")
    assert not (tmp_path / "joint").exists()


def test_strong_alleles_require_similarity_and_shared_fraction(tmp_path):
    path = tmp_path / "alleles.table"
    path.write_text("# source comments\n1 1 a b 100 200 60 0.9 +\n"
                    "2 2 a c 100 200 20 0.95 +\n3 3 b c 100 100 90 0.8 +\n")
    assert dict(load_conflicts(path)) == {"a": {"b"}, "b": {"a"}}


def test_all_filtered_reads_yield_zero_evidence(tmp_path):
    source = tmp_path / "source.concat.pqs"
    sizes = make_pqs(source)
    for quality in ("q0", "q1"):
        path = source / quality / "0.parquet"
        pl.read_parquet(path).with_columns(pl.lit("fail").alias("filter_reason")).write_parquet(path)
    evidence = prepare_evidence(source, sizes, None, tmp_path / "output")
    assert all(m.nnz == 0 for m in evidence.matrices.values())


@pytest.mark.parametrize("flags,enabled", [([], True), (["--joint-rescue"], True), (["--no-joint-rescue"], False)])
def test_rescue_cli_builds_joint_evidence_by_default_and_can_disable(tmp_path, monkeypatch, flags, enabled):
    from click.testing import CliRunner
    from cphasing import cli, collapse
    from cphasing.algorithms import hypergraph as hg_module
    from cphasing.collapse import ContactEvidence

    monkeypatch.chdir(tmp_path)
    source = tmp_path / "source.concat.pqs"
    make_pqs(source)
    clusters = tmp_path / "clusters.txt"
    collapsed = tmp_path / "collapsed.tsv"
    clusters.write_text("Chr1g1\t1\ta\n")
    collapsed.write_text("a\t20\t2\n")
    captured = {}

    class Rescue:
        def __init__(self, **kwargs):
            captured.update(kwargs)
        def filter_hypergraph(self):
            pass
        def rescue(self):
            pass

    monkeypatch.setattr("cphasing.utilities.needs_cache_rebuild", lambda *a: True)
    monkeypatch.setattr(hg_module, "HyperGraph", lambda *a, **k: object())
    monkeypatch.setattr(collapse, "CollapsedRescue", Rescue)
    reads = count_parquet_reads(monkeypatch)
    result = CliRunner().invoke(cli.rescue, [str(source), str(source / "_contigsizes"),
        str(clusters), str(collapsed), "--porec", *flags])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert isinstance(captured["joint_evidence"], ContactEvidence) == enabled
    assert not (tmp_path / "collapsed.rescue.joint/evidence").exists()
    assert (tmp_path / "collapsed.rescue.joint/evidence_source.json").exists() == enabled
    assert reads == {source / "q1/0.parquet": 1}


def test_rescue_cli_unsupported_input_explains_explicit_opt_out(tmp_path):
    from click.testing import CliRunner
    from cphasing import cli
    files = [tmp_path / name for name in ("graph.hg", "sizes", "clusters", "collapsed")]
    for path in files:
        path.write_text("fixture")
    result = CliRunner().invoke(cli.rescue, list(map(str, files)))
    assert result.exit_code == 2
    assert "--no-joint-rescue" in result.output and "native concat PQS" in result.output


def count_parquet_reads(monkeypatch):
    from threading import Lock
    reads, lock = Counter(), Lock()
    original = pl.read_parquet

    def read(path, *args, **kwargs):
        with lock:
            reads[Path(path)] += 1
        return original(path, *args, **kwargs)

    monkeypatch.setattr(pl, "read_parquet", read)
    return reads


def edge_records(edges):
    return sorted(zip(edges.col.tolist(), edges.row.tolist(),
                      edges.count.tolist(), edges.mapq.tolist()))


def filtered_fixture(path):
    rows = []

    def molecule(read_id, chroms, *, quality=60, middle=False, overlap=False, reason="pass"):
        for i, chrom in enumerate(chroms):
            start = 5_000_000 if middle else 100
            read_start = i*100 if not overlap else i*30
            rows.append((read_id, chrom, start, start+90, read_start,
                         read_start+90, quality, reason))

    molecule(0, "abc")
    molecule(1, "ab", quality=5)
    molecule(2, "ab", middle=True)
    molecule(3, "ac", overlap=True)
    molecule(4, "ac", reason="fail")
    molecule(5, "ab")
    rows.append(rows[-2])  # Exact duplicate alignment: graph counts it, joint does not.
    molecule(6, "ab", quality=255)
    molecule(7, "a"*50+"b")  # 51 alignments, but only two distinct contigs.
    molecule(8, "bc", quality=0)
    frame = pl.DataFrame(rows, schema=COLUMNS, orient="row")
    frames = [frame.filter(pl.col("read_idx") < 4), frame.filter(pl.col("read_idx") >= 4)]
    sizes = make_pqs(path, frames=frames)
    sizes = {name: 10_000_000 for name in sizes}
    (path / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in sizes.items()))
    for i, part in enumerate(frames):
        part.filter(pl.col("mapping_quality") >= 1).with_columns(
            pl.col("chrom").cast(pl.Categorical)).write_parquet(path / "q1" / f"{i}.parquet")
    return sizes


@pytest.mark.parametrize("threads", [1, 2])
@pytest.mark.parametrize("min_quality", [0, 1, 30])
def test_shared_read_preserves_independent_filters_weights_and_read_counts(tmp_path, monkeypatch, threads, min_quality):
    from cphasing.hypergraph import HyperExtractor
    source = tmp_path / "input.concat.pqs"
    sizes = filtered_fixture(source)
    idx = {name: i for i, name in enumerate(sizes)}
    expected_evidence = prepare_evidence(source, sizes, None, tmp_path / "separate")
    expected_edges = HyperExtractor(source, idx, sizes, min_quality=min_quality,
                                    threads=threads, log_dir=tmp_path / "logs").edges
    reads = count_parquet_reads(monkeypatch)
    monkeypatch.chdir(tmp_path)
    evidence, edges = prepare_evidence_and_hypergraph(
        source, sizes, None, tmp_path / "shared", idx, min_quality=min_quality, threads=threads)
    assert edge_records(edges) == edge_records(expected_edges)
    # Only reads 0, 1, 2 and 5 pass joint's whole-molecule filters.
    np.testing.assert_allclose((evidence.matrices["fit"]+evidence.matrices["heldout"]).toarray(),
                               [[0, 3.5, .5], [3.5, 0, .5], [.5, .5, 0]])
    for split in ("fit", "heldout"):
        np.testing.assert_allclose(evidence.matrices[split].toarray(), expected_evidence.matrices[split].toarray())
    assert (tmp_path / "shared/evidence/metadata.json").read_bytes() == (tmp_path / "separate/evidence/metadata.json").read_bytes()
    assert json.loads((tmp_path / "shared/evidence/manifest.json").read_text())["statistics"] == json.loads(
        (tmp_path / "separate/evidence/manifest.json").read_text())["statistics"]
    expected_files = list((source / "q1").glob("*.parquet"))
    if min_quality == 0:
        expected_files += list((source / "q0").glob("*.parquet"))
    assert reads == {path: 1 for path in expected_files}


def test_shared_read_reuses_valid_evidence_and_rejects_bad_cache_before_reading(tmp_path, monkeypatch):
    source = tmp_path / "input.concat.pqs"
    sizes = make_pqs(source)
    prepare_evidence(source, sizes, None, tmp_path / "cached")
    cache = tmp_path / "cached/evidence"
    reads = count_parquet_reads(monkeypatch)
    monkeypatch.chdir(tmp_path)
    prepare_evidence_and_hypergraph(source, sizes, None, tmp_path / "shared",
        dict(zip(sizes, range(len(sizes)))), threads=2, cache=cache)
    assert reads == {source / "q1/0.parquet": 1}
    reads.clear()
    (cache / "metadata.json").write_text("corrupt")
    with pytest.raises(ValueError, match="checksum mismatch"):
        prepare_evidence_and_hypergraph(source, sizes, None, tmp_path / "invalid",
            dict(zip(sizes, range(len(sizes)))), threads=2, cache=cache)
    assert not reads


def test_shared_read_checks_cross_shard_identity_before_publishing_cache(tmp_path, monkeypatch):
    source = tmp_path / "input.concat.pqs"
    sizes = make_pqs(source)
    (source / "q1/1.parquet").write_bytes((source / "q1/0.parquet").read_bytes())
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="multiple PQS shards"):
        prepare_evidence_and_hypergraph(source, sizes, None, tmp_path / "shared",
            dict(zip(sizes, range(len(sizes)))), threads=2)
    assert not (tmp_path / "shared/evidence/manifest.json").exists()


@pytest.mark.parametrize("evidence_cached", [False, True])
def test_rescue_cli_reuses_hypergraph_without_building_it_again(tmp_path, monkeypatch, evidence_cached):
    from click.testing import CliRunner
    from cphasing import cli, collapse
    from cphasing.hypergraph import HyperExtractor
    source = tmp_path / "input.concat.pqs"
    sizes = make_pqs(source)
    monkeypatch.chdir(tmp_path)
    graph = HyperExtractor(source, dict(zip(sizes, range(len(sizes)))), sizes)
    graph.save("input.concat.q1.hg")
    if evidence_cached:
        prepare_evidence(source, sizes, None, "collapsed.rescue.joint")
    (tmp_path / "clusters.txt").write_text("Chr1g1\t1\ta\n")
    (tmp_path / "collapsed.tsv").write_text("a\t20\t2\n")
    monkeypatch.setattr("cphasing.utilities.needs_cache_rebuild", lambda *a: False)
    monkeypatch.setattr("cphasing.hypergraph.HyperExtractor",
                        lambda *a, **k: pytest.fail("Cached graph must not be rebuilt"))
    monkeypatch.setattr(collapse.CollapsedRescue, "filter_hypergraph", lambda self: None)
    monkeypatch.setattr(collapse.CollapsedRescue, "rescue", lambda self: None)
    reads = count_parquet_reads(monkeypatch)
    result = CliRunner().invoke(cli.rescue, [str(source), str(source / "_contigsizes"),
        "clusters.txt", "collapsed.tsv", "--porec",
        *(["--joint-rescue-evidence", "collapsed.rescue.joint/evidence"] if evidence_cached else [])])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert reads == ({} if evidence_cached else {source / "q1/0.parquet": 1})
    if not evidence_cached:
        assert not (tmp_path / "collapsed.rescue.joint/evidence").exists()
        audit = json.loads((tmp_path / "collapsed.rescue.joint/evidence_source.json").read_text())
        assert audit["storage"] == "memory"
