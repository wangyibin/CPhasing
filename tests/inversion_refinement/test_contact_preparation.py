"""Columnar preparation must preserve scalar coordinates, molecule IDs and order."""
from collections import Counter
import gzip
import os

import numpy as np
import polars as pl
import pytest

from cphasing.algorithms.inversion import contacts


def mapping():
    # Disjoint and overlapping placements, clipping, both orientations, and
    # repeated copies must retain the scalar mapper's ambiguity decisions.
    return {
        "a": [(10, 60, 0, "+", 0, 0, 120, -1),
              (80, 180, 50, "-", 1, 0, 150, 1)],
        "c": [(100, 170, 50, "-", 0, 0, 120, -1),
              (150, 200, 0, "+", 1, 0, 150, 1)],
        "b": [(0, 400, 0, "+", 0, 1, 400, 1)],
        "d": [(0, 200, 0, "+", 1, 1, 200, -1)] * 2,
    }


def scalar(rows, placements, scope, min_mapq, seed):
    stats, ids, output = Counter(), [], []
    for row in rows:
        stats["input_pairs"] += 1
        qualities = [int(row[key]) for key in ("mapq", "mapq1", "mapq2") if key in row]
        if qualities and min(qualities) < min_mapq:
            stats["low_mapq_pairs"] += 1
            continue
        rid = contacts._molecule_id(scope, row["molecule"], seed)
        ids.append(rid)
        left, reason1 = contacts.map_endpoint(placements, row["chrom1"], row["pos1"])
        right, reason2 = contacts.map_endpoint(placements, row["chrom2"], row["pos2"])
        if reason1 or reason2:
            stats["ambiguous_pairs" if "ambiguous" in (reason1, reason2) else "unplaced_or_outside_pairs"] += 1
        elif left[0] != right[0]:
            stats["trans_pairs"] += 1
        else:
            stats["cis_pairs"] += 1
            output.append(dict(group=left[0], u=left[1], v=right[1], x=left[2], y=right[2], read_id=rid))
    return output, np.array(ids, dtype=np.uint64), stats


@pytest.mark.parametrize("min_mapq", [0, 10])
@pytest.mark.parametrize("scope", ["", "0.parquet"])
def test_polars_matches_scalar_with_overlap_clipping_and_duplicate_molecules(min_mapq, scope):
    rng = np.random.default_rng(41)
    rows = [dict(molecule=f"m{i % 119}", chrom1=rng.choice(["a", "b", "c", "d", "missing"]),
                 pos1=int(rng.integers(-2, 401)), chrom2=rng.choice(["a", "b", "c", "d", "missing"]),
                 pos2=int(rng.integers(-2, 401)), mapq=60, mapq1=int(rng.choice([0, 5, 60])),
                 mapq2=int(rng.choice([0, 5, 60]))) for i in range(2000)]
    # Explicit interval boundaries and base-center orientation checks.
    rows += [dict(molecule="edge", chrom1="a", pos1=p, chrom2="b", pos2=1,
                  mapq=60, mapq1=60, mapq2=60) for p in [10, 11, 60, 61, 80, 81, 180, 181]]
    expected, ids, stats = scalar(rows, mapping(), scope, min_mapq, 42)
    actual, actual_ids, actual_stats = contacts._prepare_batch(
        pl.DataFrame(rows), contacts._placement_frame(mapping()), scope, min_mapq, 42)
    assert actual.to_dicts() == expected
    np.testing.assert_array_equal(actual_ids, ids)
    assert actual_stats == stats


def test_quality_filter_precedes_missing_id_and_coordinate_validation():
    frame = pl.DataFrame(dict(molecule=[None], chrom1=["a"], pos1=[None],
                              chrom2=["b"], pos2=[None], mapq=[0]))
    rows, ids, stats = contacts._prepare_batch(frame, contacts._placement_frame(mapping()), "", 1, 42)
    assert rows is None and len(ids) == 0 and stats == {"input_pairs": 1, "low_mapq_pairs": 1}
    with pytest.raises(ValueError, match="molecule/read IDs"):
        contacts._prepare_batch(frame, contacts._placement_frame(mapping()), "", 0, 42)


@pytest.mark.parametrize("scope", ["global", "shard"])
def test_parallel_preparation_keeps_source_order_weights_and_parent_environment(tmp_path, scope):
    groups = [{"names": ["a", "b"], "lengths": [100, 100], "signs": [-1, 1]},
              {"names": ["c"], "lengths": [100], "signs": [1]}]
    source = tmp_path / "contacts.pqs"
    (source / "q1").mkdir(parents=True)
    (source / "_metadata").write_text(repr(dict(format="pairs", is_with_mapq=True, read_idx_scope=scope)))
    for name, pos in [("0", 1), ("10", 20), ("2", 40)]:
        pl.DataFrame(dict(read_idx=["same"] * 5 + [f"unique-{name}"],
                          chrom1=["a"] * 6, pos1=[pos, pos+1, pos+2, pos+3, pos+4, pos+5],
                          chrom2=["b", "c", "missing", "b", "b", "b"],
                          pos2=[2, 3, 4, 500, 5, 6], mapq=[60, 60, 60, 60, 0, 60])).write_parquet(
            source / "q1" / f"{name}.parquet")
    environment = {name: os.environ.get(name) for name in ("POLARS_MAX_THREADS", "OPENBLAS_NUM_THREADS")}
    results = []
    for threads in (1, 2):
        directory = tmp_path / f"cache-{threads}"
        directory.mkdir()
        files, stats = contacts.prepare_contacts(source, groups, directory, threads=threads)
        assert stats.pop("preparation")["cache_files"] == 3
        data = [contacts.load_group(paths, directory) for paths in files]
        results.append((stats, data))
        assert environment == {name: os.environ.get(name) for name in environment}
    assert results[0][0] == results[1][0]
    for group in range(len(groups)):
        for pool in contacts.POOLS:
            for key in results[0][1][group][pool]:
                np.testing.assert_array_equal(results[0][1][group][pool][key], results[1][1][group][pool][key])
    data = results[1][1][0]
    by_position = {}
    for pool in contacts.POOLS:
        by_position.update(zip(data[pool]["x"], data[pool]["weight"]))
    for pos in [1, 20, 40]:
        assert by_position[100.5 - pos] == (1/12 if scope == "global" else 1/4)
        assert by_position[100.5 - (pos+5)] == 1


def test_binary_cache_append_preserves_batches_and_gzip_pairs(tmp_path, monkeypatch):
    source = tmp_path / "contacts.pairs.gz"
    with gzip.open(source, "wt") as stream:
        stream.write("#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2\n")
        stream.writelines(f"read{i // 2}\ta\t{i+1}\tb\t1\t+\t-\n" for i in range(9))
    placements = contacts.source_placements([{"names": ["a", "b"], "lengths": [100, 100], "signs": [1, -1]}])
    monkeypatch.setattr(contacts, "BATCH_SIZE", 2)
    _, files, ids, stats = contacts._prepare_source(0, source, "", False, placements, tmp_path, 1, 42)
    assert stats == {"input_pairs": 9, "cis_pairs": 9} and len(files) == 1
    contacts._count_molecules([ids], tmp_path)
    raw = np.fromfile(files[0], dtype=contacts.CONTACT_DTYPE)
    np.testing.assert_array_equal(raw["x"], np.arange(9) + .5)
    np.testing.assert_array_equal(raw["y"], [99.5] * 9)
    pools = contacts.load_group([files[0]], tmp_path)
    weights = {x: w for pool in pools.values() for x, w in zip(pool["x"], pool["weight"])}
    assert weights == {i+.5: .5 if i < 8 else 1. for i in range(9)}


@pytest.mark.parametrize("count", [1, 3])
def test_uniform_molecule_counts_match_lookup_without_loading_global_index(tmp_path, monkeypatch, count):
    source = tmp_path / "molecules.bin"
    np.tile(np.arange(1, 9, dtype=np.uint64), count).tofile(source)
    contacts._count_molecules([source], tmp_path)
    cache = tmp_path / "group.bin"
    records = np.zeros(5, dtype=contacts.CONTACT_DTYPE)
    records['read_id'] = [7, 2, 1, 5, 8]
    records['x'] = np.arange(5) + .5
    records.tofile(cache)
    # Uniformity is checked across the input, including IDs absent from this
    # group. Neither large global index needs to be read by load_group.
    with monkeypatch.context() as patch:
        original_load = np.load
        def load(path, *args, **kwargs):
            assert path.name not in ("molecule_ids.npy", "molecule_counts.npy")
            return original_load(path, *args, **kwargs)
        patch.setattr(contacts.np, "load", load)
        actual = contacts.load_group([cache], tmp_path)
        empty = contacts.load_group([], tmp_path)
    (tmp_path / "molecule_uniform_count.npy").unlink()
    expected = contacts.load_group([cache], tmp_path)
    for pool in contacts.POOLS:
        assert len(empty[pool]['weight']) == 0
        for key in expected[pool]:
            np.testing.assert_array_equal(actual[pool][key], expected[pool][key])
        np.testing.assert_array_equal(actual[pool]['weight'], np.full(len(actual[pool]['weight']), 1/count))


@pytest.mark.parametrize("ids", [[1, 1, 2], []])
def test_nonuniform_or_empty_counts_remove_stale_uniform_marker(tmp_path, ids):
    marker = tmp_path / "molecule_uniform_count.npy"
    np.save(marker, 1)
    source = tmp_path / "molecules.bin"
    np.asarray(ids, dtype=np.uint64).tofile(source)
    stats = contacts._count_molecules([source], tmp_path)
    assert not marker.exists()
    assert stats['molecules'] == len(set(ids))


@pytest.mark.parametrize('available,pqs', [(False, True), (True, False), (True, True)])
def test_preparation_dispatch_preserves_text_and_missing_extension_fallback(tmp_path, monkeypatch, available, pqs):
    from cphasing.algorithms.inversion import fast_input, native
    path = tmp_path / ('input.pqs' if pqs else 'input.pairs')
    path.mkdir() if pqs else path.touch()
    calls = []
    def original(*args):
        calls.append('columnar')
        return [], {'backend': 'columnar'}
    def accelerated(*args):
        calls.append('native')
        return [], {'backend': 'native'}
    monkeypatch.setattr(native, 'input_available', lambda: available)
    monkeypatch.setattr(contacts, '_prepare_contacts_columnar', original)
    monkeypatch.setattr(fast_input, 'prepare_contacts', accelerated)
    contacts.prepare_contacts(path, [], tmp_path)
    assert calls == ['native' if available and pqs else 'columnar']
    with pytest.raises(ValueError, match='threads'):
        contacts.prepare_contacts(path, [], tmp_path, threads=0)


def test_input_capability_handles_missing_or_older_extensions_and_numba(monkeypatch):
    from types import SimpleNamespace
    from cphasing.algorithms.inversion import native
    for module in (None, SimpleNamespace(score=object())):
        monkeypatch.setattr(native, '_native', module)
        assert not native.input_available()
    module = SimpleNamespace(**{name: object() for name in (
        'input_hash_strings', 'input_map_points', 'input_partition_ids', 'input_radix_count')})
    monkeypatch.setattr(native, '_native', module)
    monkeypatch.setattr(native, 'BACKEND', 'numba')
    assert native.input_available()
