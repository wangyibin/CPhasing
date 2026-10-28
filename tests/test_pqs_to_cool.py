import logging
from pathlib import Path

import cooler
import polars as pl
import pytest

from cphasing.pqs import PQS


def _write_pairs_pqs(path: Path) -> None:
    (path / "q0").mkdir(parents=True)
    (path / "q1").mkdir()
    (path / "_contigsizes").write_text("A\t100\nB\t100\n")
    (path / "_metadata").write_text(
        "{'is_pqs': True, 'format': 'pairs', 'is_with_mapq': True, "
        "'columns': ['read_idx', 'chrom1', 'pos1', 'chrom2', 'pos2', "
        "'strand1', 'strand2', 'mapq'], "
        "'schema': {'read_idx': String, 'chrom1': Categorical, "
        "'pos1': UInt32, 'chrom2': Categorical, 'pos2': UInt32, "
        "'strand1': Categorical, 'strand2': Categorical, 'mapq': UInt8}}"
    )

    frames = [
        pl.DataFrame(
            {
                "read_idx": ["1", "2", "3"],
                "chrom1": ["A", "B", "A"],
                "pos1": pl.Series([5, 25, 5], dtype=pl.UInt32),
                "chrom2": ["B", "A", "B"],
                "pos2": pl.Series([25, 5, 25], dtype=pl.UInt32),
                "strand1": ["+", "+", "+"],
                "strand2": ["-", "-", "-"],
                "mapq": pl.Series([60, 60, 60], dtype=pl.UInt8),
            }
        ),
        pl.DataFrame(
            {
                "read_idx": ["4", "5"],
                "chrom1": ["A", "A"],
                "pos1": pl.Series([5, 45], dtype=pl.UInt32),
                "chrom2": ["B", "A"],
                "pos2": pl.Series([25, 45], dtype=pl.UInt32),
                "strand1": ["+", "+"],
                "strand2": ["-", "-"],
                "mapq": pl.Series([60, 60], dtype=pl.UInt8),
            }
        ),
    ]
    for shard_id, frame in enumerate(frames):
        frame = frame.with_columns(
            pl.col("chrom1").cast(pl.Categorical),
            pl.col("chrom2").cast(pl.Categorical),
            pl.col("strand1").cast(pl.Categorical),
            pl.col("strand2").cast(pl.Categorical),
        )
        for quality in ("q0", "q1"):
            frame.write_parquet(path / quality / f"{shard_id}.parquet")


def test_to_cool_merges_pixels_across_shards_in_bounded_batches(tmp_path, caplog):
    pairs_pqs = tmp_path / "sample.pairs.pqs"
    output = tmp_path / "sample.cool"
    _write_pairs_pqs(pairs_pqs)

    pqs = PQS(path=pairs_pqs, threads=2)
    pqs.init_read()
    with caplog.at_level(logging.DEBUG, logger="cphasing.pqs"):
        pqs.to_cool(
            pqs.read(min_mapq=1, return_as="files"),
            output,
            binsize=20,
            min_mapq=1,
        )

    timing_messages = [record.getMessage() for record in caplog.records]
    assert any("Parquet scan and binning completed" in message
               for message in timing_messages)
    assert any("global pixel group-by completed" in message
               for message in timing_messages)
    assert any("global pixel sort completed" in message
               for message in timing_messages)
    assert any("Polars-to-Pandas conversion completed" in message
               for message in timing_messages)
    assert any("Cooler/HDF5 write completed" in message
               for message in timing_messages)

    matrix = cooler.Cooler(str(output))
    assert matrix.info["sum"] == 5
    pixels = matrix.pixels()[:]
    counts = {
        (int(row.bin1_id), int(row.bin2_id)): int(row.count)
        for row in pixels.itertuples(index=False)
    }
    assert counts == {(0, 6): 4, (2, 2): 1}


def test_to_cool_optionally_distributes_aggregated_pixels_by_cn(tmp_path):
    pairs_pqs = tmp_path / "sample.pairs.pqs"
    raw_output = tmp_path / "raw.cool"
    cn_output = tmp_path / "cn.cool"
    cn_output_repeat = tmp_path / "cn.repeat.cool"
    _write_pairs_pqs(pairs_pqs)
    (pairs_pqs / "cn.info").write_text("A\t2\nB\t2\n")

    pqs = PQS(path=pairs_pqs, threads=2)
    pqs.init_read()
    chunks = list(pqs.read(min_mapq=1, return_as="files"))
    pqs.to_cool(chunks, raw_output, binsize=20, min_mapq=1)
    pqs.to_cool(chunks, cn_output, binsize=20, min_mapq=1, use_cn=True)
    pqs.to_cool(
        chunks,
        cn_output_repeat,
        binsize=20,
        min_mapq=1,
        low_memory=True,
        use_cn=True,
    )

    raw = cooler.Cooler(str(raw_output))
    assert raw.chromnames == ["A", "B"]
    assert raw.info["sum"] == 5

    matrix = cooler.Cooler(str(cn_output))
    repeated = cooler.Cooler(str(cn_output_repeat))
    assert matrix.chromnames == ["A", "A_d2", "B", "B_d2"]
    assert matrix.info["sum"] == 5
    assert repeated.info["sum"] == 5

    pixels = matrix.pixels()[:]
    repeated_pixels = repeated.pixels()[:]
    assert pixels.equals(repeated_pixels)
    counts = sorted(int(value) for value in pixels["count"])
    # Four A-B copy combinations share four contacts. The one A-A contact
    # is assigned to exactly one same-copy cis pixel.
    assert counts == [1, 1, 1, 1, 1]
    bins = matrix.bins()[:]
    pixel_chroms = [
        (bins.iloc[int(row.bin1_id)]["chrom"], bins.iloc[int(row.bin2_id)]["chrom"])
        for row in pixels.itertuples(index=False)
    ]
    assert sum(left == right and left in {"A", "A_d2"} for left, right in pixel_chroms) == 1
    assert all(
        not ({left, right} == {"A", "A_d2"})
        for left, right in pixel_chroms
    )


def test_to_cool_use_cn_defaults_to_one_when_cn_info_is_missing(tmp_path):
    pairs_pqs = tmp_path / "sample.pairs.pqs"
    output = tmp_path / "sample.cool"
    _write_pairs_pqs(pairs_pqs)

    pqs = PQS(path=pairs_pqs, threads=1)
    pqs.init_read()
    pqs.to_cool(
        pqs.read(min_mapq=1, return_as="files"),
        output,
        binsize=20,
        min_mapq=1,
        use_cn=True,
    )

    matrix = cooler.Cooler(str(output))
    assert matrix.chromnames == ["A", "B"]
    assert matrix.info["sum"] == 5


@pytest.mark.parametrize('threads,low_memory', [(1, False), (2, False), (2, True)])
def test_parallel_writer_only_used_for_multithreaded_fast_mode(tmp_path, monkeypatch, threads, low_memory):
    from cphasing import cooler_io

    calls = []
    original = cooler_io._write_pixels

    def write(*args, **kwargs):
        calls.append(args[3])
        return original(*args, **kwargs)

    monkeypatch.setattr(cooler_io, '_write_pixels', write)
    pairs_pqs = tmp_path / 'sample.pairs.pqs'
    output = tmp_path / 'sample.cool'
    _write_pairs_pqs(pairs_pqs)
    pqs = PQS(path=pairs_pqs, threads=threads)
    pqs.init_read()
    chunks = pqs.read(min_mapq=1, return_as='generator' if low_memory else 'files')
    pqs.to_cool(chunks, output, binsize=20, min_mapq=1, low_memory=low_memory)
    assert calls == ([threads] if threads > 1 and not low_memory else [])
    assert cooler.Cooler(str(output)).info['sum'] == 5
