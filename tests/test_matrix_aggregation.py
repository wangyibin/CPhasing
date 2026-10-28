from collections import defaultdict
import math

import polars as pl
import pytest

from cphasing.plot import _aggregate_matrix_chunks


def _write_chunks(directory, nbins, bin_dtype, count_dtype):
    high = nbins - 1
    pairs = [(high, high), (0, high), (high, high), (0, 0),
             (max(0, high - 1), high), (0, high), (high, high)]
    values = [2, 3, 5, 0, 7, -3, 1]
    fractional = count_dtype in (pl.Float32, pl.Float64)
    if fractional:
        values = [value / 8 for value in values]
    schema = {'bin1_id': bin_dtype, 'bin2_id': bin_dtype, 'count': count_dtype}
    frame = pl.DataFrame({'bin1_id': [a for a, b in pairs],
                          'bin2_id': [b for a, b in pairs], 'count': values}, schema=schema)
    frame[:3].write_parquet(directory / 'chunk_0.parquet')
    frame[3:].write_parquet(directory / 'chunk_1.parquet')

    groups = defaultdict(list)
    for pair, value in zip(pairs, values):
        groups[pair].append(value)
    expected = [(a, b, math.fsum(v) if fractional else sum(v))
                for (a, b), v in sorted(groups.items())]
    return expected, schema


@pytest.mark.parametrize('nbins,bin_dtype', [
    (1, pl.Int32),
    (65536, pl.Int32),
    (65537, pl.Int32),
    (65536, pl.Int64),
    (2**31 + 1, pl.Int64),
    (2**32 - 1, pl.Int64),
    (2**32, pl.Int64),
    (2**32 + 1, pl.Int64),
    (2**40 + 17, pl.Int64),
    (2**63, pl.Int64),
])
@pytest.mark.parametrize('count_dtype', [pl.Int32, pl.Int64, pl.Float32, pl.Float64])
def test_aggregation_preserves_bin_pairs_counts_and_dtypes(
        tmp_path, caplog, nbins, bin_dtype, count_dtype):
    # Sparse records exercise integer limits without allocating nbins rows.
    expected, schema = _write_chunks(tmp_path, nbins, bin_dtype, count_dtype)
    result = _aggregate_matrix_chunks(tmp_path, nbins)

    assert result.rows() == expected
    assert dict(result.schema) == schema
    assert 'Integer-key aggregation failed' not in caplog.text


def test_large_integer_counts_are_not_converted_to_float(tmp_path):
    value = 2**53 + 1
    frame = pl.DataFrame({'bin1_id': [0, 0], 'bin2_id': [1, 1],
                          'count': [value, 2]}, schema={
                              'bin1_id': pl.Int64, 'bin2_id': pl.Int64, 'count': pl.Int64})
    frame.write_parquet(tmp_path / 'chunk_0.parquet')

    result = _aggregate_matrix_chunks(tmp_path, 2)

    assert result.rows() == [(0, 1, value + 2)]
    assert result['count'].dtype == pl.Int64


@pytest.mark.parametrize('nbins', [1, 65537, 2**32 + 1])
def test_empty_chunks_keep_their_schema(tmp_path, nbins):
    schema = {'bin1_id': pl.Int64, 'bin2_id': pl.Int64, 'count': pl.Float64}
    pl.DataFrame(schema=schema).write_parquet(tmp_path / 'chunk_0.parquet')

    result = _aggregate_matrix_chunks(tmp_path, nbins)

    assert result.is_empty()
    assert dict(result.schema) == schema


@pytest.mark.parametrize('nbins', [0, -1])
def test_nonpositive_bin_count_is_rejected(tmp_path, nbins):
    with pytest.raises(ValueError, match='positive number of target bins'):
        _aggregate_matrix_chunks(tmp_path, nbins)


def test_packed_failure_retries_original_two_column_aggregation(tmp_path, monkeypatch, caplog):
    expected, _ = _write_chunks(tmp_path, 65537, pl.Int64, pl.Int64)
    collect = pl.LazyFrame.collect
    failures = []

    def fail_once(self, *args, **kwargs):
        if kwargs.get('streaming') is False and not failures:
            failures.append(True)
            raise MemoryError('simulated aggregation allocation failure')
        return collect(self, *args, **kwargs)

    monkeypatch.setattr(pl.LazyFrame, 'collect', fail_once)
    result = _aggregate_matrix_chunks(tmp_path, 65537)

    assert failures == [True]
    assert result.rows() == expected
    assert 'falling back to two-column aggregation' in caplog.text


def test_large_domain_keeps_standard_collection_fallback(tmp_path, monkeypatch, caplog):
    nbins = 2**32 + 1
    expected, _ = _write_chunks(tmp_path, nbins, pl.Int64, pl.Float64)
    collect = pl.LazyFrame.collect

    def fail_streaming(self, *args, **kwargs):
        if kwargs.get('streaming') is True:
            raise pl.exceptions.ComputeError('simulated streaming failure')
        return collect(self, *args, **kwargs)

    monkeypatch.setattr(pl.LazyFrame, 'collect', fail_streaming)
    result = _aggregate_matrix_chunks(tmp_path, nbins)

    assert result.rows() == expected
    assert 'falling back to standard collection' in caplog.text
