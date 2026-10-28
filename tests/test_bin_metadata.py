from concurrent.futures import ThreadPoolExecutor

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
from cooler.create import _create

from cphasing.utilities import (
    _infer_cooler_binsize,
    adaptive_cooler_storage,
    binnify,
)


def test_binnify_keeps_sorted_rows_and_original_categories():
    sizes = pd.Series([21, 13, 0], index=['z', 'a', 'empty'])
    expected = pd.DataFrame({
        'chrom': pd.Categorical(['a', 'a', 'z', 'z', 'z'],
                                categories=list(sizes.index), ordered=True),
        'start': [0, 10, 0, 10, 20],
        'end': [10, 13, 10, 20, 21],
    })
    pd.testing.assert_frame_equal(binnify(sizes, 10), expected)


@pytest.mark.parametrize('seed', range(8))
@pytest.mark.parametrize('step', [1, 7, 100, 2000])
def test_binnify_matches_cooler_intervals(seed, step):
    rng = np.random.default_rng(seed)
    sizes = pd.Series(rng.integers(0, 1000, 13),
                      index=[f'c{i}' for i in rng.permutation(13)])
    expected = cooler.binnify(sizes.sort_index(), step)
    expected['chrom'] = expected['chrom'].cat.reorder_categories(sizes.index)
    pd.testing.assert_frame_equal(binnify(sizes, step), expected)


@pytest.mark.parametrize('sizes', [
    pd.Series(dtype='int64'),
    pd.Series([0, 0], index=['b', 'a']),
])
def test_empty_bins_keep_original_dtypes(sizes):
    result = binnify(sizes, 10)
    assert result.empty
    assert result['start'].dtype == result['end'].dtype == np.dtype('float64')
    assert list(result['chrom'].cat.categories) == list(sizes.index)
    assert result['chrom'].cat.ordered


@pytest.mark.parametrize('length,step,trim,starts,ends', [
    (31, 10, 3, [3, 10, 20, 28], [10, 20, 28, 28]),
    (6, 10, 3, [0], [6]),
    (21.5, 10, 0, [0, 10, 20], [10, 20, 21]),
    (2**32 + 1, 2**31, 0, [0, 2**31, 2**32], [2**31, 2**32, 2**32 + 1]),
    # Preserve the original float-based ceil behavior outside the fast path.
    (2**53 + 1, 2**53, 0, [0], [2**53 + 1]),
    (2**53 + 2, 2**53 + 2, 0, [0], [2**53 + 2]),
])
def test_binnify_trim_and_coordinate_boundaries(length, step, trim, starts, ends):
    result = binnify(pd.Series([length], index=['a']), step, trim)
    assert result['start'].tolist() == starts
    assert result['end'].tolist() == ends
    assert result['start'].dtype == result['end'].dtype == np.dtype('int64')


@pytest.mark.parametrize('dtype', ['uint64', 'Int64', 'object'])
def test_binnify_integer_input_dtypes(dtype):
    sizes = pd.Series([21, 10], index=['b', 'a'], dtype=dtype)
    pd.testing.assert_frame_equal(binnify(sizes, 10), binnify(sizes.astype('int64'), 10))


def test_binnify_preserves_duplicate_category_error():
    with pytest.raises(ValueError, match='unique'):
        binnify(pd.Series([10, 20], index=['a', 'a']), 10)


@pytest.mark.parametrize('chrom,starts,ends,expected', [
    (['a', 'a', 'b', 'b'], [0, 10, 0, 10], [10, 13, 10, 11], 10),
    (['a', 'a', 'a'], [0, 10, 21], [10, 21, 22], None),
    (['b', 'a', 'b', 'a'], [0, 0, 10, 10], [10, 10, 11, 19], 10),
    (['a', 'b'], [0, 0], [10, 10], None),
    ([], [], [], None),
    (['a', None, 'a', np.nan], [0, 0, 10, 0], [10, 77, 12, 99], 10),
    (['a', 'a'], [2**53, 2**53 + 11], [2**53 + 11, 2**53 + 14], 11),
    (['a', 'a'], [0, 2**53 + 1], [2**53 + 1, 2**53 + 2], 2**53 + 1),
])
@pytest.mark.parametrize('categorical', [False, True])
def test_binsize_matches_cooler_semantics(chrom, starts, ends, expected, categorical):
    bins = pd.DataFrame({'chrom': chrom, 'start': np.array(starts, dtype=np.int64),
                         'end': np.array(ends, dtype=np.int64)})
    if categorical:
        bins['chrom'] = pd.Categorical(bins['chrom'], categories=['b', 'a', 'unused'])
    # Selection must be positional even if DataFrame labels are duplicated.
    bins.index = [0] * len(bins)
    assert cooler.util.get_binsize(bins) == expected
    assert _infer_cooler_binsize(bins) == expected


@pytest.mark.parametrize('dtype', ['int8', 'int32', 'int64', 'uint32', 'uint64', 'float32', 'float64'])
def test_binsize_numeric_dtypes(dtype):
    bins = pd.DataFrame({'chrom': ['a', 'b', 'a', 'b'],
                         'start': np.array([0, 0, 10, 10], dtype=dtype),
                         'end': np.array([10, 10, 14, 15], dtype=dtype)})
    expected = cooler.util.get_binsize(bins)
    actual = _infer_cooler_binsize(bins)
    assert actual == expected == 10
    assert type(actual) is type(expected)


@pytest.mark.parametrize('starts,ends', [
    (pd.Series([0, 10], dtype=object), pd.Series([10, 12], dtype=object)),
    (pd.Series([0, 10], dtype='Int64'), pd.Series([10, pd.NA], dtype='Int64')),
    (pd.Series([0., 10.]), pd.Series([10., np.nan])),
    (pd.Series([0., 10.]), pd.Series([np.inf, 12.])),
])
def test_binsize_unusual_columns_use_cooler_fallback(monkeypatch, starts, ends):
    bins = pd.DataFrame({'chrom': ['a', 'a'], 'start': starts, 'end': ends})
    original = cooler.util.get_binsize
    calls = []

    def reference(frame):
        calls.append(frame)
        return original(frame)

    monkeypatch.setattr(cooler.util, 'get_binsize', reference)
    expected = original(bins)
    assert _infer_cooler_binsize(bins) == expected
    assert len(calls) == 1 and calls[0] is bins


def test_cooler_context_restores_metadata_and_dtypes_after_nested_error():
    names = ('BIN_DTYPE', 'CHROMSIZE_DTYPE', 'COORD_DTYPE', 'PIXEL_DTYPES', 'get_binsize')
    original = {name: getattr(_create, name) for name in names}
    public_infer = cooler.util.get_binsize
    small = binnify(pd.Series([21], index=['a']), 10)
    large = binnify(pd.Series([2**32 + 1], index=['a']), 2**31)
    with adaptive_cooler_storage(small):
        assert _create.get_binsize is _infer_cooler_binsize
        assert cooler.util.get_binsize is public_infer
        assert _create.COORD_DTYPE is np.uint8
        with pytest.raises(RuntimeError, match='test failure'):
            with adaptive_cooler_storage(large):
                assert _create.COORD_DTYPE is np.uint64
                raise RuntimeError('test failure')
        assert _create.COORD_DTYPE is np.uint8
        assert _create.get_binsize is _infer_cooler_binsize
    assert all(getattr(_create, name) is value for name, value in original.items())


def test_concurrent_cooler_writes_keep_each_tables_metadata(tmp_path):
    original_infer = _create.get_binsize

    def write(number, length, step):
        bins = binnify(pd.Series([length], index=['a']), step)
        pixels = pd.DataFrame({'bin1_id': [0], 'bin2_id': [0], 'count': [3]})
        output = str(tmp_path / f'{number}.cool')
        with adaptive_cooler_storage(bins):
            cooler.create_cooler(output, bins, pixels, ordered=True)
        return output

    inputs = [(0, 21, 10), (1, 2**32 + 1, 2**31), (2, 5, 10)]
    with ThreadPoolExecutor(max_workers=3) as pool:
        paths = list(pool.map(lambda args: write(*args), inputs))
    for path, (_, length, step) in zip(paths, inputs):
        matrix = cooler.Cooler(path)
        assert matrix.binsize == (step if length > step else None)
        assert matrix.info['sum'] == 3
        with h5py.File(path) as h5:
            assert h5['bins/end'][-1] == length
            assert h5['bins/end'].dtype == np.dtype('uint64' if length > 2**32 else 'uint8')
            for group in ('chroms', 'bins', 'indexes', 'pixels'):
                for dataset in h5[group].values():
                    assert dataset.compression == 'gzip'
                    assert dataset.compression_opts == 6
    assert _create.get_binsize is original_infer
