from concurrent.futures import ThreadPoolExecutor
from threading import Lock, get_ident

import cooler
from cooler.create import _create
import h5py
import numpy as np
import pandas as pd
import pytest

from cphasing import cooler_io
from cphasing.utilities import adaptive_cooler_storage, binnify


@pytest.fixture
def bins():
    return binnify(pd.Series([170], index=['a']), 10)


@pytest.fixture
def small_chunks(monkeypatch):
    original = _create.prepare_pixels

    def prepare(grp, n_bins, max_size, columns, dtypes, h5opts):
        return original(grp, n_bins, max_size, columns, dtypes, dict(h5opts, chunks=(8,)))

    monkeypatch.setattr(_create, 'prepare_pixels', prepare)


def pixels(n=33):
    ids = np.sort(np.random.default_rng(n).integers(0, 17, n))
    return pd.DataFrame({'bin1_id': ids, 'bin2_id': ids,
                         'count': np.arange(n, dtype=np.int64)})


def write(path, bins, chunks, threads=1, **kwargs):
    with adaptive_cooler_storage(bins, threads=threads):
        cooler.create_cooler(str(path), bins, iter(chunks), ordered=True,
                             dupcheck=False, **kwargs)


def equal_files(first, second, raw=False):
    with h5py.File(first) as a, h5py.File(second) as b:
        for key in set(a.attrs) - {'creation-date'}:
            np.testing.assert_array_equal(a.attrs[key], b.attrs[key])
        for group in ('chroms', 'bins', 'pixels', 'indexes'):
            assert set(a[group]) == set(b[group])
            for name in a[group]:
                x, y = a[group][name], b[group][name]
                assert x.dtype == y.dtype and x.dtype.metadata == y.dtype.metadata
                np.testing.assert_array_equal(x[:], y[:])
                for option in ('compression', 'compression_opts', 'shuffle', 'fletcher32',
                               'scaleoffset', 'chunks', 'maxshape'):
                    assert getattr(x, option) == getattr(y, option)
                if raw and group == 'pixels':
                    for start in range(0, len(x), x.chunks[0]):
                        assert x.id.read_direct_chunk((start,)) == y.id.read_direct_chunk((start,))


@pytest.mark.parametrize('dtype', ['i1', 'u1', 'i2', 'u2', 'i4', 'u4', 'i8', '>i8'])
@pytest.mark.parametrize('n', [0, 1, 7, 8, 9, 31, 32, 33, 129])
def test_chunk_boundaries_and_storage_bytes(tmp_path, bins, small_chunks, dtype, n):
    frame = pixels(n)
    if np.dtype(dtype).itemsize == 8 and n:
        frame.loc[n-1, 'count'] = 2**53 + 1
    if np.dtype(dtype) == np.dtype('i1'):
        frame['count'] %= 120
    # Missing bin IDs, duplicate rows, zero counts and irregular/empty batches.
    chunks = [frame.iloc[:0], frame.iloc[:3], frame.iloc[3:11], frame.iloc[11:]]
    first, second = tmp_path / 'old.cool', tmp_path / 'new.cool'
    opts = dict(dtypes={col: dtype for col in frame})
    write(first, bins, chunks, **opts)
    write(second, bins, chunks, threads=3, **opts)
    equal_files(first, second, raw=True)
    x, y = cooler.Cooler(str(first)), cooler.Cooler(str(second))
    if np.dtype(dtype).isnative:
        np.testing.assert_array_equal(x.matrix(balance=False)[:], y.matrix(balance=False)[:])
    else:
        # SciPy rejects non-native byte order even for the original Cooler.
        pd.testing.assert_frame_equal(x.pixels()[:], y.pixels()[:])


@pytest.mark.parametrize('source,target,value,valid', [
    ('u8', 'i8', 2**63 - 1, True), ('u8', 'i8', 2**63, False),
    ('u8', 'i8', 2**64 - 1, False), ('i8', 'u8', -1, False),
    ('i8', 'u8', 2**63 - 1, True), ('i8', 'i4', 2**31, False),
    ('i8', 'i4', -2**31, True), ('i8', 'i4', -2**31 - 1, False),
    ('u8', 'u4', 2**32, False), ('u8', 'u4', 2**32 - 1, True),
    ('f8', 'i8', 1.5, False),
])
def test_exact_integer_conversion_limits(source, target, value, valid):
    values = np.array([value], dtype=source)
    result = cooler_io._lossless_integer_cast(values, np.dtype(target))
    if valid:
        assert result.dtype == np.dtype(target) and int(result[0]) == int(value)
    else:
        assert result is None


@pytest.mark.parametrize('h5opts,dtype', [
    ({'compression': 'gzip', 'compression_opts': 4}, 'i4'),
    ({'shuffle': False}, 'i4'), ({'fletcher32': True}, 'i4'),
    ({'compression': 'lzf'}, 'i4'), ({'fillvalue': 3}, 'i4'), ({}, 'f8'),
])
def test_unsupported_storage_uses_original_writer(tmp_path, bins, h5opts, dtype, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('Unsupported storage must not use direct chunk writing')

    monkeypatch.setattr(cooler_io, '_write_pixels', forbidden)
    if 'fillvalue' in h5opts:
        # Applying an integer fillvalue to Cooler's string chrom names would
        # fail before reaching the writer; restrict it to the pixel datasets.
        original = _create.prepare_pixels

        def prepare(grp, n_bins, max_size, columns, dtypes, opts):
            return original(grp, n_bins, max_size, columns, dtypes, dict(opts, fillvalue=3))

        monkeypatch.setattr(_create, 'prepare_pixels', prepare)
        h5opts = {}
    first, second = tmp_path / 'old.cool', tmp_path / 'new.cool'
    opts = dict(dtypes={'count': dtype}, h5opts=h5opts)
    write(first, bins, [pixels()], **opts)
    write(second, bins, [pixels()], threads=2, **opts)
    equal_files(first, second)


@pytest.mark.parametrize('bad_count', [1.5, np.uint64(2**63), np.int64(2**31)])
@pytest.mark.parametrize('prefix', [0, 3, 13])
def test_type_conversion_fallback_preserves_pending_tails(tmp_path, bins, small_chunks, bad_count, prefix):
    frame = pixels(33)
    before, after = frame.iloc[:prefix], frame.iloc[prefix:].copy()
    after['count'] = bad_count
    first, second = tmp_path / 'old.cool', tmp_path / 'new.cool'
    opts = dict(dtypes={'count': 'i4'})
    write(first, bins, [before, after], **opts)
    write(second, bins, [before, after], threads=2, **opts)
    equal_files(first, second)


def test_empty_iterator_and_uint64_index(tmp_path, bins, small_chunks):
    empty = tmp_path / 'empty.cool'
    write(empty, bins, [], threads=2)
    matrix = cooler.Cooler(str(empty))
    assert matrix.info['nnz'] == 0 and len(matrix.pixels()[:]) == 0
    frame = pixels()
    output = tmp_path / 'uint64.cool'
    write(output, bins, [frame], threads=2,
          dtypes={'bin1_id': 'u8', 'bin2_id': 'u8', 'count': 'i8'})
    with h5py.File(output) as handle:
        np.testing.assert_array_equal(handle['indexes/bin1_offset'][:],
                                      np.r_[0, np.cumsum(np.bincount(frame.bin1_id, minlength=len(bins)))])
    np.testing.assert_array_equal(cooler.Cooler(str(output)).pixels()['bin1_id'][:], frame.bin1_id)


def test_external_lock_and_foreign_thread_use_original_writer(tmp_path, bins, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('Locked or foreign-thread writes must use original Cooler')

    monkeypatch.setattr(cooler_io, '_write_pixels', forbidden)
    locked, foreign = tmp_path / 'locked.cool', tmp_path / 'foreign.cool'
    write(locked, bins, [pixels()], threads=2, lock=Lock())
    with adaptive_cooler_storage(bins, threads=2), ThreadPoolExecutor(max_workers=1) as pool:
        pool.submit(cooler.create_cooler, str(foreign), bins, pixels(),
                    ordered=True, dupcheck=False).result()
    equal_files(locked, foreign)


def test_context_restores_hooks_after_compression_error(tmp_path, bins, small_chunks, monkeypatch):
    originals = (_create.write_pixels, _create.index_pixels, _create.get_binsize)

    def fail(job):
        raise RuntimeError('compression failed')

    with adaptive_cooler_storage(bins, threads=2):
        outer = (_create.write_pixels, _create.index_pixels)
        with monkeypatch.context() as patch:
            patch.setattr(cooler_io, '_encode_chunks', fail)
            with pytest.raises(RuntimeError, match='compression failed'):
                write(tmp_path / 'failed.cool', bins, [pixels()], threads=3)
        assert (_create.write_pixels, _create.index_pixels) == outer
        write(tmp_path / 'ok.cool', bins, [pixels()], threads=2)
    assert (_create.write_pixels, _create.index_pixels, _create.get_binsize) == originals
    assert cooler.Cooler(str(tmp_path / 'ok.cool')).info['sum'] == sum(range(33))


def test_compression_thread_budget_and_hdf5_thread(tmp_path, bins, small_chunks, monkeypatch):
    original_pool = cooler_io.ThreadPoolExecutor
    original_encode = cooler_io._encode_chunks
    original_emit = cooler_io._emit_chunks
    budgets, compressors, writers = [], set(), set()
    caller = get_ident()

    def pool(*args, **kwargs):
        budgets.append(kwargs['max_workers'])
        return original_pool(*args, **kwargs)

    def encode(job):
        compressors.add(get_ident())
        return original_encode(job)

    def emit(*args, **kwargs):
        writers.add(get_ident())
        return original_emit(*args, **kwargs)

    monkeypatch.setattr(cooler_io, 'ThreadPoolExecutor', pool)
    monkeypatch.setattr(cooler_io, '_encode_chunks', encode)
    monkeypatch.setattr(cooler_io, '_emit_chunks', emit)
    write(tmp_path / 'budget.cool', bins, [pixels()], threads=3)
    assert budgets == [3] and 1 <= len(compressors) <= 3
    assert caller not in compressors and writers == {caller}


def test_pending_compression_jobs_are_bounded():
    outstanding, peak = 0, 0

    class Future:
        def result(self):
            nonlocal outstanding
            outstanding -= 1
            return []

    class Pool:
        def submit(self, fn, job):
            nonlocal outstanding, peak
            outstanding += 1
            peak = max(peak, outstanding)
            return Future()

    cooler_io._emit_chunks(Pool(), range(100), {}, workers=3)
    assert outstanding == 0 and peak == 6


def test_private_api_change_falls_back(tmp_path, bins, monkeypatch):
    original = _create.write_pixels
    calls = []

    def wrapped(*args, **kwargs):
        calls.append(True)
        return original(*args, **kwargs)

    def forbidden(*args, **kwargs):
        pytest.fail('Unknown private Cooler signatures must use original writer')

    monkeypatch.setattr(_create, 'write_pixels', wrapped)
    monkeypatch.setattr(cooler_io, '_write_pixels', forbidden)
    write(tmp_path / 'api.cool', bins, [pixels()], threads=2)
    assert calls == [True] and _create.write_pixels is wrapped


def test_concurrent_contexts_restore_global_hooks(tmp_path):
    original = (_create.write_pixels, _create.index_pixels, _create.COORD_DTYPE)

    def create(number):
        length, step = (170, 10) if number % 2 else (2**32 + 1, 2**31)
        table = binnify(pd.Series([length], index=['a']), step)
        frame = pd.DataFrame({'bin1_id': [0], 'bin2_id': [0], 'count': [number+1]})
        output = tmp_path / f'{number}.cool'
        write(output, table, [frame], threads=2)
        with h5py.File(output) as handle:
            assert int(handle['bins/end'][-1]) == length
        return cooler.Cooler(str(output)).info['sum']

    with ThreadPoolExecutor(max_workers=3) as pool:
        assert list(pool.map(create, range(3))) == [1, 2, 3]
    assert (_create.write_pixels, _create.index_pixels, _create.COORD_DTYPE) == original


def test_nested_single_thread_context_does_not_inherit_parallel_writer(tmp_path, bins, monkeypatch):
    original = cooler_io._write_pixels
    budgets = []

    def capture(*args, **kwargs):
        budgets.append(args[3])
        return original(*args, **kwargs)

    monkeypatch.setattr(cooler_io, '_write_pixels', capture)
    with adaptive_cooler_storage(bins, threads=3):
        write(tmp_path / 'single.cool', bins, [pixels()], threads=1)
        write(tmp_path / 'double.cool', bins, [pixels()], threads=2)
        cooler.create_cooler(str(tmp_path / 'outer.cool'), bins, pixels(), ordered=True, dupcheck=False)
    assert budgets == [2, 3]
    equal_files(tmp_path / 'single.cool', tmp_path / 'double.cool')
