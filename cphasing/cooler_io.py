"""Bounded parallel compression for CPhasing's ordered integer Cooler writes."""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from contextvars import ContextVar
from inspect import signature
from itertools import islice
import logging
import os
from threading import get_ident
import zlib

import h5py
import numpy as np

logger = logging.getLogger(__name__)
_COMPRESSION_THREADS = ContextVar('cphasing_cooler_compression_threads', default=1)


def _lossless_integer_cast(values, dtype):
    """Return storage bytes, or None to retain HDF5's conversion semantics."""
    if values.dtype.kind not in 'iu' or dtype.kind not in 'iu':
        return None
    if values.size and not np.can_cast(values.dtype, dtype, casting='safe'):
        limits = np.iinfo(dtype)
        # NumPy signed/unsigned scalar comparisons can promote to float64.
        # Python ints preserve the boundaries at 2**63 and 2**64 exactly.
        if int(values.min()) < int(limits.min) or int(values.max()) > int(limits.max):
            return None
    return np.ascontiguousarray(values, dtype=dtype)


def _supports_direct_chunks(dataset):
    filters = dataset.id.get_create_plist()
    pipeline = [filters.get_filter(i) for i in range(filters.get_nfilters())]
    return (
        dataset.ndim == 1 and dataset.chunks is not None
        and dataset.dtype.kind in 'iu' and dataset.dtype.itemsize in (1, 2, 4, 8)
        and dataset.dtype.metadata is None and dataset.fillvalue == 0
        and [item[0] for item in pipeline] == [2, 1]
        and pipeline[0][2] == (dataset.dtype.itemsize,)
        and pipeline[1][2] == (6,)
    )


def _encode_chunks(job):
    name, offset, values, step = job
    blocks = (len(values) + step - 1) // step
    if len(values) != blocks * step:
        padded = np.zeros(blocks * step, dtype=values.dtype)
        padded[:len(values)] = values
        values = padded
    # Apply the dataset's exact shuffle -> deflate filter chain, retaining
    # its byte order, physical chunk boundaries and zero-filled final chunk.
    shuffled = np.ascontiguousarray(
        values.view(np.uint8).reshape(blocks, step, values.dtype.itemsize).transpose(0, 2, 1)
    ).reshape(blocks, -1)
    return [(name, offset + i * step, zlib.compress(row, level=6))
            for i, row in enumerate(shuffled)]


def _emit_chunks(pool, jobs, datasets, workers):
    # Executor.map eagerly submits every job on Python 3.12. Bound both
    # pending jobs and completed compressed buffers, including slow jobs.
    jobs = iter(jobs)
    pending = deque(pool.submit(_encode_chunks, job) for job in islice(jobs, 2 * workers))
    while pending:
        for name, offset, compressed in pending.popleft().result():
            # Only the caller thread accesses HDF5.
            datasets[name].id.write_direct_chunk((offset,), compressed, filter_mask=0)
        for job in islice(jobs, 1):
            pending.append(pool.submit(_encode_chunks, job))


def _write_pixels(handle, datasets, iterable, workers, offset_dtype):
    columns = list(datasets)
    n_bins = len(next(iter(datasets.values())).parent.parent['bins/start'])
    counts = np.zeros(n_bins, dtype=offset_dtype)
    steps = {name: dataset.chunks[0] for name, dataset in datasets.items()}
    tails = {name: np.empty(0, dtype=dataset.dtype) for name, dataset in datasets.items()}
    written = dict.fromkeys(columns, 0)
    nnz, total, previous = 0, 0, -1
    direct = True
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for batch in iterable:
            batch = {name: np.asarray(batch[name]) for name in columns}
            n = len(batch[columns[0]])
            if any(values.ndim != 1 or len(values) != n for values in batch.values()):
                raise ValueError('Cooler pixel columns must be one-dimensional and have equal lengths')
            if not n:
                continue
            if direct:
                prepared = {name: _lossless_integer_cast(batch[name], dataset.dtype)
                            for name, dataset in datasets.items()}
                if any(values is None for values in prepared.values()):
                    # A later batch may need HDF5's rounding/clipping or type
                    # conversion. Flush pending tails before regular writes;
                    # never replay or discard part of a one-shot iterator.
                    for name, dataset in datasets.items():
                        dataset[written[name]:nnz] = tails[name]
                    direct, counts = False, None
                    logger.debug('Using regular HDF5 writes for pixel type conversion.')
            if counts is not None:
                ids = prepared['bin1_id']
                if (int(ids[0]) < previous or int(ids[0]) < 0 or int(ids[-1]) >= n_bins
                        or np.any(ids[1:] < ids[:-1])):
                    # Let the original indexer retain its existing behavior
                    # for inputs outside the sorted, valid-bin fast path.
                    counts = None
                else:
                    previous = int(ids[-1])
                    counts += np.bincount(ids.astype(np.intp, copy=False), minlength=n_bins)
            jobs = []
            for name, dataset in datasets.items():
                dataset.resize((nnz + n,))
                if not direct:
                    dataset[nnz:nnz+n] = batch[name]
                    continue
                data = prepared[name]
                if len(tails[name]):
                    data = np.concatenate((tails[name], data), dtype=dataset.dtype)
                step = steps[name]
                full = len(data) // step * step
                tails[name] = data[full:].copy()
                for start in range(0, full, 16 * step):
                    jobs.append((name, written[name] + start, data[start:min(start+16*step, full)], step))
                written[name] += full
            _emit_chunks(pool, jobs, datasets, workers)
            nnz += n
            total += batch['count'].sum()
        if direct:
            _emit_chunks(pool, [(name, written[name], tails[name], steps[name])
                                for name in columns if len(tails[name])], datasets, workers)
        for dataset in datasets.values():
            dataset.resize((nnz,))
        handle.flush()
    offsets = None
    if counts is not None:
        offsets = np.empty(n_bins + 1, dtype=offset_dtype)
        offsets[0] = 0
        np.cumsum(counts, out=offsets[1:])
    return nnz, total, offsets


@contextmanager
def parallel_cooler_writer(threads):
    """Scope private Cooler hooks under utilities._COOLER_DTYPE_LOCK.

    Called only by adaptive_cooler_storage. Other threads, external locks,
    non-integer storage and other filter chains retain the original writer.
    No compression settings, schema or dataset chunk sizes are changed.
    """
    token = _COMPRESSION_THREADS.set(threads)
    try:
        with _parallel_writer_hooks(threads):
            yield
    finally:
        _COMPRESSION_THREADS.reset(token)


@contextmanager
def _parallel_writer_hooks(threads):
    from cooler.create import _create

    if threads <= 1 or not hasattr(h5py.h5d.DatasetID, 'write_direct_chunk'):
        yield
        return
    original_write, original_index = _create.write_pixels, _create.index_pixels
    try:
        supported = (
            tuple(signature(original_write).parameters) ==
            ('filepath', 'grouppath', 'columns', 'iterable', 'h5opts', 'lock')
            and tuple(signature(original_index).parameters) == ('grp', 'n_bins', 'nnz'))
    except (TypeError, ValueError):
        supported = False
    if not supported:
        logger.debug('Using original Cooler writer: unsupported private API signature.')
        yield
        return
    owner = get_ident()
    cache = {}

    def write(filepath, grouppath, columns, iterable, h5opts, lock):
        if (get_ident() != owner or _COMPRESSION_THREADS.get() != threads or lock is not None
                or set(columns) != {'bin1_id', 'bin2_id', 'count'} or len(columns) != 3):
            return original_write(filepath, grouppath, columns, iterable, h5opts, lock)
        with h5py.File(filepath, 'r+') as handle:
            datasets = {col: handle[grouppath][col] for col in columns}
            if all(_supports_direct_chunks(dataset) for dataset in datasets.values()):
                key = (os.path.realpath(filepath), handle[grouppath].name)
                cache.pop(key, None)
                logger.debug('Writing Cooler pixels with %d compression threads (gzip 6).', threads)
                nnz, total, offsets = _write_pixels(
                    handle, datasets, iterable, threads, _create.BIN1OFFSET_DTYPE)
                if offsets is not None:
                    cache[key] = offsets
                return nnz, total
        return original_write(filepath, grouppath, columns, iterable, h5opts, lock)

    def index(grp, n_bins, nnz):
        if get_ident() == owner and _COMPRESSION_THREADS.get() == threads:
            offsets = cache.pop((os.path.realpath(grp.file.filename), grp.name), None)
            if offsets is not None and len(offsets) == n_bins + 1 and offsets[-1] == nnz:
                return offsets
        return original_index(grp, n_bins, nnz)

    _create.write_pixels, _create.index_pixels = write, index
    try:
        yield
    finally:
        _create.write_pixels, _create.index_pixels = original_write, original_index
        cache.clear()
