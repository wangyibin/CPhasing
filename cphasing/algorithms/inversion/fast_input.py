"""Exact PQS preparation using Arrow buffers and optional native kernels.

All passing molecules contribute to weights, including trans, ambiguous and
unplaced contacts. Source and row order remain unchanged for model reduction.
"""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing
import os
from pathlib import Path
import time

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from . import contacts, native

SEGMENT = np.dtype([(key, '<i8') for key in ('low', 'high', 'start', 'end', 'offset', 'length')]
                   + [(key, '<i4') for key in ('orientation', 'sign', 'group', 'node')])
BUCKET_BITS = 6
logger = contacts.logger


class PlacementIndex:
    def __init__(self, placements):
        self.placements = placements
        self._names = pa.array(list(placements), type=pa.large_string())
        # A lookup miss uses index -1, the final empty range.
        self._ranges = np.zeros((len(placements) + 1, 2), dtype=np.int64)
        self._dictionary_cache = ()
        segments = []
        for chrom_index, rows in enumerate(placements.values()):
            first = len(segments)
            events = defaultdict(lambda: [[], []])
            for i, row in enumerate(rows):
                if row[1] <= row[0]:
                    continue
                events[row[0]][0].append(i)
                events[row[1]][1].append(i)
            active = set()
            points = sorted(events)
            for low, high in zip(points, points[1:]):
                active.difference_update(events[low][1])
                active.update(events[low][0])
                if not active:
                    continue
                if len(active) > 1:
                    segments.append((low, high, 0, 0, 0, 0, 1, 1, -2, -1))
                else:
                    start, end, offset, orientation, group, node, length, sign = rows[next(iter(active))]
                    segments.append((low, high, start, end, offset, length,
                                     1 if orientation == '+' else -1, sign, group, node))
            self._ranges[chrom_index] = first, len(segments)
        self.segments = np.array(segments, dtype=SEGMENT)

    def dictionary(self, values):
        if not isinstance(values, pa.Array):
            values = pa.array(values, type=pa.large_string())
        # Arrow compares logical values, including order, nulls and slices.
        for previous, ranges in self._dictionary_cache:
            if values.equals(previous):
                return ranges, self.segments
        indices = pc.index_in(values.cast(pa.large_string()), value_set=self._names)
        codes = pc.fill_null(indices, -1).to_numpy()
        ranges = self._ranges[codes].ravel()
        self._dictionary_cache = ((values, ranges),) + self._dictionary_cache[:3]
        return ranges, self.segments


def integer_array(column, keep, error):
    if column.null_count and np.any(column.is_null().to_numpy(zero_copy_only=False)[keep.astype(bool)]):
        raise ValueError(error)
    column = pc.fill_null(column, 0)
    return np.ascontiguousarray(column.cast(pa.int64()).to_numpy(zero_copy_only=False), dtype=np.int64)


def hash_ids(column, keep, scope, seed):
    if column.null_count and np.any(column.is_null().to_numpy(zero_copy_only=False)[keep.astype(bool)]):
        raise ValueError('Inversion refinement requires nonempty, stable molecule/read IDs.')
    column = pc.fill_null(column, '')
    if not pa.types.is_large_string(column.type):
        column = column.cast(pa.large_string())
    offsets = np.frombuffer(column.buffers()[1], np.int64, count=len(column) + 1, offset=8 * column.offset)
    buffer = column.buffers()[2]
    data = np.frombuffer(buffer, np.uint8) if buffer is not None else np.empty(0, np.uint8)
    prefix = np.frombuffer(f'{seed}\0{scope}\0'.encode(), np.uint8)
    result = np.empty(len(column), np.uint64)
    native._native.input_hash_strings(data, offsets, keep, prefix, result)
    return result


def map_side(chrom, position, keep, index):
    if not pa.types.is_dictionary(chrom.type):
        chrom = chrom.dictionary_encode()
    ranges, segments = index.dictionary(chrom.dictionary)
    codes = np.ascontiguousarray(
        pc.fill_null(chrom.indices.cast(pa.int32()), -1).to_numpy(zero_copy_only=False), dtype=np.int32)
    positions = integer_array(position, keep, 'Inversion contacts contain missing endpoint coordinates.')
    groups, nodes, points = np.empty(len(chrom), np.int32), np.empty(len(chrom), np.int32), np.empty(len(chrom))
    native._native.input_map_points(codes, positions, keep, ranges, segments.view(np.uint8), groups, nodes, points)
    return groups, nodes, points


def prepare_batch(batch, index, scope, min_mapq, seed):
    n = batch.num_rows
    rid = next((name for name in contacts.ID_COLUMNS if name in batch.schema.names), None)
    if rid is None or not set(contacts.COORD_COLUMNS) <= set(batch.schema.names):
        raise ValueError('Inversion refinement needs read_id/read_idx and both contact coordinates.')
    qualities = [name for name in ('mapq', 'mapq1', 'mapq2') if name in batch.schema.names]

    def text_type(dtype):
        if pa.types.is_dictionary(dtype):
            dtype = dtype.value_type
        return pa.types.is_string(dtype) or pa.types.is_large_string(dtype)

    def integer_type(dtype):
        # UInt64 can overflow Int64. Keep the established filter/cast order
        # for those schemas, including overflows in filtered-out positions.
        return pa.types.is_integer(dtype) and not pa.types.is_uint64(dtype)

    if (not (pa.types.is_string(batch[rid].type) or pa.types.is_large_string(batch[rid].type))
            or any(not text_type(batch[name].type) for name in ('chrom1', 'chrom2'))
            or any(not integer_type(batch[name].type) for name in ['pos1', 'pos2', *qualities])):
        import polars as pl
        frame = pl.from_arrow(batch).rename({rid: 'molecule'})
        cis, ids, stats = contacts._prepare_batch(
            frame, contacts._placement_frame(index.placements), scope, min_mapq, seed)
        if cis is None:
            return np.empty(0, contacts.CONTACT_DTYPE), np.empty(0, np.int32), ids, stats
        records = cis.select(*contacts.CONTACT_DTYPE.names).to_numpy(structured=True).astype(
            contacts.CONTACT_DTYPE, copy=False)
        return records, cis['group'].to_numpy(), ids, stats

    keep = np.ones(n, np.uint8)
    if any(batch[name].null_count for name in qualities):
        raise ValueError('Inversion contacts contain missing mapping qualities.')
    for name in qualities:
        keep &= (batch[name].cast(pa.int64()).to_numpy(zero_copy_only=False) >= min_mapq).astype(np.uint8)
    stats = Counter(input_pairs=n, low_mapq_pairs=n - int(keep.sum()))
    if not np.any(keep):
        return np.empty(0, contacts.CONTACT_DTYPE), np.empty(0, np.int32), np.empty(0, np.uint64), +stats
    ids = hash_ids(batch[rid], keep, scope, seed)
    g1, u, x = map_side(batch['chrom1'], batch['pos1'], keep, index)
    g2, v, y = map_side(batch['chrom2'], batch['pos2'], keep, index)
    passed = keep.astype(bool)
    ambiguous = passed & ((g1 == -2) | (g2 == -2))
    valid = passed & (g1 >= 0) & (g2 >= 0)
    cis = valid & (g1 == g2)
    stats.update(ambiguous_pairs=int(ambiguous.sum()),
                 unplaced_or_outside_pairs=int((passed & ~valid & ~ambiguous).sum()),
                 trans_pairs=int((valid & ~cis).sum()), cis_pairs=int(cis.sum()))
    records = np.empty(stats['cis_pairs'], contacts.CONTACT_DTYPE)
    for key, values in [('u', u), ('v', v), ('x', x), ('y', y), ('read_id', ids)]:
        records[key] = values[cis]
    return records, g1[cis], ids[passed], +stats


_INDEX = None


def initialize(placements):
    global _INDEX
    _INDEX = PlacementIndex(placements)


def prepare_source(index, source, scope, directory, min_mapq, seed):
    target = Path(directory) / f'source-{index:06d}'
    target.mkdir()
    stats, timings = Counter(), Counter()
    files, all_ids = {}, []
    with pq.ParquetFile(source) as reader:
        names = reader.schema_arrow.names
        rid = next((name for name in contacts.ID_COLUMNS if name in names), None)
        if rid is None or not set(contacts.COORD_COLUMNS) <= set(names):
            raise ValueError(f'{source}: inversion refinement needs read_id/read_idx and both contact coordinates.')
        columns = [rid, *contacts.COORD_COLUMNS, *[name for name in ('mapq', 'mapq1', 'mapq2') if name in names]]
        batches = reader.iter_batches(batch_size=contacts.BATCH_SIZE, columns=columns, use_threads=False)
        while True:
            start = time.perf_counter()
            try:
                batch = next(batches)
            except StopIteration:
                break
            timings['decode_seconds'] += time.perf_counter() - start
            start = time.perf_counter()
            records, groups, ids, counts = prepare_batch(batch, _INDEX, scope, min_mapq, seed)
            timings['transform_seconds'] += time.perf_counter() - start
            stats.update(counts)
            all_ids.append(ids)
            start = time.perf_counter()
            for group in np.unique(groups):
                path = target / f'{group}.bin'
                with path.open('ab') as stream:
                    records[groups == group].tofile(stream)
                files[int(group)] = str(path)
            timings['write_seconds'] += time.perf_counter() - start
    start = time.perf_counter()
    ids = np.concatenate(all_ids) if all_ids else np.empty(0, np.uint64)
    partitioned, offsets = np.empty_like(ids), np.empty((1 << BUCKET_BITS) + 1, np.int64)
    native._native.input_partition_ids(ids, BUCKET_BITS, partitioned, offsets)
    molecule_file = target / 'molecules.bin'
    partitioned.tofile(molecule_file)
    timings['partition_write_seconds'] += time.perf_counter() - start
    return index, files, str(molecule_file), offsets.tolist(), stats, dict(timings)


def count_bucket(bucket, sources):
    size = sum(offsets[bucket + 1] - offsets[bucket] for path, offsets in sources)
    values, cursor = np.empty(size, np.uint64), 0
    for path, offsets in sources:
        length = offsets[bucket + 1] - offsets[bucket]
        if not length:
            continue
        block = np.memmap(path, np.uint64, 'r', offset=offsets[bucket] * 8, shape=(length,))
        values[cursor:cursor + length] = block
        cursor += length
        del block
    summary = np.empty(7, np.uint64)
    native._native.input_radix_count(values, summary)
    return [int(x) for x in summary]


def prepare_contacts(path, groups, directory, min_mapq=1, seed=42, block_map=None, threads=1):
    """Called only for PQS when the installed extension has input kernels."""
    started = time.perf_counter()
    path, directory = Path(path), Path(directory)
    placements = contacts.source_placements(groups, block_map)
    sources = contacts._pqs_sources(path, min_mapq)
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else os.cpu_count() or 1
    workers = min(threads, len(sources), cpus)
    logger.info('Inversion contacts: preparing %d sources with %d processes (native PQS input).', len(sources), workers)
    results, stats, timings = {}, Counter(), Counter()
    with contacts._input_thread_limits(), ProcessPoolExecutor(max_workers=workers,
            mp_context=multiprocessing.get_context('spawn'), initializer=initialize, initargs=(placements,)) as pool:
        futures = [pool.submit(prepare_source, i, source, scope, str(directory), min_mapq, seed)
                   for i, (scope, source) in enumerate(sources)]
        for future in as_completed(futures):
            i, files, molecules, offsets, counts, elapsed = future.result()
            results[i] = (files, molecules, offsets)
            stats.update(counts)
            timings.update(elapsed)
            logger.debug('Inversion contacts: %d/%d sources, %s pairs processed, %.1f s elapsed.',
                         len(results), len(sources), format(stats['input_pairs'], ','), time.perf_counter() - started)
        scan_seconds = time.perf_counter() - started
        logger.info('Inversion contacts: counting molecules in %d buckets across all sources (including trans contacts).',
                    1 << BUCKET_BITS)
        count_start = time.perf_counter()
        segments = [(results[i][1], results[i][2]) for i in range(len(sources))]
        summaries = list(pool.map(count_bucket, range(1 << BUCKET_BITS), [segments] * (1 << BUCKET_BITS)))
        total = sum(row[0] for row in summaries)
        nonempty = [row for row in summaries if row[0]]
        uniform = bool(nonempty) and min(row[1] for row in nonempty) == max(row[2] for row in nonempty)
        if uniform:
            np.save(directory / 'molecule_uniform_count.npy', np.int64(nonempty[0][1]))
            for name in ('molecule_ids.npy', 'molecule_counts.npy'):
                (directory / name).unlink(missing_ok=True)
            buckets = [sum(row[k] for row in summaries) for k in range(3, 7)]
            molecule_stats = {'molecules': total, 'pool_molecules': dict(zip(
                contacts.POOLS, [buckets[0] + buckets[1], buckets[2], buckets[3]]))}
        else:
            # Exact fallback for irregular multiplicities (or an empty input).
            molecule_stats = pool.submit(contacts._count_molecules, [p for p, o in segments], str(directory)).result()
        count_seconds = time.perf_counter() - count_start
    files = [[] for _ in groups]
    for i in range(len(sources)):
        for group, path in results[i][0].items():
            files[group].append(path)
        Path(results[i][1]).unlink()
    stats = dict(stats)
    stats.update(molecule_stats)
    stats['preparation'] = dict(backend='native-pqs', workers=workers, sources=len(sources),
        scan_seconds=scan_seconds, count_seconds=count_seconds, cache_files=sum(map(len, files)),
        uniform_index_elided=uniform, worker_stage_seconds=dict(timings), molecule_buckets=1 << BUCKET_BITS)
    logger.info('Inversion contacts: ready in %.1f s; %s cis pairs, %s molecules.',
                time.perf_counter() - started, format(stats.get('cis_pairs', 0), ','), format(stats['molecules'], ','))
    return files, stats
