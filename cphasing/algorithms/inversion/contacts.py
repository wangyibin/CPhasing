"""Stream pairs into scaffold-local contacts without splitting molecules.

Input pairs positions are one-based. Model coordinates are base centers on a
zero-based axis. Each molecule has total weight one across the filtered input,
including trans contacts, before contacts are assigned to individual scaffolds.
"""
import ast
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
import csv
import gzip
import hashlib
import logging
import multiprocessing
import os
from pathlib import Path
import time

import numpy as np


ID_COLUMNS = ("read_idx", "read_id", "readID")
COORD_COLUMNS = ("chrom1", "pos1", "chrom2", "pos2")
POOLS = ("training", "validation", "confirmation")
CONTACT_DTYPE = np.dtype([("u", "<i4"), ("v", "<i4"), ("x", "<f8"),
                          ("y", "<f8"), ("read_id", "<u8")])
BATCH_SIZE = 262144
logger = logging.getLogger(__name__)


def _molecule_id(scope, value, seed):
    if value is None or str(value) in ("", ".", "*", "nan"):
        raise ValueError("Inversion refinement requires nonempty, stable molecule/read IDs.")
    key = f"{seed}\0{scope}\0{value}".encode()
    return int.from_bytes(hashlib.blake2b(key, digest_size=8).digest(), "little")


def _pqs_sources(path, min_mapq):
    """Select one quality directory, preserving the original shard order."""
    path = Path(path)
    try:
        tree = ast.parse((path / "_metadata").read_text(), mode="eval").body
        if not isinstance(tree, ast.Dict):
            raise ValueError("PQS metadata must be a dictionary")
        # Legacy schemas contain Polars type names. Never evaluate those names.
        metadata = {ast.literal_eval(key): ast.literal_eval(value)
                    for key, value in zip(tree.keys, tree.values)
                    if ast.literal_eval(key) in ("format", "is_with_mapq", "read_idx_scope")}
    except (OSError, ValueError, SyntaxError) as exc:
        raise ValueError(f"Cannot read pairs PQS metadata: {path}/_metadata") from exc
    if metadata.get("format") != "pairs":
        raise ValueError("--inversion-contacts requires pairs PQS; convert concat/Pore-C to pairs first.")
    scope = metadata.get("read_idx_scope", "global")
    if scope not in ("global", "shard"):
        raise ValueError(f"Unsupported PQS read_idx_scope: {scope!r}")
    quality = "q1" if metadata.get("is_with_mapq", False) and min_mapq > 0 else "q0"
    shards = sorted((path / quality).glob("*.parquet"))
    if not shards:
        raise ValueError(f"No Parquet contact shards in {path / quality}")
    return [(shard.name if scope == "shard" else "", shard) for shard in shards]


def _parquet_batches(path):
    import polars as pl
    import pyarrow.parquet as pq

    with pq.ParquetFile(path) as reader:
        columns = reader.schema_arrow.names
        rid = next((name for name in ID_COLUMNS if name in columns), None)
        if rid is None or not set(COORD_COLUMNS) <= set(columns):
            raise ValueError(f"{path}: inversion refinement needs read_id/read_idx and both contact coordinates.")
        selected = [rid, *COORD_COLUMNS]
        selected.extend(name for name in ("mapq", "mapq1", "mapq2") if name in columns)
        # Arrow only decodes bounded batches; all filtering and joins use Polars.
        for batch in reader.iter_batches(batch_size=BATCH_SIZE, columns=selected, use_threads=False):
            yield pl.from_arrow(batch).rename({rid: "molecule"})


def pair_batches(path, min_mapq):
    """Yield (scope, Polars frame) without materializing coordinate rows in Python."""
    import polars as pl

    path = Path(path)
    if path.is_dir():
        for scope, shard in _pqs_sources(path, min_mapq):
            for batch in _parquet_batches(shard):
                yield scope, batch
        return

    opener = gzip.open if path.suffix == ".gz" else open
    names = ["readID", "chrom1", "pos1", "chrom2", "pos2", "strand1", "strand2"]
    batch = []
    with opener(path, "rt") as stream:
        for line_number, line in enumerate(stream, 1):
            if line.startswith("#columns:"):
                names = line.split(":", 1)[1].split()
                continue
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < len(names):
                raise ValueError(f"{path}:{line_number}: incomplete pairs row.")
            batch.append(fields[:len(names)])
            if len(batch) == BATCH_SIZE:
                yield "", pl.DataFrame(_text_batch(names, batch, path))
                batch = []
    if batch:
        yield "", pl.DataFrame(_text_batch(names, batch, path))


def _text_batch(names, rows, path):
    data = dict(zip(names, map(list, zip(*rows))))
    rid = next((name for name in ID_COLUMNS if name in data), None)
    if rid is None or not set(COORD_COLUMNS) <= set(data):
        raise ValueError(f"{path}: pairs require readID/read_id/read_idx, chrom1, pos1, chrom2, pos2.")
    data["molecule"] = data.pop(rid)
    return data


def source_placements(groups, block_map=None):
    """Map source intervals to indivisible tour units; preserve ambiguous copies."""
    placements = defaultdict(list)
    units = defaultdict(list)
    for group_index, group in enumerate(groups):
        for node, (name, length, sign) in enumerate(zip(group["names"], group["lengths"], group["signs"])):
            units[name].append((group_index, node, int(length), int(sign)))
    mapped = set()
    if block_map:
        with open(block_map) as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            required = {"Block", "Segment", "Orientation", "Start", "End", "Offset"}
            if not required <= set(reader.fieldnames or []):
                raise ValueError(f"Malformed GFA block map: {block_map}")
            for row in reader:
                unit = row["Block"]
                if unit not in units:
                    continue
                start, end, offset = int(row["Start"]) - 1, int(row["End"]), int(row["Offset"])
                if start < 0 or end <= start or offset < 0 or row["Orientation"] not in ("+", "-"):
                    raise ValueError(f"Invalid GFA source interval for {unit}")
                for group_index, node, length, sign in units[unit]:
                    if offset + end - start > length:
                        raise ValueError(f"GFA block map exceeds Count_RE length for {unit}")
                    placements[row["Segment"]].append((start, end, offset, row["Orientation"], group_index, node, length, sign))
                mapped.add(unit)
    for unit, locations in units.items():
        if unit not in mapped:
            for group_index, node, length, sign in locations:
                placements[unit].append((0, length, 0, "+", group_index, node, length, sign))
    return placements


def map_endpoint(placements, chrom, position):
    point = int(position) - 0.5
    matches = [row for row in placements.get(chrom, ()) if row[0] <= point < row[1]]
    if len(matches) != 1:
        return None, "ambiguous" if len(matches) > 1 else "unplaced_or_outside"
    start, end, offset, orientation, group, node, length, sign = matches[0]
    local = offset + (point - start if orientation == "+" else end - point)
    return (group, node, local if sign > 0 else length - local), None


def _placement_frame(placements):
    import polars as pl

    rows = [(chrom, start, end, offset, 1 if orientation == "+" else -1,
             group, node, length, sign)
            for chrom, intervals in placements.items()
            for start, end, offset, orientation, group, node, length, sign in intervals]
    return pl.DataFrame(rows, orient="row", schema={
        "chrom": pl.String, "start": pl.Int64, "end": pl.Int64, "offset": pl.Int64,
        "orientation": pl.Int8, "group": pl.Int32, "node": pl.Int32,
        "length": pl.Int64, "sign": pl.Int8})


def _map_endpoints(frame, placements, side):
    import polars as pl

    points = frame.select("_row", pl.col(f"chrom{side}").cast(pl.String).alias("chrom"),
                          pl.col(f"pos{side}").cast(pl.Int64).alias("position"))
    if points["position"].null_count():
        raise ValueError("Inversion contacts contain missing endpoint coordinates.")
    matches = points.join(placements, on="chrom", how="inner").filter(
        (pl.col("position") > pl.col("start")) & (pl.col("position") <= pl.col("end")))
    point = pl.col("position").cast(pl.Float64) - .5
    local = pl.col("offset") + pl.when(pl.col("orientation") > 0).then(
        point - pl.col("start")).otherwise(pl.col("end") - point)
    matches = matches.with_columns(pl.when(pl.col("sign") > 0).then(local).otherwise(
        pl.col("length") - local).alias("local"))
    return matches.group_by("_row").agg(
        pl.len().alias(f"matches{side}"), pl.col("group").first().alias(f"group{side}"),
        pl.col("node").first().alias("u" if side == 1 else "v"),
        pl.col("local").first().alias("x" if side == 1 else "y"))


def _prepare_batch(frame, placements, scope, min_mapq, seed):
    import polars as pl

    stats = Counter(input_pairs=frame.height)
    quality = [pl.col(key).cast(pl.Int64) >= min_mapq
               for key in ("mapq", "mapq1", "mapq2") if key in frame.columns]
    if quality:
        if any(frame[key].null_count() for key in ("mapq", "mapq1", "mapq2") if key in frame.columns):
            raise ValueError("Inversion contacts contain missing mapping qualities.")
        frame = frame.filter(pl.all_horizontal(quality))
    stats["low_mapq_pairs"] = stats["input_pairs"] - frame.height
    if not frame.height:
        return None, np.array([], dtype=np.uint64), +stats
    frame = frame.with_row_index("_row")
    if frame["molecule"].null_count():
        raise ValueError("Inversion refinement requires nonempty, stable molecule/read IDs.")
    unique = frame["molecule"].unique(maintain_order=True)
    hashed = pl.Series("read_id", [_molecule_id(scope, value, seed) for value in unique], dtype=pl.UInt64)
    if len(unique) == frame.height:
        frame = frame.with_columns(hashed)
    else:
        frame = frame.join(pl.DataFrame([unique, hashed]), on="molecule", how="left", maintain_order="left")
    # Count every passing contact, including trans and ambiguous/unplaced ones.
    ids = frame["read_id"].to_numpy()
    mapped = frame.select("_row", "read_id")
    for side in (1, 2):
        mapped = mapped.join(_map_endpoints(frame, placements, side), on="_row", how="left", maintain_order="left")
    mapped = mapped.with_columns(pl.col("matches1", "matches2").fill_null(0))
    ambiguous = (pl.col("matches1") > 1) | (pl.col("matches2") > 1)
    valid = (pl.col("matches1") == 1) & (pl.col("matches2") == 1)
    stats["ambiguous_pairs"] = mapped.select(ambiguous.sum()).item()
    stats["unplaced_or_outside_pairs"] = mapped.select((~valid & ~ambiguous).sum()).item()
    stats["trans_pairs"] = mapped.select((valid & (pl.col("group1") != pl.col("group2"))).sum()).item()
    cis = mapped.filter(valid & (pl.col("group1") == pl.col("group2"))).select(
        pl.col("group1").alias("group"), *CONTACT_DTYPE.names)
    stats["cis_pairs"] = cis.height
    return cis, ids, +stats


def _prepare_source(index, source, scope, is_parquet, placements, directory, min_mapq, seed):
    directory = Path(directory) / f"source-{index:06d}"
    directory.mkdir()
    mapping = _placement_frame(placements)
    batches = ((scope, frame) for frame in _parquet_batches(source)) if is_parquet else pair_batches(source, min_mapq)
    stats, files = Counter(), {}
    molecule_file = directory / "molecules.bin"
    with molecule_file.open("wb") as molecules:
        for batch_scope, frame in batches:
            cis, ids, counts = _prepare_batch(frame, mapping, batch_scope, min_mapq, seed)
            stats.update(counts)
            ids.astype("<u8", copy=False).tofile(molecules)
            if cis is None:
                continue
            for (group,), part in cis.partition_by("group", as_dict=True, maintain_order=True).items():
                target = directory / f"{group}.bin"
                values = part.select(*CONTACT_DTYPE.names).to_numpy(structured=True).astype(CONTACT_DTYPE, copy=False)
                with target.open("ab") as stream:
                    values.tofile(stream)
                files[group] = str(target)
    return index, files, str(molecule_file), stats


def _count_molecules(paths, directory):
    import polars as pl

    parts = [np.memmap(path, dtype="<u8", mode="r") for path in paths if Path(path).stat().st_size]
    ids = np.concatenate(parts) if parts else np.array([], dtype=np.uint64)
    # Sort in Polars, then run-length count without a hash table for every pair.
    ids = pl.Series("read_id", ids).sort().to_numpy()
    starts = np.r_[0, np.flatnonzero(ids[1:] != ids[:-1]) + 1] if len(ids) else np.array([], dtype=np.int64)
    counts = np.diff(np.r_[starts, len(ids)])
    ids = ids[starts]
    np.save(Path(directory) / "molecule_ids.npy", ids)
    np.save(Path(directory) / "molecule_counts.npy", counts)
    # Many Hi-C inputs have one pair per molecule. Verify uniformity globally,
    # including trans/unplaced pairs, before avoiding per-group ID lookups.
    uniform = Path(directory) / "molecule_uniform_count.npy"
    if len(counts) and np.all(counts == counts[0]):
        np.save(uniform, counts[0])
    else:
        uniform.unlink(missing_ok=True)
    return {"molecules": len(ids), "pool_molecules": {name: int(np.sum(_pool_mask(ids, name))) for name in POOLS}}


@contextmanager
def _input_thread_limits():
    # Spawn avoids inheriting a running Polars pool from the pipeline. Set the
    # limits before spawning/importing Polars; changing them afterwards is late.
    names = ("POLARS_MAX_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
    previous = {name: os.environ.get(name) for name in names}
    try:
        os.environ.update({name: "1" for name in names})
        yield
    finally:
        for name, value in previous.items():
            if value is None:
                os.environ.pop(name, None)
            else:
                os.environ[name] = value


def prepare_contacts(path, groups, directory, min_mapq=1, seed=42, block_map=None, threads=1):
    """Prepare contacts with the available backend, preserving global weights."""
    if threads < 1:
        raise ValueError("Contact preparation requires --threads >= 1.")
    from .native import input_available
    if Path(path).is_dir() and input_available():
        from .fast_input import prepare_contacts as prepare_pqs
        return prepare_pqs(path, groups, directory, min_mapq, seed, block_map, threads)
    return _prepare_contacts_columnar(path, groups, directory, min_mapq, seed, block_map, threads)


def _prepare_contacts_columnar(path, groups, directory, min_mapq=1, seed=42, block_map=None, threads=1):
    """Map shards with Polars, retaining source order and global molecule weights."""
    if threads < 1:
        raise ValueError("Contact preparation requires --threads >= 1.")
    started = time.perf_counter()
    path, directory = Path(path), Path(directory)
    placements = source_placements(groups, block_map)
    sources = _pqs_sources(path, min_mapq) if path.is_dir() else [("", path)]
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
    workers = min(threads, len(sources), cpus)
    logger.info("Inversion contacts: preparing %d sources with %d processes (Polars: 1 thread/process).",
                len(sources), workers)
    results, stats = {}, Counter()
    with _input_thread_limits(), ProcessPoolExecutor(max_workers=workers,
            mp_context=multiprocessing.get_context("spawn")) as pool:
        futures = [pool.submit(_prepare_source, index, source, scope, path.is_dir(),
                               placements, str(directory), min_mapq, seed)
                   for index, (scope, source) in enumerate(sources)]
        for future in as_completed(futures):
            index, files, molecules, counts = future.result()
            results[index] = (files, molecules)
            stats.update(counts)
            logger.debug("Inversion contacts: %d/%d sources, %s pairs processed, %.1f s elapsed.",
                        len(results), len(sources), format(stats["input_pairs"], ","), time.perf_counter() - started)
        scan_seconds = time.perf_counter() - started
        logger.info("Inversion contacts: counting molecules across all sources (including trans contacts).")
        count_start = time.perf_counter()
        molecule_stats = pool.submit(_count_molecules,
            [results[i][1] for i in range(len(sources))], str(directory)).result()
        count_seconds = time.perf_counter() - count_start
    files = [[] for _ in groups]
    # Completion order must not change contact order or floating-point sums.
    for index in range(len(sources)):
        for group, source_file in results[index][0].items():
            files[group].append(source_file)
        Path(results[index][1]).unlink()
    stats = dict(stats)
    stats.update(molecule_stats)
    stats["preparation"] = {"workers": workers, "sources": len(sources), "scan_seconds": scan_seconds,
                            "count_seconds": count_seconds, "cache_files": sum(map(len, files))}
    logger.info("Inversion contacts: ready in %.1f s; %s cis pairs, %s molecules.",
                time.perf_counter() - started, format(stats.get("cis_pairs", 0), ","), format(stats["molecules"], ","))
    return files, stats


def _pool_mask(ids, pool):
    bucket = ids % 4
    return bucket < 2 if pool == "training" else bucket == (2 if pool == "validation" else 3)


def load_group(files, directory):
    parts = []
    for path in files:
        if Path(path).suffix == ".bin":
            data = np.memmap(path, dtype=CONTACT_DTYPE, mode="r")
            parts.append({key: data[key] for key in CONTACT_DTYPE.names})
        else:
            with np.load(path) as data:
                parts.append({key: data[key] for key in CONTACT_DTYPE.names})
    data = {key: np.concatenate([part[key] for part in parts]) for key in parts[0]} if parts else {
        key: np.array([], dtype=dtype) for key, dtype in (("u", np.int32), ("v", np.int32),
            ("x", float), ("y", float), ("read_id", np.uint64))}
    uniform = Path(directory) / "molecule_uniform_count.npy"
    if uniform.exists():
        data["weight"] = np.full(len(data["read_id"]), 1.0 / np.load(uniform).item())
    else:
        ids = np.load(Path(directory) / "molecule_ids.npy", mmap_mode="r")
        counts = np.load(Path(directory) / "molecule_counts.npy", mmap_mode="r")
        data["weight"] = 1.0 / counts[np.searchsorted(ids, data["read_id"])]
    pools = {}
    for pool in POOLS:
        mask = _pool_mask(data["read_id"], pool)
        pools[pool] = {key: values[mask] for key, values in data.items()}
    return pools
