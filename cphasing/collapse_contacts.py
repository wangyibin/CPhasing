"""Whole-molecule evidence for joint rescue, independent of rescued copies."""

import ast
from collections import Counter, defaultdict
from contextlib import contextmanager, nullcontext
import hashlib
import json
import logging
import os
from pathlib import Path
from threading import Lock, get_ident
from time import perf_counter

import numpy as np
import polars as pl
from scipy.sparse import csr_matrix, load_npz, save_npz, triu

from .algorithms.hypergraph import HyperGraph
from .collapse_joint import ContactEvidence
from .pqs_validation import validate_pqs

logger = logging.getLogger(__name__)
RECIPE = "joint-rescue-q1-whole-molecule-v1"
PAIRS_RECIPE = "joint-rescue-pairs-q1-row-ordinal-v1"
OUTPUTS = ("metadata.json", "fit_upper.npz", "heldout_upper.npz")
COLUMNS = ["read_idx", "chrom", "start", "end", "read_start", "read_end",
           "mapping_quality", "filter_reason"]


class RescueTimings:
    """Optional wall-clock spans; concurrent worker spans are not CPU seconds."""

    def __init__(self):
        self.origin = perf_counter()
        self.main_thread = get_ident()
        self.events = []
        self.lock = Lock()

    def start(self):
        return perf_counter()

    def record(self, stage, started):
        ended = perf_counter()
        event = (stage, get_ident(), started-self.origin, ended-self.origin)
        with self.lock:
            self.events.append(event)

    @contextmanager
    def step(self, stage):
        started = self.start()
        try:
            yield
        finally:
            self.record(stage, started)

    def write(self, path, **sections):
        grouped = defaultdict(list)
        for stage, thread, start, end in self.events:
            grouped[stage].append((start, end, thread))
        stages = {}
        for stage, spans in grouped.items():
            durations = [end-start for start, end, _ in spans]
            active, previous_end = 0.0, float("-inf")
            for start, end, _ in sorted(spans):
                active += max(0.0, end-max(start, previous_end))
                previous_end = max(previous_end, end)
            stages[stage] = dict(calls=len(spans), elapsed_sum_seconds=sum(durations),
                elapsed_max_seconds=max(durations), active_wall_seconds=active,
                worker_elapsed_seconds=sum(end-start for start, end, thread in spans
                                           if thread != self.main_thread))
        report = dict(clock="perf_counter", main_thread=self.main_thread,
            note="Elapsed spans include waiting. Worker times overlap and are not CPU time. "
                 "active_wall_seconds is the interval union for each stage; stages also overlap.",
            sections=sections, stages=stages,
            event_columns=["stage", "thread", "start_seconds", "end_seconds"], events=self.events)
        Path(path).write_text(json.dumps(report, indent=2)+"\n")
        logger.info("Rescue timing report: %s", path)
        for stage, row in sorted(stages.items(), key=lambda item: -item[1]["elapsed_sum_seconds"]):
            logger.info("Rescue timing %s: summed elapsed %.3fs, active wall %.3fs (%d calls)",
                        stage, row["elapsed_sum_seconds"], row["active_wall_seconds"], row["calls"])


def timing_step(timings, stage):
    return timings.step(stage) if timings is not None else nullcontext()


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_metadata(source):
    """Read format flags without evaluating Polars types in legacy metadata."""
    tree = ast.parse((Path(source) / "_metadata").read_text(), mode="eval").body
    fields = {ast.literal_eval(k): v for k, v in zip(tree.keys, tree.values)}
    defaults = dict(format=None, is_with_mapq=True, complete_groups=False, read_idx_scope="global")
    return {key: ast.literal_eval(fields.get(key, ast.Constant(default)))
            for key, default in defaults.items()}


def validate_source(source, sizes=None):
    """Require source contacts, with complete molecule coordinates for Pore-C."""
    source = Path(source)
    valid = validate_pqs(source)
    if not valid.valid or valid.contact_format not in {"concat", "porec", "pairs"}:
        raise ValueError(
            "Joint rescue requires native concat/porec PQS or Hi-C pairs PQS input. "
            "Convert text contacts to PQS, or use --no-joint-rescue for text or .hg input. "
            f"Input: {source}; {valid.error or valid.contact_format}"
        )
    metadata = source_metadata(source)
    is_pairs = valid.contact_format == "pairs"
    if not is_pairs and (metadata["complete_groups"] is not True or metadata["read_idx_scope"] != "global"):
        raise ValueError(
            "Joint rescue requires complete_groups=True and read_idx_scope='global' "
            "in PQS metadata. Rebuild the native PQS with complete molecules, "
            "or use --no-joint-rescue."
        )
    if sizes is not None:
        source_sizes = {n: int(length) for n, length in
                        (line.split() for line in (source / "_contigsizes").read_text().splitlines()
                         if line.strip())}
        if source_sizes != sizes:
            raise ValueError("Joint-rescue contig sizes differ from the input PQS; use matching source contigs")
    def order(path):
        return (0, int(path.stem)) if path.stem.isdigit() else (1, path.name)
    partition = "q0" if is_pairs and not metadata["is_with_mapq"] else "q1"
    shards = sorted((source / partition).glob("*.parquet"), key=order)
    if is_pairs:
        return shards  # validate_pqs has already checked both pair endpoints.
    for shard in shards:
        missing = set(COLUMNS) - set(pl.read_parquet_schema(shard))
        if missing:
            raise ValueError(
                f"Joint-rescue PQS shard {shard} lacks molecule columns {sorted(missing)}. "
                "Rebuild the native PQS with read coordinates and filter annotations, "
                "or use --no-joint-rescue."
            )
    return shards


def split_ids(ids):
    """Stable 80/20 split by original numeric read ID, before copy expansion."""
    with np.errstate(over="ignore"):
        x = np.asarray(ids, dtype=np.uint64) + np.uint64(0x9E3779B97F4A7C15)
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        x ^= x >> np.uint64(31)
    return x % np.uint64(5) == 0


def mark_ids(seen, ids):
    """Reject split molecules; a bounded bitmap avoids retaining all read IDs."""
    ids = np.unique(np.asarray(ids, dtype=np.uint64))
    if not len(ids):
        return seen
    if ids[-1] > 1_000_000_000:
        raise ValueError("Joint-rescue read IDs exceed the bitmap limit; renumber native PQS IDs or use --no-joint-rescue")
    size = int(ids[-1] // np.uint64(8)) + 1
    if size > len(seen):
        seen = np.pad(seen, (0, size-len(seen)))
    offsets = (ids >> np.uint64(3)).astype(np.int64)
    masks = (np.uint64(1) << (ids & np.uint64(7))).astype(np.uint8)
    if np.any(seen[offsets] & masks):
        raise ValueError("A read occurs in multiple PQS shards; joint rescue needs complete, globally unique molecules")
    np.bitwise_or.at(seen, offsets, masks)
    return seen


def _previous_read_end(frame):
    """Shift each read's prefix maximum; read groups must be contiguous."""
    ends, ids = frame["read_end"], frame["read_idx"]
    if (not frame.is_empty() and ends.dtype.is_integer() and ids.dtype.is_integer()
            and not ends.null_count() and not ids.null_count() and ends.min() >= 0):
        read_ids = ids.to_numpy()
        first = np.empty(frame.height, dtype=bool)
        first[0] = True
        first[1:] = read_ids[1:] != read_ids[:-1]
        codes = np.cumsum(first, dtype=np.uint64)
        codes -= np.uint64(1)
        bits = int(ends.max()).bit_length()
        if bits <= 64 and int(codes[-1]) <= (2**64 - 1) >> bits:
            # A later read's high bits exceed every earlier read's code.
            # One global prefix maximum therefore resets at each boundary,
            # while the low bits retain the exact within-read maximum.
            codes <<= np.uint64(bits)
            codes |= ends.to_numpy().astype(np.uint64, copy=False)
            np.maximum.accumulate(codes, out=codes)
            codes &= np.uint64((1 << bits) - 1)
            previous = pl.Series("previous_end", codes).cast(ends.dtype).shift(1)
            return previous.set(pl.Series(first), None)
    # Preserve the original null, signed-coordinate and oversized-input behavior.
    return frame.select(
        pl.col("read_end").cum_max().shift(1).over("read_idx").alias("previous_end")).to_series()


def clean(frame, timings=None):
    with timing_step(timings, "quality_filter"):
        frame = frame.filter((pl.col("mapping_quality") >= 1) & (pl.col("mapping_quality") < 255)
                             & (pl.col("filter_reason") == "pass"))
    with timing_step(timings, "alignment_deduplicate"):
        frame = frame.unique(subset=["read_idx", "chrom", "start", "end", "read_start", "read_end"])
    with timing_step(timings, "molecule_order_filter"):
        counts = frame.group_by("read_idx").len().filter((pl.col("len") >= 2) & (pl.col("len") <= 50))
        frame = frame.join(counts.select("read_idx"), on="read_idx", how="semi")
    with timing_step(timings, "read_coordinate_sort"):
        frame = frame.sort(["read_idx", "read_start", "read_end"])
    with timing_step(timings, "overlap_window"):
        frame = frame.with_columns(_previous_read_end(frame))
    with timing_step(timings, "overlap_find_bad"):
        bad = frame.filter(pl.col("previous_end")-pl.col("read_start").cast(pl.Int64) > 10).select("read_idx").unique()
    with timing_step(timings, "overlap_exclude"):
        return frame.join(bad, on="read_idx", how="anti").with_columns(pl.col("chrom").cast(pl.String)), bad.height


def molecule_incidence(frame, contig_idx, sizes, mapping_df, timings=None):
    """Reuse the Pore-C loader, retaining original IDs and binary membership."""
    from .hypergraph import process_pore_c_table

    with timing_step(timings, "joint_contig_aggregation"):
        if not set(frame["chrom"].unique()) <= contig_idx.keys():
            raise ValueError("Unknown source contig in joint-rescue PQS evidence")
        nodes = process_pore_c_table(frame, contig_idx, sizes, min_order=1, max_order=50,
                                    edge_length=None, mapping_df=mapping_df, dense_read_ids=False)
    with timing_step(timings, "incidence_build"):
        # Split by the original IDs, not the dense column indices needed by sparse H.
        read_ids, columns = np.unique(nodes["read_idx"].to_numpy(), return_inverse=True)
        H = csr_matrix((np.ones(nodes.height, dtype=np.float32),
                        (nodes["chrom_idx"].to_numpy(), columns)),
                       shape=(len(contig_idx), len(read_ids)))
    return H, read_ids


def _strict_upper_csr(counts):
    """Extract col > row directly from CSR, preserving triu's canonical output."""
    if not isinstance(counts, csr_matrix):
        return triu(counts, k=1, format="csr")
    if counts.nnz == 0:
        return csr_matrix(counts.shape, dtype=counts.dtype)
    row_counts = np.diff(counts.indptr)
    rows = np.repeat(np.arange(counts.shape[0], dtype=counts.indices.dtype), row_counts)
    keep = counts.indices > rows
    nonempty = np.flatnonzero(row_counts)
    indptr = np.zeros(counts.shape[0] + 1, dtype=counts.indptr.dtype)
    # Skip empty rows: reduceat would otherwise count the next row's first item.
    indptr[nonempty + 1] = np.add.reduceat(keep, counts.indptr[nonempty], dtype=indptr.dtype)
    np.cumsum(indptr, out=indptr)
    upper = csr_matrix((counts.data[keep], counts.indices[keep], indptr), shape=counts.shape)
    # Match triu(..., format="csr") for unsorted indices and duplicate entries.
    # Keep explicit zeros; weighting and batch accumulation happen afterwards.
    upper.sum_duplicates()
    return upper


def project_molecules(H, timings=None):
    """Use the unchanged clique kernel, applying joint weights in float64."""
    with timing_step(timings, "projection_prepare"):
        H = H.tocsc()
        degrees = np.diff(H.indptr)
        matrix = csr_matrix((H.shape[0], H.shape[0]), dtype=np.float64)
        active_degrees = np.unique(degrees[degrees >= 2])
    for degree in active_degrees:
        with timing_step(timings, "projection_prepare"):
            columns = np.flatnonzero(degrees == degree)
        # The public kernel uses float32. Unit-weight counts are exact up to
        # 2**24; batch larger inputs before applying 1/(d-1) in float64.
        for start in range(0, len(columns), 2**24):
            with timing_step(timings, "clique_expansion"):
                counts = HyperGraph.clique_expansion_init(
                    H[:, columns[start:start + 2**24]], min_weight=0, use_high_order=False)
            with timing_step(timings, "projection_upper_triangle"):
                upper = _strict_upper_csr(counts)
            with timing_step(timings, "projection_cast_float64"):
                upper = upper.astype(np.float64)
            with timing_step(timings, "projection_weight"):
                upper.data /= int(degree) - 1
            with timing_step(timings, "projection_accumulate"):
                matrix += upper
    return matrix


def load_conflicts(alleletable, similarity=.85):
    conflicts = defaultdict(set)
    if alleletable is None:
        logger.warning("Joint rescue has no allele table; only identical-source copy conflicts are available")
        return conflicts
    with Path(alleletable).open() as stream:
        for number, line in enumerate(stream, 1):
            f = line.split()
            if not f or f[0].startswith("#"):
                continue
            try:
                a, b = f[2:4]
                n1, n2, shared = map(int, f[4:7])
                strong = float(f[7]) >= similarity and min(n1, n2) > 0 and shared/min(n1, n2) >= .5
            except (ValueError, IndexError) as exc:
                raise ValueError(f"Malformed allele2 record in {alleletable}, line {number}") from exc
            if a != b and strong:
                conflicts[a].add(b)
                conflicts[b].add(a)
    return conflicts


def load_cache(cache, source, sizes, shards):
    cache, source = Path(cache), Path(source)
    manifest = json.loads((cache / "manifest.json").read_text())
    recipe = PAIRS_RECIPE if source_metadata(source)["format"] == "pairs" else RECIPE
    if manifest.get("contact_recipe") != recipe:
        # Read the already-audited v0 experiment cache without importing lab code.
        scripts = {Path(p).name: value for p, value in manifest.get("scripts", {}).items()}
        if (recipe != RECIPE
                or scripts.get("contacts.py") != "6904944d49acfc63f9dbdc4308123824496a88916ca485ea1f12c29830b6a5c7"
                or scripts.get("extract_contacts.py") != "0d59bff73e199752aa22a4b1f658b0a569c68aa667f90211596d0961b180376b"):
            raise ValueError("Unrecognized joint-rescue contact recipe; rebuild the evidence cache")
    if sha(source / "_metadata") != manifest["source_metadata_sha256"]:
        raise ValueError("Joint-rescue cache was built from different PQS metadata")
    records = manifest["pqs_shards"]
    if len(records) != len(shards) or len({r.get("name", Path(r["path"]).name) for r in records}) != len(shards):
        raise ValueError("Joint-rescue cache has a different set of PQS shards")
    expected = {r.get("name", Path(r["path"]).name): r for r in records}
    for path in shards:
        old = expected.get(path.name)
        if old is None or not Path(old["path"]).exists() or not path.samefile(old["path"]):
            raise ValueError(f"Joint-rescue cache has a different source shard: {path}")
        stat = path.stat()
        if (stat.st_size, stat.st_mtime_ns) != (old["size"], old["mtime_ns"]):
            raise ValueError(f"Joint-rescue source shard changed: {path}")
    for name in OUTPUTS:
        if sha(cache / name) != manifest["outputs"][name]:
            raise ValueError(f"Joint-rescue evidence checksum mismatch: {cache / name}")
    metadata = json.loads((cache / "metadata.json").read_text())
    if set(metadata["nodes"]) != set(sizes):
        raise ValueError("Joint-rescue cache and contig sizes have different source names")
    if "contig_sizes" in metadata and metadata["contig_sizes"] != sizes:
        raise ValueError("Joint-rescue cache has different source lengths")
    matrices = {}
    for split in ("fit", "heldout"):
        upper = load_npz(cache / f"{split}_upper.npz")
        if (upper.diagonal() != 0).any() or (upper - triu(upper)).nnz:
            raise ValueError("Joint-rescue cache must store each contact once in the strict upper triangle")
        matrices[split] = (upper + upper.T).tocsr()
    return metadata, matrices, manifest


class ContactCacheBuilder:
    """Consume raw shards shared with HyperExtractor, before either set of filters.

    Workers calculate independent shard contributions. Reduction stays in source
    order so scheduling cannot change floating-point addition or read-ID checks.
    Only reduced contributions, never whole input shards, wait for earlier jobs.
    """

    recipe = RECIPE

    def __init__(self, destination, source, sizes, shards):
        self.destination, self.source = Path(destination), Path(source)
        self.destination.mkdir(parents=True, exist_ok=True)
        self.sizes, self.shards = sizes, shards
        self.names = sorted(sizes)
        self.contig_idx = {name: i for i, name in enumerate(self.names)}
        self.mapping_df = pl.DataFrame({"chrom": self.names, "chrom_idx": range(len(self.names))})
        self.matrices = {s: csr_matrix((len(self.names), len(self.names)), dtype=float)
                         for s in ("fit", "heldout")}
        self.exposure = {s: np.zeros(len(self.names), dtype=np.int64) for s in self.matrices}
        self.stamps = [dict(path=str(p.resolve()), name=p.name, size=p.stat().st_size,
                           mtime_ns=p.stat().st_mtime_ns) for p in shards]
        self.positions = {p.absolute(): i for i, p in enumerate(shards)}
        self.metadata_hash = sha(self.source / "_metadata")
        self.seen, self.stats = np.zeros(0, dtype=np.uint8), Counter()
        self.pending, self.processed = {}, set()
        self.next_index = 0
        self.lock = Lock()
        self.timings = RescueTimings() if os.environ.get("CPHASING_RESCUE_TIMING") == "1" else None

    def read_shard(self, path, *, columns=COLUMNS):
        index = self.positions.get(Path(path).absolute())
        if index is None:
            # e.g. rescue -q 0 uses q0; joint evidence must still use q1.
            with timing_step(self.timings, "parquet_read"):
                return pl.read_parquet(path, columns=columns)
        with timing_step(self.timings, "parquet_read"):
            frame = pl.read_parquet(path, columns=list(dict.fromkeys([*COLUMNS, *columns])))
        with timing_step(self.timings, "molecule_ids_and_exposure"):
            ids = frame["read_idx"].unique().to_numpy()
        cleaned, rejected = clean(frame, self.timings)
        H, read_ids = molecule_incidence(cleaned, self.contig_idx, self.sizes, self.mapping_df, self.timings)
        with timing_step(self.timings, "molecule_ids_and_exposure"):
            heldout = split_ids(read_ids)
            degrees = H.getnnz(axis=0).astype(np.int64)
            observations = int((degrees * (degrees - 1) // 2).sum())
        contributions = {}
        for split, held in (("fit", False), ("heldout", True)):
            with timing_step(self.timings, "molecule_ids_and_exposure"):
                split_H = H[:, heldout == held]
                counts = split_H.getnnz(axis=1)
                indices = np.flatnonzero(counts)
            matrix = project_molecules(split_H, self.timings)
            contributions[split] = (indices, counts[indices], matrix)
        self.reduce_shard(path, index, ids, dict(source_molecules=len(ids), overlap_rejections=rejected,
                                               undirected_observations=observations), contributions)
        return frame.select(columns)

    def reduce_shard(self, path, index, ids, statistics, contributions):
        """Publish a shard in source order; only Pore-C needs cross-shard ID checks."""
        stat, stamp = Path(path).stat(), self.stamps[index]
        if (stat.st_size, stat.st_mtime_ns) != (stamp["size"], stamp["mtime_ns"]):
            raise ValueError(f"PQS changed while building joint-rescue evidence: {path}")
        wait_started = self.timings.start() if self.timings is not None else None
        with self.lock:
            if self.timings is not None:
                self.timings.record("reduction_lock_wait", wait_started)
                reduce_started = self.timings.start()
            if index in self.processed:
                raise ValueError(f"Joint-rescue source shard was read twice: {path}")
            self.processed.add(index)
            self.pending[index] = (ids, statistics, contributions)
            while self.next_index in self.pending:
                raw_ids, statistics, contributions = self.pending.pop(self.next_index)
                if raw_ids is not None:
                    self.seen = mark_ids(self.seen, raw_ids)
                self.stats.update(statistics)
                for split, (indices, counts, matrix) in contributions.items():
                    self.exposure[split][indices] += counts
                    self.matrices[split] += matrix
                self.next_index += 1
                if self.next_index % 25 == 0 or self.next_index == len(self.shards):
                    logger.debug("Joint-rescue contacts: %d/%d shards", self.next_index, len(self.shards))
            if self.timings is not None:
                self.timings.record("shard_reduce", reduce_started)

    def finish(self):
        for index, path in enumerate(self.shards):
            if index not in self.processed:
                self.read_shard(path)
        if sha(self.source / "_metadata") != self.metadata_hash:
            raise ValueError("PQS metadata changed while building joint-rescue evidence")
        for split, matrix in self.matrices.items():
            save_npz(self.destination / f"{split}_upper.npz", matrix)
        metadata = dict(nodes=self.names, contig_sizes=self.sizes,
                        exposure={s: v.tolist() for s, v in self.exposure.items()})
        (self.destination / "metadata.json").write_text(json.dumps(metadata)+"\n")
        manifest = dict(contact_recipe=self.recipe, source_metadata_sha256=self.metadata_hash,
                        pqs_shards=self.stamps, statistics=dict(self.stats),
                        outputs={name: sha(self.destination / name) for name in OUTPUTS})
        (self.destination / "manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")


class PairContactCacheBuilder(ContactCacheBuilder):
    """Each Hi-C row is one contact, independent of optional/legacy read IDs.

    The split hashes its ordinal in numerically ordered source shards, before
    filtering. Cache validation binds those ordinals to the original shards.
    """

    recipe = PAIRS_RECIPE

    def __init__(self, destination, source, sizes, shards):
        import pyarrow.parquet as pq

        super().__init__(destination, source, sizes, shards)
        self.with_mapq = source_metadata(source)["is_with_mapq"]
        self.columns = ["chrom1", "chrom2"] + (["mapq"] if self.with_mapq else [])
        rows = [pq.read_metadata(path).num_rows for path in shards]
        self.offsets = np.cumsum([0, *rows], dtype=np.uint64)

    def read_shard(self, path, *, columns=None):
        columns = self.columns if columns is None else columns
        index = self.positions.get(Path(path).absolute())
        if index is None:
            with timing_step(self.timings, "parquet_read"):
                return pl.read_parquet(path, columns=columns)
        with timing_step(self.timings, "parquet_read"):
            frame = pl.read_parquet(path, columns=list(dict.fromkeys([*self.columns, *columns])))
        with timing_step(self.timings, "pair_filter_and_incidence"):
            cleaned = frame.with_row_index("_pair_row")
            if self.with_mapq:
                cleaned = cleaned.filter((pl.col("mapq") >= 1) & (pl.col("mapq") < 255))
            endpoints = []
            for name in ("chrom1", "chrom2"):
                values = cleaned[name].cast(pl.String).replace_strict(self.contig_idx, default=None)
                if values.null_count():
                    raise ValueError("Unknown source contig in joint-rescue Hi-C evidence")
                endpoints.append(values.to_numpy().astype(np.int64, copy=False))
            a, b = endpoints
            cols = np.arange(len(cleaned))
            distinct = a != b
            rows = np.concatenate((a, b[distinct]))
            cols = np.concatenate((cols, cols[distinct]))
            H = csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)),
                           shape=(len(self.names), len(cleaned)))
            ids = cleaned["_pair_row"].to_numpy().astype(np.uint64) + self.offsets[index]
            heldout = split_ids(ids)
        contributions = {}
        for split, held in (("fit", False), ("heldout", True)):
            with timing_step(self.timings, "molecule_ids_and_exposure"):
                split_H = H[:, heldout == held]
                counts = split_H.getnnz(axis=1)
                indices = np.flatnonzero(counts)
            contributions[split] = (indices, counts[indices], project_molecules(split_H, self.timings))
        self.reduce_shard(path, index, None,
                          dict(source_pairs=len(frame), retained_pairs=len(cleaned),
                               undirected_observations=int(distinct.sum())), contributions)
        return frame.select(columns)


def contact_builder(source):
    return PairContactCacheBuilder if source_metadata(source)["format"] == "pairs" else ContactCacheBuilder


def build_cache(destination, source, sizes, shards):
    builder = contact_builder(source)(destination, source, sizes, shards)
    started = perf_counter()
    builder.finish()
    if builder.timings is not None:
        builder.timings.write(Path(destination).parent / "rescue_timing.json",
                              mode="evidence_only", evidence_build_wall_seconds=perf_counter()-started,
                              pqs_shards=len(shards))


def prepare_evidence_and_hypergraph(source, sizes, alleletable, output_dir,
                                   contig_idx, min_quality=1, threads=1, cache=None):
    """Build the rescue graph and joint evidence with one read per shared shard."""
    from .hypergraph import Extractor, HyperExtractor

    destination = Path(output_dir)
    evidence_path = Path(cache) if cache else destination / "evidence"
    builder = None
    if cache or (evidence_path / "manifest.json").exists():
        # Validate a supplied cache before doing any expensive graph work.
        evidence = prepare_evidence(source, sizes, alleletable, output_dir, cache=cache)
    else:
        shards = validate_source(source, sizes)
        builder = contact_builder(source)(evidence_path, source, sizes, shards)
        logger.info("Building rescue hypergraph and joint contacts from shared PQS reads (%d workers)", threads)
    started = perf_counter()
    if source_metadata(source)["format"] == "pairs":
        extractor = Extractor(source, contig_idx, sizes, min_quality=min_quality, threads=threads,
                              pairs_shard_reader=builder.read_shard if builder else None)
    else:
        extractor = HyperExtractor(source, contig_idx, sizes, min_quality=min_quality, threads=threads,
                                   concat_shard_reader=builder.read_shard if builder else None,
                                   concat_shard_timings=builder.timings if builder else None)
    graph_wall = perf_counter()-started
    if builder is not None:
        with timing_step(builder.timings, "evidence_finish"):
            builder.finish()
        with timing_step(builder.timings, "evidence_load"):
            evidence = prepare_evidence(source, sizes, alleletable, output_dir)
        if builder.timings is not None:
            builder.timings.write(destination / "rescue_timing.json", mode="shared_build", threads=threads,
                                  pqs_shards=len(builder.shards), hypergraph_wall_seconds=graph_wall,
                                  shared_build_wall_seconds=perf_counter()-started)
    return evidence, extractor.edges


def prepare_evidence(source, sizes, alleletable, output_dir, cache=None):
    shards = validate_source(source, sizes)
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    evidence_path = Path(cache) if cache else destination / "evidence"
    if not (evidence_path / "manifest.json").exists():
        if cache:
            raise ValueError(f"Missing joint-rescue evidence manifest in {cache}")
        build_cache(evidence_path, source, sizes, shards)
    try:
        metadata, matrices, manifest = load_cache(evidence_path, source, sizes, shards)
    except (ValueError, KeyError, OSError) as exc:
        raise ValueError(f"Invalid joint-rescue evidence cache {evidence_path}: {exc}. Use a fresh output/cache directory.") from exc
    evidence = ContactEvidence(metadata["nodes"], sizes, matrices, metadata["exposure"], load_conflicts(alleletable))
    (destination / "evidence_source.json").write_text(json.dumps(dict(
        source=str(Path(source).resolve()), cache=str(evidence_path.resolve()),
        manifest_sha256=sha(evidence_path / "manifest.json"), outputs=manifest["outputs"],
        allele_table_sha256=sha(alleletable) if alleletable else None), indent=2)+"\n")
    return evidence
