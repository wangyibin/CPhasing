#!/usr/bin/env python
# -*- coding:utf-8 -*-


"""Refine sorter tours transactionally before HaplotypeAlign reads them."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import logging
import multiprocessing
import os
from pathlib import Path
import shutil
import tempfile
import time

import numpy as np
from threadpoolctl import threadpool_limits

from .config import settings_for
from .contacts import POOLS, load_group, prepare_contacts
from .joint_search import search
from .kernels import BACKEND
from .native import inversion_backend, unavailable_reason
from .joint_bridge_model import JointBridgeModel


logger = logging.getLogger(__name__)


def read_tours(paths, lengths):
    groups = []
    seen = set()
    for path in paths:
        path = Path(path).absolute()
        if path in seen:
            raise ValueError(f"Duplicate tour path: {path}")
        seen.add(path)
        lines = [line.strip() for line in path.read_text().splitlines()
                 if line.strip() and not line.startswith("#")]
        if not lines:
            raise ValueError(f"Empty scaffold tour: {path}")
        tokens = lines[-1].split()
        if any(len(token) < 2 or token[-1] not in ("+", "-") for token in tokens):
            raise ValueError(f"Invalid signed contig in scaffold tour: {path}")
        names = [token[:-1] for token in tokens]
        if len(names) != len(set(names)):
            raise ValueError(f"Repeated contig in scaffold tour: {path}")
        missing = [name for name in names if name not in lengths or int(lengths[name]) <= 0]
        if missing:
            raise ValueError(f"{path}: missing or nonpositive Count_RE lengths: {', '.join(missing[:5])}")
        groups.append({"path": str(path), "name": path.stem, "names": names,
                       "lengths": [int(lengths[name]) for name in names],
                       "signs": [1 if token[-1] == "+" else -1 for token in tokens],
                       "input_sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    return groups


def _searchable_bin_count(lengths):
    """Return the number of 250 kb model bins, or zero for groups outside the size limits."""
    if not 2 <= len(lengths) <= 512:
        return 0
    bins = sum((int(length) - 1) // 250_000 + 1 for length in lengths)
    return bins if bins <= 4096 else 0


def refine_layout(pools, lengths, config):
    """Pure model adapter; coordinates and signs are relative to the input tour."""
    started = time.perf_counter()
    lengths = np.asarray(lengths, dtype=np.int64)
    initial = np.arange(len(lengths), dtype=np.int32), np.ones(len(lengths), dtype=np.int8)
    counts = {pool: len(np.unique(pools[pool]["read_id"])) for pool in POOLS}
    record = {"pool_molecules": counts, "backend": BACKEND,
              "inversion_kernel": inversion_backend(), "status": "unchanged"}
    reason = None
    if len(lengths) < 2:
        reason = "fewer_than_two_units"
    elif min(counts.values()) < config["decision"]["minimum_new_join_molecules"]:
        reason = "insufficient_independent_molecules"
    elif not np.any(pools["training"]["u"] != pools["training"]["v"]):
        reason = "no_inter_unit_training_contacts"
    # The current model is dense and the complete reversal scan is quadratic.
    # Abstain explicitly instead of silently coarsening the validated model.
    elif not _searchable_bin_count(lengths):
        reason = "model_size_limit"
    if reason:
        record.update(status="skipped", reason=reason, seconds=time.perf_counter() - started)
        return initial, record
    with threadpool_limits(limits=1):
        model = JointBridgeModel(pools["training"], lengths, config["model"])
        views = {pool: model.view(pools[pool]) for pool in POOLS}
        model_seconds = time.perf_counter() - started
        layout, audit = search(model, views["training"], views["validation"], initial,
                               config["search"], config["decision"], confirmation=views["confirmation"])
    if sorted(layout[0].tolist()) != list(range(len(lengths))) or not np.all(np.isin(layout[1], [-1, 1])):
        raise RuntimeError("Inversion refinement produced an invalid signed permutation.")
    changed = not (np.array_equal(layout[0], initial[0]) and np.array_equal(layout[1], initial[1]))
    record.update(status="changed" if changed else "unchanged", model=model.diagnostics,
                  search=audit, performance_counters=dict(model.counters), model_seconds=model_seconds,
                  seconds=time.perf_counter() - started)
    return layout, record


def _worker(index, group, files, directory, config):
    started = time.perf_counter()
    pools = load_group(files, directory)
    layout, record = refine_layout(pools, group["lengths"], config)
    order, signs = layout
    final_signs = signs * np.array(group["signs"], dtype=np.int8)
    record.update(group=group["name"], names=group["names"], initial_signs=group["signs"],
                  order=order.tolist(), signs=final_signs.tolist(), total_seconds=time.perf_counter() - started)
    return index, record


def _dump(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


class ScaffoldInversionRefiner:
    def __init__(self, contacts, output_dir="logs/inversion_refinement", min_mapq=1, seed=42,
                 block_map=None):
        self.contacts = Path(contacts).absolute()
        if not self.contacts.exists():
            raise ValueError(f"Inversion contact input does not exist: {self.contacts}")
        self.output_dir = Path(output_dir).absolute()
        self.block_map = Path(block_map).absolute() if block_map else None
        self.min_mapq = min_mapq
        self.seed = seed
        self._completed = None

    def write_protection(self, agp, output):
        from .protection import write_protection

        if self._completed is None:
            raise ValueError("No completed inversion refinement is available for this AGP")
        groups, records, config, directory = self._completed
        return write_protection(agp, output, groups, records, config,
                                block_map=self.block_map, run_directory=directory)

    def run(self, tours, lengths, threads=8):
        self._completed = None
        started = time.perf_counter()
        groups = read_tours(tours, lengths)
        if not groups:
            return None
        if threads < 1:
            raise ValueError("Inversion refinement requires at least one worker (--threads >= 1).")
        config = settings_for(len(groups))
        self.output_dir.mkdir(parents=True, exist_ok=True)
        output = Path(tempfile.mkdtemp(prefix="run-", dir=self.output_dir))
        original, refined = output / "original", output / "refined"
        original.mkdir()
        refined.mkdir()
        for index, group in enumerate(groups):
            shutil.copy2(group["path"], original / f"{index}.tour")
        _dump(output / "inputs.json", {"contacts": str(self.contacts), "block_map": str(self.block_map) if self.block_map else None,
                                      "min_mapq": self.min_mapq, "seed": self.seed, "groups": groups, "config": config})
        logger.info("Inversion refinement: preparing contacts for %d groups; audit: %s", len(groups), output)
        if inversion_backend() == 'numpy':
            logger.warning("Inversion refinement: using NumPy fallback; %s", unavailable_reason())
        try:
            with tempfile.TemporaryDirectory(prefix=".contacts-", dir=output) as temporary:
                files, contact_stats = prepare_contacts(self.contacts, groups, temporary,
                                                       self.min_mapq, self.seed, self.block_map, threads=threads)
                load_seconds = time.perf_counter() - started
                workers = min(threads, len(groups), len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1)
                records = {}
                # Schedule the largest searchable models first, keeping input order for ties.
                indices = sorted(range(len(groups)),
                                 key=lambda i: _searchable_bin_count(groups[i]["lengths"]),
                                 reverse=True)
                logger.info("Inversion refinement: searching %d groups with %d processes (inversion kernel: %s) after %.1f s of contact preparation.",
                            len(groups), workers, inversion_backend(), load_seconds)
                search_start = time.perf_counter()
                def completed(index, record):
                    _dump(output / f"{index}.audit.json", record)
                    records[index] = record
                    logger.debug("Inversion refinement: %d/%d groups complete; %s: %s; %.1f s elapsed.",
                                len(records), len(groups), groups[index]["name"], record["status"],
                                time.perf_counter() - search_start)
                if workers == 1:
                    for index in indices:
                        _, record = _worker(index, groups[index], files[index], temporary, config)
                        completed(index, record)
                else:
                    # Forking after contact preparation can crash threadpoolctl in a search worker.
                    with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("spawn")) as pool:
                        futures = [pool.submit(_worker, index, groups[index], files[index], temporary, config) for index in indices]
                        for future in as_completed(futures):
                            index, record = future.result()
                            completed(index, record)
                search_seconds = time.perf_counter() - search_start
            for index, group in enumerate(groups):
                record = records[index]
                destination = refined / f"{index}.tour"
                if record["status"] == "changed":
                    tokens = [group["names"][node] + ("+" if record["signs"][node] > 0 else "-") for node in record["order"]]
                    destination.write_text(" ".join(tokens) + "\n")
                else:
                    shutil.copy2(original / f"{index}.tour", destination)
                if record["status"] == "skipped":
                    logger.debug("Inversion refinement retained %s: %s", group["name"], record["reason"])
            # All workers and audit serialization must succeed before publishing.
            for group in groups:
                if hashlib.sha256(Path(group["path"]).read_bytes()).hexdigest() != group["input_sha256"]:
                    raise RuntimeError(f"Tour changed during inversion refinement: {group['path']}")
            published = []
            try:
                for index, group in enumerate(groups):
                    if records[index]["status"] != "changed":
                        continue
                    target = Path(group["path"])
                    fd, staging = tempfile.mkstemp(prefix=".inversion-", dir=target.parent)
                    os.close(fd)
                    try:
                        shutil.copy2(refined / f"{index}.tour", staging)
                        os.replace(staging, target)
                    finally:
                        Path(staging).unlink(missing_ok=True)
                    published.append(index)
            except BaseException:
                for index in published:
                    shutil.copy2(original / f"{index}.tour", groups[index]["path"])
                raise
            summary = {"status": "complete", "groups": len(groups), "workers": workers,
                       "changed": sum(r["status"] == "changed" for r in records.values()),
                       "skipped": sum(r["status"] == "skipped" for r in records.values()),
                       "contacts": contact_stats, "input_seconds": load_seconds,
                       "search_wall_seconds": search_seconds, "total_seconds": time.perf_counter() - started,
                       "backend": BACKEND, "inversion_kernel": inversion_backend(), "output": str(output)}
            _dump(output / "summary.json", summary)
            _dump(self.output_dir / "latest.json", summary)
            # Retain only provenance, not the potentially large search audits,
            # while downstream alignment and AGP construction are running.
            provenance = {index: {key: record[key] for key in ("status", "order", "signs")}
                          for index, record in records.items()}
            self._completed = (groups, provenance, config, output)
            logger.info("Inversion refinement: %d/%d groups changed in %.2f s; audit: %s",
                        summary["changed"], len(groups), summary["total_seconds"], output)
            return summary
        except BaseException as exc:
            _dump(output / "failure.json", {"status": "failed", "error": str(exc)})
            raise
