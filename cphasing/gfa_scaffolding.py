#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
Contract contact-supported GFA blocks for scaffold optimization.

The optimizer sees each accepted block as one indivisible proxy contig.  Final
AGP output is expanded back to the original unitig names and retained sequence
intervals, so proxy identifiers never leak into the assembly deliverable.
"""

from collections import OrderedDict, defaultdict
from dataclasses import dataclass
from functools import wraps
import gzip
import heapq
import logging
import os
from pathlib import Path
import pickle
import shutil
import subprocess
import sys
import tempfile
from time import perf_counter
from typing import Optional

import pandas as pd

from .core import ClusterTable, CountRE
from .gfa import EndContact, Gfa, SegmentEnd
from .utilities import rust_binary_candidate as _rust_binary_candidate, xopen


logger = logging.getLogger(__name__)


TIMING_LOG_PREFIX = "GFA preprocessing timing:"


def _log_timing(stage):
    def decorate(function):
        @wraps(function)
        def timed(*args, **kwargs):
            started = perf_counter()
            try:
                return function(*args, **kwargs)
            finally:
                logger.debug(
                    "%s %s: %.3f s",
                    TIMING_LOG_PREFIX,
                    stage,
                    perf_counter() - started,
                )

        return timed

    return decorate


MIN_SORT_MEMORY = 64 * 1024 * 1024
SORT_MEMORY_PER_THREAD = 16 * 1024 * 1024
MAX_SORT_MEMORY = 1024 * 1024 * 1024


def _flip(orientation):
    return "+" if orientation == "-" else "-"


def _record_size(value):
    """Return a conservative shallow-recursive size estimate for a sort record."""
    size = sys.getsizeof(value)
    if isinstance(value, (tuple, list)):
        size += sum(_record_size(item) for item in value)
    return size


def _read_pickle_records(path):
    with open(path, "rb") as stream:
        while True:
            try:
                yield pickle.load(stream)
            except EOFError:
                return


def _write_pickle_records(records, directory):
    descriptor, name = tempfile.mkstemp(prefix="run-", suffix=".pickle", dir=directory)
    try:
        with os.fdopen(descriptor, "wb") as stream:
            for record in records:
                pickle.dump(record, stream, protocol=pickle.HIGHEST_PROTOCOL)
    except Exception:
        Path(name).unlink(missing_ok=True)
        raise
    return Path(name)


def _merge_pickle_runs(paths):
    iterators = [_read_pickle_records(path) for path in paths]
    return heapq.merge(
        *iterators,
        key=lambda record: (record[0], record[1]),
    )


def _external_sort_records(records, directory, memory_limit, merge_fan_in):
    """Sort records with bounded memory, preserving input order within each key."""
    paths = []
    chunk = []
    chunk_size = 0
    for record in records:
        chunk.append(record)
        chunk_size += _record_size(record)
        if chunk_size >= memory_limit:
            chunk.sort(key=lambda item: (item[0], item[1]))
            paths.append(_write_pickle_records(chunk, directory))
            chunk = []
            chunk_size = 0
    if chunk:
        chunk.sort(key=lambda item: (item[0], item[1]))
        paths.append(_write_pickle_records(chunk, directory))

    while len(paths) > merge_fan_in:
        merged_paths = []
        for start in range(0, len(paths), merge_fan_in):
            group = paths[start : start + merge_fan_in]
            merged_paths.append(
                _write_pickle_records(_merge_pickle_runs(group), directory)
            )
            for path in group:
                path.unlink()
        paths = merged_paths

    if paths:
        yield from _merge_pickle_runs(paths)


def _open_intermediate_output(path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "wt", compresslevel=1)
    return open(path, "w")


def _system_sort(source, output, directory, keys, memory_limit):
    executable = shutil.which("sort")
    if executable is None:
        return False
    command = [
        executable,
        "--stable",
        "--field-separator=\t",
        f"--buffer-size={max(memory_limit, 1024 * 1024)}",
        f"--temporary-directory={directory}",
    ]
    command.extend(f"--key={key}" for key in keys)
    command.extend((f"--output={output}", str(source)))
    environment = os.environ.copy()
    environment["LC_ALL"] = "C"
    try:
        subprocess.run(
            command,
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
            text=True,
            env=environment,
        )
    except subprocess.CalledProcessError as error:
        detail = error.stderr.strip() or "unknown error"
        raise RuntimeError(f"Failed to externally sort remapped records: {detail}")
    return True


_RUST_GFA_CONTRACT_SUPPORT = {}
_RUST_GFA_GROUPED_CONTACTS = set()
_RUST_GFA_AGGREGATE_SUPPORT = {}


def _rust_gfa_contract_executable():
    executable = _rust_binary_candidate()
    if not executable:
        return None
    if executable not in _RUST_GFA_CONTRACT_SUPPORT:
        try:
            probe = subprocess.run(
                [executable, "gfa", "contract-inputs", "--help"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=10,
            )
        except (OSError, subprocess.TimeoutExpired):
            _RUST_GFA_CONTRACT_SUPPORT[executable] = False
        else:
            help_text = probe.stdout + probe.stderr
            if probe.returncode == 0 and "--contacts-output-dir" in help_text:
                _RUST_GFA_GROUPED_CONTACTS.add(executable)
            _RUST_GFA_CONTRACT_SUPPORT[executable] = (
                probe.returncode == 0
                and "--contacts-output" in help_text
                and "No such subcommand" not in help_text
            )
    return executable if _RUST_GFA_CONTRACT_SUPPORT[executable] else None


def _rust_gfa_aggregate_executable():
    executable = _rust_binary_candidate()
    if not executable:
        return None
    if executable not in _RUST_GFA_AGGREGATE_SUPPORT:
        try:
            probe = subprocess.run(
                [executable, "gfa", "aggregate-contacts", "--help"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=10,
            )
        except (OSError, subprocess.TimeoutExpired):
            _RUST_GFA_AGGREGATE_SUPPORT[executable] = False
        else:
            help_text = probe.stdout + probe.stderr
            _RUST_GFA_AGGREGATE_SUPPORT[executable] = (
                probe.returncode == 0
                and "--segments" in help_text
                and "No such subcommand" not in help_text
            )
    return executable if _RUST_GFA_AGGREGATE_SUPPORT[executable] else None


@dataclass(frozen=True)
class GfaBlockMember:
    segment: str
    orientation: str
    start: int
    end: int
    offset: int

    @property
    def length(self):
        return self.end - self.start


@dataclass(frozen=True)
class GfaScaffoldingInputs:
    cluster_table: str
    count_re: str
    split_contacts: str
    clm: Optional[str]
    block_map: str


class GfaScaffoldingPreprocessor:
    """Build and expand proxy contigs used by fast/precision scaffolding."""

    def __init__(
        self,
        gfa,
        cluster_table,
        count_re,
        split_contacts,
        clm=None,
        chimeric_bed=None,
        output_dir="gfa_scaffolding",
        min_contact_count=5,
        min_best_buddy=1.2,
        redundant_percent=100.0,
        sort_memory_limit=None,
        spool_memory_limit=8 * 1024 * 1024,
        merge_fan_in=32,
        threads=1,
    ):
        self.gfa = Gfa(gfa)
        if chimeric_bed:
            self.gfa.apply_chimeric_bed(chimeric_bed)
        self.clusters = ClusterTable(cluster_table)
        self.count_re = CountRE(count_re, minRE=1)
        self.split_contacts = str(Path(split_contacts).absolute())
        self.clm = str(Path(clm).absolute()) if clm else None
        self.output_dir = Path(output_dir).absolute()
        self.min_contact_count = min_contact_count
        self.min_best_buddy = min_best_buddy
        self.redundant_percent = redundant_percent
        self.threads = max(1, int(threads))
        if sort_memory_limit is None:
            # Rust divides this total budget across concurrent per-group sorts.
            # Scale it with available parallelism so fragmented assemblies do
            # not force every GNU sort worker into many tiny merge runs.
            sort_memory_limit = min(
                MAX_SORT_MEMORY,
                max(MIN_SORT_MEMORY, self.threads * SORT_MEMORY_PER_THREAD),
            )
        self.sort_memory_limit = max(1, int(sort_memory_limit))
        self.spool_memory_limit = max(1, int(spool_memory_limit))
        self.merge_fan_in = max(2, int(merge_fan_in))

        self.units = OrderedDict()
        self.segment_to_unit = {}
        self.segment_members = {}
        self.unit_lengths = {}
        self.half_map = {}
        self.clm_map = {}
        self.segment_groups = defaultdict(set)
        for group, segments in self.clusters.data.items():
            for segment in segments:
                self.segment_groups[segment].add(group)
        self.redundant_segments = set()
        self.prepared_clusters = OrderedDict()
        self._grouped_contacts_dirs = []

    def _redundant_segments(self):
        if self.redundant_percent is None:
            return set()
        threshold = float(self.redundant_percent)
        if threshold <= 0:
            return set(self.gfa.segments)
        if threshold > 100:
            return set()

        # The general GFA summary path materializes all intervals as pandas and
        # PyRanges objects.  Scaffolding only needs the names crossing one
        # coverage threshold, so merge the end-overlap intervals directly.
        intervals = defaultdict(list)
        segments = self.gfa.segments
        for link in self.gfa.links:
            segment1 = link["from"]
            segment2 = link["to"]
            length1 = segments[segment1]
            length2 = segments[segment2]
            overlap1 = min(link["from_overlap"], length1)
            overlap2 = min(link["to_overlap"], length2)
            intervals[segment1].append(
                (length1 - overlap1, length1)
                if link["from_orient"] == "+"
                else (0, overlap1)
            )
            intervals[segment2].append(
                (length2 - overlap2, length2)
                if link["to_orient"] == "-"
                else (0, overlap2)
            )

        redundant = set()
        for segment, ranges in intervals.items():
            required = segments[segment] * threshold / 100.0
            covered = 0
            current_start = current_end = None
            for start, end in sorted(ranges):
                if current_end is None:
                    current_start, current_end = start, end
                elif start <= current_end:
                    current_end = max(current_end, end)
                else:
                    covered += current_end - current_start
                    if covered >= required:
                        break
                    current_start, current_end = start, end
            else:
                if current_end is not None:
                    covered += current_end - current_start
            if covered >= required:
                redundant.add(segment)
        return redundant

    @staticmethod
    def _overlap_at(link, segment, side):
        if link.end1.segment == segment and link.end1.side == side:
            return link.overlap1
        if link.end2.segment == segment and link.end2.side == side:
            return link.overlap2
        raise ValueError(f"GFA link is not incident on {segment}:{side}")

    def _block_members(self, block):
        members = []
        offset = 0
        for index, (segment, orientation) in enumerate(block.segments):
            length = self.gfa.segments[segment]
            trim = 0
            if index:
                incoming_side = "L" if orientation == "+" else "R"
                trim = min(
                    length,
                    self._overlap_at(block.links[index - 1], segment, incoming_side),
                )
            if orientation == "+":
                start, end = trim, length
            else:
                start, end = 0, length - trim
            if end <= start:
                raise ValueError(
                    f"GFA overlap removes the complete sequence of {segment} in a block"
                )
            member = GfaBlockMember(segment, orientation, start, end, offset)
            members.append(member)
            offset += member.length
        return tuple(members)

    @_log_timing("_select_units")
    def _select_units(self):
        self.redundant_segments = self._redundant_segments()
        allowed = set(self.gfa.segments) - self.redundant_segments
        contacts, competitor_scores = self._load_end_contacts(allowed)
        # Contract only links whose GFA topology agrees with the contact map.
        # Even nonbranching links require contact support because contraction
        # makes their order and orientation indivisible to the optimizer.
        matching = self.gfa.match_contact_supported_links(
            contacts,
            allowed_segments=allowed,
            min_contact_count=self.min_contact_count,
            min_best_buddy=self.min_best_buddy,
            include_safe_nonbranching=False,
            competitor_scores=competitor_scores,
        )

        accepted = []
        audit_rows = []
        for block in matching.blocks:
            segments = tuple(segment for segment, _ in block.segments)
            anchors = tuple(s for s in segments if s in self.segment_groups)
            candidates = tuple(s for s in segments if s not in self.segment_groups)
            anchor_group_sets = tuple(
                frozenset(self.segment_groups[segment]) for segment in anchors
            )
            groups = set().union(*anchor_group_sets) if anchor_group_sets else set()
            shared_groups = (
                anchor_group_sets[0]
                if anchor_group_sets
                and all(item == anchor_group_sets[0] for item in anchor_group_sets)
                else frozenset()
            )
            if not shared_groups:
                reason = "cross_group_or_unanchored"
            elif candidates and len(anchors) < 2:
                reason = "single_anchor_rescue_disabled"
            else:
                reason = "accepted"
                ordered_groups = tuple(
                    group for group in self.clusters.data if group in shared_groups
                )
                accepted.append((ordered_groups, block))
            audit_rows.append(
                {
                    "Segments": ",".join(segments),
                    "Groups": ",".join(sorted(groups)),
                    "Anchors": ",".join(anchors),
                    "Candidates": ",".join(candidates),
                    "Accepted": reason == "accepted",
                    "Reason": reason,
                }
            )

        used = set()
        group_index = defaultdict(int)
        for block_groups, block in accepted:
            segments = {segment for segment, _ in block.segments}
            if segments & used:
                continue
            group = block_groups[0]
            group_index[group] += 1
            unit = f"gfa_block_{group}_{group_index[group]:04d}"
            members = self._block_members(block)
            self.units[unit] = members
            for member in members:
                self.segment_to_unit[member.segment] = unit
            used.update(segments)

        count_re_segments = set(self.count_re.data.index)
        for segment in self.gfa.segments:
            if segment in self.redundant_segments or segment in used:
                continue
            if segment in count_re_segments:
                member = GfaBlockMember(
                    segment, "+", 0, self.gfa.segments[segment], 0
                )
                self.units[segment] = (member,)
                self.segment_to_unit[segment] = segment

        for segment in self.count_re.data.index:
            if segment in self.segment_to_unit or segment in self.redundant_segments:
                continue
            length = int(self.count_re.data.loc[segment, "Length"])
            member = GfaBlockMember(segment, "+", 0, length, 0)
            self.units[segment] = (member,)
            self.segment_to_unit[segment] = segment

        audit = pd.DataFrame(
            audit_rows,
            columns=(
                "Segments",
                "Groups",
                "Anchors",
                "Candidates",
                "Accepted",
                "Reason",
            ),
        )
        self._build_mapping_cache()
        return matching, audit

    def _load_end_contacts(self, allowed):
        executable = _rust_gfa_aggregate_executable()
        if executable is None:
            candidate = _rust_binary_candidate()
            logger.info(
                "cphasing-rs gfa aggregate-contacts is unavailable; "
                "using Python contact loading (candidate: %s).",
                candidate or "not found",
            )
            return (
                self.gfa.load_end_contacts(
                    self.split_contacts,
                    allowed_segments=allowed,
                ),
                None,
            )

        segments_path = self.output_dir / "blocks.allowed-segments.tsv"
        links_path = self.output_dir / "blocks.gfa-links.tsv"
        contacts_path = self.output_dir / "blocks.end-contacts.tsv"
        with open(segments_path, "w") as stream:
            stream.write("#Segment\tLength\n")
            for segment in sorted(allowed):
                stream.write(f"{segment}\t{self.gfa.segments[segment]}\n")
        with open(links_path, "w") as stream:
            stream.write("#Segment1\tEnd1\tSegment2\tEnd2\n")
            for link in self.gfa.iter_physical_links():
                if (
                    link.end1.segment not in allowed
                    or link.end2.segment not in allowed
                ):
                    continue
                stream.write(
                    f"{link.end1.segment}\t{link.end1.side}\t"
                    f"{link.end2.segment}\t{link.end2.side}\n"
                )
        command = [
            executable,
            "gfa",
            "aggregate-contacts",
            "--segments",
            str(segments_path),
            "--contacts",
            self.split_contacts,
            "--gfa-links",
            str(links_path),
            "--output",
            str(contacts_path),
            "--threads",
            str(self.threads),
        ]
        logger.info(
            "Running cphasing-rs gfa aggregate-contacts to build GFA-end evidence."
        )
        try:
            result = subprocess.run(
                command,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )
            if result.returncode != 0:
                detail = result.stderr.strip() or "unknown error"
                raise RuntimeError(
                    f"cphasing-rs gfa aggregate-contacts failed: {detail}"
                )

            contacts = {}
            competitor_scores = {}
            with open(contacts_path) as stream:
                for line_number, line in enumerate(stream, 1):
                    if not line.strip() or line.startswith("#"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != 8:
                        raise RuntimeError(
                            "Malformed cphasing-rs gfa aggregate-contacts output at "
                            f"line {line_number}: expected 8 fields"
                        )
                    end1 = SegmentEnd(fields[0], fields[1])
                    end2 = SegmentEnd(fields[2], fields[3])
                    contact = EndContact(
                        end1=end1,
                        end2=end2,
                        count=float(fields[4]),
                        score=float(fields[5]),
                    )
                    contacts[contact.key] = contact
                    competitor_scores[contact.key] = (
                        float(fields[6]),
                        float(fields[7]),
                    )
            logger.info(
                "Loaded %s GFA-link evidence records.",
                f"{len(contacts):,}",
            )
            return contacts, competitor_scores
        finally:
            segments_path.unlink(missing_ok=True)
            links_path.unlink(missing_ok=True)
            contacts_path.unlink(missing_ok=True)

    def _build_mapping_cache(self):
        self.segment_members = {
            member.segment: member
            for members in self.units.values()
            for member in members
        }
        self.unit_lengths = {
            unit: sum(member.length for member in members)
            for unit, members in self.units.items()
        }
        self.half_map = {}
        self.clm_map = {}
        for segment, member in self.segment_members.items():
            unit = self.segment_to_unit[segment]
            unit_length = self.unit_lengths[unit]
            original_length = self.gfa.segments.get(segment, member.end)
            for suffix, fraction in (("0", 0.25), ("1", 0.75)):
                position = self._member_position(member, original_length * fraction)
                half = 0 if position < unit_length / 2 else 1
                self.half_map[f"{segment}_{suffix}"] = (unit, f"{unit}_{half}")
            for orientation in ("+", "-"):
                token = f"{segment}{orientation}"
                unit_orientation = (
                    orientation if member.orientation == "+" else _flip(orientation)
                )
                for role in ("left", "right"):
                    if role == "left":
                        physical_end = "R" if orientation == "+" else "L"
                    else:
                        physical_end = "L" if orientation == "+" else "R"
                    original_position = 0 if physical_end == "L" else original_length
                    position = self._member_position(member, original_position)
                    if role == "left":
                        offset = (
                            unit_length - position
                            if unit_orientation == "+"
                            else position
                        )
                    else:
                        offset = (
                            position
                            if unit_orientation == "+"
                            else unit_length - position
                        )
                    self.clm_map[(token, role)] = (
                        unit,
                        unit_orientation,
                        max(0, int(offset)),
                    )

    def _write_clusters(self, path):
        prepared = OrderedDict()
        with open(path, "w") as stream:
            for group, segments in self.clusters.data.items():
                units = []
                seen = set()
                for segment in segments:
                    unit = self.segment_to_unit.get(segment)
                    if unit is None or unit in seen:
                        continue
                    units.append(unit)
                    seen.add(unit)
                prepared[group] = units
                stream.write(f"{group}\t{len(units)}\t{' '.join(units)}\n")
        self.prepared_clusters = prepared

    def _write_count_re(self, path):
        with open(path, "w") as stream:
            stream.write("#Contigs\tRECounts\tLength\n")
            for unit, members in self.units.items():
                re_count = sum(
                    int(self.count_re.data.loc[m.segment, "RECounts"])
                    for m in members
                    if m.segment in self.count_re.data.index
                )
                length = sum(member.length for member in members)
                stream.write(f"{unit}\t{re_count}\t{length}\n")

    def _member_position(self, member, original_position):
        original_position = min(max(original_position, member.start), member.end)
        if member.orientation == "+":
            return member.offset + original_position - member.start
        return member.offset + member.end - original_position

    def _map_half(self, label):
        return self.half_map.get(label)

    def _write_contacts(self, path):
        def mapped_records():
            sequence = 0
            with xopen(self.split_contacts) as source:
                for line in source:
                    if not line.strip() or line.startswith("#"):
                        continue
                    end1, end2, count = line.rstrip("\n").split("\t", 2)
                    mapped1 = self._map_half(end1)
                    mapped2 = self._map_half(end2)
                    if (
                        mapped1 is None
                        or mapped2 is None
                        or mapped1[0] == mapped2[0]
                    ):
                        continue
                    key = tuple(sorted((mapped1[1], mapped2[1])))
                    yield key, sequence, float(count)
                    sequence += 1

        wrote_record = False
        with tempfile.TemporaryDirectory(
            prefix=".contacts-sort-", dir=self.output_dir
        ) as temp_dir, _open_intermediate_output(path) as stream:
            mapped_path = Path(temp_dir) / "mapped.tsv"
            sorted_path = Path(temp_dir) / "sorted.tsv"
            used_system_sort = False
            if shutil.which("sort") is not None:
                with open(mapped_path, "w") as mapped_stream:
                    for key, sequence, count in mapped_records():
                        mapped_stream.write(
                            f"{key[0]}\t{key[1]}\t{sequence}\t{count!r}\n"
                        )
                used_system_sort = _system_sort(
                    mapped_path,
                    sorted_path,
                    temp_dir,
                    ("1,1", "2,2", "3,3n"),
                    self.sort_memory_limit,
                )

            def text_records():
                with open(sorted_path) as sorted_stream:
                    for line in sorted_stream:
                        end1, end2, sequence, count = line.rstrip("\n").split(
                            "\t", 3
                        )
                        yield (end1, end2), int(sequence), float(count)

            current_key = None
            current_count = 0.0
            sorted_records = (
                text_records()
                if used_system_sort
                else _external_sort_records(
                    mapped_records(),
                    temp_dir,
                    self.sort_memory_limit,
                    self.merge_fan_in,
                )
            )
            for key, _, count in sorted_records:
                if current_key is not None and key != current_key:
                    value = (
                        int(current_count)
                        if current_count.is_integer()
                        else current_count
                    )
                    stream.write(f"{current_key[0]}\t{current_key[1]}\t{value}\n")
                    wrote_record = True
                    current_count = 0.0
                current_key = key
                current_count += count
            if current_key is not None:
                value = (
                    int(current_count) if current_count.is_integer() else current_count
                )
                stream.write(f"{current_key[0]}\t{current_key[1]}\t{value}\n")
                wrote_record = True
            if not wrote_record and self.units:
                # HapHiC's headerless reader needs one typed row even when all
                # observed contacts became internal to contracted blocks.
                unit = next(iter(self.units))
                stream.write(f"{unit}_0\t{unit}_1\t0\n")

    def _map_clm_token(self, token, role):
        return self.clm_map.get((token, role))

    def _write_clm(self, path):
        def mapped_records():
            sequence = 0
            with xopen(self.clm) as source:
                for line in source:
                    if not line.strip() or line.startswith("#"):
                        continue
                    token_pair, _, distances = line.rstrip("\n").split("\t", 2)
                    token1, token2 = token_pair.split()
                    mapped1 = self._map_clm_token(token1, "left")
                    mapped2 = self._map_clm_token(token2, "right")
                    if (
                        mapped1 is None
                        or mapped2 is None
                        or mapped1[0] == mapped2[0]
                    ):
                        continue
                    key = f"{mapped1[0]}{mapped1[1]} {mapped2[0]}{mapped2[1]}"
                    yield key, sequence, (mapped1[2] + mapped2[2], distances)
                    sequence += 1

        with tempfile.TemporaryDirectory(
            prefix=".clm-sort-", dir=self.output_dir
        ) as temp_dir, _open_intermediate_output(path) as stream:
            mapped_path = Path(temp_dir) / "mapped.tsv"
            sorted_path = Path(temp_dir) / "sorted.tsv"
            used_system_sort = False
            if shutil.which("sort") is not None:
                with open(mapped_path, "w") as mapped_stream:
                    for key, sequence, payload in mapped_records():
                        shift, distances = payload
                        mapped_stream.write(
                            f"{key}\t{sequence}\t{shift}\t{distances}\n"
                        )
                used_system_sort = _system_sort(
                    mapped_path,
                    sorted_path,
                    temp_dir,
                    ("1,1", "2,2n"),
                    self.sort_memory_limit,
                )

            def text_records():
                with open(sorted_path) as sorted_stream:
                    for line in sorted_stream:
                        key, sequence, shift, distances = line.rstrip("\n").split(
                            "\t", 3
                        )
                        yield key, int(sequence), (int(shift), distances)

            current_key = None
            distance_count = 0
            spool = None

            def flush():
                if spool is None:
                    return
                stream.write(f"{current_key}\t{distance_count}\t")
                spool.seek(0)
                shutil.copyfileobj(spool, stream, length=1024 * 1024)
                stream.write("\n")
                spool.close()

            sorted_records = (
                text_records()
                if used_system_sort
                else _external_sort_records(
                    mapped_records(),
                    temp_dir,
                    self.sort_memory_limit,
                    self.merge_fan_in,
                )
            )
            for key, _, payload in sorted_records:
                if current_key is not None and key != current_key:
                    flush()
                    spool = None
                    distance_count = 0
                if spool is None:
                    spool = tempfile.SpooledTemporaryFile(
                        max_size=self.spool_memory_limit,
                        mode="w+t",
                    )
                    current_key = key
                shift, distances = payload
                values = distances.split()
                adjusted = [str(max(2, int(value) + shift)) for value in values]
                if distance_count and adjusted:
                    spool.write(" ")
                spool.write(" ".join(adjusted))
                distance_count += len(adjusted)
            flush()

    def _write_rust_remap_table(self, path):
        with open(path, "w") as stream:
            stream.write(
                "#Segment\tUnit\tHalf0\tHalf1\tPlusOrientation\t"
                "PlusLeftOffset\tPlusRightOffset\tMinusOrientation\t"
                "MinusLeftOffset\tMinusRightOffset\n"
            )
            for segment in self.segment_members:
                unit = self.segment_to_unit[segment]
                half0 = self.half_map[f"{segment}_0"][1]
                half1 = self.half_map[f"{segment}_1"][1]
                plus_left = self.clm_map[(f"{segment}+", "left")]
                plus_right = self.clm_map[(f"{segment}+", "right")]
                minus_left = self.clm_map[(f"{segment}-", "left")]
                minus_right = self.clm_map[(f"{segment}-", "right")]
                stream.write(
                    f"{segment}\t{unit}\t{half0}\t{half1}\t"
                    f"{plus_left[1]}\t{plus_left[2]}\t{plus_right[2]}\t"
                    f"{minus_left[1]}\t{minus_left[2]}\t{minus_right[2]}\n"
                )

    def _write_contacts_and_clm_with_rust(
        self, contacts_path, clm_path, cluster_path, group_contacts=False
    ):
        executable = _rust_gfa_contract_executable()
        if executable is None:
            return False, contacts_path, clm_path
        mapping_path = self.output_dir / "blocks.remap.tsv"
        self._write_rust_remap_table(mapping_path)
        command = [
            executable,
            "gfa",
            "contract-inputs",
            "--mapping",
            str(mapping_path),
            "--contacts",
            self.split_contacts,
            "--tmp-dir",
            str(self.output_dir),
            "--sort-buffer",
            str(self.sort_memory_limit),
            "--threads",
            str(self.threads),
        ]
        grouped = group_contacts and executable in _RUST_GFA_GROUPED_CONTACTS
        if clm_path or grouped:
            command.extend(("--clusters", str(cluster_path)))
        if clm_path:
            split_clm_dir = self.output_dir / "blocks.clmb"
            if split_clm_dir.exists():
                if split_clm_dir.is_dir():
                    shutil.rmtree(split_clm_dir)
                else:
                    split_clm_dir.unlink()
            command.extend(
                (
                    "--clm",
                    self.clm,
                    "--clm-output-dir",
                    str(split_clm_dir),
                )
            )
        if grouped:
            contacts_path = Path(tempfile.mkdtemp(prefix="blocks.contacts.", dir=self.output_dir))
            command.extend(("--contacts-output-dir", str(contacts_path)))
        else:
            command.extend(("--contacts-output", str(contacts_path)))
        started = perf_counter()
        try:
            result = subprocess.run(
                command,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.PIPE,
                text=True,
            )
            if result.returncode != 0:
                detail = result.stderr.strip() or "unknown error"
                raise RuntimeError(f"cphasing-rs gfa contract-inputs failed: {detail}")
        except BaseException:
            if grouped:
                shutil.rmtree(contacts_path)
            raise
        finally:
            logger.debug(
                "%s contract-inputs: %.3f s",
                TIMING_LOG_PREFIX,
                perf_counter() - started,
            )
            mapping_path.unlink(missing_ok=True)
        for line in result.stderr.splitlines():
            if TIMING_LOG_PREFIX in line:
                logger.debug(line[line.index(TIMING_LOG_PREFIX) :])
        if grouped:
            self._grouped_contacts_dirs.append(contacts_path)
        return True, contacts_path, split_clm_dir if clm_path else None

    def _write_block_map(self, path, audit, matching):
        with open(path, "w") as stream:
            stream.write("Block\tSegment\tOrientation\tStart\tEnd\tOffset\n")
            for unit, members in self.units.items():
                for member in members:
                    stream.write(
                        f"{unit}\t{member.segment}\t{member.orientation}\t"
                        f"{member.start + 1}\t{member.end}\t{member.offset}\n"
                    )
        audit.to_csv(self.output_dir / "gfa_block_selection.tsv", sep="\t", index=False)
        matching.evidence.to_csv(
            self.output_dir / "gfa_link_selection.tsv", sep="\t", index=False
        )

    def prepare(self, *, group_contacts=False):
        self.output_dir.mkdir(parents=True, exist_ok=True)
        matching, audit = self._select_units()
        cluster_path = self.output_dir / "blocks.clusters.txt"
        count_re_path = self.output_dir / "blocks.counts_RE.txt"
        contacts_path = self.output_dir / "blocks.split.contacts.gz"
        clm_path = self.output_dir / "blocks.clm.gz" if self.clm else None
        block_map_path = self.output_dir / "blocks.map.tsv"
        self._write_clusters(cluster_path)
        self._write_count_re(count_re_path)
        used_rust, contacts_path, prepared_clm = self._write_contacts_and_clm_with_rust(
            contacts_path, clm_path, cluster_path, group_contacts=group_contacts
        )
        if not used_rust:
            self._write_contacts(contacts_path)
            if clm_path:
                self._write_clm(clm_path)
            prepared_clm = clm_path
        self._write_block_map(block_map_path, audit, matching)
        return GfaScaffoldingInputs(
            str(cluster_path),
            str(count_re_path),
            str(contacts_path),
            str(prepared_clm) if prepared_clm else None,
            str(block_map_path),
        )

    def remap_reference_paf(self, paf, output=None):
        """Map member-level reference alignments onto contracted block proxies."""
        output = Path(output or self.output_dir / "blocks.reference.paf")
        with open(paf) as source, open(output, "w") as stream:
            for line in source:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 12:
                    raise ValueError(
                        "Malformed reference PAF: expected at least 12 fields"
                    )
                segment = fields[0]
                unit = self.segment_to_unit.get(segment)
                if unit is None:
                    continue
                member = next(
                    item for item in self.units[unit] if item.segment == segment
                )
                query_start = max(int(fields[2]), member.start)
                query_end = min(int(fields[3]), member.end)
                if query_end <= query_start:
                    continue
                if member.orientation == "+":
                    proxy_start = member.offset + query_start - member.start
                    proxy_end = member.offset + query_end - member.start
                    proxy_strand = fields[4]
                else:
                    proxy_start = member.offset + member.end - query_end
                    proxy_end = member.offset + member.end - query_start
                    proxy_strand = _flip(fields[4])

                original_span = max(1, int(fields[3]) - int(fields[2]))
                retained_fraction = (query_end - query_start) / original_span
                fields[0] = unit
                fields[1] = str(sum(item.length for item in self.units[unit]))
                fields[2] = str(proxy_start)
                fields[3] = str(proxy_end)
                fields[4] = proxy_strand
                fields[9] = str(max(1, round(int(fields[9]) * retained_fraction)))
                fields[10] = str(
                    max(1, round(int(fields[10]) * retained_fraction))
                )
                stream.write("\t".join(fields) + "\n")
        return str(output)

    def cleanup_intermediates(self):
        """Remove reproducible proxy inputs while preserving audit tables."""
        for filename in (
            "blocks.clusters.txt",
            "blocks.counts_RE.txt",
            "blocks.split.contacts.gz",
            "blocks.clm.gz",
            "blocks.reference.paf",
            "blocks.remap.tsv",
        ):
            path = self.output_dir / filename
            if path.is_file():
                path.unlink()
        for directory in self._grouped_contacts_dirs:
            shutil.rmtree(directory, ignore_errors=True)
        self._grouped_contacts_dirs.clear()
        for dirname in ("blocks.clmb", "blocks.clm"):
            split_clm_dir = self.output_dir / dirname
            if split_clm_dir.is_dir():
                shutil.rmtree(split_clm_dir)

    def _oriented_members(self, unit, orientation):
        members = self.units[unit]
        if orientation == "+":
            return members
        return tuple(
            GfaBlockMember(
                member.segment,
                _flip(member.orientation),
                member.start,
                member.end,
                member.offset,
            )
            for member in reversed(members)
        )

    def write_expanded_agp(self, tour_files, output, gap_size=100):
        used_units = set()
        with open(output, "w") as stream:
            for tour_file in sorted(map(Path, tour_files)):
                lines = [
                    line.strip()
                    for line in tour_file.read_text().splitlines()
                    if line.strip()
                ]
                if not lines:
                    continue
                tokens = [
                    token
                    for token in lines[-1].split()
                    if not token.startswith(">")
                ]
                if not tokens:
                    continue
                object_name = tour_file.stem
                object_position = 1
                part_number = 1
                object_units = set()
                for unit_index, token in enumerate(tokens):
                    unit, orientation = token[:-1], token[-1]
                    if unit not in self.units:
                        raise ValueError(f"Unknown GFA block proxy in tour: {unit}")
                    if unit in object_units:
                        raise ValueError(
                            f"GFA block proxy occurs more than once in "
                            f"{object_name}: {unit}"
                        )
                    object_units.add(unit)
                    used_units.add(unit)
                    if unit_index:
                        gap_end = object_position + gap_size - 1
                        stream.write(
                            f"{object_name}\t{object_position}\t{gap_end}\t{part_number}\t"
                            f"U\t{gap_size}\tcontig\tyes\tmap\n"
                        )
                        object_position = gap_end + 1
                        part_number += 1
                    for member in self._oriented_members(unit, orientation):
                        component_length = member.length
                        object_end = object_position + component_length - 1
                        stream.write(
                            f"{object_name}\t{object_position}\t{object_end}\t{part_number}\t"
                            f"W\t{member.segment}\t{member.start + 1}\t{member.end}\t"
                            f"{member.orientation}\n"
                        )
                        object_position = object_end + 1
                        part_number += 1

            for unit, members in self.units.items():
                if unit in used_units:
                    continue
                object_position = 1
                part_number = 1
                for member in members:
                    object_end = object_position + member.length - 1
                    stream.write(
                        f"{unit}\t{object_position}\t{object_end}\t{part_number}\tW\t"
                        f"{member.segment}\t{member.start + 1}\t{member.end}\t"
                        f"{member.orientation}\n"
                    )
                    object_position = object_end + 1
                    part_number += 1
