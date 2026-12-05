#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
parse gfa
"""

import argparse
import io
import logging
import itertools
import json
import math
import os
import os.path as op
import sys
import struct
import subprocess

import re

import networkx as nx
import pandas as pd
import polars as pl
import numpy as np

from collections import Counter, defaultdict, deque
from contextlib import nullcontext
from dataclasses import dataclass
from pathlib import Path
from time import perf_counter
from typing import Dict, List, Optional, Sequence, Set, Tuple
from pyranges import PyRanges
from concurrent.futures import ThreadPoolExecutor, as_completed
from xopen import xopen as open_compressed

from .utilities import rust_binary_candidate, xopen

logger = logging.getLogger(__name__)

_cigar_re = re.compile(r"(\d+)([MIDNSHPX=])")


@dataclass(frozen=True, order=True)
class SegmentEnd:
    """A physical end of a GFA segment."""

    segment: str
    side: str

    def __post_init__(self):
        if self.side not in ("L", "R"):
            raise ValueError(f"Invalid segment end {self.side!r}; expected 'L' or 'R'")


@dataclass(frozen=True)
class PhysicalLink:
    """A reverse-complement-deduplicated physical GFA link."""

    end1: SegmentEnd
    end2: SegmentEnd
    overlap1: int
    overlap2: int
    overlap1_range: tuple
    overlap2_range: tuple
    record_indices: tuple
    overlap_disagreement: bool = False

    @property
    def key(self):
        return self.end1, self.end2

    def overlap_for(self, segment_end):
        if segment_end == self.end1:
            return self.overlap1
        if segment_end == self.end2:
            return self.overlap2
        raise ValueError(f"Segment end {segment_end!r} is not incident on this link")


@dataclass(frozen=True)
class GfaBlock:
    """A deterministic orientation of a safe linear GFA chain."""

    segments: tuple
    links: tuple
    length: int


@dataclass(frozen=True)
class GfaPath:
    """An oriented path through canonical physical links."""

    segments: tuple
    links: tuple
    internal_added_bp: int


@dataclass(frozen=True)
class GfaPathSearchResult:
    paths: tuple
    truncated: bool = False


@dataclass(frozen=True)
class EndContact:
    """Observed and length-normalized contact evidence between segment ends."""

    end1: SegmentEnd
    end2: SegmentEnd
    count: float
    score: float

    @property
    def key(self):
        return self.end1, self.end2


@dataclass(frozen=True)
class GfaMatchingResult:
    """Selected GFA links, resulting blocks, and per-edge audit evidence."""

    selected_links: tuple
    blocks: tuple
    evidence: object


@dataclass(frozen=True)
class GfaRescueResult:
    """Conservatively accepted blocks containing previously unplaced segments."""

    blocks: tuple
    rescued_segments: tuple
    evidence: object


@dataclass(frozen=True)
class OrientedStep:
    """Directed adjacency edge from an oriented segment to a successor."""

    target: str
    target_orient: str
    source_ov: int
    target_ov: int
    link: PhysicalLink
    via_nodes: Tuple[Tuple[str, str], ...] = ()
    via_links: Tuple[PhysicalLink, ...] = ()


@dataclass(frozen=True)
class GfaCnCalibrationResult:
    """Result bundle from pure-GFA copy-number calibration."""

    haploid_depth: float
    core_intervals: Dict[str, Tuple[int, int]]
    redundant_segments: Set[str]
    contracted_links: Tuple[PhysicalLink, ...]
    calibrated_read_depths: Dict[str, float]
    effective_read_depths: Dict[str, float]
    effective_cn_ratios: Dict[str, float]
    copy_numbers: Dict[str, int]
    bubble_demoted: Dict[str, Tuple[str, ...]]
    linear_demoted: Set[str]
    flow_promoted: Set[str]
    bubble_exempted: Set[str]


class Gfa:
    def __init__(self, gfa):
        self.file = gfa
        self.filename = Path(gfa).name
        self.segments = {}  # name -> length
        self.links = []  # list of dict(from, to, from_orient, to_orient, overlap_len, raw_overlap)
        self._graph = None
        self._physical_links = None
        self._end_graph = None
        self._oriented_adjacency = None
        self.parse()

    def _invalidate_graph_cache(self):
        self._graph = None
        self._physical_links = None
        self._end_graph = None
        self._oriented_adjacency = None

    def parse(self):
        segments = {}
        segment_seqs = {}
        segment_tags = {}
        links = []
        with xopen(self.file) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                t = parts[0]
                if t == "S":
                    # GFA1: S <name> <sequence> [opt TAGs]
                    name = parts[1]
                    seq = parts[2]
                    length = None
                    tags = parts[3:]
                    for tag in tags:
                        if tag.startswith("LN:i:"):
                            try:
                                length = int(tag.split(":")[-1])
                            except:
                                pass
                            break
                    if length is None:
                        length = 0 if seq == "*" else len(seq)
                    segments[name] = length
                    segment_tags[name] = tags
                   
                    if seq != "*":
                        segment_seqs[name] = seq
                elif t == "L":
                    # L <from> <from_orient> <to> <to_orient> <overlap>
                    if len(parts) < 6:
                        continue
                    frm, fo, to, to_o, ov = parts[1:6]
                    from_overlap, to_overlap = self._parse_overlap_lengths(ov)
                    links.append(
                        {
                            "from": frm,
                            "from_orient": fo,
                            "to": to,
                            "to_orient": to_o,
                            "overlap": ov,
                            # Retained for compatibility with callers which expect
                            # one overlap length. New graph code uses the two
                            # endpoint-specific values below.
                            "ov_len": min(from_overlap, to_overlap),
                            "from_overlap": from_overlap,
                            "to_overlap": to_overlap,
                            "tags": parts[6:],
                        }
                    )
                else:
                    continue
        self.segments = segments
        self.seqment_seqs = segment_seqs
        self.segment_tags = segment_tags
        if len(self.seqment_seqs) == 0:
            logger.warning("There is no segment sequences in the GFA file.")

        self.links = links
        self._invalidate_graph_cache()

    @staticmethod
    def _parse_overlap_lengths(cigar):
        """Return reference/from and query/to consumption for a GFA1 CIGAR."""
        if cigar == "*":
            return 0, 0

        tokens = _cigar_re.findall(cigar)
        if not tokens or "".join(f"{n}{op}" for n, op in tokens) != cigar:
            raise ValueError(f"Malformed GFA overlap CIGAR: {cigar!r}")

        from_overlap = 0
        to_overlap = 0
        for raw_length, operation in tokens:
            length = int(raw_length)
            if operation in ("M", "D", "N", "=", "X"):
                from_overlap += length
            if operation in ("M", "I", "S", "=", "X"):
                to_overlap += length
        return from_overlap, to_overlap

    @staticmethod
    def _parse_overlap(ov):
        """Compatibility helper returning the shared aligned span."""
        return min(Gfa._parse_overlap_lengths(ov))

    @staticmethod
    def _from_end(segment, orientation):
        return SegmentEnd(segment, "R" if orientation == "+" else "L")

    @staticmethod
    def _to_end(segment, orientation):
        return SegmentEnd(segment, "L" if orientation == "+" else "R")

    def iter_physical_links(self):
        """Iterate links after merging reverse-complement duplicate records."""
        if self._physical_links is None:
            grouped = defaultdict(list)
            for index, link in enumerate(self.links):
                from_end = self._from_end(link["from"], link["from_orient"])
                to_end = self._to_end(link["to"], link["to_orient"])
                if from_end <= to_end:
                    key = (from_end, to_end)
                    overlaps = (link["from_overlap"], link["to_overlap"])
                else:
                    key = (to_end, from_end)
                    overlaps = (link["to_overlap"], link["from_overlap"])
                grouped[key].append((index, overlaps))

            physical_links = []
            for (end1, end2), records in sorted(grouped.items()):
                overlap_pairs = {overlaps for _, overlaps in records}
                overlap1_values = tuple(sorted(x[0] for x in overlap_pairs))
                overlap2_values = tuple(sorted(x[1] for x in overlap_pairs))
                # A reverse-complement pair may differ by a few bases in
                # assembler output. Use the smaller endpoint consumption to
                # avoid over-trimming, and retain the range for auditing.
                overlap1 = overlap1_values[0]
                overlap2 = overlap2_values[0]
                physical_links.append(
                    PhysicalLink(
                        end1=end1,
                        end2=end2,
                        overlap1=overlap1,
                        overlap2=overlap2,
                        overlap1_range=(overlap1_values[0], overlap1_values[-1]),
                        overlap2_range=(overlap2_values[0], overlap2_values[-1]),
                        record_indices=tuple(index for index, _ in records),
                        overlap_disagreement=len(overlap_pairs) > 1,
                    )
                )
            self._physical_links = tuple(physical_links)

        yield from self._physical_links

    def to_end_graph(self):
        """Return an undirected graph whose nodes are physical segment ends."""
        if self._end_graph is None:
            graph = nx.Graph()
            for segment in self.segments:
                graph.add_node(SegmentEnd(segment, "L"))
                graph.add_node(SegmentEnd(segment, "R"))
            for link in self.iter_physical_links():
                graph.add_edge(link.end1, link.end2, link=link)
            self._end_graph = graph
        return self._end_graph

    def end_neighbors(self, segment, side):
        """Return canonical links incident on one physical segment end."""
        query = SegmentEnd(segment, side)
        links = []
        for link in self.iter_physical_links():
            if link.end1 == query or link.end2 == query:
                links.append(link)
        return tuple(links)

    def _effective_end_degrees(self, allowed_segments=None):
        """Count physical-end degrees after removing out-of-scope segments."""
        allowed = set(allowed_segments) if allowed_segments is not None else None
        degrees = Counter()
        for link in self.iter_physical_links():
            if allowed is not None and (
                link.end1.segment not in allowed
                or link.end2.segment not in allowed
            ):
                continue
            degrees[link.end1] += 1
            degrees[link.end2] += 1
        return degrees

    def _build_oriented_adjacency(self):
        adjacency = defaultdict(list)
        for link in self.iter_physical_links():
            for source_end, target_end, source_overlap, target_overlap in (
                (link.end1, link.end2, link.overlap1, link.overlap2),
                (link.end2, link.end1, link.overlap2, link.overlap1),
            ):
                source_orient = "+" if source_end.side == "R" else "-"
                target_orient = "+" if target_end.side == "L" else "-"
                adjacency[(source_end.segment, source_orient)].append(
                    (
                        target_end.segment,
                        target_orient,
                        source_overlap,
                        target_overlap,
                        link,
                    )
                )
        for key in adjacency:
            adjacency[key].sort(key=lambda x: (x[0], x[1], -x[3]))
        self._oriented_adjacency = adjacency

    def oriented_successors(self, segment, orientation):
        """Return outgoing oriented links from an oriented segment."""
        if orientation not in ("+", "-"):
            raise ValueError(
                f"Invalid segment orientation {orientation!r}; expected '+' or '-'"
            )
        if self._oriented_adjacency is None:
            self._build_oriented_adjacency()
        successors = self._oriented_adjacency.get((segment, orientation), ())
        return tuple(successors)

    def physical_links_to_dataframe(self, allowed_segments=None):
        """Return an audit table for canonical physical links."""
        allowed = set(allowed_segments) if allowed_segments is not None else None
        end_graph = self.to_end_graph()
        rows = []
        for link in self.iter_physical_links():
            in_scope = allowed is None or (
                link.end1.segment in allowed and link.end2.segment in allowed
            )
            degree1 = end_graph.degree(link.end1)
            degree2 = end_graph.degree(link.end2)
            rows.append(
                {
                    "Segment1": link.end1.segment,
                    "End1": link.end1.side,
                    "Segment2": link.end2.segment,
                    "End2": link.end2.side,
                    "Overlap1": link.overlap1,
                    "Overlap2": link.overlap2,
                    "Degree1": degree1,
                    "Degree2": degree2,
                    "Record_Count": len(link.record_indices),
                    "Overlap1_Range": link.overlap1_range,
                    "Overlap2_Range": link.overlap2_range,
                    "Overlap_Disagreement": link.overlap_disagreement,
                    "In_Scope": in_scope,
                    "Safe_Nonbranching": (
                        in_scope
                        and degree1 == 1
                        and degree2 == 1
                    ),
                }
            )
        return pd.DataFrame(rows)

    def find_unambiguous_chains(self, allowed_segments=None, min_segments=2):
        """Extract maximal chains made only from degree-1 physical-end links."""
        if min_segments < 2:
            raise ValueError("min_segments must be at least 2")

        allowed = set(allowed_segments) if allowed_segments is not None else None
        effective_degrees = self._effective_end_degrees(allowed)
        selected_links = []

        for link in self.iter_physical_links():
            if allowed is not None and (
                link.end1.segment not in allowed or link.end2.segment not in allowed
            ):
                continue
            if (
                effective_degrees[link.end1] != 1
                or effective_degrees[link.end2] != 1
            ):
                continue
            selected_links.append(link)

        return self.build_blocks_from_links(selected_links, min_segments=min_segments)

    def build_blocks_from_links(self, selected_links, min_segments=2):
        """Build deterministic linear blocks from endpoint-disjoint links."""
        if min_segments < 2:
            raise ValueError("min_segments must be at least 2")

        selected_by_end = {}
        segment_graph = nx.MultiGraph()
        for link in selected_links:
            if link.end1 in selected_by_end or link.end2 in selected_by_end:
                raise ValueError("Selected links reuse a physical segment end")
            selected_by_end[link.end1] = (link.end2, link)
            selected_by_end[link.end2] = (link.end1, link)
            segment_graph.add_edge(link.end1.segment, link.end2.segment, link=link)

        blocks = []
        for component in nx.connected_components(segment_graph):
            if len(component) < min_segments:
                continue

            free_ends = sorted(
                SegmentEnd(segment, side)
                for segment in component
                for side in ("L", "R")
                if SegmentEnd(segment, side) not in selected_by_end
            )
            # A component without two free ends is a cycle or otherwise not a
            # simple linear block and must not be fixed for scaffolding.
            if len(free_ends) != 2:
                continue

            start_end = free_ends[0]
            orientation = "+" if start_end.side == "L" else "-"
            current_segment = start_end.segment
            path = [(current_segment, orientation)]
            path_links = []
            block_length = self.segments.get(current_segment, 0)
            visited = {current_segment}

            while True:
                exit_side = "R" if orientation == "+" else "L"
                exit_end = SegmentEnd(current_segment, exit_side)
                next_item = selected_by_end.get(exit_end)
                if next_item is None:
                    break

                entry_end, link = next_item
                next_segment = entry_end.segment
                if next_segment in visited:
                    path = []
                    break
                next_orientation = "+" if entry_end.side == "L" else "-"
                path_links.append(link)
                path.append((next_segment, next_orientation))
                block_length += max(
                    0,
                    self.segments.get(next_segment, 0)
                    - link.overlap_for(entry_end),
                )
                visited.add(next_segment)
                current_segment = next_segment
                orientation = next_orientation

            if path and visited == component and len(path) >= min_segments:
                blocks.append(
                    GfaBlock(
                        segments=tuple(path),
                        links=tuple(path_links),
                        length=block_length,
                    )
                )

        blocks.sort(key=lambda block: block.segments)
        return tuple(blocks)

    @staticmethod
    def _half_label_to_end(label):
        try:
            segment, suffix = label.rsplit("_", 1)
        except ValueError as error:
            raise ValueError(f"Invalid split-contact end label: {label!r}") from error
        if not segment or suffix not in ("0", "1"):
            raise ValueError(
                f"Invalid split-contact end label {label!r}; expected '<segment>_0' or '<segment>_1'"
            )
        return SegmentEnd(segment, "L" if suffix == "0" else "R")

    def load_end_contacts(
        self,
        contacts_path,
        allowed_segments=None,
        normalization="multiplication",
    ):
        """Load CPhasing split contacts as canonical physical-end evidence."""
        if normalization not in ("none", "sum", "multiplication", "geometric_mean"):
            raise ValueError(
                "normalization must be one of: none, sum, multiplication, geometric_mean"
            )

        allowed = set(allowed_segments) if allowed_segments is not None else None
        counts = defaultdict(float)
        with xopen(contacts_path) as stream:
            for line_number, line in enumerate(stream, 1):
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 3:
                    raise ValueError(
                        f"Malformed split-contact line {line_number}: expected 3 fields"
                    )
                end1 = self._half_label_to_end(fields[0])
                end2 = self._half_label_to_end(fields[1])
                if end1.segment == end2.segment:
                    continue
                if end1.segment not in self.segments or end2.segment not in self.segments:
                    continue
                if allowed is not None and (
                    end1.segment not in allowed or end2.segment not in allowed
                ):
                    continue
                try:
                    count = float(fields[2])
                except ValueError as error:
                    raise ValueError(
                        f"Malformed contact count on line {line_number}: {fields[2]!r}"
                    ) from error
                if count < 0:
                    raise ValueError(
                        f"Negative contact count on line {line_number}: {count}"
                    )
                key = tuple(sorted((end1, end2)))
                counts[key] += count

        contacts = {}
        for (end1, end2), count in sorted(counts.items()):
            half_length1 = max(self.segments[end1.segment] / 2.0, 1.0)
            half_length2 = max(self.segments[end2.segment] / 2.0, 1.0)
            if normalization == "none":
                denominator = 1.0
            elif normalization == "sum":
                denominator = half_length1 + half_length2
            elif normalization == "geometric_mean":
                denominator = np.sqrt(half_length1 * half_length2)
            else:
                denominator = half_length1 * half_length2
            contacts[(end1, end2)] = EndContact(
                end1=end1,
                end2=end2,
                count=count,
                score=count / denominator,
            )
        return contacts

    def match_contact_supported_links(
        self,
        contacts,
        allowed_segments=None,
        min_contact_count=1,
        min_best_buddy=1.0,
        include_safe_nonbranching=True,
        competitor_scores=None,
    ):
        """Select endpoint-disjoint GFA links using SALSA-style best buddy."""
        if min_contact_count < 0:
            raise ValueError("min_contact_count must be non-negative")
        if min_best_buddy < 0:
            raise ValueError("min_best_buddy must be non-negative")

        allowed = set(allowed_segments) if allowed_segments is not None else None
        end_graph = self.to_end_graph()
        effective_degrees = self._effective_end_degrees(allowed)
        incident_contacts = None
        if competitor_scores is None:
            incident_contacts = defaultdict(list)
            for key, contact in contacts.items():
                incident_contacts[contact.end1].append((key, contact.score))
                incident_contacts[contact.end2].append((key, contact.score))

        rows = []
        candidates = []
        for link in self.iter_physical_links():
            key = link.key
            contact = contacts.get(key)
            count = contact.count if contact is not None else 0.0
            score = contact.score if contact is not None else 0.0
            if competitor_scores is None:
                competitor1 = max(
                    (
                        value
                        for other_key, value in incident_contacts[link.end1]
                        if other_key != key
                    ),
                    default=0.0,
                )
                competitor2 = max(
                    (
                        value
                        for other_key, value in incident_contacts[link.end2]
                        if other_key != key
                    ),
                    default=0.0,
                )
            else:
                competitor1, competitor2 = competitor_scores.get(key, (0.0, 0.0))
            competitor = max(competitor1, competitor2)
            best_buddy = score / competitor if competitor > 0 else (
                float("inf") if score > 0 else 0.0
            )
            in_scope = allowed is None or (
                link.end1.segment in allowed and link.end2.segment in allowed
            )
            safe = (
                effective_degrees[link.end1] == 1
                and effective_degrees[link.end2] == 1
            )

            if not in_scope:
                reason = "out_of_scope"
                eligible = False
            elif include_safe_nonbranching and safe:
                reason = "candidate_safe_nonbranching"
                eligible = True
            elif count < min_contact_count:
                reason = "insufficient_contacts"
                eligible = False
            elif best_buddy <= min_best_buddy:
                reason = "best_buddy_not_above_threshold"
                eligible = False
            else:
                reason = "candidate_contact_best_buddy"
                eligible = True

            row = {
                "Segment1": link.end1.segment,
                "End1": link.end1.side,
                "Segment2": link.end2.segment,
                "End2": link.end2.side,
                "Overlap1": link.overlap1,
                "Overlap2": link.overlap2,
                "Gfa_Degree1": end_graph.degree(link.end1),
                "Gfa_Degree2": end_graph.degree(link.end2),
                "Effective_Gfa_Degree1": effective_degrees[link.end1],
                "Effective_Gfa_Degree2": effective_degrees[link.end2],
                "Safe_Nonbranching": safe,
                "Contact_Count": count,
                "Contact_Score": score,
                "Competitor1_Score": competitor1,
                "Competitor2_Score": competitor2,
                "Best_Buddy": best_buddy,
                "Selected": False,
                "Reason": reason,
                "_Link": link,
            }
            rows.append(row)
            if eligible:
                candidates.append(row)

        def candidate_sort_key(row):
            link = row["_Link"]
            return (
                -int(row["Safe_Nonbranching"]),
                -row["Best_Buddy"],
                -row["Contact_Score"],
                -row["Contact_Count"],
                link.key,
            )

        parent = {segment: segment for segment in self.segments}

        def find(segment):
            while parent[segment] != segment:
                parent[segment] = parent[parent[segment]]
                segment = parent[segment]
            return segment

        def union(segment1, segment2):
            root1 = find(segment1)
            root2 = find(segment2)
            if root1 == root2:
                return False
            if root1 < root2:
                parent[root2] = root1
            else:
                parent[root1] = root2
            return True

        used_ends = set()
        selected_links = []
        for row in sorted(candidates, key=candidate_sort_key):
            link = row["_Link"]
            if link.end1 in used_ends or link.end2 in used_ends:
                row["Reason"] = "endpoint_already_matched"
                continue
            if find(link.end1.segment) == find(link.end2.segment):
                row["Reason"] = "would_form_cycle"
                continue
            union(link.end1.segment, link.end2.segment)
            used_ends.update((link.end1, link.end2))
            selected_links.append(link)
            row["Selected"] = True
            row["Reason"] = (
                "selected_safe_nonbranching"
                if row["Safe_Nonbranching"]
                else "selected_contact_best_buddy"
            )

        blocks = self.build_blocks_from_links(selected_links)
        for row in rows:
            row.pop("_Link")
        evidence = pd.DataFrame(rows)
        return GfaMatchingResult(tuple(selected_links), blocks, evidence)

    def match_reciprocal_best_overlap_links(self, allowed_segments=None):
        """Select stable GFA links by reciprocal strict-best overlap.

        Unbranched links are always eligible.  At a branched physical end, a
        link is eligible only when its overlap is strictly larger than every
        competing link at both ends.  The resulting blocks therefore depend
        only on GFA topology and overlap lengths, never on contact counts.
        """
        overlap_evidence = {}
        for link in self.iter_physical_links():
            overlap = min(link.overlap1, link.overlap2)
            overlap_evidence[link.key] = EndContact(
                end1=link.end1,
                end2=link.end2,
                count=overlap,
                score=overlap,
            )
        return self.match_contact_supported_links(
            overlap_evidence,
            allowed_segments=allowed_segments,
            min_contact_count=0,
            min_best_buddy=1.0,
            include_safe_nonbranching=True,
        )

    def classify_rescue_blocks(
        self,
        matching_result,
        anchor_segments,
        rescue_candidates,
        allow_single_anchor=False,
    ):
        """Keep matched blocks which safely place candidate segments by anchors."""
        anchors = set(anchor_segments)
        candidates = set(rescue_candidates)
        overlap = anchors & candidates
        if overlap:
            examples = ", ".join(sorted(overlap)[:5])
            raise ValueError(
                f"anchor_segments and rescue_candidates overlap: {examples}"
            )

        accepted_blocks = []
        rescued_segments = []
        rows = []
        for index, block in enumerate(matching_result.blocks, 1):
            block_segments = tuple(segment for segment, _ in block.segments)
            block_anchors = tuple(segment for segment in block_segments if segment in anchors)
            rescued = tuple(segment for segment in block_segments if segment in candidates)
            forbidden = tuple(
                segment
                for segment in block_segments
                if segment not in anchors and segment not in candidates
            )

            if forbidden:
                accepted = False
                reason = "contains_forbidden_segment"
            elif not rescued:
                accepted = False
                reason = "anchor_only"
            elif len(block_anchors) >= 2:
                accepted = True
                reason = "accepted_anchored_bridge"
            elif len(block_anchors) == 1 and allow_single_anchor:
                accepted = True
                reason = "accepted_single_anchor_extension"
            elif len(block_anchors) == 1:
                accepted = False
                reason = "single_anchor_extension_disabled"
            else:
                accepted = False
                reason = "no_anchor"

            if accepted:
                accepted_blocks.append(block)
                rescued_segments.extend(rescued)
            rows.append(
                {
                    "Block": index,
                    "Segments": block.segments,
                    "Length": block.length,
                    "Anchors": block_anchors,
                    "Rescued": rescued,
                    "Forbidden": forbidden,
                    "Accepted": accepted,
                    "Reason": reason,
                }
            )

        evidence_columns = (
            "Block",
            "Segments",
            "Length",
            "Anchors",
            "Rescued",
            "Forbidden",
            "Accepted",
            "Reason",
        )
        return GfaRescueResult(
            blocks=tuple(accepted_blocks),
            rescued_segments=tuple(rescued_segments),
            evidence=pd.DataFrame(rows, columns=evidence_columns),
        )

    def find_paths_between_handles(
        self,
        source,
        target,
        allowed_internal=None,
        max_hops=5,
        max_internal_bp=5_000_000,
        max_paths=100,
        max_states=None,
        *,
        either_target_orientation=False,
    ):
        """Enumerate bounded simple oriented paths between two anchor handles.

        ``source`` and ``target`` are ``(segment, orientation)`` tuples as they
        would appear in a scaffold tour. Only non-anchor nodes are restricted
        by ``allowed_internal``. When either target orientation is accepted,
        both orientations terminate a path and share the same search budget.
        """
        if max_hops < 1:
            raise ValueError("max_hops must be at least 1")
        if max_internal_bp < 0:
            raise ValueError("max_internal_bp must be non-negative")
        if max_paths < 1:
            raise ValueError("max_paths must be at least 1")
        if max_states is not None and max_states < 1:
            raise ValueError("max_states must be at least 1")

        source = tuple(source)
        target = tuple(target)
        if len(source) != 2 or len(target) != 2:
            raise ValueError("source and target must be (segment, orientation) pairs")
        if source[1] not in ("+", "-") or target[1] not in ("+", "-"):
            raise ValueError("source and target orientations must be '+' or '-'")

        # Reuse an immutable snapshot across searches; mutable inputs and
        # iterators still get a private snapshot for this call.
        allowed = frozenset(allowed_internal) if allowed_internal is not None else None
        queue = deque(
            [
                (
                    source[0],
                    source[1],
                    (source,),
                    (),
                    0,
                    (source[0],),
                )
            ]
        )
        paths = []
        truncated = False
        states = 1

        while queue:
            segment, orientation, path, path_links, internal_bp, visited = queue.popleft()
            if len(path_links) >= max_hops:
                continue

            for next_segment, next_orient, _, target_overlap, link in (
                self.oriented_successors(segment, orientation)
            ):
                next_handle = (next_segment, next_orient)
                if next_handle == target or (either_target_orientation and next_segment == target[0]):
                    paths.append(
                        GfaPath(
                            segments=path + (next_handle,),
                            links=path_links + (link,),
                            internal_added_bp=internal_bp,
                        )
                    )
                    if len(paths) >= max_paths:
                        truncated = True
                        break
                    continue

                if next_segment in visited:
                    continue
                if allowed is not None and next_segment not in allowed:
                    continue

                added_bp = max(
                    0,
                    self.segments.get(next_segment, 0) - target_overlap,
                )
                next_internal_bp = internal_bp + added_bp
                if next_internal_bp > max_internal_bp:
                    continue
                if max_states is not None and states >= max_states:
                    return GfaPathSearchResult(tuple(paths), truncated=True)
                states += 1
                queue.append(
                    (
                        next_segment,
                        next_orient,
                        path + (next_handle,),
                        path_links + (link,),
                        next_internal_bp,
                        # Paths are hop-bounded; copying a short tuple avoids
                        # rebuilding a hash table for every queued state.
                        visited + (next_segment,),
                    )
                )
            if len(paths) >= max_paths:
                break

        paths.sort(
            key=lambda path: (
                len(path.links),
                path.internal_added_bp,
                path.segments,
            )
        )
        return GfaPathSearchResult(tuple(paths), truncated=truncated)

    def find_bridge_paths(self, source, target, allowed_internal, max_hops,
                          max_internal_bp, max_states):
        """Find enough paths to decide whether a bridge is unique across strands."""
        allowed = frozenset(allowed_internal)
        limits = dict(allowed_internal=allowed, max_hops=max_hops,
                      max_internal_bp=max_internal_bp, max_paths=2, max_states=max_states)
        if target[0] not in allowed:
            return self.find_paths_between_handles(source, target, either_target_orientation=True, **limits)

        # With a traversable target one strand may be an interior node on a
        # path ending at the other. Preserve independent state budgets here.
        paths = []
        truncated = False
        for strand in ("+", "-"):
            result = self.find_paths_between_handles(source, (target[0], strand), **limits)
            paths.extend(result.paths)
            truncated |= result.truncated
        return GfaPathSearchResult(tuple(paths), truncated)

    def to_graph(self):
        if self._graph is not None:
            return self._graph
        G = nx.DiGraph()
        for s, ln in self.segments.items():
            G.add_node(s, length=ln)
        for e in self.links:
            if e["from"] in G and e["to"] in G:
                G.add_edge(
                    e["from"],
                    e["to"],
                    ov_len=e["ov_len"],
                    overlap=e["overlap"],
                    from_orient=e["from_orient"],
                    to_orient=e["to_orient"],
                )
        self._graph = G
        return G

    def remove_link_by_min_overlap(self, min_overlap=0):
        if min_overlap <= 0:
            return
        self.links = [e for e in self.links if e["ov_len"] >= min_overlap]
        self._invalidate_graph_cache()

    def find_bubbles(
        self,
        max_depth=50,
        max_nodes_per_branch=200,
        max_path_bp=500000,
        require_all_branches=False,
    ):
        G = self.to_graph()
        bubbles = {}
        for s in G.nodes():
            succs = list(G.successors(s))
            if len(succs) < 2:
                continue

            sink_paths = defaultdict(list)
            for i in range(len(succs)):
                for j in range(i + 1, len(succs)):
                    u, v = succs[i], succs[j]
                    meet_node, path_u, path_v = self._pair_branch_meet(
                        G,
                        s,
                        u,
                        v,
                        max_depth=max_depth,
                        max_nodes=max_nodes_per_branch,
                        max_bp=max_path_bp,
                    )
                    if meet_node:
                        sink_paths[meet_node].append(path_u)
                        sink_paths[meet_node].append(path_v)
            if not sink_paths:
                continue

            for sink, paths in sink_paths.items():
                uniq = []
                seen_tuple = set()
                for p in paths:
                    t = tuple(p)
                    if t not in seen_tuple:
                        seen_tuple.add(t)
                        uniq.append(p)
                if require_all_branches and len(uniq) < len(succs):
                    continue
                key = (s, sink)
                if key not in bubbles:
                    bubbles[key] = {"source": s, "sink": sink, "paths": uniq}
                else:
                    for p in uniq:
                        t = tuple(p)
                        if all(tuple(x) != t for x in bubbles[key]["paths"]):
                            bubbles[key]["paths"].append(p)

        result = []
        for (s, t), info in bubbles.items():
            second_nodes = set()
            for p in info["paths"]:
                if len(p) >= 2:
                    second_nodes.add(p[1])
            info["n_branches"] = len(second_nodes)
            result.append(info)
        return result

    def _pair_branch_meet(
        self, G, source, u, v, max_depth=50, max_nodes=200, max_bp=500000
    ):
        def limited_bfs(start):
            paths = {start: [source, start]}
            q = deque([(start, 0, self.segments.get(start, 0))])
            while q:
                node, depth, acc_bp = q.popleft()
                if depth >= max_depth:
                    continue
                for nxt in G.successors(node):
                    if nxt == source:
                        continue
                    edge_len = self.segments.get(nxt, 0)
                    new_bp = acc_bp + edge_len
                    if new_bp > max_bp:
                        continue
                    if nxt not in paths:
                        prev_path = paths[node][:]
                        paths[nxt] = prev_path + [nxt]
                        if len(paths) > max_nodes:
                            return paths
                        q.append((nxt, depth + 1, new_bp))
            return paths

        paths_u = limited_bfs(u)
        paths_v = limited_bfs(v)

        candidates = set(paths_u.keys()) & set(paths_v.keys())
        candidates.discard(u)
        candidates.discard(v)
        candidates.discard(source)
        if not candidates:
            return None, None, None

        best = None
        best_len_sum = 10**12
        for c in candidates:
            lu = len(paths_u[c])
            lv = len(paths_v[c])
            if lu + lv < best_len_sum:
                best = c
                best_len_sum = lu + lv
        return best, paths_u[best], paths_v[best]

    def bubbles_to_dataframe(self, bubbles):
        rows = []
        for b in bubbles:
            for p in b["paths"]:
                rows.append(
                    {
                        "source": b["source"],
                        "sink": b["sink"],
                        "n_branches": b["n_branches"],
                        "path": ",".join(p),
                        "path_len_nodes": len(p),
                        "path_len_bp": sum(self.segments.get(x, 0) for x in p),
                    }
                )
        return pd.DataFrame(rows)

    def filter_bubbles_two_utg(
        self, bubbles, utg_prefix="utg", count_internal=True, require_two_branches=True
    ):
        res = []
        for b in bubbles:
            if require_two_branches and b.get("n_branches", None) != 2:
                continue
            all_nodes = set()
            internal_nodes = set()
            for p in b["paths"]:
                all_nodes.update(p)
                if len(p) > 2:
                    internal_nodes.update(p[1:-1])
            target_nodes = internal_nodes if count_internal else all_nodes
            utg_nodes = [n for n in target_nodes if n.startswith(utg_prefix)]
            if len(utg_nodes) == 2:
                b_copy = dict(b)
                b_copy["utg_nodes"] = utg_nodes
                res.append(b_copy)
        return res

    def bubbles_two_utg_to_dataframe(self, bubbles, **kwargs):
        filt = self.filter_bubbles_two_utg(bubbles, **kwargs)
        rows = []
        for b in filt:
            rows.append(
                {
                    "source": b["source"],
                    "sink": b["sink"],
                    "n_branches": b["n_branches"],
                    "utg_nodes": ";".join(b.get("utg_nodes", [])),
                    "n_paths": len(b["paths"]),
                }
            )
        return pd.DataFrame(rows)

    def filter_bubbles_two_internal_utg_pattern(
        self, bubbles, utg_prefix="utg", exact_path_len=3, require_degree=True
    ):
        G = self.to_graph()
        res = []
        for b in bubbles:
            if b.get("n_branches", 0) != 2:
                continue
            paths = b["paths"]
            if len(paths) != 2:
                continue
            p1, p2 = paths
            if exact_path_len and (
                len(p1) != exact_path_len or len(p2) != exact_path_len
            ):
                continue
            if not (p1[0] == p2[0] and p1[-1] == p2[-1]):
                continue
            source = p1[0]
            sink = p1[-1]
            internal1 = p1[1:-1]
            internal2 = p2[1:-1]

            if len(internal1) != 1 or len(internal2) != 1:
                continue
            n1, n2 = internal1[0], internal2[0]
            if n1 == n2:
                continue

            if not (n1.startswith(utg_prefix) and n2.startswith(utg_prefix)):
                continue
            if require_degree:
                preds1 = set(G.predecessors(n1)) - {source}
                preds2 = set(G.predecessors(n2)) - {source}

                succs1 = set(G.successors(n1)) - {sink}
                succs2 = set(G.successors(n2)) - {sink}
                if preds1 or preds2 or succs1 or succs2:
                    continue
            b_copy = dict(b)
            b_copy["internal_nodes"] = [n1, n2]
            res.append(b_copy)
        return res

    def bubbles_two_internal_utg_to_dataframe(self, bubbles, **kwargs):
        filt = self.filter_bubbles_two_internal_utg_pattern(bubbles, **kwargs)
        rows = []
        for b in filt:
            rows.append(
                {
                    "source": b["source"],
                    "sink": b["sink"],
                    "internal_utg1": b["internal_nodes"][0],
                    "internal_utg2": b["internal_nodes"][1],
                    "n_paths": len(b["paths"]),
                }
            )
        return pd.DataFrame(rows)

    def overlap_to_bed(self, invert=False):
        chroms = []
        starts = []
        ends = []
        
        segments = self.segments
        for e in self.links:
            c1, s1 = e["from"], e["from_orient"]
            c2, s2 = e["to"], e["to_orient"]

            l1 = segments[c1]
            l2 = segments[c2]
            ov1 = min(e["from_overlap"], l1)
            ov2 = min(e["to_overlap"], l2)
            
            chroms.extend((c1, c2))
            
            if s1 == "+":
                starts.append(l1 - ov1)
                ends.append(l1)
            else:
                starts.append(0)
                ends.append(ov1)

            if s2 == "-":
                starts.append(l2 - ov2)
                ends.append(l2)
            else:
                starts.append(0)
                ends.append(ov2)
        df = pd.DataFrame({"Chromosome": chroms, "Start": starts, "End": ends})
        df = PyRanges(df).merge().df

        if invert:
            chrom_df = pd.DataFrame(
                {
                    "Chromosome": list(segments.keys()),
                    "Start": 0,
                    "End": list(segments.values()),
                }
            )
            inv = PyRanges(chrom_df).subtract(PyRanges(df)).df
            return inv

        return df

    def calculate_overlap_percentage(self):
        overlap_df = self.overlap_to_bed()

        if overlap_df.empty:
            result_df = pd.DataFrame(
                list(self.segments.items()), columns=["Chromosome", "Length"]
            )
            result_df["Overlap_Length"] = 0
            result_df["Overlap_Percentage"] = 0.0
            return result_df

        overlap_df["Overlap_Length"] = overlap_df["End"] - overlap_df["Start"]

        overlap_sum = (
            overlap_df.groupby("Chromosome")["Overlap_Length"].sum().reset_index()
        )

        contig_lengths = pd.DataFrame(
            list(self.segments.items()), columns=["Chromosome", "Length"]
        )

        result_df = pd.merge(contig_lengths, overlap_sum, on="Chromosome", how="left")

        result_df["Overlap_Length"] = result_df["Overlap_Length"].fillna(0).astype(int)

        result_df["Overlap_Percentage"] = (
            result_df["Overlap_Length"] / result_df["Length"]
        ) * 100
        result_df["Overlap_Percentage"] = result_df["Overlap_Percentage"].clip(
            upper=100.0
        )

        return result_df

    def _fully_overlapped_segments(self):
        """Return segments whose union of GFA-link overlaps covers all bases.

        A GFA link overlap always touches one end of each incident segment.
        Consequently, the interval union for a segment is fully described by
        the furthest covered position from the left and the earliest covered
        position from the right.  Scanning the links once avoids constructing
        pandas/PyRanges objects for the common 100% redundancy check.
        """
        left_covered_to = defaultdict(int)
        right_covered_from = dict(self.segments)

        for link in self.links:
            from_segment = link["from"]
            from_length = self.segments[from_segment]
            from_overlap = min(max(link["from_overlap"], 0), from_length)
            if link["from_orient"] == "+":
                right_covered_from[from_segment] = min(
                    right_covered_from[from_segment],
                    from_length - from_overlap,
                )
            else:
                left_covered_to[from_segment] = max(
                    left_covered_to[from_segment], from_overlap
                )

            to_segment = link["to"]
            to_length = self.segments[to_segment]
            to_overlap = min(max(link["to_overlap"], 0), to_length)
            if link["to_orient"] == "+":
                left_covered_to[to_segment] = max(
                    left_covered_to[to_segment], to_overlap
                )
            else:
                right_covered_from[to_segment] = min(
                    right_covered_from[to_segment],
                    to_length - to_overlap,
                )

        return {
            segment
            for segment, length in self.segments.items()
            if length > 0
            and left_covered_to[segment] >= right_covered_from[segment]
        }

    def summary(self):
        lengths = list(self.segments.values())
        num_seqs = len(lengths)
        sum_len = sum(lengths) if lengths else 0
        min_len = min(lengths) if lengths else 0
        max_len = max(lengths) if lengths else 0
        avg_len = sum_len / num_seqs if num_seqs > 0 else 0

        lengths.sort(reverse=True)
        n50, L50 = 0, 0
        n90, L90 = 0, 0
        cumsum = 0
        for i, l in enumerate(lengths):
            cumsum += l
            if n50 == 0 and cumsum >= sum_len / 2:
                n50 = l
                L50 = i + 1
            if n90 == 0 and cumsum >= sum_len * 0.9:
                n90 = l
                L90 = i + 1

        link_num = len(self.links)

        ov_lens = [e["ov_len"] for e in self.links if e["ov_len"] > 0]
        overlap_seq_len = sum(ov_lens) if ov_lens else 0
        overlap_seq_median = np.median(ov_lens) if ov_lens else 0
        overlap_seq_avg = np.mean(ov_lens) if ov_lens else 0

        overlap_df = self.calculate_overlap_percentage()
        if not overlap_df.empty:
            cov_100 = (overlap_df["Overlap_Percentage"] >= 99.99).sum()
            cov_100_len = (
                overlap_df[overlap_df["Overlap_Percentage"] >= 99.99]["Length"]
            ).sum()
            cov_90 = (overlap_df["Overlap_Percentage"] >= 90).sum()
            cov_90_len = (
                overlap_df[overlap_df["Overlap_Percentage"] >= 90]["Length"]
            ).sum()
            cov_75 = (overlap_df["Overlap_Percentage"] >= 75).sum()
            cov_75_len = (
                overlap_df[overlap_df["Overlap_Percentage"] >= 75]["Length"]
            ).sum()
            cov_50 = (overlap_df["Overlap_Percentage"] >= 50).sum()
            cov_50_len = (
                overlap_df[overlap_df["Overlap_Percentage"] >= 50]["Length"]
            ).sum()
        else:
            cov_100 = cov_90 = cov_75 = cov_50 = 0

        try:
            G = self.to_graph()
            isolated_nodes = nx.number_of_isolates(G)
            dead_ends = sum(
                1 for n in G.nodes() if G.in_degree(n) == 0 or G.out_degree(n) == 0
            )
            n_components = (
                nx.number_weakly_connected_components(G) if num_seqs > 0 else 0
            )
        except Exception as e:
            logger.warning(f"Graph topology calculation failed: {e}")
            isolated_nodes = dead_ends = n_components = 0

        avg_degree = (link_num * 2 / num_seqs) if num_seqs > 0 else 0.0

        try:
            bubbles = self.find_bubbles()
            total_bubbles = len(bubbles)
            simple_bubbles = sum(1 for b in bubbles if b.get("n_branches", 0) == 2)
        except Exception as e:
            logger.warning(f"Bubble calculation failed: {e}")
            total_bubbles = simple_bubbles = 0

        summary_dict = {
            "num_seqs": num_seqs,
            "sum_len": sum_len,
            "min_len": min_len,
            "avg_len": round(avg_len, 2),
            "max_len": max_len,
            "N50": n50,
            "L50": L50,
            "N90": n90,
            "L90": L90,
            "link_num": link_num,
            "avg_degree": round(avg_degree, 2),
            "isolated_nodes": isolated_nodes,
            "dead_ends": dead_ends,
            "connected_components": n_components,
            "total_bubbles": total_bubbles,
            "simple_bubbles": simple_bubbles,
            "overlap_seq_len": overlap_seq_len,
            "overlap_seq_median": round(float(overlap_seq_median), 2),
            "overlap_seq_avg": round(float(overlap_seq_avg), 2),
            "overlap_coverage_ge100": int(cov_100),
            "overlap_coverage_ge100_len": int(cov_100_len),
            "overlap_coverage_ge90": int(cov_90),
            "overlap_coverage_ge90_len": int(cov_90_len),
            "overlap_coverage_ge75": int(cov_75),
            "overlap_coverage_ge75_len": int(cov_75_len),
            "overlap_coverage_ge50": int(cov_50),
            "overlap_coverage_ge50_len": int(cov_50_len),
        }

        return pd.Series(summary_dict)

    @staticmethod
    def _revcomp(seq: str) -> str:
        comp = str.maketrans("ACGTRYMKBDHVNacgtrymkbdhvn", "TGCAYRKMVHDBNtgcayrkmvhdbn")
        return seq.translate(comp)[::-1]

    def _find_link_between(self, a, b):
        for e in self.links:
            if e["from"] == a and e["to"] == b:
                return e, 1
            if e["from"] == b and e["to"] == a:
                return e, -1
        return None, 0

    def _internal_unique_sequence(self, source, internal, sink):
        if internal not in self.seqment_seqs:
            raise ValueError(f"The sequence missing {internal} (S line might be '*')")

        seq = self.seqment_seqs[internal]
        seq_oriented = seq
        oriented = False

        left_ov = 0
        e1, dir1 = self._find_link_between(source, internal)
        if e1:
            if dir1 == 1:
                left_ov = e1["to_overlap"]
                internal_orient = e1["to_orient"]
            else:
                left_ov = e1["from_overlap"]
                internal_orient = e1["from_orient"]
            if internal_orient == "-" and not oriented:
                seq_oriented = self._revcomp(seq_oriented)
                oriented = True

        right_ov = 0
        e2, dir2 = self._find_link_between(internal, sink)
        if e2:
            if dir2 == 1:
                internal_orient2 = e2["from_orient"]
                right_ov = e2["from_overlap"]
            else:
                internal_orient2 = e2["to_orient"]
                right_ov = e2["to_overlap"]

            if internal_orient2 == "-" and not oriented:
                seq_oriented = self._revcomp(seq_oriented)
                oriented = True

        left_cut = left_ov
        right_cut = right_ov
        if left_cut + right_cut >= len(seq_oriented):
            left_cut = min(left_cut, max(0, len(seq_oriented) - 1))
            right_cut = 0
        unique_seq = seq_oriented[
            left_cut : len(seq_oriented) - right_cut
            if right_cut > 0
            else len(seq_oriented)
        ]
        return unique_seq, {
            "left_overlap": left_ov,
            "right_overlap": right_ov,
            "final_length": len(unique_seq),
            "oriented": oriented,
        }

    def extract_bubble_internal_unique_sequences(self, bubble):
        if "internal_nodes" in bubble:
            internals = bubble["internal_nodes"]
        else:
            paths = bubble["paths"]
            mids = set()
            for p in paths:
                if len(p) >= 3:
                    mids.add(p[1])
            if len(mids) != 2:
                raise ValueError(
                    "Two internal nodes cannot be automatically determined (bubble['internal_nodes'] is required)."
                )
            internals = list(mids)

        source = bubble["source"]
        sink = bubble["sink"]
        result = {}
        for internal in internals:
            seq_trim, meta = self._internal_unique_sequence(source, internal, sink)
            result[internal] = {"seq": seq_trim, "meta": meta}
        return result

    def write_bubble_internal_unique_fasta(self, bubble, out_fa):
        data = self.extract_bubble_internal_unique_sequences(bubble)
        with open(out_fa, "w") as fh:
            for name, info in data.items():
                seq = info["seq"]
                meta = info["meta"]
                desc = f"leftOv={meta['left_overlap']} rightOv={meta['right_overlap']} len={meta['final_length']}"
                fh.write(f">{name} {desc}\n")

                for i in range(0, len(seq), 80):
                    fh.write(seq[i : i + 80] + "\n")
        return out_fa

    def _revcomp2(self, s: str) -> str:
        tbl = str.maketrans("ACGTNacgtn", "TGCANtgcan")
        return s.translate(tbl)[::-1]

    def _parse_edlib_cigar(self, cigar: str):
        m = x = ins = dele = 0
        num = []
        for ch in cigar or "":
            if ch.isdigit():
                num.append(ch)
                continue
            n = int("".join(num)) if num else 1
            num = []
            if ch == "=":
                m += n
            elif ch == "X":
                x += n
            elif ch == "I":
                ins += n
            elif ch == "D":
                dele += n
            elif ch == "M":
                m += n
        alen = m + x + ins + dele
        q_consume = m + x + ins
        t_consume = m + x + dele
        return m, x, ins, dele, alen, q_consume, t_consume

    def _cigar_qt_consume(self, cigar: str):
        q_consume = t_consume = alen = 0
        num = []
        for ch in cigar or "":
            if ch.isdigit():
                num.append(ch)
                continue
            n = int("".join(num)) if num else 1
            num = []
            if ch in ("M", "=", "X"):
                q_consume += n
                t_consume += n
                alen += n
            elif ch == "I":
                q_consume += n
                alen += n
            elif ch == "D":
                t_consume += n
                alen += n
        return q_consume, t_consume, alen

    def align_internal_utgs(
        self,
        bubble,
        output_prefix="bubble_utg_align",
        method="wfmash",
        minimap2="minimap2",
        biopython_mode="globalxx",
        mm2_threads=1,
        ps_match=2,
        ps_mismatch=-3,
        ps_open=5,
        ps_extend=2,
    ):
        fasta = f"{output_prefix}.fa"
        self.write_bubble_internal_unique_fasta(bubble, fasta)
        internals = list(self.extract_bubble_internal_unique_sequences(bubble).keys())
        if len(internals) != 2:
            raise ValueError("Need two internal utg")
        a, b2 = internals
        if len(internals) != 2:
            raise ValueError("Need two internal utg")
        if method == "minimap2":
            paf = f"{output_prefix}.paf"

            cmd = f"{minimap2} -t {mm2_threads} -c -k 19 -w 19 -DP {fasta} {fasta} > {paf}"
            import subprocess

            subprocess.run(cmd, shell=True, check=True)
            return {"fasta": fasta, "result": paf, "cmd": cmd}

        elif method == "wfmash":
            paf = f"{output_prefix}.paf"
            cmd = f"wfmash -t {mm2_threads} -n 1 -X -N {fasta} {fasta} > {paf}"
            import subprocess

            subprocess.run(cmd, shell=True, check=True)
            return {"fasta": fasta, "result": paf, "cmd": cmd}
        elif method == "edlib":
            try:
                import edlib
            except ImportError as e:
                raise ImportError("Please intall edlib: pip install edlib") from e

            data = self.extract_bubble_internal_unique_sequences(bubble)
            a, b2 = internals
            s1 = data[a]["seq"]
            s2 = data[b2]["seq"]
            qlen, tlen = len(s1), len(s2)

            def parse_ext_cigar(cigar: str):
                m = x = ins = dele = 0
                num = []
                for ch in cigar or "":
                    if ch.isdigit():
                        num.append(ch)
                        continue
                    n = int("".join(num)) if num else 1
                    num = []
                    if ch == "=":
                        m += n
                    elif ch == "X":
                        x += n
                    elif ch == "I":
                        ins += n
                    elif ch == "D":
                        dele += n
                    elif ch == "M":
                        m += n
                alen = m + x + ins + dele
                q_consume = m + x + ins
                t_consume = m + x + dele
                return m, x, ins, dele, alen, q_consume, t_consume

            def ext_to_cg(cigar: str):
                out = []
                num = []
                last_op = None
                run = 0

                def flush(op, n):
                    if n > 0:
                        out.append(f"{n}{op}")

                for ch in cigar or "":
                    if ch.isdigit():
                        num.append(ch)
                        continue
                    n = int("".join(num)) if num else 1
                    num = []
                    op = "M" if ch in ("=", "X", "M") else ch
                    if op == last_op:
                        run += n
                    else:
                        if last_op is not None:
                            flush(last_op, run)
                        last_op, run = op, n
                if last_op is not None:
                    flush(last_op, run)
                return "".join(out)

            def run_one(target: str, strand: str):
                res = edlib.align(s1, target, mode="HW", task="path")
                cigar = res.get("cigar") or ""
                # edlib.locations: [(start, end)] 0-based, inclusive
                locs = res.get("locations") or []
                if locs and isinstance(locs[0], (list, tuple)) and len(locs[0]) == 2:
                    ts_incl, te_incl = int(locs[0][0]), int(locs[0][1])
                else:
                    ts_incl, te_incl = 0, len(target) - 1
                m, x, ins, dele, alen, q_consume, t_consume = parse_ext_cigar(cigar)
                nmatch = m
                ident = (nmatch / alen) if alen > 0 else 0.0

                qstart, qend = 0, q_consume
                if strand == "+":
                    tstart, tend = ts_incl, te_incl + 1
                else:
                    tstart = tlen - 1 - te_incl
                    tend = (tlen - 1 - ts_incl) + 1
                return {
                    "identity": ident,
                    "nmatch": nmatch,
                    "alen": alen,
                    "qstart": qstart,
                    "qend": qend,
                    "tstart": tstart,
                    "tend": tend,
                    "strand": strand,
                    "cigar_ext": cigar,
                }

            info_f = run_one(s2, "+")
            info_r = run_one(self._revcomp2(s2), "-")
            best = (
                info_f
                if (info_f["identity"], info_f["alen"])
                >= (info_r["identity"], info_r["alen"])
                else info_r
            )

            paf = f"{output_prefix}.paf"
            mapq = 255
            cg = ext_to_cg(best["cigar_ext"]) if best["cigar_ext"] else ""
            with open(paf, "w") as fh:
                fields = [
                    a,
                    str(qlen),
                    str(best["qstart"]),
                    str(best["qend"]),
                    best["strand"],
                    b2,
                    str(tlen),
                    str(best["tstart"]),
                    str(best["tend"]),
                    str(best["nmatch"]),
                    str(best["alen"]),
                    str(mapq),
                ]
                line = "\t".join(fields)
                if cg:
                    line += f"\tcg:Z:{cg}\tNM:i:{best['alen'] - best['nmatch']}"
                fh.write(line + "\n")

            return {"fasta": fasta, "result": paf, "cmd": "edlib:HW"}

        elif method == "biopython":
            try:
                from Bio import pairwise2
            except ImportError:
                raise ImportError("Can not import biopython for method=biopython")
            seqs = {}
            for line in open(fasta):
                if line.startswith(">"):
                    cur = line[1:].split()[0]
                    seqs[cur] = []
                else:
                    seqs[cur].append(line.strip())
            seqs = {k: "".join(v) for k, v in seqs.items()}
            a, b = internals
            s1 = seqs[a]
            s2 = seqs[b]
            if biopython_mode == "globalxx":
                alns = pairwise2.align.globalxx(s1, s2, one_alignment_only=True)
            else:
                alns = pairwise2.align.localxx(s1, s2, one_alignment_only=True)
            out_txt = f"{output_prefix}.biopy.aln.txt"
            with open(out_txt, "w") as fh:
                if alns:
                    aln = alns[0]
                    fh.write(f"{a} vs {b}\nScore={aln.score}\n{aln.seqA}\n{aln.seqB}\n")
                else:
                    fh.write("No alignment produced\n")
            return {"fasta": fasta, "result": out_txt}
        else:
            raise ValueError("method only support for minimap2 or biopython")

    def _ensure_dir(self, d):
        if d and not os.path.isdir(d):
            os.makedirs(d, exist_ok=True)

    def _parse_pair_paf(self, paf_path, a, b):
        best = None
        if not os.path.isfile(paf_path):
            return best

        def _to_int(x, default=0):
            try:
                return int(x)
            except Exception:
                return default

        with open(paf_path) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 12:
                    continue
                qn, qlen, qs, qe, strand, tn, tlen, ts, te, nmatch, alen, mapq = parts[
                    :12
                ]
                if qn == tn:
                    continue
                if not ({qn, tn} == {a, b}):
                    continue
                qlen = _to_int(qlen)
                qs, qe = _to_int(qs), _to_int(qe)
                tlen = _to_int(tlen)
                ts, te = _to_int(ts), _to_int(te)
                nmatch = _to_int(nmatch)
                alen = _to_int(alen, default=max(qe - qs, te - ts))
                mapq = _to_int(mapq, default=0)
                ident = (nmatch / alen) if alen > 0 else 0.0
                cg = None
                for tag in parts[12:]:
                    if tag.startswith("cg:Z:"):
                        cg = tag[5:]
                        break
                rec = {
                    "qname": qn,
                    "tname": tn,
                    "strand": strand,
                    "qlen": qlen,
                    "qstart": qs,
                    "qend": qe,
                    "tlen": tlen,
                    "tstart": ts,
                    "tend": te,
                    "nmatch": nmatch,
                    "alen": alen,
                    "mapq": mapq,
                    "identity": ident,
                    "cigar": cg,
                }
                if (
                    (best is None)
                    or (rec["identity"] > best["identity"])
                    or (
                        rec["identity"] == best["identity"]
                        and rec["alen"] > best["alen"]
                    )
                ):
                    best = rec
        return best

    def _parse_edlib_cigar(self, cigar: str):
        m = x = ins = dele = 0
        num = []
        for ch in cigar:
            if ch.isdigit():
                num.append(ch)
                continue
            n = int("".join(num)) if num else 1
            num = []
            if ch == "=":
                m += n
            elif ch == "X":
                x += n
            elif ch == "I":
                ins += n
            elif ch == "D":
                dele += n
            elif ch == "M":
                m += n
        alen = m + x + ins + dele
        return m, x, ins, dele, alen

    def align_bubbles_and_collect(
        self,
        bubbles,
        out_dir="bubble_align_all",
        utg_prefix="utg",
        exact_path_len=3,
        require_degree=False,
        method="wfmash",
        minimap2="minimap2",
        biopython_mode="globalxx",
        tsv_path=None,
        n_jobs=20,
        mm2_threads=1,
    ):
        targets = self.filter_bubbles_two_internal_utg_pattern(
            bubbles,
            utg_prefix=utg_prefix,
            exact_path_len=exact_path_len,
            require_degree=require_degree,
        )
        self._ensure_dir(out_dir)

        def do_one(idx, b):
            bid = f"b{idx}"
            internals = b["internal_nodes"]
            data = self.extract_bubble_internal_unique_sequences(b)
            a, b2 = internals[0], internals[1]
            len_a = len(data[a]["seq"])
            len_b = len(data[b2]["seq"])
            meta_a = data[a]["meta"]
            meta_b = data[b2]["meta"]
            prefix = os.path.join(out_dir, f"{bid}_{b['source']}_{b['sink']}")
            try:
                res = self.align_internal_utgs(
                    b,
                    output_prefix=prefix,
                    method=method,
                    minimap2=minimap2,
                    biopython_mode=biopython_mode,
                    mm2_threads=mm2_threads,
                )
                fasta_path = res["fasta"]
                out_path = res["result"]
                if method == "minimap2":
                    paf_best = self._parse_pair_paf(out_path, a, b2)
                    if paf_best is None:
                        row = {
                            "bubble_id": bid,
                            "source": b["source"],
                            "sink": b["sink"],
                            "int1": a,
                            "int2": b2,
                            "len1": len_a,
                            "len2": len_b,
                            "leftOv1": meta_a["left_overlap"],
                            "rightOv1": meta_a["right_overlap"],
                            "leftOv2": meta_b["left_overlap"],
                            "rightOv2": meta_b["right_overlap"],
                            "method": method,
                            "fasta": fasta_path,
                            "paf": out_path,
                            "identity": np.nan,
                            "alen": 0,
                            "nmatch": 0,
                            "mapq": np.nan,
                            "strand": None,
                            "qstart": None,
                            "qend": None,
                            "tstart": None,
                            "tend": None,
                            "cigar": None,
                        }
                    else:
                        row = {
                            "bubble_id": bid,
                            "source": b["source"],
                            "sink": b["sink"],
                            "int1": a,
                            "int2": b2,
                            "len1": len_a,
                            "len2": len_b,
                            "leftOv1": meta_a["left_overlap"],
                            "rightOv1": meta_a["right_overlap"],
                            "leftOv2": meta_b["left_overlap"],
                            "rightOv2": meta_b["right_overlap"],
                            "method": method,
                            "fasta": fasta_path,
                            "paf": out_path,
                            "identity": paf_best["identity"],
                            "alen": paf_best["alen"],
                            "nmatch": paf_best["nmatch"],
                            "mapq": paf_best["mapq"],
                            "strand": paf_best["strand"],
                            "qstart": paf_best["qstart"],
                            "qend": paf_best["qend"],
                            "tstart": paf_best["tstart"],
                            "tend": paf_best["tend"],
                            "cigar": paf_best["cigar"],
                        }
                elif method in ("edlib", "parasail"):
                    st = res.get("stats", {})
                    row = {
                        "bubble_id": bid,
                        "source": b["source"],
                        "sink": b["sink"],
                        "int1": a,
                        "int2": b2,
                        "len1": len_a,
                        "len2": len_b,
                        "leftOv1": meta_a["left_overlap"],
                        "rightOv1": meta_a["right_overlap"],
                        "leftOv2": meta_b["left_overlap"],
                        "rightOv2": meta_b["right_overlap"],
                        "method": method,
                        "fasta": fasta_path,
                        "paf_or_txt": out_path,
                        "identity": st.get("identity", np.nan),
                        "alen": st.get("alen", 0),
                        "nmatch": st.get("nmatch", 0),
                        "mapq": np.nan,
                        "strand": st.get("strand", "+"),
                        "qstart": st.get("qstart"),
                        "qend": st.get("qend"),
                        "tstart": st.get("tstart"),
                        "tend": st.get("tend"),
                        "cigar": st.get("cigar"),
                    }
                else:
                    row = {
                        "bubble_id": bid,
                        "source": b["source"],
                        "sink": b["sink"],
                        "int1": a,
                        "int2": b2,
                        "len1": len_a,
                        "len2": len_b,
                        "leftOv1": meta_a["left_overlap"],
                        "rightOv1": meta_a["right_overlap"],
                        "leftOv2": meta_b["left_overlap"],
                        "rightOv2": meta_b["right_overlap"],
                        "method": method,
                        "fasta": fasta_path,
                        "aln_txt": out_path,
                    }
            except Exception as e:
                logger.warning(f"bubble {bid} failed align: {e}")
                row = {
                    "bubble_id": bid,
                    "source": b["source"],
                    "sink": b["sink"],
                    "int1": a,
                    "int2": b2,
                    "len1": len_a,
                    "len2": len_b,
                    "leftOv1": meta_a["left_overlap"],
                    "rightOv1": meta_a["right_overlap"],
                    "leftOv2": meta_b["left_overlap"],
                    "rightOv2": meta_b["right_overlap"],
                    "method": method,
                    "fasta": None,
                    "paf": None,
                    "identity": np.nan,
                    "alen": 0,
                    "nmatch": 0,
                    "mapq": np.nan,
                    "strand": None,
                    "qstart": None,
                    "qend": None,
                    "tstart": None,
                    "tend": None,
                    "cigar": None,
                }
            return idx, row

        rows = [None] * len(targets)
        with ThreadPoolExecutor(max_workers=max(1, int(n_jobs))) as ex:
            futs = {ex.submit(do_one, idx, b): idx for idx, b in enumerate(targets)}
            for fut in as_completed(futs):
                idx, row = fut.result()
                rows[idx] = row

        df = pd.DataFrame([r for r in rows if r is not None])
        if tsv_path:
            df.to_csv(tsv_path, sep="\t", index=False)
        return df

    def write(self, out_handle):
        for name, ln in self.segments.items():
            has_ln = False
            tags = self.segment_tags.get(name, [])
            new_tags = []
            for t in tags:
                if t.startswith("LN:i:"):
                    new_tags.append(f"LN:i:{ln}")
                    has_ln = True
                else:
                    new_tags.append(t)
            if not has_ln:
                new_tags.insert(0, f"LN:i:{ln}")
            
            tags_str = "\t".join(new_tags)
            out_handle.write(f"S\t{name}\t*\t{tags_str}\n")
          
        for e in self.links:
            length1 = self.segments[e["from"]]
            length2 = self.segments[e["to"]]
            out_handle.write(
                f"L\t{e['from']}\t{e['from_orient']}\t{e['to']}\t{e['to_orient']}\t{e['overlap']}\tL1:i:{length1}\tL2:i:{length2}\n"
            )


    def generate_mock_hic_files(
        self,
        clm_path="mock.clm",
        contacts_path="mock.split.contacts",
        weight_scale=0.1,  
        min_weight=50,   
    ):
        with xopen(clm_path, "w") as f_clm, xopen(contacts_path, "w") as f_cnt:
            for e in self.links:
                ctg1 = e["from"]
                o1 = e["from_orient"]
                ctg2 = e["to"]
                o2 = e["to_orient"]

                ctg1_ht = f"{ctg1}_1" if o1 == "+" else f"{ctg1}_0"
                ctg2_ht = f"{ctg2}_0" if o2 == "+" else f"{ctg2}_1"

                weight = max(min_weight, int(e["ov_len"] * weight_scale))

                f_cnt.write(f"{ctg1_ht}\t{ctg2_ht}\t{weight}\n")

                for dir1 in ["+", "-"]:
                    for dir2 in ["+", "-"]:
                        if dir1 == o1 and dir2 == o2:
                            dist = 10
                        else:
                            dist = 100000 

                        distances = " ".join([str(dist)] * weight)

                        ctg1_dir = f"{ctg1}{dir1}"
                        ctg2_dir = f"{ctg2}{dir2}"

                        if ctg1_dir > ctg2_dir:
                            ctg1_dir, ctg2_dir = ctg2_dir, ctg1_dir

                        f_clm.write(f"{ctg1_dir} {ctg2_dir}\t{weight}\t{distances}\n")

        logger.info(
            f"Generated mock Hi-C files: `{clm_path}`, `{contacts_path}` from {len(self.links)} overlaps."
        )
        return clm_path, contacts_path


    def apply_chimeric_bed(self, bed_file):
        """
        Update the GFA graph using a BED file containing chimeric breakpoints.
        BED format: original_contig  start  end  new_contig_name
        """
        breaks = defaultdict(list)
        with open(bed_file, 'r') as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.strip().split()
                orig = parts[0]
                start = int(parts[1])
                end = int(parts[2])
                new_name = parts[3]
                breaks[orig].append({"start": start, "end": end, "new_name": new_name})

        for orig in breaks:
            breaks[orig].sort(key=lambda x: x["start"])

        new_segments = {}
        new_seqs = {}
        new_tags = {}
        for orig, pieces in breaks.items():
            if orig in self.segments:
                orig_tags = self.segment_tags.get(orig, [])
                for p in pieces:
                    new_name = p["new_name"]
                    length = p["end"] - p["start"] + 1
                    new_segments[new_name] = length
                    new_tags[new_name] = orig_tags[:] 

                    
                    if orig in self.seqment_seqs:
                        new_seqs[new_name] = self.seqment_seqs[orig][p["start"] - 1 : p["end"]]


                self.segments.pop(orig, None)
                self.seqment_seqs.pop(orig, None)

        self.segments.update(new_segments)
        self.seqment_seqs.update(new_seqs)
        if hasattr(self, "segment_tags"):
            self.segment_tags.update(new_tags)
        new_links = []
        for link in self.links:
            frm = link["from"]
            to = link["to"]
            fo = link["from_orient"]
            to_o = link["to_orient"]

            new_frm = frm
            new_to = to

            if frm in breaks:
                if fo == "+":
                    new_frm = breaks[frm][-1]["new_name"]  # + strand out, attaches to 3' end
                else:
                    new_frm = breaks[frm][0]["new_name"]   # - strand out, attaches to 5' end
            
            if to in breaks:
                if to_o == "+":
                    new_to = breaks[to][0]["new_name"]     # + strand in, attaches to 5' end
                else:
                    new_to = breaks[to][-1]["new_name"]    # - strand in, attaches to 3' end

            link["from"] = new_frm
            link["to"] = new_to
            new_links.append(link)

        self.links = new_links
        self._invalidate_graph_cache()
        logger.info(f"Applied chimeric breaks for {len(breaks)} contigs.")


    def _get_directed_outgoing_links(self, u, u_strand):
        return {
            (target, target_orient, target_overlap)
            for target, target_orient, _, target_overlap, _ in self.oriented_successors(
                u, u_strand
            )
        }

    def rescue_agp_with_gfa(
        self,
        in_agp,
        out_agp,
        default_gap=100,
        rescue=True,
        remove_redundant=True,
        redundant_perc=100.0,
        max_path_hops=None,
        max_path_bp=5_000_000,
        split_contacts=None,
        restore_missing=None,
        contig_sizes=None,
        local_reorder=None,
        extend_ends=None,
        min_contact_count=5,
        min_score_ratio=1.2,
        max_search_states=10000,
        audit=None,
        legacy_first=True,
        _gap_only=False,
        _events=None,
        inversion_protection=None,
        _protected_orientations=None,
    ):
        from collections import defaultdict

        evidence = split_contacts is not None
        if restore_missing is None:
            restore_missing = evidence and contig_sizes is not None
        if local_reorder is None:
            local_reorder = evidence
        if extend_ends is None:
            extend_ends = evidence
        if max_path_hops is None:
            max_path_hops = 20 if evidence else 5

        if split_contacts is not None or restore_missing or local_reorder or extend_ends:
            if not rescue:
                raise ValueError("Evidence-guided options cannot be used with disable-reassemble")
            return _GfaReassembly(
                self, split_contacts, restore_missing, contig_sizes,
                local_reorder, extend_ends, min_contact_count, min_score_ratio,
                max_path_hops, max_path_bp, max_search_states,
                remove_redundant, redundant_perc, audit,
                legacy_first, inversion_protection,
            ).run(in_agp, out_agp)
        if contig_sizes is not None or audit is not None or inversion_protection is not None:
            raise ValueError("contig-sizes, audit and inversion-protection require split-contacts")

        if max_path_hops < 1:
            raise ValueError("max_path_hops must be at least 1")
        if max_path_bp < 0:
            raise ValueError("max_path_bp must be non-negative")

        redundant_set = set()
        if remove_redundant:
            logger.info(
                f"Scanning for redundant contigs (Overlap >= {redundant_perc}%)..."
            )
            if redundant_perc == 100.0:
                redundant_set = self._fully_overlapped_segments()
            else:
                res_df = self.calculate_overlap_percentage()
                if not res_df.empty:
                    redundant_set = set(
                        res_df[
                            res_df["Overlap_Percentage"] >= redundant_perc
                        ]["Chromosome"]
                    )
            logger.info(
                f"Identified {len(redundant_set)} redundant contigs to be removed."
            )

        agp_tigs = set()
        placed_tigs = set() 
        
        raw_scaffolds = defaultdict(list)
        with open(in_agp, "r") as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.strip().split("\t")
                chr_name = p[0]
                part_type = p[4]

                if part_type in ("W", "D", "F"):
                    tig = p[5]
                    agp_tigs.add(tig)
                    is_redundant = tig in redundant_set
                    if (tig != chr_name) and (not is_redundant):
                        placed_tigs.add(tig)
                    raw_scaffolds[chr_name].append(
                        {
                            "type": "W",
                            "id": tig,
                            "tig_s": int(p[6]),
                            "tig_e": int(p[7]),
                            "strand": p[8],
                            "ov_after": 0,
                            "deleted": (tig in redundant_set),
                        }
                    )
                elif part_type in ("U", "N"):
                    raw_scaffolds[chr_name].append(
                        {"type": "GAP", "len": int(p[5]), "deleted": False}
                    )
        
        unplaced = agp_tigs - placed_tigs
        if remove_redundant and redundant_set:
            unplaced -= redundant_set

        logger.info(
            f"AGP contigs: total={len(agp_tigs)}, placed={len(placed_tigs)}, candidate_unplaced={len(unplaced)}"
        )


        out_edges = defaultdict(set)
        for segment in self.segments:
            for orientation in ("+", "-"):
                for target, target_orient, _, target_overlap, _ in (
                    self.oriented_successors(segment, orientation)
                ):
                    out_edges[(segment, orientation)].add(
                        (target, target_orient, target_overlap)
                    )

        scaffolds = defaultdict(list)
        unplaced_scaffolds = {}
        corrections, overlap_trims = 0, 0
        rescued_internal = 0
        rescued_internal_segments = 0
        closed_direct = 0
        rescued_count = 0

        for chr_name, cseq in raw_scaffolds.items():
            w_nodes = [x for x in cseq if x["type"] == "W" and not x.get("deleted")]
            has_gap = any(x["type"] == "GAP" for x in cseq)
            is_unplaced_singleton = (
                len(cseq) == 1
                and len(w_nodes) == 1
                and w_nodes[0]["id"] == chr_name
            )
            if is_unplaced_singleton:
                if _gap_only and (chr_name not in unplaced or w_nodes[0]["tig_s"] != 1
                                  or w_nodes[0]["tig_e"] != self.segments[chr_name]):
                    # Preserve partial or already-placed source instances;
                    # neither is an available full-length rescue copy.
                    scaffolds[chr_name] = cseq
                    unplaced.discard(chr_name)
                    continue
                # Keep singleton objects available for rescue. They are added
                # back unchanged only if no main scaffold consumes them.
                unplaced_scaffolds[chr_name] = cseq
                continue
            if len(w_nodes) >= 1 or has_gap:
                scaffolds[chr_name] = cseq
                for x in w_nodes:
                    unplaced.discard(x["id"])
            else:
                continue

        logger.info(
            f"Loaded {len(scaffolds)} main scaffolds and identified {len(unplaced)} available unplaced contigs."
        )

        def remaining_incoming_overlap(node, required_overlap):
            """Return overlap not already represented by an AGP component trim."""
            segment_length = self.segments.get(node["id"], node["tig_e"])
            if node["strand"] == "+":
                already_trimmed = max(0, node["tig_s"] - 1)
            else:
                already_trimmed = max(0, segment_length - node["tig_e"])
            return max(0, required_overlap - already_trimmed)
    
        if rescue:
            allowed_unplaced = frozenset(unplaced)
            for chr_name, cseq in scaffolds.items():
                w_idx = [
                    i
                    for i, x in enumerate(cseq)
                    if x["type"] == "W" and not x.get("deleted")
                ]
                insertions = {}
                pending_incoming = {}
                for k in range(len(w_idx) - 1):
                    i1, i2 = w_idx[k], w_idx[k + 1]
                    # The compatibility pass must not revisit existing gapless
                    # joins (their overlap has already been trimmed).
                    if _gap_only and not any(
                        x["type"] == "GAP" and not x.get("deleted")
                        for x in cseq[i1 + 1:i2]
                    ):
                        continue
                    u, u_str = cseq[i1]["id"], cseq[i1]["strand"]
                    v, v_str = cseq[i2]["id"], cseq[i2]["strand"]

                    candidate_paths = []
                    search_truncated = False
                    for v_expected_str in ("+", "-"):
                        result = self.find_paths_between_handles(
                            (u, u_str),
                            (v, v_expected_str),
                            allowed_internal=allowed_unplaced,
                            max_hops=max_path_hops,
                            max_internal_bp=max_path_bp,
                            # Two paths are sufficient to establish ambiguity.
                            max_paths=2,
                        )
                        candidate_paths.extend(result.paths)
                        search_truncated = search_truncated or result.truncated

                    if search_truncated or len(candidate_paths) != 1:
                        reason = (
                            "bounded search was truncated"
                            if search_truncated
                            else f"found {len(candidate_paths)} candidate paths"
                        )
                        logger.debug(
                            f"[Ambiguous] Kept gap {chr_name}:{u}-{v}; {reason}."
                        )
                        continue

                    path = candidate_paths[0]
                    internal_handles = path.segments[1:-1]
                    v_expected_str = path.segments[-1][1]

                    if _gap_only:
                        left_node = cseq[i1]
                        exit_exposed = (left_node["tig_e"] == self.segments[u] if u_str == "+"
                                        else left_node["tig_s"] == 1)
                        previous_trim = pending_incoming.get(i1, 0)
                        retained_length = left_node["tig_e"] - left_node["tig_s"] + 1 - previous_trim
                        required = path.links[0].overlap_for(SegmentEnd(u, "R" if u_str == "+" else "L"))
                        if not exit_exposed or retained_length < required:
                            continue

                    if v_str != v_expected_str:
                        if _gap_only and v in (_protected_orientations or {}).get(chr_name, set()):
                            # Topology alone must not undo an independently
                            # supported inversion. Contact-supported block
                            # reordering below can still reconsider this join.
                            if _events is not None:
                                _events.append(dict(operation="legacy", reason="orientation_conflict_deferred",
                                    scaffold=chr_name, path=path.segments,
                                    previous_target_orientation=v_str))
                            continue
                        if _gap_only and i2 + 1 < len(cseq) and cseq[i2 + 1]["type"] == "W":
                            # Flipping just the first component breaks an
                            # existing gapless block. Leave this to block-level
                            # refinement instead.
                            continue
                        logger.debug(
                            f"[Correction] Adjusted orientation {chr_name}:{v} "
                            f"to {v_expected_str}"
                        )
                        cseq[i2]["strand"] = v_expected_str
                        corrections += 1

                    transition_overlaps = []
                    for target_handle, link in zip(path.segments[1:], path.links):
                        target_id, target_strand = target_handle
                        incoming_end = SegmentEnd(
                            target_id,
                            "L" if target_strand == "+" else "R",
                        )
                        overlap = link.overlap_for(incoming_end)
                        if target_id == v:
                            overlap = remaining_incoming_overlap(cseq[i2], overlap)
                        transition_overlaps.append(overlap)

                    cseq[i1]["ov_after"] = transition_overlaps[0]
                    pending_incoming[i2] = transition_overlaps[-1]
                    overlap_trims += sum(
                        overlap > 0 for overlap in transition_overlaps
                    )

                    if internal_handles:
                        insertions[i1] = [
                            {
                                "type": "W",
                                "id": segment,
                                "tig_s": 1,
                                "tig_e": self.segments[segment],
                                "strand": orientation,
                                "ov_after": transition_overlaps[index + 1],
                                "deleted": False,
                            }
                            for index, (segment, orientation) in enumerate(
                                internal_handles
                            )
                        ]
                        for segment, _ in internal_handles:
                            unplaced.discard(segment)
                        # Only a successful internal rescue changes availability.
                        # Refresh before the next gap so sources cannot be reused.
                        allowed_unplaced = frozenset(unplaced)
                        rescued_internal += 1
                        rescued_internal_segments += len(internal_handles)
                        logger.debug(
                            f"[Rescue] Filled internal GAP in {chr_name} between "
                            f"{u} and {v} with {path.segments[1:-1]}"
                        )
                    else:
                        closed_direct += 1

                    for g_i in range(i1 + 1, i2):
                        cseq[g_i]["deleted"] = True
                    if _events is not None:
                        _events.append(dict(operation="legacy", reason="accepted", scaffold=chr_name,
                                            path=path.segments, previous_target_orientation=v_str,
                                            overlap_trim_bp=sum(transition_overlaps)))

                if insertions:
                    new_cseq = []
                    for i, item in enumerate(cseq):
                        new_cseq.append(item)
                        if i in insertions:
                            new_cseq.extend(insertions[i])
                    scaffolds[chr_name] = new_cseq
            logger.info(
                "Finished internal bridge rescue round! "
                f"Closed {closed_direct} direct gaps and bridged "
                f"{rescued_internal} internal gaps with "
                f"{rescued_internal_segments} unplaced GFA segments."
            )

            for chr_name, cseq in scaffolds.items():
                cseq = [x for x in cseq if not x["deleted"]]

                while False:
                    last_w = next((x for x in reversed(cseq) if x["type"] == "W"), None)
                    if not last_w:
                        break

                    links = [
                        l
                        for l in out_edges.get((last_w["id"], last_w["strand"]), set())
                        if l[0] in unplaced
                    ]
                    if links:
                        links.sort(key=lambda x: x[2], reverse=True)
                        if len(links) == 1 or links[0][2] >= 2 * links[1][2]:
                            v, v_str, ov = links[0]
                            unplaced.remove(v)
                            last_w["ov_after"] = ov
                            if ov > 0:
                                overlap_trims += 1
                            cseq.append(
                                {
                                    "type": "W",
                                    "id": v,
                                    "tig_s": 1,
                                    "tig_e": self.segments[v],
                                    "strand": v_str,
                                    "ov_after": 0,
                                    "deleted": False,
                                }
                            )
                            logger.info(
                                f"[Rescue] Appended {v}({v_str}) to Tail of {chr_name}"
                            )
                            rescued_count += 1
                        else:
                            break
                    else:
                        break

                while False:
                    first_w = next((x for x in cseq if x["type"] == "W"), None)
                    if not first_w:
                        break

                    rev_s = "-" if first_w["strand"] == "+" else "+"
                    links = [
                        l
                        for l in out_edges.get((first_w["id"], rev_s), set())
                        if l[0] in unplaced
                    ]
                    if links:
                        links.sort(key=lambda x: x[2], reverse=True)
                        if len(links) == 1 or links[0][2] >= 2 * links[1][2]:
                            u, u_rev_s, ov = links[0]
                            unplaced.remove(u)
                            u_str = "-" if u_rev_s == "+" else "+"

                            new_node = {
                                "type": "W",
                                "id": u,
                                "tig_s": 1,
                                "tig_e": self.segments[u],
                                "strand": u_str,
                                "ov_after": ov,
                                "deleted": False,
                            }
                            if ov > 0:
                                overlap_trims += 1
                            cseq.insert(0, new_node)
                            logger.info(
                                f"[Rescue] Prepended {u}({u_str}) to Head of {chr_name}"
                            )
                            rescued_count += 1
                        else:
                            break
                    else:
                        break
                scaffolds[chr_name] = cseq

        if remove_redundant:
            old_unplaced_len = len(unplaced)
            unplaced = unplaced - redundant_set
            logger.info(
                f"Cleaned {old_unplaced_len - len(unplaced)} unplaced redundant contigs."
            )

            for chr_name, cseq in scaffolds.items():
                if (
                    len(cseq) == 1
                    and cseq[0]["type"] == "W"
                    and cseq[0]["id"] in redundant_set
                ):
                    cseq[0]["deleted"] = True

        for u_tig in sorted(unplaced):
            if u_tig in unplaced_scaffolds:
                scaffolds[u_tig] = unplaced_scaffolds[u_tig]
            else:
                scaffolds[u_tig] = [
                    {
                        "type": "W",
                        "id": u_tig,
                        "tig_s": 1,
                        "tig_e": self.segments[u_tig],
                        "strand": "+",
                        "ov_after": 0,
                        "deleted": False,
                    }
                ]

        logger.info(
            f"Done graph traversing. Outputting AGP: Rescued={rescued_count}, Corrected={corrections}, OverlapsTrimmed={overlap_trims}."
        )

        is_handle = hasattr(out_agp, "write")
        out = out_agp if is_handle else open(out_agp, "w")
        try:
            for chr_name, cseq in scaffolds.items():
                cleaned_cseq = []
                for x in cseq:
                    if x.get("deleted"):
                        continue
                    if x["type"] == "GAP":
                        if not cleaned_cseq or cleaned_cseq[-1]["type"] == "GAP":
                            continue
                    cleaned_cseq.append(x)

                if cleaned_cseq and cleaned_cseq[-1]["type"] == "GAP":
                    cleaned_cseq.pop()

                if not cleaned_cseq:
                    continue
                obj_s = 1
                part = 1
                for i, item in enumerate(cleaned_cseq):
                    if item.get("deleted"):
                        continue
                    if item["type"] == "GAP":
                        gap_len = item["len"]
                        obj_e = obj_s + gap_len - 1
                        out.write(
                            f"{chr_name}\t{obj_s}\t{obj_e}\t{part}\tU\t{gap_len}\tscaffold\tyes\tmap\n"
                        )
                        obj_s = obj_e + 1
                        part += 1
                    elif item["type"] == "W":
                        tig_s, tig_e = item["tig_s"], item["tig_e"]

                        if i > 0:
                            prev = cleaned_cseq[i - 1]
                            if prev["type"] == "W" and prev.get("ov_after", 0) > 0:
                                O = prev["ov_after"]
                                if item["strand"] == "+":
                                    tig_s += O
                                else:
                                    tig_e -= O

                        if tig_s > tig_e:
                            raise ValueError(
                                "GFA overlap trimming exhausts AGP component "
                                f"{item['id']!r} in object {chr_name!r}: "
                                f"trimmed component range would be {tig_s}-{tig_e}. "
                                "Check that the GFA overlap and AGP component "
                                "coordinates describe the same assembly."
                            )

                        c_len = tig_e - tig_s + 1
                        obj_e = obj_s + c_len - 1

                        out.write(
                            f"{chr_name}\t{obj_s}\t{obj_e}\t{part}\tW\t{item['id']}\t{tig_s}\t{tig_e}\t{item['strand']}\n"
                        )
                        obj_s = obj_e + 1
                        part += 1
        finally:
            if not is_handle:
                out.close()

        out_name = getattr(out_agp, "name", str(out_agp)) if is_handle else str(out_agp)
        logger.info(f"Rescued AGP exported to `{out_name}`")

        if out_name != "<stdout>":
            if is_handle:
                out_agp.flush()
            from .cli import statagp
            try:
                statagp.main(args=[out_name, "-o", f"{out_name}.stat"], prog_name="statagp")
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0
                
                if exit_code != 0:
                    raise e

        return out_agp

    
    def order_and_orient_group(self, contig_group):
        group = set(contig_group)
        edges = defaultdict(list)
        in_degree = {n: 0 for n in group}

        for e in self.links:
            u, u_str = e["from"], e["from_orient"]
            v, v_str = e["to"], e["to_orient"]
            ov = e["ov_len"]

            if u in group and v in group:
                edges[(u, u_str)].append((v, v_str, ov))
                in_degree[v] += 1
                
                rev_u = "-" if u_str == "+" else "+"
                rev_v = "-" if v_str == "+" else "+"
                edges[(v, rev_v)].append((u, rev_u, ov))

        for k in edges:
            edges[k].sort(key=lambda x: x[2], reverse=True)

        all_paths = []
        visited = set()


        starts = [n for n in group if in_degree[n] == 0]
        if not starts:
            starts = sorted(list(group), key=lambda x: self.segments.get(x, 0), reverse=True)
        else:
            starts = sorted(starts, key=lambda x: self.segments.get(x, 0), reverse=True)

        for start_node in starts:
            if start_node in visited:
                continue

            curr = start_node
            curr_str = "+"
            if len(edges.get((curr, "-"), [])) > len(edges.get((curr, "+"), [])):
                curr_str = "-"

            current_path = []
            while curr and curr not in visited:
                current_path.append((curr, curr_str))
                visited.add(curr)
            
                next_node, next_str = None, None
                for nxt, nxt_str, ov in edges.get((curr, curr_str), []):
                    if nxt not in visited:
                        next_node = nxt
                        next_str = nxt_str
                        break
                
                curr, curr_str = next_node, next_str
            
            if current_path:
                all_paths.append(current_path)

        for node in group:
            if node not in visited:
                all_paths.append([(node, "+")])
                visited.add(node)

        return all_paths

    def extract_read_depths(self) -> Dict[str, float]:
        """Extract segment read depths from ``rd:i:``, ``rd:f:``, or ``dp:f:`` tags."""
        depths: Dict[str, float] = {}
        for name in self.segments:
            tags = self.segment_tags.get(name, ())
            for tag in tags:
                if tag.startswith("rd:i:") or tag.startswith("rd:f:") or tag.startswith("dp:f:"):
                    depths[name] = float(tag.split(":")[-1])
        return depths

    def calibrate_copy_numbers(
        self,
        haploid_depth: Optional[float] = None,
        ploidy: Optional[int] = None,
    ) -> GfaCnCalibrationResult:
        """Run pure-GFA copy-number calibration on this graph."""
        return calibrate_gfa_copy_numbers(
            segments=self.segments,
            read_depths=self.extract_read_depths(),
            links=list(self.iter_physical_links()),
            haploid_depth=haploid_depth,
            ploidy=ploidy,
        )


class _GfaReassembly:
    """Opt-in, contact-supported AGP refinement using the canonical GFA graph.

    Existing gapless blocks are indivisible. A source may be moved from a
    singleton or restored once if absent; placed sources are never copied.
    All hypotheses are generated before allocating sources, so AGP file order
    cannot decide which haplotype receives a shared intermediate.
    """

    def __init__(self, graph, contacts, restore_missing, sizes, local_reorder,
                 extend_ends, min_count, ratio, hops, bp, states,
                 remove_redundant, redundant_perc, audit, legacy_first=True,
                 inversion_protection=None):
        if contacts is None:
            raise ValueError("Evidence-guided reassembly requires --split-contacts")
        if restore_missing and sizes is None:
            raise ValueError("--restore-missing requires --contig-sizes from the output FASTA")
        if not math.isfinite(min_count) or min_count <= 0:
            raise ValueError("min-contact-count must be finite and greater than zero")
        if not math.isfinite(ratio) or ratio <= 1:
            raise ValueError("min-score-ratio must be finite and greater than one")
        if hops < 1 or bp < 0 or states < 1:
            raise ValueError("Path hops/states must be positive and path bp non-negative")
        if not math.isfinite(redundant_perc) or not 0 <= redundant_perc <= 100:
            raise ValueError("percent must be between 0 and 100")
        self.g = graph
        self.contacts_file, self.sizes_file = contacts, sizes
        self.restore_missing, self.local_reorder = restore_missing, local_reorder
        self.extend_ends, self.min_count, self.ratio = extend_ends, min_count, ratio
        self.hops, self.bp, self.states = hops, bp, states
        self.remove_redundant, self.redundant_perc = remove_redundant, redundant_perc
        self.audit_file = audit
        self.legacy_first = legacy_first
        self.inversion_protection = inversion_protection
        self.links = {link.key: link for link in graph.iter_physical_links()}
        self.counts = defaultdict(float)
        self.sizes = None
        self.events = []
        self.trimmed_bp = 0
        self.restored = set()
        self.consumed = set()

    @staticmethod
    def handle(row):
        return row[5], row[8]

    @staticmethod
    def flip(handle):
        return handle[0], "-" if handle[1] == "+" else "+"

    @staticmethod
    def key(a, b):
        return tuple(sorted((SegmentEnd(a[0], "R" if a[1] == "+" else "L"),
                             SegmentEnd(b[0], "L" if b[1] == "+" else "R"))))

    @staticmethod
    def span(row):
        return int(row[7]) - int(row[6]) + 1

    @staticmethod
    def summary(objects):
        components = [r for rows in objects.values() for r in rows if r[4] == "W"]
        return {
            "gaps": sum(r[4] in ("U", "N") for rows in objects.values() for r in rows),
            "components": len(components),
            "component_bp": sum(_GfaReassembly.span(r) for r in components),
            "anchored_bp": sum(_GfaReassembly.span(r) for r in components if r[0] != r[5]),
        }

    def event(self, operation, reason, **details):
        self.events.append(dict(operation=operation, reason=reason, **details))

    def read_agp(self, path):
        objects = defaultdict(list)
        positions = {}
        with (nullcontext(path) if hasattr(path, "read") else open(path)) as stream:
            for number, line in enumerate(stream, 1):
                if not line.strip() or line.startswith("#"):
                    continue
                r = line.split()
                try:
                    if len(r) != 9:
                        raise ValueError("expected nine columns")
                    pos, part = positions.get(r[0], (0, 0))
                    if int(r[1]) != pos + 1 or int(r[3]) != part + 1:
                        raise ValueError("object coordinates or part numbers are not consecutive")
                    if r[4] in ("W", "D", "F"):
                        r[4] = "W"
                        if r[5] not in self.g.segments:
                            raise ValueError(f"source {r[5]!r} is absent from GFA; check ID/chimeric mappings")
                        if r[8] not in ("+", "-"):
                            raise ValueError("evidence-guided mode requires known component orientations")
                        if not 1 <= int(r[6]) <= int(r[7]) <= self.g.segments[r[5]]:
                            raise ValueError("component interval exceeds its GFA segment")
                        if self.sizes is not None and self.sizes.get(r[5]) != self.g.segments[r[5]]:
                            raise ValueError(f"FASTA size index disagrees with GFA for {r[5]!r}")
                        length = self.span(r)
                    elif r[4] in ("U", "N"):
                        length = int(r[5])
                    else:
                        raise ValueError(f"unsupported component type {r[4]!r}")
                    if length <= 0 or int(r[2]) - int(r[1]) + 1 != length:
                        raise ValueError("record length does not match its coordinates")
                    positions[r[0]] = int(r[2]), int(r[3])
                except ValueError as error:
                    raise ValueError(f"Invalid AGP line {number}: {error}") from error
                objects[r[0]].append(r)
        if not objects:
            raise ValueError("AGP contains no records")
        return dict(objects)

    def safe_overlap(self, link):
        return not link.overlap_disagreement and all(
            re.fullmatch(r"\d+[M=]", self.g.links[i]["overlap"])
            for i in link.record_indices
        )

    def spell(self, a, b, handles, links):
        """Spell a path without extending clipped endpoints or double trimming."""
        if any(not self.safe_overlap(link) for link in links):
            return None, "unknown_complex_or_conflicting_overlap"
        if (a[8] == "+" and int(a[7]) != self.g.segments[a[5]]) or (a[8] == "-" and int(a[6]) != 1):
            return None, "left_endpoint_clipped"
        if (b[8] == "+" and int(b[6]) != 1) or (b[8] == "-" and int(b[7]) != self.g.segments[b[5]]):
            return None, "right_endpoint_clipped"
        exit_end = SegmentEnd(a[5], "R" if a[8] == "+" else "L")
        if links[0].overlap_for(exit_end) > self.span(a):
            return None, "left_overlap_exceeds_component"
        result, trims = [], []
        for index, (source, strand) in enumerate(handles[1:]):
            row = list(b) if index == len(handles) - 2 else [
                a[0], "0", "0", "0", "W", source, "1", str(self.g.segments[source]), strand,
            ]
            overlap = links[index].overlap_for(SegmentEnd(source, "L" if strand == "+" else "R"))
            col = 6 if strand == "+" else 7
            row[col] = str(int(row[col]) + (overlap if col == 6 else -overlap))
            if int(row[6]) > int(row[7]):
                return None, "overlap_exhausts_component"
            result.append(row)
            trims.append(overlap)
        return (result, sum(trims)), None

    def join(self, a, b):
        key = self.key(self.handle(a), self.handle(b))
        link = self.links.get(key)
        if link is None or a[5] == b[5]:
            return None
        spelled, _ = self.spell(a, b, (self.handle(a), self.handle(b)), (link,))
        return spelled

    def score(self, key):
        a, b = key
        return self.counts[key] / max(1, self.g.segments[a.segment] / 2) / max(1, self.g.segments[b.segment] / 2)

    @staticmethod
    def reverse_block(block, reverse):
        if not reverse:
            return block
        result = []
        for row in reversed(block):
            row = list(row)
            row[8] = "-" if row[8] == "+" else "+"
            result.append(row)
        return result

    def reorder_options(self, objects):
        self.blocks, self.gaps = {}, {}
        options = []
        for obj, rows in objects.items():
            if obj in self.singleton_objects:
                continue
            blocks, gaps = [[]], []
            for row in rows:
                if row[4] == "W":
                    blocks[-1].append(row)
                else:
                    gaps.append(row)
                    blocks.append([])
            self.blocks[obj], self.gaps[obj] = blocks, gaps
            if not self.local_reorder:
                continue
            # Candidate scoring only uses the first/last row of each block.
            # Do not copy whole (potentially long) blocks for every permutation.
            endpoints = [(block[0], block[-1]) for block in blocks]
            reversed_endpoints = []
            for first, last in endpoints:
                first, last = list(last), list(first)
                first[8] = "-" if first[8] == "+" else "+"
                last[8] = "-" if last[8] == "+" else "+"
                reversed_endpoints.append((first, last))
            edge_cache = {}

            def edge(a, b):
                signature = (tuple(a[5:9]), tuple(b[5:9]))
                if signature not in edge_cache:
                    edge_cache[signature] = (self.key(self.handle(a), self.handle(b)), bool(self.join(a, b)))
                return edge_cache[signature]

            for width in (2, 3):
                for start in range(len(blocks) - width + 1):
                    stop = start + width
                    old = endpoints[max(0, start - 1):min(len(blocks), stop + 1)]
                    oldedges = [edge(a[-1], b[0]) for a, b in zip(old, old[1:])]
                    oldkeys = [key for key, _ in oldedges]
                    oldjoins = [key for key, joined in oldedges if joined]
                    oldset = set(oldkeys)
                    for perm in itertools.permutations(range(start, stop)):
                        for revs in itertools.product((False, True), repeat=width):
                            if tuple(range(start, stop)) == perm and not any(revs):
                                continue
                            variant = [reversed_endpoints[k] if rev else endpoints[k] for k, rev in zip(perm, revs)]
                            around = ([endpoints[start - 1]] if start else []) + variant + ([endpoints[stop]] if stop < len(blocks) else [])
                            edges = [edge(a[-1], b[0]) for a, b in zip(around, around[1:])]
                            joins = [key for key, joined in edges if joined]
                            if len(joins) <= len(oldjoins):
                                continue
                            keys = [key for key, _ in edges]
                            changed = set(keys) - oldset
                            if changed:
                                options.append(dict(obj=obj, start=start, stop=stop, perm=perm, revs=revs,
                                                    old=oldkeys, new=keys, changed=changed, joins=joins, oldjoins=oldjoins))
        return options

    def load_contacts(self, wanted):
        if not self._load_contacts_native(wanted):
            self._load_contacts_python(wanted)

    def _load_contacts_native(self, wanted):
        path = Path(self.contacts_file)
        executable = rust_binary_candidate()
        if not executable or self.counts or not path.is_file():
            return False
        if path.suffix.lower() in {".xz", ".bz2", ".zst", ".zstd"}:
            return False
        with path.open("rb") as handle:
            magic = handle.read(6)
        if (magic.startswith((b"BZh", b"\xfd7zXZ\0", b"\x28\xb5\x2f\xfd"))
                or (path.suffix.lower() == ".gz" and not magic.startswith(b"\x1f\x8b"))):
            return False

        keys = []
        query = bytearray()
        for a, b in wanted:
            if a.segment == b.segment:
                continue
            if any(c in name for name in (a.segment, b.segment) for c in ("\n", "\r", "\t")):
                return False
            keys.append((a, b))
            query.extend(f"{a.segment}_{int(a.side == 'R')}\t{b.segment}_{int(b.side == 'R')}\n".encode())

        # Commit only a complete result. Replaying the text parser preserves its
        # line-number diagnostics and supports older cphasing-rs executables.
        try:
            result = subprocess.run([executable, "gfa", "query-contacts", str(path)],
                                    input=query, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        except OSError as error:
            logger.debug("Could not start native contact query: %s", error)
            return False
        if result.returncode or len(result.stdout) != 8 * len(keys):
            logger.debug("Using Python contact parser after native query (exit %s): %s",
                         result.returncode, result.stderr.decode(errors="replace").strip())
            return False
        for key, (value,) in zip(keys, struct.iter_unpack("<d", result.stdout)):
            if not math.isnan(value):
                self.counts[key] = value
        return True

    def _load_contacts_python(self, wanted):
        # Parse/filter bounded batches in Polars, then add only selected rows
        # in file order. This preserves Python float summation and does not
        # materialize the entire decompressed genome-scale contact matrix.
        ends = {f"{source}_{index}": SegmentEnd(source, side)
                for source in self.g.segments for index, side in ((0, "L"), (1, "R"))}
        keys, pairs = [], []
        for key in wanted:
            a, b = key
            if a.segment == b.segment:
                continue
            left = f"{a.segment}_{0 if a.side == 'L' else 1}"
            right = f"{b.segment}_{0 if b.side == 'L' else 1}"
            index = len(keys)
            keys.append(key)
            pairs.extend(((left, right, index), (right, left, index)))
        wanted_frame = pl.DataFrame(pairs, schema={"a": pl.String, "b": pl.String, "key": pl.Int64}, orient="row")
        offset = 0
        # Use the existing xopen dependency's accelerated gzip backend, with
        # its standard-library fallback and without extra worker processes.
        with open_compressed(self.contacts_file, threads=0) as stream:
            while True:
                chunk = stream.read(8 * 1024 * 1024)
                if not chunk:
                    break
                if not chunk.endswith("\n"):
                    chunk += stream.readline()
                try:
                    frame = pl.read_csv(
                        chunk.encode("utf-8"), separator="\t", has_header=False,
                        schema={"a": pl.String, "b": pl.String, "count": pl.String},
                        quote_char=None, comment_prefix="#", raise_if_empty=False,
                        n_threads=min(4, pl.thread_pool_size()),
                    ).with_columns(pl.col("count").cast(pl.Float64, strict=False))
                    valid = (pl.col("a").str.contains(r"^[^\s\x1c-\x1f]+_[01]$")
                             & pl.col("b").str.contains(r"^[^\s\x1c-\x1f]+_[01]$")
                             & pl.col("count").is_finite() & (pl.col("count") >= 0))
                    # CSV readers strip a leading BOM, whereas the original
                    # whitespace parser treats it as part of the first label.
                    fallback = chunk.startswith("\ufeff") or frame.select((~valid.fill_null(False)).any()).item()
                except pl.exceptions.PolarsError:
                    fallback = True
                if fallback:
                    # Keep whitespace-separated input and Python numeric
                    # syntax compatible, and retain precise original line
                    # errors even for malformed, unwanted pairs. A batch is
                    # validated before any counts from it are committed.
                    self._load_contact_lines(io.StringIO(chunk), wanted, ends, offset)
                elif frame.height:
                    selected = (frame.with_row_index("row").join(wanted_frame, on=["a", "b"], how="inner")
                                .sort("row").select("key", "count"))
                    for index, count in selected.iter_rows():
                        self.counts[keys[index]] += count
                offset += chunk.count("\n")

    def _load_contact_lines(self, stream, wanted, ends, offset=0):
        for number, line in enumerate(stream, offset + 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            try:
                if len(fields) != 3:
                    raise ValueError("expected two end labels and a count")
                a, b = (ends[x] if x in ends else self.g._half_label_to_end(x) for x in fields[:2])
                count = float(fields[2])
                if not math.isfinite(count) or count < 0:
                    raise ValueError("count must be finite and non-negative")
            except ValueError as error:
                raise ValueError(f"Invalid split-contact line {number}: {error}") from error
            key = tuple(sorted((a, b)))
            if a.segment != b.segment and key in wanted:
                self.counts[key] += count

    def reorder(self, objects, options):
        windows = defaultdict(list)
        for option in options:
            option["old_score"] = sum(map(self.score, option["old"]))
            option["score"] = sum(map(self.score, option["new"]))
            option["gain"] = sum(self.counts[k] >= self.min_count for k in option["joins"]) - sum(self.counts[k] >= self.min_count for k in option["oldjoins"])
            windows[option["obj"], option["start"], option["stop"]].append(option)
        winners = []
        for candidates in windows.values():
            candidates.sort(key=lambda o: (-o["score"], o["perm"], o["revs"]))
            best = candidates[0]
            reason = None
            if any(self.counts[k] < self.min_count for k in best["changed"]):
                reason = "insufficient_contacts"
            elif best["gain"] <= 0 or best["score"] <= self.ratio * best["old_score"]:
                reason = "insufficient_improvement"
            elif len(candidates) > 1 and best["score"] <= self.ratio * candidates[1]["score"]:
                reason = "competing_local_order"
            if reason:
                self.event("reorder", reason, scaffold=best["obj"], start_block=best["start"])
            else:
                winners.append(best)
        used = defaultdict(set)
        for option in sorted(winners, key=lambda o: (-o["gain"], -o["score"], o["obj"], o["start"])):
            obj, start, stop = option["obj"], option["start"], option["stop"]
            touched = set(range(max(0, start - 1), min(len(self.blocks[obj]), stop + 1)))
            if used[obj] & touched:
                self.event("reorder", "overlapping_window", scaffold=obj, start_block=start)
                continue
            used[obj].update(touched)
            self.blocks[obj][start:stop] = [self.reverse_block(self.blocks[obj][k], rev) for k, rev in zip(option["perm"], option["revs"])]
            self.event("reorder", "accepted", scaffold=obj, start_block=start, stop_block=stop,
                       permutation=option["perm"], reversed=option["revs"],
                       old_score=option["old_score"], new_score=option["score"], potential_gap_gain=option["gain"])
        for obj, blocks in self.blocks.items():
            assembled = []
            for i, block in enumerate(blocks):
                if i:
                    assembled.append(list(self.gaps[obj][i - 1]))
                assembled.extend(list(r) for r in block)
            objects[obj] = assembled

    def bridge(self, objects):
        candidates = []
        # Availability stays fixed during candidate discovery. Allocation and
        # conflicts are resolved afterwards, so all searches share one snapshot.
        allowed_internal = frozenset(self.available)
        for obj, rows in objects.items():
            if obj in self.singleton_objects:
                continue
            for i, row in enumerate(rows):
                if row[4] == "W":
                    continue
                a, b = rows[i - 1], rows[i + 1]
                result = self.g.find_bridge_paths(
                    self.handle(a), self.handle(b), allowed_internal,
                    self.hops, self.bp, self.states,
                )
                paths, truncated = result.paths, result.truncated
                reason = None
                if len(paths) > 1:
                    reason = "multiple_paths"
                elif truncated:
                    reason = "search_state_limit"
                elif not paths:
                    reason = "no_path_within_budget"
                elif paths[0].segments[-1] != self.handle(b):
                    reason = "different_target_orientation"
                if reason:
                    self.event("bridge", reason, scaffold=obj, part=int(row[3]), left=self.handle(a), right=self.handle(b))
                    continue
                path = paths[0]
                sources = {h[0] for h in path.segments[1:-1]}
                support = min(self.counts[link.key] for link in path.links)
                if support < self.min_count:
                    reason = "insufficient_contacts"
                elif any(s in self.singleton_rows and (int(self.singleton_rows[s][6]) != 1 or int(self.singleton_rows[s][7]) != self.g.segments[s]) for s in sources):
                    reason = "partial_singleton"
                elif any(s not in self.original_sources and (self.sizes is None or self.sizes.get(s) != self.g.segments[s]) for s in sources):
                    reason = "missing_or_mismatched_fasta_size"
                spelled, geometry_reason = self.spell(a, b, path.segments, path.links)
                reason = reason or geometry_reason
                if reason:
                    self.event("bridge", reason, scaffold=obj, part=int(row[3]), min_contacts=support)
                    continue
                candidates.append(dict(obj=obj, i=i, sources=sources, support=support, path=path, spelled=spelled))
        demand = defaultdict(list)
        for c in candidates:
            for source in c["sources"]:
                demand[source].append(c)
        accepted = defaultdict(dict)
        anchor_rows, outgoing_required, claimed_ends = {}, {}, set()
        for c in sorted(candidates, key=lambda c: (-c["support"], c["obj"], c["i"])):
            competitors = [other for s in c["sources"] for other in demand[s] if other is not c]
            left, right = (c["obj"], c["i"] - 1), (c["obj"], c["i"] + 1)
            a = anchor_rows.get(left, objects[left[0]][left[1]])
            b = anchor_rows.get(right, objects[right[0]][right[1]])
            left_end = SegmentEnd(a[5], "R" if a[8] == "+" else "L")
            right_end = SegmentEnd(b[5], "L" if b[8] == "+" else "R")
            touched = {(left, left_end), (right, right_end)}
            spelled, geometry_reason = self.spell(a, b, c["path"].segments, c["path"].links)
            # A previous outgoing join may rely on sequence that this incoming
            # join proposes to trim. Check the combined retained interval in
            # either processing order, not just whether the node is shared.
            if spelled is not None and self.span(spelled[0][-1]) < outgoing_required.get(right, 0):
                geometry_reason = "outgoing_overlap_exceeds_retained_interval"
            if competitors and c["support"] <= self.ratio * max(o["support"] for o in competitors):
                reason = "shared_source_without_margin"
            elif c["sources"] & self.consumed:
                reason = "source_already_allocated"
            elif touched & claimed_ends:
                reason = "anchor_endpoint_conflict"
            elif geometry_reason:
                reason = "anchor_interval_conflict"
            else:
                reason = "accepted"
                c["spelled"] = spelled
                accepted[c["obj"]][c["i"]] = c
                claimed_ends.update(touched)
                anchor_rows[right] = spelled[0][-1]
                outgoing_required[left] = c["path"].links[0].overlap_for(left_end)
                self.consumed.update(c["sources"])
                self.restored.update(c["sources"] - self.original_sources)
                self.trimmed_bp += c["spelled"][1]
            self.event("bridge", reason, scaffold=c["obj"], row_index=c["i"],
                       path=c["path"].segments, min_contacts=c["support"],
                       overlap_trim_bp=c["spelled"][1], interval_conflict=geometry_reason)
        for obj, edits in accepted.items():
            assembled, right_rows = [], {}
            for i, row in enumerate(objects[obj]):
                if i in edits:
                    spelled = edits[i]["spelled"][0]
                    assembled.extend(spelled[:-1])
                    right_rows[i + 1] = spelled[-1]
                else:
                    assembled.append(list(right_rows.get(i, row)))
            objects[obj] = assembled
        for source in self.consumed:
            if source in self.singleton_objects:
                objects.pop(source, None)

    def extend(self, objects):
        candidates = []
        for obj, rows in objects.items():
            if obj in self.singleton_objects:
                continue
            for side, anchor in (("head", rows[0]), ("tail", rows[-1])):
                handle = self.flip(self.handle(anchor)) if side == "head" else self.handle(anchor)
                edges = self.g.oriented_successors(*handle)
                eligible = [e for e in edges if e[0] in self.singleton_rows and e[0] not in self.consumed]
                if not eligible:
                    continue
                if len(edges) != 1:
                    self.event("extend", "branching_exit", scaffold=obj, side=side)
                    continue
                source, strand, _, _, link = eligible[0]
                node = list(self.singleton_rows[source])
                if int(node[6]) != 1 or int(node[7]) != self.g.segments[source]:
                    self.event("extend", "partial_singleton", scaffold=obj, side=side)
                    continue
                node[0], node[8] = obj, self.flip((source, strand))[1] if side == "head" else strand
                a, b = (node, anchor) if side == "head" else (anchor, node)
                spelled = self.join(a, b)
                if spelled is None or self.counts[link.key] < self.min_count:
                    self.event("extend", "geometry_or_contacts", scaffold=obj, side=side)
                    continue
                candidates.append(dict(obj=obj, side=side, source=source, node=node, support=self.counts[link.key]))
        demand = Counter(c["source"] for c in candidates)
        for c in sorted(candidates, key=lambda c: (c["obj"], c["side"])):
            if demand[c["source"]] != 1:
                self.event("extend", "shared_source", scaffold=c["obj"], source=c["source"])
                continue
            rows = objects[c["obj"]]
            a, b = (c["node"], rows[0]) if c["side"] == "head" else (rows[-1], c["node"])
            spelled = self.join(a, b)
            if spelled is None:
                self.event("extend", "changed_endpoint", scaffold=c["obj"], side=c["side"])
                continue
            if c["side"] == "head":
                rows[0] = spelled[0][0]
                rows.insert(0, c["node"])
            else:
                rows.append(spelled[0][0])
            self.trimmed_bp += spelled[1]
            self.consumed.add(c["source"])
            objects.pop(c["source"], None)
            self.event("extend", "accepted", scaffold=c["obj"], side=c["side"],
                       source=c["source"], min_contacts=c["support"], overlap_trim_bp=spelled[1])

    def run(self, in_agp, out_agp):
        # Probing LazyFile.write opens/truncates Click outputs. Inspect only
        # their name until alias checks and input validation have succeeded.
        output_name = os.fspath(out_agp) if isinstance(out_agp, (str, os.PathLike)) else getattr(out_agp, "name", None)
        output_path = Path(output_name) if output_name and not str(output_name).startswith("<") else None
        report_path = Path(self.audit_file) if self.audit_file else (Path(str(output_path) + ".audit.json") if output_path else None)
        inputs = [Path(p).resolve() for p in (in_agp, self.g.file, self.contacts_file, self.sizes_file,
                                             self.inversion_protection) if p is not None]
        destinations = [p.resolve() for p in (output_path, report_path, Path(str(output_path) + ".stat") if output_path else None) if p is not None]
        aliases = any(a.exists() and b.exists() and os.path.samefile(a, b)
                      for a in destinations for b in inputs)
        aliases |= any(a.exists() and b.exists() and os.path.samefile(a, b)
                       for a, b in itertools.combinations(destinations, 2))
        if aliases or len(set(destinations)) != len(destinations) or set(destinations) & set(inputs):
            raise ValueError("AGP output, audit and stat paths must be distinct from each other and all inputs")
        protected, protection_audit = {}, None
        if self.inversion_protection is not None:
            from .algorithms.inversion.protection import load_protection
            protected, protection_audit = load_protection(self.inversion_protection, in_agp)
        if self.sizes_file is not None:
            self.sizes = {}
            with open(self.sizes_file) as stream:
                for number, line in enumerate(stream, 1):
                    if not line.strip() or line.startswith("#"):
                        continue
                    p = line.split()
                    if len(p) != 2 or not p[1].isdigit() or int(p[1]) <= 0 or p[0] in self.sizes:
                        raise ValueError(f"Invalid or duplicate contig-size record at line {number}")
                    self.sizes[p[0]] = int(p[1])
        objects = self.read_agp(in_agp)
        before = self.summary(objects)
        original_counts = Counter(r[5] for rows in objects.values() for r in rows if r[4] == "W")
        self.original_sources = set(original_counts)
        original_placed = {r[5] for rows in objects.values() for r in rows if r[4] == "W" and r[0] != r[5]}
        redundant = set()
        if self.remove_redundant:
            if self.redundant_perc == 100:
                redundant = self.g._fully_overlapped_segments()
            else:
                frame = self.g.calculate_overlap_percentage()
                if not frame.empty:
                    redundant = set(frame.loc[frame["Overlap_Percentage"] >= self.redundant_perc, "Chromosome"])
        removed = Counter()
        for obj, rows in list(objects.items()):
            cleaned = []
            for row in rows:
                if row[4] == "W" and row[5] in redundant:
                    removed[row[5]] += 1
                    continue
                if row[4] != "W" and (not cleaned or cleaned[-1][4] != "W"):
                    continue
                cleaned.append(row)
            if cleaned and cleaned[-1][4] != "W":
                cleaned.pop()
            if cleaned:
                objects[obj] = cleaned
            else:
                del objects[obj]
        retained = self.summary(objects)
        legacy_trimmed_bp = 0
        if self.legacy_first:
            # Reuse the old connection algorithm, then refine its result.
            # Keep this in memory: no temporary AGP/stat files or recursive
            # evidence-mode invocation, and validate before writing outputs.
            with io.StringIO() as baseline:
                baseline.name = "<stdout>"
                self.g.rescue_agp_with_gfa(
                    in_agp, baseline, remove_redundant=self.remove_redundant,
                    redundant_perc=self.redundant_perc,
                    max_path_hops=min(5, self.hops), max_path_bp=self.bp,
                    _gap_only=True, _events=self.events,
                    _protected_orientations=protected,
                )
                baseline.seek(0)
                objects = self.read_agp(baseline)
            counts = Counter(r[5] for rows in objects.values() for r in rows if r[4] == "W")
            baseline_summary = self.summary(objects)
            legacy_trimmed_bp = retained["component_bp"] - baseline_summary["component_bp"]
            if counts != original_counts - removed or legacy_trimmed_bp < 0 or baseline_summary["gaps"] > retained["gaps"]:
                raise ValueError("Legacy baseline component/overlap accounting failed; no AGP was written")
            self.trimmed_bp += legacy_trimmed_bp
            self.event("legacy", "completed", gaps_before=retained["gaps"],
                       gaps_after=baseline_summary["gaps"], overlap_trim_bp=legacy_trimmed_bp)
        baseline_summary = self.summary(objects)
        logger.debug("Reassembly baseline: gaps %s -> %s; starting incremental refinement",
                    retained["gaps"], baseline_summary["gaps"])
        self.singleton_rows = {obj: rows[0] for obj, rows in objects.items()
                               if len(rows) == 1 and rows[0][4] == "W" and rows[0][5] == obj
                               and obj not in original_placed and original_counts[obj] == 1}
        self.singleton_objects = set(self.singleton_rows)
        self.available = set(self.singleton_rows)
        if self.restore_missing:
            self.available.update(set(self.g.segments) - self.original_sources)
        started = perf_counter()
        options = self.reorder_options(objects)
        logger.info("Reassembly candidate enumeration: %.2fs (%d candidates)",
                    perf_counter() - started, len(options))
        started = perf_counter()
        wanted = set(self.links)
        for option in options:
            wanted.update(option["old"])
            wanted.update(option["new"])
        self.load_contacts(wanted)
        logger.info("Reassembly contact loading: %.2fs (%d requested end pairs)",
                    perf_counter() - started, len(wanted))
        started = perf_counter()
        if self.local_reorder:
            self.reorder(objects, options)
        logger.info("Reassembly local reorder: %.2fs", perf_counter() - started)
        started = perf_counter()
        self.bridge(objects)
        logger.info("Reassembly bridge search and allocation: %.2fs", perf_counter() - started)
        started = perf_counter()
        if self.extend_ends:
            self.extend(objects)
        logger.info("Reassembly end extension: %.2fs", perf_counter() - started)
        after = self.summary(objects)
        if after["gaps"] > baseline_summary["gaps"]:
            raise ValueError("Incremental reassembly increased baseline gaps; no AGP was written")
        expected = original_counts - removed
        expected.update(self.restored)
        actual = Counter(r[5] for rows in objects.values() for r in rows if r[4] == "W")
        added_bp = sum(self.g.segments[s] for s in self.restored)
        if expected != actual or after["component_bp"] != retained["component_bp"] + added_bp - self.trimmed_bp:
            raise ValueError("Reassembly component/overlap accounting failed; no AGP was written")
        report = dict(
            mode="evidence_guided", input_agp=str(in_agp), input_gfa=str(self.g.file),
            split_contacts=str(self.contacts_file), before=before, after_redundancy=retained,
            after_legacy=baseline_summary, after=after,
            legacy_overlap_trim_bp=legacy_trimmed_bp,
            incremental_overlap_trim_bp=self.trimmed_bp - legacy_trimmed_bp,
            removed_sources=dict(removed), restored_sources=sorted(self.restored), overlap_trim_bp=self.trimmed_bp,
            component_accounting_passed=True,
            parameters=dict(legacy_first=self.legacy_first, legacy_max_path_hops=min(5, self.hops),
                            restore_missing=self.restore_missing, local_reorder=self.local_reorder,
                            extend_ends=self.extend_ends, min_contact_count=self.min_count, min_score_ratio=self.ratio,
                            max_path_hops=self.hops, max_path_bp=self.bp, max_search_states=self.states),
            reason_counts=dict(Counter(e["operation"] + ":" + e["reason"] for e in self.events)), events=self.events,
            limitations=["Path uniqueness is bounded by hops, bp and search states",
                         "Source-level contacts do not establish haplotype-specific phase",
                         "No new biological copy number is inferred; missing sources are restored at most once"],
        )
        if protection_audit is not None:
            report["inversion_protection"] = protection_audit
        out = out_agp if hasattr(out_agp, "write") else open(out_agp, "w")
        try:
            for obj, rows in objects.items():
                pos = 0
                for part, row in enumerate(rows, 1):
                    row = list(row)
                    size = self.span(row) if row[4] == "W" else int(row[5])
                    row[1:4] = str(pos + 1), str(pos + size), str(part)
                    out.write("\t".join(row) + "\n")
                    pos += size
            out.flush()
        finally:
            if out is not out_agp:
                out.close()
        if report_path:
            with open(report_path, "w") as stream:
                json.dump(report, stream, indent=2)
                stream.write("\n")
        logger.info("Evidence-guided reassembly: gaps %s -> %s; restored %s sources; trimmed %s overlap bp",
                    before["gaps"], after["gaps"], len(self.restored), self.trimmed_bp)
        if output_path:
            from .cli import statagp
            statagp.main(args=[str(output_path), "-o", str(output_path) + ".stat"], prog_name="statagp", standalone_mode=False)
        return out_agp


def flip_orient(orient: str) -> str:
    """Flip a GFA orientation ('+' <-> '-')."""
    return "-" if orient == "+" else "+"


def compute_core_intervals(
    segments: Dict[str, int],
    links: Sequence[PhysicalLink],
) -> Tuple[Dict[str, Tuple[int, int]], Set[str]]:
    """Compute non-overlapped core intervals and fully overlapped redundant segments."""
    left_cov: Dict[str, int] = defaultdict(int)
    right_cov: Dict[str, int] = dict(segments)
    for link in links:
        for end, ov in ((link.end1, link.overlap1), (link.end2, link.overlap2)):
            if end.segment not in segments:
                continue
            length = segments[end.segment]
            ov = min(max(ov, 0), length)
            if end.side == "L":
                left_cov[end.segment] = max(left_cov[end.segment], ov)
            else:
                right_cov[end.segment] = min(right_cov[end.segment], length - ov)

    cores: Dict[str, Tuple[int, int]] = {}
    redundant: Set[str] = set()
    for seg, length in segments.items():
        cs = left_cov[seg]
        ce = right_cov[seg]
        if length <= 0 or cs >= ce:
            cores[seg] = (0, 0)
            if length > 0:
                redundant.add(seg)
        else:
            cores[seg] = (cs, ce)
    return cores, redundant


def estimate_haploid_depth(
    segments: Dict[str, int],
    read_depths: Dict[str, float],
    redundant: Set[str],
    min_len: int = 10_000,
) -> float:
    """Length-weighted histogram fallback estimator for haploid read depth."""
    weighted = []
    for seg, depth in read_depths.items():
        if seg in redundant or depth <= 0:
            continue
        length = segments.get(seg, 0)
        if length >= min_len:
            weighted.append((depth, length))
    if not weighted:
        weighted = [
            (d, segments.get(s, 1))
            for s, d in read_depths.items()
            if s not in redundant and d > 0
        ]
    if not weighted:
        return 1.0

    depths = np.array([d for d, _ in weighted], dtype=float)
    weights = np.array([w for _, w in weighted], dtype=float)
    hi = np.quantile(depths, 0.98)
    lo = max(1e-6, np.quantile(depths, 0.02))
    mask = (depths >= lo) & (depths <= hi)
    if not np.any(mask):
        return float(np.median(depths))
    depths = depths[mask]
    weights = weights[mask]

    nbins = min(200, max(20, int(np.sqrt(len(depths)) * 2)))
    hist, edges = np.histogram(depths, bins=nbins, weights=weights)
    centers = 0.5 * (edges[:-1] + edges[1:])
    if len(hist) >= 3:
        smooth = np.convolve(hist, [0.25, 0.5, 0.25], mode="same")
    else:
        smooth = hist.astype(float)
    peak_idx = int(np.argmax(smooth))
    peak = float(centers[peak_idx])
    half_mask = (centers >= 0.35 * peak) & (centers <= 0.65 * peak)
    if np.any(half_mask) and smooth[half_mask].max() >= 0.45 * smooth[peak_idx]:
        sub_idx = np.where(half_mask)[0][int(np.argmax(smooth[half_mask]))]
        peak = float(centers[sub_idx])
    return max(peak, 1e-6)


def contract_redundant_links(
    segments: Dict[str, int],
    links: Sequence[PhysicalLink],
    redundant: Set[str],
    max_red_hops: int = 6,
    max_bridge_gap_bp: int = 50_000,
) -> Tuple[
    Tuple[PhysicalLink, ...],
    Dict[
        Tuple[Tuple[str, str], Tuple[str, str]],
        Tuple[Tuple[Tuple[str, str], ...], Tuple[PhysicalLink, ...]],
    ],
]:
    """Contract paths traversing redundant segments into direct non-redundant links."""
    nr_links: Dict[Tuple[SegmentEnd, SegmentEnd], PhysicalLink] = {}
    raw_adj: Dict[Tuple[str, str], List[Tuple[str, str, int, int, PhysicalLink]]] = defaultdict(list)
    for lk in links:
        if lk.end1.segment not in segments or lk.end2.segment not in segments:
            continue
        if lk.end1.segment not in redundant and lk.end2.segment not in redundant:
            nr_links[(lk.end1, lk.end2)] = lk
        for s_end, t_end, s_ov, t_ov in (
            (lk.end1, lk.end2, lk.overlap1, lk.overlap2),
            (lk.end2, lk.end1, lk.overlap2, lk.overlap1),
        ):
            s_ori = "+" if s_end.side == "R" else "-"
            t_ori = "+" if t_end.side == "L" else "-"
            raw_adj[(s_end.segment, s_ori)].append((t_end.segment, t_ori, s_ov, t_ov, lk))

    if not redundant:
        return tuple(nr_links.values()), {}

    pos_links: Dict[Tuple[SegmentEnd, SegmentEnd], Tuple[int, int]] = {}
    bridge_cands: Dict[
        Tuple[SegmentEnd, SegmentEnd],
        Tuple[
            int,
            int,
            Tuple[str, str],
            Tuple[str, str],
            Tuple[Tuple[str, str], ...],
            Tuple[PhysicalLink, ...],
        ],
    ] = {}

    for u in sorted(segments):
        if u in redundant:
            continue
        for ou in ("+", "-"):
            uh = (u, ou)
            q: deque = deque()
            for nxt, nori, ov_u, ov_r, lk0 in raw_adj.get(uh, ()):
                if nxt in redundant:
                    disp = segments[nxt] - ov_r
                    q.append((nxt, nori, 1, disp, ((nxt, nori),), (lk0,), {u, nxt}))
            pops = 0
            while q and pops < 400:
                cur, cori, hops, disp, vnodes, vlinks, vis = q.popleft()
                pops += 1
                for nxt, nori, ov_c, ov_n, lk_step in raw_adj.get((cur, cori), ()):
                    if nxt in vis:
                        continue
                    if nxt not in redundant:
                        if nxt == u:
                            continue
                        net_ov = ov_c - disp
                        e1 = SegmentEnd(u, "R" if ou == "+" else "L")
                        e2 = SegmentEnd(nxt, "L" if nori == "+" else "R")
                        key = (e1, e2) if e1 <= e2 else (e2, e1)
                        if key in nr_links:
                            continue
                        if 0 < net_ov < min(segments[u], segments[nxt]):
                            prev = pos_links.get(key)
                            if prev is None or hops < prev[0] or (hops == prev[0] and net_ov > prev[1]):
                                pos_links[key] = (hops, net_ov)
                        elif -max_bridge_gap_bp <= net_ov <= 0 and hops <= 4:
                            prev_b = bridge_cands.get(key)
                            if prev_b is None or hops < prev_b[0] or (hops == prev_b[0] and net_ov > prev_b[1]):
                                bridge_cands[key] = (
                                    hops,
                                    net_ov,
                                    uh,
                                    (nxt, nori),
                                    vnodes,
                                    vlinks + (lk_step,),
                                )
                    elif hops < max_red_hops:
                        new_disp = disp + (segments[nxt] - ov_n)
                        if new_disp <= max_bridge_gap_bp:
                            q.append(
                                (
                                    nxt,
                                    nori,
                                    hops + 1,
                                    new_disp,
                                    vnodes + ((nxt, nori),),
                                    vlinks + (lk_step,),
                                    vis | {nxt},
                                )
                            )

    merged_links: Dict[Tuple[SegmentEnd, SegmentEnd], PhysicalLink] = dict(nr_links)
    for (e1, e2), (_, net_ov) in pos_links.items():
        merged_links[(e1, e2)] = PhysicalLink(
            end1=e1,
            end2=e2,
            overlap1=net_ov,
            overlap2=net_ov,
            overlap1_range=(net_ov, net_ov),
            overlap2_range=(net_ov, net_ov),
            record_indices=(),
        )

    deg_a: Counter = Counter()
    for e1, e2 in merged_links:
        deg_a[e1] += 1
        deg_a[e2] += 1

    bridge_paths_dir: Dict[
        Tuple[Tuple[str, str], Tuple[str, str]],
        Tuple[Tuple[Tuple[str, str], ...], Tuple[PhysicalLink, ...]],
    ] = {}
    for key, (_, _, uh, vh, vnodes, vlinks) in bridge_cands.items():
        if key in merged_links:
            continue
        if deg_a[key[0]] == 0 and deg_a[key[1]] == 0:
            bridge_paths_dir[(uh, vh)] = (vnodes, vlinks)
            rc_uh = (vh[0], flip_orient(vh[1]))
            rc_vh = (uh[0], flip_orient(uh[1]))
            rc_vnodes = tuple((s, flip_orient(o)) for s, o in reversed(vnodes))
            rc_vlinks = tuple(reversed(vlinks))
            bridge_paths_dir[(rc_uh, rc_vh)] = (rc_vnodes, rc_vlinks)

    contracted = tuple(merged_links[k] for k in sorted(merged_links))
    return contracted, bridge_paths_dir


def build_oriented_adj(
    links: Sequence[PhysicalLink],
    redundant: Set[str],
    bridge_paths_dir: Optional[
        Dict[
            Tuple[Tuple[str, str], Tuple[str, str]],
            Tuple[Tuple[Tuple[str, str], ...], Tuple[PhysicalLink, ...]],
        ]
    ] = None,
) -> Dict[Tuple[str, str], Tuple[OrientedStep, ...]]:
    """Build directed adjacency keyed by (segment, orientation)."""
    raw: Dict[Tuple[str, str], List[OrientedStep]] = defaultdict(list)
    for link in links:
        if link.end1.segment in redundant or link.end2.segment in redundant:
            continue
        for s_end, t_end, s_ov, t_ov in (
            (link.end1, link.end2, link.overlap1, link.overlap2),
            (link.end2, link.end1, link.overlap2, link.overlap1),
        ):
            s_ori = "+" if s_end.side == "R" else "-"
            t_ori = "+" if t_end.side == "L" else "-"
            raw[(s_end.segment, s_ori)].append(
                OrientedStep(t_end.segment, t_ori, s_ov, t_ov, link)
            )
    if bridge_paths_dir:
        for (uh, vh), (vnodes, vlinks) in bridge_paths_dir.items():
            e1 = SegmentEnd(uh[0], "R" if uh[1] == "+" else "L")
            e2 = SegmentEnd(vh[0], "L" if vh[1] == "+" else "R")
            stub = PhysicalLink(
                end1=e1,
                end2=e2,
                overlap1=0,
                overlap2=0,
                overlap1_range=(0, 0),
                overlap2_range=(0, 0),
                record_indices=(),
            )
            raw[uh].append(
                OrientedStep(vh[0], vh[1], 0, 0, stub, via_nodes=vnodes, via_links=vlinks)
            )
    return {
        k: tuple(sorted(v, key=lambda x: (x.target, x.target_orient)))
        for k, v in raw.items()
    }


def calibrate_bubble_depths(
    segments: Dict[str, int],
    read_depths: Dict[str, float],
    adj: Dict[Tuple[str, str], Sequence[object]],
    redundant: Set[str],
    haploid_depth: float,
    min_seg_len: int = 10_000,
    high_ratio_min: float = 1.45,
    sister_min_ratio: float = 0.22,
    sister_max_ratio: float = 0.80,
    closed_min_len_ratio: float = 0.60,
    yfork_min_len_ratio: float = 0.60,
    max_chain_hops: int = 4,
    closed_sister_min_ratio: float = 0.05,
    yfork_anc_min_ratio: float = 0.85,
) -> Tuple[Dict[str, float], Dict[str, Tuple[str, ...]]]:
    """Pure-GFA bubble flow-conservation depth calibration (zero external data).

    Corrects hifiasm read-assignment skew on near-homozygous haplotype bubbles where
    total coverage across sister branches is conserved (``r_u + r_v ~ C_tot``).
    Applies three topological rules in priority order:
      1) Closed 1-vs-k chain bubble (1 <= k <= max_chain_hops)
      2) Closed k-branch superbubble (k >= 3)
      3) Strict Y-fork open half-bubble (exact bifurcation degree 2 on shared anchor)
    """
    calibrated: Dict[str, float] = dict(read_depths)
    demoted: Dict[str, Tuple[str, ...]] = {}
    if haploid_depth <= 0 or not read_depths:
        return calibrated, demoted

    end_adj: Dict[Tuple[str, str], Set[Tuple[str, str]]] = defaultdict(set)
    for (u, ou), steps in adj.items():
        if u in redundant:
            continue
        us = "R" if ou == "+" else "L"
        for st in steps:
            if isinstance(st, OrientedStep):
                v, ov = st.target, st.target_orient
            else:
                v, ov = st[0], st[1]  # type: ignore[index]
            if v in redundant or v == u:
                continue
            vs = "L" if ov == "+" else "R"
            end_adj[(u, us)].add((v, vs))
            end_adj[(v, vs)].add((u, us))

    ratios: Dict[str, float] = {
        s: d / haploid_depth
        for s, d in read_depths.items()
        if s not in redundant and d > 0
    }

    candidates = [
        s
        for s, r in ratios.items()
        if r >= high_ratio_min and segments.get(s, 0) >= min_seg_len
    ]
    candidates.sort(key=lambda s: (-segments.get(s, 0), s))

    claimed: Set[str] = set()

    def _other_side(side: str) -> str:
        return "L" if side == "R" else "R"

    for u in candidates:
        if u in claimed:
            continue
        lu = segments.get(u, 0)
        ru = ratios[u]
        l_nbs = end_adj.get((u, "L"), set())
        r_nbs = end_adj.get((u, "R"), set())

        # Rule 1: Closed 1-vs-k chain bubble (s -> u -> t vs s -> v1 -> ... -> vk -> t)
        best_r1: Optional[Tuple[float, Tuple[str, ...], float, float]] = None
        if l_nbs and r_nbs:
            for s_anc in sorted(l_nbs):
                if s_anc[0] == u:
                    continue
                r_s = ratios.get(s_anc[0], 2.0)
                for v1, v1_in in sorted(end_adj.get(s_anc, set())):
                    if v1 == u or v1 in claimed or v1 not in ratios:
                        continue
                    stack: List[Tuple[List[str], str, str]] = [
                        ([v1], v1, _other_side(v1_in))
                    ]
                    while stack:
                        path, cur, cur_exit = stack.pop()
                        nbs_exit = end_adj.get((cur, cur_exit), set())
                        hit_r = nbs_exit & r_nbs
                        if hit_r:
                            alt_len = sum(segments.get(x, 0) for x in path)
                            if alt_len > 0 and all(x in ratios and x not in claimed for x in path):
                                lr = min(lu, alt_len) / max(lu, alt_len)
                                r_alt = (
                                    sum(ratios[x] * segments[x] for x in path) / alt_len
                                )
                                r_sum = ru + r_alt
                                c_tot = int(round(r_sum))
                                if lr >= closed_min_len_ratio and r_alt < sister_max_ratio:
                                    target_pair: Optional[Tuple[float, float, float]] = None
                                    if (
                                        c_tot == 2
                                        and r_alt >= closed_sister_min_ratio
                                        and 1.60 <= r_sum <= 2.38
                                    ):
                                        avg_r = 0.5 * r_sum
                                        target_pair = (avg_r, avg_r, 2.55)
                                    elif (
                                        c_tot >= 3
                                        and r_alt >= sister_min_ratio
                                        and int(round(ru)) >= c_tot
                                        and (c_tot - 0.35) <= r_sum <= (c_tot + 0.35)
                                    ):
                                        target_pair = (r_sum - 1.0, 1.0, c_tot + 0.55)
                                    if target_pair is not None:
                                        new_ru, new_rv, max_flank = target_pair
                                        for t_anc in hit_r:
                                            if t_anc[0] == u or t_anc == s_anc:
                                                continue
                                            r_t = ratios.get(t_anc[0], float(c_tot))
                                            if min(r_s, r_t) < max_flank:
                                                score = abs(r_sum - c_tot) + (1.0 - lr) + 0.05 * (len(path) - 1)
                                                if best_r1 is None or score < best_r1[0]:
                                                    best_r1 = (score, tuple(path), new_ru, new_rv)
                        if len(path) < max_chain_hops and len(nbs_exit) <= 2:
                            for nxt, nxt_in in sorted(nbs_exit):
                                if (
                                    nxt == u
                                    or nxt in path
                                    or nxt == s_anc[0]
                                    or nxt in claimed
                                    or nxt not in ratios
                                ):
                                    continue
                                stack.append((path + [nxt], nxt, _other_side(nxt_in)))

        if best_r1 is not None:
            _, sis_path, new_ru, new_rv = best_r1
            calibrated[u] = new_ru * haploid_depth
            sis_rd = new_rv * haploid_depth
            for v in sis_path:
                calibrated[v] = sis_rd
                claimed.add(v)
            claimed.add(u)
            demoted[u] = sis_path
            continue

        # Rule 2: Closed k-branch superbubble (k >= 3 parallel comparable branches)
        best_r2: Optional[Tuple[float, Tuple[str, ...], float]] = None
        if l_nbs and r_nbs:
            for s_anc in sorted(l_nbs):
                if s_anc[0] == u:
                    continue
                s_sides: Dict[str, Set[str]] = defaultdict(set)
                for v, vs in end_adj.get(s_anc, set()):
                    s_sides[v].add(vs)
                r_s = ratios.get(s_anc[0], 2.0)
                for t_anc in sorted(r_nbs):
                    if t_anc[0] == u or t_anc == s_anc:
                        continue
                    t_sides: Dict[str, Set[str]] = defaultdict(set)
                    for v, vs in end_adj.get(t_anc, set()):
                        t_sides[v].add(vs)
                    sisters_all = {
                        v
                        for v in (s_sides.keys() & t_sides.keys())
                        if any(_other_side(s0) in t_sides[v] for s0 in s_sides[v])
                    }
                    if u not in sisters_all or len(sisters_all) < 3:
                        continue
                    valid = sorted(
                        x
                        for x in sisters_all
                        if x in ratios
                        and x not in claimed
                        and ratios[x] >= sister_min_ratio
                        and 0.50 <= (segments.get(x, 0) / max(lu, 1)) <= 2.0
                    )
                    if u not in valid or len(valid) < 3:
                        continue
                    k = len(valid)
                    r_sum = sum(ratios[x] for x in valid)
                    r_min_other = min(ratios[x] for x in valid if x != u)
                    r_t = ratios.get(t_anc[0], 2.0)
                    if (
                        r_min_other < sister_max_ratio
                        and (k - 0.40) <= r_sum <= (k + 0.35)
                        and min(r_s, r_t) < (k + 0.65)
                    ):
                        score = abs(r_sum - k)
                        others = tuple(x for x in valid if x != u)
                        if best_r2 is None or score < best_r2[0]:
                            best_r2 = (score, others, r_sum / k)

        if best_r2 is not None:
            _, others, avg_r = best_r2
            smooth_rd = avg_r * haploid_depth
            calibrated[u] = smooth_rd
            for v in others:
                calibrated[v] = smooth_rd
                claimed.add(v)
            claimed.add(u)
            demoted[u] = others
            continue

        # Rule 3: Strict Y-fork open half-bubble (exact bifurcation deg==2 on shared anchor)
        best_r3: Optional[Tuple[float, str, float, float]] = None
        for u_side in ("L", "R"):
            for anc in sorted(end_adj.get((u, u_side), set())):
                if anc[0] == u:
                    continue
                anc_peers = end_adj.get(anc, set())
                if len(anc_peers) != 2:
                    continue
                r_anc = ratios.get(anc[0], 0.0)
                if r_anc < yfork_anc_min_ratio:
                    continue
                for v, _ in anc_peers:
                    if v == u or v in claimed or v not in ratios:
                        continue
                    lv = segments.get(v, 0)
                    if lv <= 0:
                        continue
                    lr = min(lu, lv) / max(lu, lv)
                    rv = ratios[v]
                    if lr < yfork_min_len_ratio or not (sister_min_ratio <= rv < sister_max_ratio):
                        continue
                    r_sum = ru + rv
                    c_tot = int(round(r_sum))
                    if c_tot == 2 and 1.65 <= r_sum <= 2.35 and r_anc <= 2.55:
                        avg_r = 0.5 * r_sum
                        score = abs(r_sum - 2.0) + (1.0 - lr)
                        if best_r3 is None or score < best_r3[0]:
                            best_r3 = (score, v, avg_r, avg_r)
                    elif (
                        c_tot >= 3
                        and int(round(ru)) >= c_tot
                        and (c_tot - 0.35) <= r_sum <= (c_tot + 0.35)
                        and r_anc <= (c_tot + 0.55)
                    ):
                        score = abs(r_sum - c_tot) + (1.0 - lr)
                        if best_r3 is None or score < best_r3[0]:
                            best_r3 = (score, v, r_sum - 1.0, 1.0)

        if best_r3 is not None:
            _, v, new_ru, new_rv = best_r3
            calibrated[u] = new_ru * haploid_depth
            calibrated[v] = new_rv * haploid_depth
            claimed.add(u)
            claimed.add(v)
            demoted[u] = (v,)

    return calibrated, demoted


def estimate_copy_numbers(
    segments: Dict[str, int],
    read_depths: Dict[str, float],
    adj: Dict[Tuple[str, str], Tuple[OrientedStep, ...]],
    redundant: Set[str],
    ploidy: Optional[int] = None,
    haploid_depth: Optional[float] = None,
    protected_cn1: Optional[Set[str]] = None,
    raw_read_depths: Optional[Dict[str, float]] = None,
) -> Tuple[Dict[str, int], float, Set[str], Set[str], Set[str]]:
    """Estimate integer segment copy numbers with flow-coupled posterior refinement."""
    hap_cov = (
        float(haploid_depth)
        if haploid_depth is not None and haploid_depth > 0
        else estimate_haploid_depth(segments, read_depths, redundant)
    )
    cn: Dict[str, int] = {}
    ratios: Dict[str, float] = {}
    for seg in segments:
        if seg in redundant:
            cn[seg] = 0
            ratios[seg] = 0.0
            continue
        depth = read_depths.get(seg, 0.0)
        if depth > 0 and hap_cov > 0:
            ratio = depth / hap_cov
            ratios[seg] = ratio
            if ratio < 1.45:
                est = 1
            else:
                est = max(2, int(round(ratio)))
        else:
            ratios[seg] = 1.0
            est = 1
        cn[seg] = est

    # Pass 1: Demote 1-in/1-out linear chain segments (1.45 <= ratio < 1.62)
    # flanked strictly by CN=1 unique neighbors (ratio < 1.35).
    linear_demoted: Set[str] = set()
    for seg in segments:
        if seg in redundant:
            continue
        steps_p = adj.get((seg, "+"), ())
        steps_m = adj.get((seg, "-"), ())
        out_p = len(steps_p)
        out_m = len(steps_m)
        ratio = ratios.get(seg, 1.0)
        slen = segments.get(seg, 0)

        if (
            cn[seg] == 2
            and 1.45 <= ratio < 1.62
            and slen >= 20_000
            and out_p == 1
            and out_m == 1
        ):
            nb_p = steps_p[0].target
            nb_m = steps_m[0].target
            if (
                nb_p != nb_m
                and ratios.get(nb_p, 1.0) < 1.35
                and ratios.get(nb_m, 1.0) < 1.35
            ):
                cn[seg] = 1
                linear_demoted.add(seg)

    # Pass 2: CN-weighted multi-branch flow promotion & bubble-demotion exemption
    protected = protected_cn1 or set()
    raw_src = raw_read_depths if raw_read_depths is not None else read_depths
    flow_promoted: Set[str] = set()
    bubble_exempted: Set[str] = set()
    for seg in segments:
        if seg in redundant or cn.get(seg, 0) != 1:
            continue
        steps_p = adj.get((seg, "+"), ())
        steps_m = adj.get((seg, "-"), ())
        out_p = len(steps_p)
        out_m = len(steps_m)
        flow_p = sum(max(1, cn.get(st.target, 1)) for st in steps_p)
        flow_m = sum(max(1, cn.get(st.target, 1)) for st in steps_m)
        if flow_p < 2 or flow_m < 2 or max(out_p, out_m) < 2:
            continue

        slen = segments.get(seg, 0)
        if seg in protected:
            raw_rd = raw_src.get(seg, 0.0)
            raw_ratio = (raw_rd / hap_cov) if (raw_rd > 0 and hap_cov > 0) else 0.0
            if slen <= 100_000 and raw_ratio >= 1.45:
                est = max(2, int(round(raw_ratio)))
                cn[seg] = min(ploidy, est) if ploidy is not None else est
                bubble_exempted.add(seg)
            continue

        has_rd = read_depths.get(seg, 0.0) > 0 and hap_cov > 0
        if not has_rd:
            est = max(2, min(flow_p, flow_m))
            cn[seg] = min(ploidy, est) if ploidy is not None else est
            flow_promoted.add(seg)
        elif slen <= 100_000:
            min_promo_ratio = 1.20 if slen < 40_000 else 1.25
            if ratios.get(seg, 1.0) >= min_promo_ratio:
                cn[seg] = 2
                flow_promoted.add(seg)

    return cn, hap_cov, linear_demoted, flow_promoted, bubble_exempted


def calibrate_gfa_copy_numbers(
    segments: Dict[str, int],
    read_depths: Dict[str, float],
    links: Sequence[PhysicalLink],
    haploid_depth: Optional[float] = None,
    ploidy: Optional[int] = None,
) -> GfaCnCalibrationResult:
    """Run tcore_v7 pure-GFA CN calibration and build CN-consistent effective depths."""
    core_intervals, redundant = compute_core_intervals(segments, links)
    contracted_links, bridge_paths_dir = contract_redundant_links(
        segments, links, redundant
    )
    adj = build_oriented_adj(contracted_links, redundant, bridge_paths_dir)
    hap_est = (
        float(haploid_depth)
        if haploid_depth is not None and haploid_depth > 0
        else estimate_haploid_depth(segments, read_depths, redundant)
    )
    cal_depths, bubble_demoted = calibrate_bubble_depths(
        segments, read_depths, adj, redundant, haploid_depth=hap_est
    )
    protected_cn1 = {
        s
        for s in bubble_demoted
        if cal_depths.get(s, 0.0) / max(hap_est, 1e-6) < 1.45
    }
    cn, hap_cov, linear_demoted, flow_promoted, bubble_exempted = estimate_copy_numbers(
        segments=segments,
        read_depths=cal_depths,
        adj=adj,
        redundant=redundant,
        ploidy=ploidy,
        haploid_depth=hap_est,
        protected_cn1=protected_cn1,
        raw_read_depths=read_depths,
    )
    for s in protected_cn1:
        if cn.get(s, 0) >= 2 and s in read_depths:
            bubble_demoted.pop(s, None)
            cal_depths[s] = read_depths[s]

    effective_read_depths: Dict[str, float] = {}
    effective_cn_ratios: Dict[str, float] = {}
    for seg in segments:
        c = cn.get(seg, 1)
        has_obs = seg in cal_depths or seg in read_depths
        cal_rd = float(cal_depths.get(seg, read_depths.get(seg, 0.0)))
        raw_ratio = (cal_rd / hap_cov) if (cal_rd > 0 and hap_cov > 0) else 0.0
        if seg in redundant:
            if has_obs:
                effective_read_depths[seg] = cal_rd
                effective_cn_ratios[seg] = raw_ratio
        elif c >= 2:
            if raw_ratio < 1.5 or int(round(raw_ratio)) != c:
                cn_ratio = float(c)
                eff_rd = hap_cov * cn_ratio
            else:
                cn_ratio = raw_ratio
                eff_rd = cal_rd
            effective_read_depths[seg] = eff_rd
            effective_cn_ratios[seg] = cn_ratio
        else:
            if seg in linear_demoted:
                effective_read_depths[seg] = hap_cov
                effective_cn_ratios[seg] = 1.0
            elif has_obs:
                effective_read_depths[seg] = cal_rd
                effective_cn_ratios[seg] = raw_ratio

    return GfaCnCalibrationResult(
        haploid_depth=hap_cov,
        core_intervals=core_intervals,
        redundant_segments=redundant,
        contracted_links=contracted_links,
        calibrated_read_depths=cal_depths,
        effective_read_depths=effective_read_depths,
        effective_cn_ratios=effective_cn_ratios,
        copy_numbers=cn,
        bubble_demoted=bubble_demoted,
        linear_demoted=linear_demoted,
        flow_promoted=flow_promoted,
        bubble_exempted=bubble_exempted,
    )
