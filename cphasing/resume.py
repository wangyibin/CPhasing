#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
Persistent, dependency-aware cache records without reading large data files.
"""

import hashlib
import json
import logging
import os
import shutil
import uuid
from pathlib import Path

logger = logging.getLogger(__name__)


def signature(path):
    path = Path(path).resolve()
    if not path.exists():
        return {"path": str(path), "missing": True}
    info = path.stat()
    result = {"path": str(path), "size": info.st_size, "mtime_ns": info.st_mtime_ns}
    if path.is_dir() and (path / "_metadata").exists():
        members = [path / name for name in ("_metadata", "_contigsizes", "_metadata_counts", "cn.info")]
        for quality in ("q0", "q1"):
            directory = path / quality
            members.extend(sorted(directory.glob("*.parquet")))
        result["members"] = [signature(member) for member in members]
    elif path.is_dir():
        # Stage directories: inspect direct data products, not recursive logs
        # or temporary work trees. Native PQS children inspect their shards.
        members = [p for p in sorted(path.iterdir())
                   if not p.name.startswith(".") and not p.name.endswith((".sh", ".log"))
                   and (p.is_file() or (p.is_dir() and (p / "_metadata").exists()))]
        result["members"] = [signature(member) for member in members]
    return result


def executable_signature(name):
    executable = shutil.which(name)
    return signature(executable) if executable else {"command": name, "missing": True}


def read_record(path):
    try:
        value = json.loads(Path(path).read_text())
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError):
        return {}


def write_record(path, value):
    path = Path(path)
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    try:
        temporary.write_text(json.dumps(value, sort_keys=True, indent=2) + "\n")
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def cache_matches(path, config):
    return read_record(path) == json.loads(json.dumps(config))


STAGE_DIRS = {
    "0.2": "0.2.correct", "0.3": "0.3.hcr", "1": "1.alleles",
    "2": "2.prepare", "3": "3.hyperpartition", "4": "4.scaffolding",
    "5": "5.plot", "6": "6.curation",
}

STAGE_OPTIONS = {
    "0.2": "low_memory",
    "filter": "whitelist blacklist Nx",
    "0.3": "hcr_flag hcr_lower hcr_upper collapsed_contig_ratio hcr_bs hcr_bed hcr_invert "
           "collapsed_rescue collapsed_contigs gfa disable_gfa_collapsed cn_offset pattern",
    "1": "alleles_kmer_size alleles_window_size alleles_minimum_similarity alleles_diff_thres alleles_trim_length mode",
    "2": "pattern hcr_bs mapping_quality",
    "3": "n mode use_pairs edge_length split_length resolution1 resolution2 init_resolution1 init_resolution2 "
         "first_cluster mono_ref mono_aligner mono_min_mapq mono_min_identity disable_mono_prepartition "
         "contact_only_first_round collapsed_edge_factor normalize allelic_factor disable_merge_in_first disable_merge_use_allele allelic_positive_factor "
         "exclude_group_to_second exclude_group_from_first allelic_similarity min_allelic_overlap "
         "min_weight min_cis_weight min_quality1 min_quality2 min_contacts min_length cluster_method "
         "enable_misassembly_remove disable_recluster_by_linkage refine collapsed_rescue defer_collapsed "
         "collapsed_contigs disable_conflict_check kprune_norm_method output_hg min_scaffold_length "
         "joint_rescue joint_rescue_evidence rescue_reassign "
         "hcr_bed hcr_invert alleles_kmer_size alleles_window_size alleles_minimum_similarity "
         "alleles_diff_thres alleles_trim_length",
    "4": "scaffolding_method enable_haplotype_cluster gfa disable_gfa_scaffolding gfa_min_contact_count "
         "gfa_min_best_buddy collapsed_contigs mono_ref mono_aligner mono_min_mapq mono_min_identity "
         "disable_mono_guided_scaffolding disable_mono_rename min_scaffold_length n mode",
    "5": "binsize colormap whitered balance min_quality2 mono_ref mono_min_mapq mono_min_identity mode",
    "6": "binsize n gfa mono_ref min_quality2",
}
FILE_OPTIONS = {"whitelist", "blacklist", "hcr_bed", "collapsed_contigs", "gfa", "first_cluster", "mono_ref", "joint_rescue_evidence"}


def pipeline_specs(options, reference, contacts, version):
    """Describe semantic dependencies, excluding resource-only options."""
    correct = bool(options["chimeric_correct"] or options["chimeric_corrected"]
                   or "0.2" in options["skip_steps"])
    filtering = bool(options["whitelist"] or options["blacklist"] or 0 < options["Nx"] < 100)
    hcr = bool(options["hcr_flag"] or options["collapsed_rescue"] or "0.3" in options["steps"])
    alleles = options["mode"] not in {"basal", "haploid", "phasing"}
    enabled = {"0.2": correct, "filter": filtering, "0.3": hcr, "1": alleles}
    dependencies = {
        "0.2": [], "filter": ["0.2"], "0.3": ["0.2", "filter"],
        "1": ["0.2", "filter"], "2": ["0.2", "filter", "0.3"],
        "3": ["0.2", "filter", "0.3", "1", "2"],
        "4": ["3", "2"], "5": ["4", "0.3"], "6": ["4", "2", "0.3"],
    }
    specs = {}
    for stage, names in STAGE_OPTIONS.items():
        config = {name: options[name] for name in names.split()}
        config["version"] = version
        if stage == "4" and options.get("refine_inversions", True):
            config["inversion_refinement"] = "regional-v2-bridge-damage-gfa-protection"
        if stage == "0.2":
            # Rebuild FASTA fragments previously sliced with a 1-based start.
            config["fasta_coordinate_policy"] = "one-based-inclusive-v1"
        if stage == "3":
            config["allelic_split_policy"] = "apply-v1"
            # Older audits could skip a whole phasing group on a clipped terminal bin.
            if (options["mode"] == "phasing" and options["alleles_trim_length"]
                    and str(options["split_length"]).lower() not in {"none", "no", "null", "0"}):
                config["allelic_split_policy"] = "apply-v2-empty-slices"
            # Recompute partitions made with the contig-loss resolution guard.
            config["allelic_conflict_policy"] = "legacy-target-count-with-audit-v2"
            if options["joint_rescue"]:
                config["joint_rescue_group_policy"] = "positive-n2-cap-v1"
                if options["rescue_reassign"]:
                    from .collapse import POLICY
                    config["rescue_reassignment_policy"] = POLICY
        config["enabled"] = enabled.get(stage, True)
        if stage in {"0.2", "filter", "0.3", "1", "2"}:
            config["reference"] = signature(reference)
        if stage in {"0.2", "0.3", "2", "3", "5"}:
            config["contacts"] = [signature(p) for p in contacts if p is not None]
        if not config["enabled"]:
            config = {"enabled": False}
        specs[stage] = {"config": config,
                        "deps": dependencies[stage] if config["enabled"] else [],
                        "force": stage in {"3", "4"} and bool(options["mono_force"] and options["mono_ref"])}
    return specs


def snapshot_options(options):
    result = dict(options)
    result["steps"] = set(map(str, options["steps"]))
    result["skip_steps"] = set(map(str, options["skip_steps"]))
    for name in FILE_OPTIONS:
        result[name] = signature(options[name]) if options[name] else None
    # n may refer to a group-count file (e.g. 8:counts.txt).
    n = str(options["n"])
    candidate = n.split(":", 1)[-1]
    if candidate and Path(candidate).is_file():
        result["n"] = {"value": n, "file": signature(candidate)}
    return result


class PipelineResume:
    def __init__(self, root, specs, requested, skipped):
        self.root = Path(root).absolute()
        self.path = self.root / "pipeline.stages.json"
        self.records = read_record(self.path)
        self.specs = specs
        self.active = set(requested) - set(skipped)
        self.dirty = set()
        self.expected = {}
        planned = {}
        for stage, spec in specs.items():
            config = {"options": spec["config"], "dependencies": {
                parent: planned[parent]["generation"] for parent in spec["deps"]}}
            fingerprint = hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()
            old = self.records.get(stage, {})
            if not isinstance(old, dict):
                old = {}
            intact = all(signature(self.root / p) == value for p, value in old.get("outputs", {}).items())
            valid = (old.get("fingerprint") == fingerprint and old.get("status") == "complete"
                     and intact and not spec.get("force", False))
            if not valid:
                self.dirty.add(stage)
            planned[stage] = old if valid else {
                "fingerprint": fingerprint, "generation": uuid.uuid4().hex,
                "status": "pending",
                "outputs": {},
            }
            self.expected[stage] = fingerprint
        # Include stale prerequisites automatically, but honour explicit skips.
        def require(stage):
            if not specs[stage]["config"]["enabled"]:
                return
            if stage in skipped and stage in self.dirty:
                raise ValueError(f"Stage {stage} is stale but explicitly skipped. Remove it from --skip-steps and rerun.")
            if stage in self.dirty:
                self.active.add(stage)
            for parent in specs[stage]["deps"]:
                require(parent)
        for stage in requested:
            if stage in specs:
                require(stage)
        self.records = planned
        self.backup = self.root / ".pipeline-stale" / uuid.uuid4().hex
        # Persist invalidation before moving anything: interruption is retryable.
        self.save()
        for stage in self.dirty:
            directory = STAGE_DIRS.get(stage)
            if directory:
                self.archive(self.root / directory)
            if not specs[stage]["config"]["enabled"]:
                self.records[stage]["status"] = "complete"
        self.save()

    def save(self):
        write_record(self.path, self.records)

    def archive(self, path):
        path = Path(path).absolute()
        if os.path.lexists(path):
            relative = path.relative_to(self.root)
            destination = self.backup / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            os.replace(path, destination)
            logger.info("Preserved stale output `%s` in `%s`", path, destination)

    def begin(self, stage):
        self.records[stage]["status"] = "running"
        self.save()

    def finish(self, stage, outputs=()):
        selected = {}
        for output in outputs:
            output = Path(output).absolute()
            if not output.exists():
                raise RuntimeError(f"Stage {stage} did not produce `{output}`.")
            relative = str(output.relative_to(self.root))
            selected[relative] = signature(output)
        self.records[stage]["outputs"] = selected
        self.records[stage]["status"] = "complete"
        self.save()
