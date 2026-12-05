#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
pipeline of C-Phasing
"""

import logging
import json
import os
import os.path as op
import re
import shlex
import stat
import sys
import shutil
import glob
import time 
import tempfile

import pandas as pd

from datetime import datetime, date
from pathlib import Path

from .. import __version__
from ..cli import (mapper as porec_mapper,
                    hcr,
                    alleles, 
                    prepare,
                    hyperpartition,
                    rescue as collapsed_rescue_cli,
                    from_gfa as collapsed_from_gfa,
                    pairs_dup,
                    agp_dup,
                    agp2fasta,
                    scaffolding,
                    pairs2cool,
                    pairs2pqs,
                    plot,
                    dotplot,
                    statagp,
)
from ..core import Pairs2
from .._config import *
from .._threads import with_polars_threads
from .._numeric_threads import single_threaded_numeric_libraries
from ..expection import *
from ..hic.cli import mapper as hic_mapper
from ..pqs import PQS
from ..utilities import (
    pretty_cmd,
    run_cmd, 
    calculate_Nx_from_contigsizes,
    to_humanized2,
    to_humanized3,
    humanized2numeric,
    recommend_binsize_by_genomesize,
    read_chrom_sizes,
    is_empty,
    is_compressed_table_empty,
    is_file_changed,
    generate_to_hic_cmd,
    generate_plot_cmd,
    generate_curation_cmd,
    command_script_preamble,
    MemoryMonitor
    )

monitor = MemoryMonitor()
logger = logging.getLogger(__name__)

_CONCAT_PQS_SUFFIXES = (".concat.pqs", ".porec.pqs")


def _is_concat_pqs(path):
    if path is None:
        return False
    path = Path(path)
    return path.is_dir() and PQS(path=path).is_concat()


def _pqs_contact_format(path):
    """Return the representation only for a structurally valid PQS."""
    from ..pqs_validation import validate_pqs
    result = validate_pqs(path)
    return result.contact_format if result.valid else None


def _is_pairs_pqs(path):
    return _pqs_contact_format(path) == "pairs"


def _normalize_pipeline_contact_inputs(porec_table, pairs):
    """Validate PQS inputs and correct swapped flags before creating links."""
    from ..pqs_validation import validate_pqs

    def contact_format(path, option):
        if path is None or not Path(path).is_dir():
            return None
        result = validate_pqs(path)
        if not result.valid:
            raise ValueError(f"Invalid PQS for `{option} {path}`: {result.error}")
        return result.contact_format

    porec_format = contact_format(porec_table, "--porectable/-pct")
    pairs_format = contact_format(pairs, "--pairs/-prs")
    porec_is_pairs = porec_format == "pairs"
    pairs_is_porec = pairs_format in {"concat", "porec"}

    if porec_is_pairs and pairs_is_porec:
        logger.warning(
            "Detected swapped pipeline contact inputs: `%s` is a pairs PQS "
            "and `%s` is a %s PQS; correcting --porectable/-pct and "
            "--pairs/-prs automatically.",
            porec_table,
            pairs,
            pairs_format,
        )
        return pairs, porec_table

    if pairs_is_porec:
        if porec_table is not None:
            raise ValueError(
                f"`--pairs/-prs {pairs}` is a {pairs_format} PQS, but "
                "--porectable/-pct is already set; please keep only the "
                "intended Pore-C input."
            )
        logger.warning(
            "`--pairs/-prs %s` is a %s PQS; treating it as "
            "--porectable/-pct automatically.",
            pairs,
            pairs_format,
        )
        return pairs, None

    if porec_is_pairs:
        if pairs is not None:
            raise ValueError(
                f"`--porectable/-pct {porec_table}` is a pairs PQS, but "
                "--pairs/-prs is already set; please keep only the intended "
                "pairs input."
            )
        logger.warning(
            "`--porectable/-pct %s` is a pairs PQS; treating it as "
            "--pairs/-prs automatically.",
            porec_table,
        )
        return None, porec_table

    return porec_table, pairs


def _supports_cn_info(path):
    """Return whether *path* is a PQS directory that can store cn.info."""
    if path is None:
        return False
    path = Path(path)
    return path.is_dir() and (path / "_contigsizes").is_file()


def _ensure_private_pqs_cn_info(path):
    """Detach a linked PQS directory before writing its ``cn.info``.

    Pipeline inputs are normally directory symlinks.  Writing a sidecar below
    such a link would modify the user's source PQS.  Replace the directory link
    with a lightweight local overlay: immutable PQS members remain symlinked to
    the source, while an existing ``cn.info`` is copied into the output tree.
    """
    target = Path(path)
    if not _supports_cn_info(target):
        raise ValueError(
            f"Cannot create a private cn.info overlay for non-PQS path `{target}`"
        )

    if not target.is_symlink():
        return target

    source = target.resolve(strict=True)
    overlay = Path(tempfile.mkdtemp(
        prefix=f".{target.name}.cn-overlay-",
        dir=str(target.parent),
    ))
    original_link = overlay.with_name(f"{overlay.name}.source-link")
    link_detached = False
    try:
        for source_root, directory_names, file_names in os.walk(source):
            source_root = Path(source_root)
            relative_root = source_root.relative_to(source)
            overlay_root = overlay / relative_root

            for directory_name in list(directory_names):
                source_directory = source_root / directory_name
                overlay_directory = overlay_root / directory_name
                if source_directory.is_symlink():
                    overlay_directory.symlink_to(
                        source_directory.resolve(), target_is_directory=True
                    )
                    directory_names.remove(directory_name)
                else:
                    overlay_directory.mkdir()

            for file_name in file_names:
                source_file = source_root / file_name
                overlay_file = overlay_root / file_name
                relative_file = source_file.relative_to(source)
                if relative_file == Path("cn.info"):
                    shutil.copy2(source_file, overlay_file)
                    overlay_file.chmod(overlay_file.stat().st_mode | stat.S_IWUSR)
                else:
                    overlay_file.symlink_to(source_file.resolve())

        shutil.copystat(source, overlay)
        overlay.chmod(overlay.stat().st_mode | stat.S_IWUSR | stat.S_IXUSR)
        from ..resume import signature, write_record
        write_record(overlay / ".pipeline-source.json",
                     {"kind": "cn-overlay", "source": str(source), "signature": signature(source)})
        os.replace(target, original_link)
        link_detached = True
        try:
            os.replace(overlay, target)
        except Exception:
            os.replace(original_link, target)
            link_detached = False
            raise
        original_link.unlink()
        link_detached = False
    except Exception:
        if (link_detached and os.path.lexists(original_link)
                and not os.path.lexists(target)):
            os.replace(original_link, target)
        shutil.rmtree(overlay, ignore_errors=True)
        raise

    logger.info(
        "Created pipeline-private cn.info overlay `%s` for source PQS `%s`.",
        target,
        source,
    )
    return target


def _private_pqs_cn_info_command(path):
    """Return the replay command that protects a PQS input sidecar."""
    return [
        "python",
        "-c",
        (
            "import sys; from cphasing.pipeline.pipeline import "
            "_ensure_private_pqs_cn_info as protect; protect(sys.argv[1])"
        ),
        str(path),
    ]


def _collapsed_rescue_contact_input(hg_input, input_param):
    """Use the same contact representation selected for hyperpartition."""
    return f"../{hg_input}", input_param


def _collapsed_rescue_limit_args(group_spec, joint_rescue=True):
    """Separate the CN cutoff from a positive second-round group target.

    group_spec is the parsed pipeline -n value: a positive n2 supplies both
    limits; n2=0 keeps the CN cutoff at 4 and leaves group count automatic.
    Single-round specs retain their existing CN cutoff of 2.
    """
    second = group_spec[1] if group_spec and len(group_spec) > 1 else None
    cn_limit = (second or 4) if second is not None else 2
    args = ["-n", str(cn_limit)]
    if joint_rescue:
        group_limit = second if isinstance(second, int) and second > 0 else 0
        args.extend(["--joint-rescue-max-groups", str(group_limit)])
    return args


def _porec_pipeline_name(path=None):
    """Canonical pipeline link name for a Pore-C input."""
    return "input.concat.pqs" if _is_concat_pqs(path) else "input.porec.gz"


def _porec_prefix(path):
    """Strip known Pore-C storage suffixes without damaging parent paths."""
    value = str(path)
    for suffix in (*_CONCAT_PQS_SUFFIXES, ".concat.gz", ".porec.gz", ".concat", ".porec"):
        if value.endswith(suffix):
            return value[:-len(suffix)]
    return str(Path(value).with_suffix(""))


def _porec_path_ready(path):
    path = Path(path)
    return path.exists() and not is_compressed_table_empty(path)


def _porec_transform_output(source, prefix, operation):
    """Keep native concat PQS storage across break/dup transformations."""
    suffix = "concat.pqs" if _is_concat_pqs(source) else "porec.gz"
    return f"{prefix}.{operation}.{suffix}"


def _file_signature(path):
    path = Path(path).absolute()
    stat = path.stat()
    return {
        "path": str(path),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
    }


def _write_manifest(path, data):
    path = Path(path)
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    with open(tmp_path, "w") as stream:
        json.dump(data, stream, indent=2, sort_keys=True)
        stream.write("\n")
    os.replace(tmp_path, path)


def _manifest_matches(path, expected):
    path = Path(path)
    if not path.is_file():
        return False
    try:
        with open(path) as stream:
            return json.load(stream) == expected
    except (OSError, ValueError, TypeError):
        return False


def _bind_pipeline_reference(reference, output_dir):
    """Refuse to reuse an output tree with a different reference."""
    reference_name = Path(reference).name
    reference = Path(reference).resolve(strict=True)
    output_dir = Path(output_dir).absolute()
    manifest = output_dir / "pipeline.reference.json"
    expected = _file_signature(reference)
    target = output_dir / reference_name
    if manifest.exists():
        if not _manifest_matches(manifest, expected):
            raise ValueError(
                "The reference differs from the reference recorded for this "
                "output directory. Use a new --outdir to avoid reusing stale results."
            )
    elif os.path.lexists(target):
        if target.resolve() != reference:
            raise ValueError(
                f"Existing reference `{target}` does not point to `{reference}`. "
                "Use a new --outdir; existing results have been preserved."
            )
        logger.warning(
            "Recording the reference for a legacy output directory; reference "
            "changes made before this record cannot be detected."
        )
    elif any((output_dir / name).exists() for name in
             ("0.mapper", "0.2.correct", "1.alleles", "2.prepare", "3.hyperpartition")):
        raise ValueError(
            "Cannot verify the reference of this existing output directory. "
            "Use a new --outdir and explicitly supply any results to reuse."
        )
    if os.path.lexists(target) and target.resolve() != reference:
        raise ValueError(f"Reference link `{target}` was changed; use a new --outdir.")
    _write_manifest(manifest, expected)


def _link_pipeline_input(source, target):
    """Update a managed link without deleting a source or a real directory."""
    source, target = Path(source).absolute(), Path(target).absolute()
    if source == target or (os.path.lexists(target) and target.resolve() == source.resolve()):
        return
    if os.path.lexists(target):
        if not target.is_symlink():
            from ..resume import signature, read_record
            record = read_record(target / ".pipeline-source.json")
            if record.get("kind") != "cn-overlay":
                raise ValueError(
                    f"Cannot replace existing data at `{target}` with `{source}`. "
                    "Use a new --outdir or move the conflicting data first."
                )
            if record.get("signature") == signature(source):
                return
            _archive_pipeline_overlay(target)
        else:
            target.unlink()
    target.symlink_to(source)


def _archive_pipeline_overlay(target):
    """Preserve an owned cn.info overlay before restoring its source link."""
    import uuid
    target = Path(target).absolute()
    destination = target.parent / ".pipeline-stale" / uuid.uuid4().hex / target.name
    destination.parent.mkdir(parents=True, exist_ok=True)
    os.replace(target, destination)


def _reset_pipeline_overlay(target):
    from ..resume import read_record
    target = Path(target).absolute()
    if target.is_symlink() or not target.is_dir():
        return
    record = read_record(target / ".pipeline-source.json")
    if record.get("kind") == "cn-overlay":
        source = Path(record["source"])
        if not source.exists():
            raise ValueError(f"Missing source of copy-number overlay: {source}")
        _archive_pipeline_overlay(target)
        target.symlink_to(source)


def _pipeline_cn_cache(hcr_dir, restore=False):
    """Retain cn.info across rebuilding input links when HCR is skipped."""
    for name in ("input.pairs.pqs", "input.concat.pqs"):
        target = Path(name)
        cached = Path(hcr_dir) / f"{name}.cn.info"
        if restore:
            if cached.is_file() and _supports_cn_info(target):
                _ensure_private_pqs_cn_info(target)
                shutil.copy2(cached, target / "cn.info")
        elif (target / "cn.info").is_file():
            shutil.copy2(target / "cn.info", cached)


def _contact_signature(path):
    path = Path(path).resolve(strict=True)
    signature = _file_signature(path)
    if path.is_dir():
        signature["metadata"] = _file_signature(path / "_metadata")
        signature["contigsizes"] = _file_signature(path / "_contigsizes")
    return signature


def _prepare_pipeline_contacts(paf, porec, pairs, contigsizes, mapping_quality,
                               threads, output_dir):
    """Convert only the selected inputs; never discover inputs by timestamp."""
    output_dir = Path(output_dir).absolute()
    mapper_dir = output_dir / "0.mapper"
    paf, porec, pairs = (Path(p).absolute() if p is not None else None
                         for p in (paf, porec, pairs))
    from ..pqs_validation import validate_pqs
    for path in (paf, porec, pairs):
        if path is not None and not path.exists():
            raise ValueError(
                f"Missing selected input/output `{path}`. Run mapper step 0 "
                "or explicitly supply the results to reuse."
            )

        if path is not None and path.is_dir():
            result = validate_pqs(path)
            if not result.valid:
                raise ValueError(f"Invalid selected PQS `{path}`: {result.error}")

    def convert(command, inputs, output, contact_format):
        manifest = Path(f"{output}.conversion.json")
        expected = {"command": command, "inputs": [_contact_signature(p) for p in inputs]}
        ready = _pqs_contact_format(output) == contact_format and _porec_path_ready(output)
        if ready and _manifest_matches(manifest, expected):
            return output
        # Invalidate before writing: a failed conversion must not become reusable.
        _write_manifest(manifest, {})
        if output.is_symlink() or output.is_file():
            output.unlink()
        elif output.exists():
            shutil.rmtree(output)
        flag = run_cmd(command, log=str(mapper_dir / "logs" / f"{output.name}.log"))
        if flag != 0:
            raise RuntimeError(f"{command[1]} failed; check `{mapper_dir / 'logs'}`.")
        result = validate_pqs(output, expected_format=contact_format)
        if not result.valid:
            raise RuntimeError(f"{command[1]} did not produce a valid {contact_format} PQS: {output}: {result.error}")
        _append_command_script(mapper_dir / "pipeline.cmd.sh", command, output_dir)
        _write_manifest(manifest, expected)
        return output

    if paf is not None and porec is None:
        output = mapper_dir / "input.concat.pqs"
        porec = convert(
            ["cphasing-rs", "paf2concat", str(paf), "-q", "0", "-o", str(output),
             "--threads", str(threads)], [paf], output, "concat",
        )
    if porec is not None and not porec.is_dir():
        output = mapper_dir / "input.concat.pqs"
        porec = convert(
            ["cphasing-rs", "concat2pqs", str(porec), str(Path(contigsizes).absolute()),
             "-o", str(output), "--threads", str(threads)],
            [porec, contigsizes], output, "concat",
        )
    if pairs is None and porec is not None:
        output = mapper_dir / "input.pairs.pqs"
        pairs = convert(
            ["cphasing-rs", "concat2pairs", str(porec), str(Path(contigsizes).absolute()),
             "-o", str(output), "-q", str(mapping_quality), "--threads", str(threads)],
            [porec, contigsizes], output, "pairs",
        )
    elif pairs is not None and not pairs.is_dir():
        output = mapper_dir / "input.pairs.pqs"
        pairs = convert(
            ["cphasing", "pairs2pqs", str(pairs), "-t", str(threads), "-o", str(output)],
            [pairs], output, "pairs",
        )
    if pairs is None or not _is_pairs_pqs(pairs) or not _porec_path_ready(pairs):
        raise ValueError("No valid pairs PQS for the selected inputs; run mapper step 0 or supply --pairs.")
    if porec is not None and not _porec_path_ready(porec):
        raise ValueError(f"Missing or invalid selected Pore-C output: {porec}")
    if paf is not None and not paf.is_file():
        raise ValueError(f"Missing selected PAF: {paf}; run mapper step 0.")
    return paf, porec, pairs


def _portable_script_argument(value, output_dir, script_dir):
    """Rebase an output-internal absolute path for a generated stage script.

    Input files outside the pipeline output directory intentionally remain
    absolute.  Files produced by the pipeline must not retain the original
    output directory name, because users commonly copy or rename that tree
    before re-running a recorded command.
    """
    if not isinstance(value, (str, os.PathLike)):
        return value

    path = Path(value)
    if not path.is_absolute():
        return value
    try:
        path.relative_to(output_dir)
    except ValueError:
        return value
    return os.path.relpath(str(path), start=str(script_dir))


def _portable_script_arguments(arguments, output_dir, script_dir):
    return [
        _portable_script_argument(argument, output_dir, script_dir)
        for argument in arguments
    ]


def _select_cstudio_coverage(
        gfa, hcr_dir, prepare_dir, prepare_prefix, binsize):
    """Choose the best available bedGraph source for C-Studio."""
    candidates = []
    if gfa:
        gfa_path = Path(gfa)
        uncompressed_gfa = (
            gfa_path.with_suffix("")
            if gfa_path.suffix.lower() == ".gz"
            else gfa_path
        )
        candidates.append(uncompressed_gfa.with_suffix(".depth"))
        legacy_gfa_depth = Path(str(gfa_path).replace(".gfa", ".depth"))
        if legacy_gfa_depth not in candidates:
            candidates.append(legacy_gfa_depth)

    prepare_prefix = str(prepare_prefix)
    hcr_dir = Path(hcr_dir)
    prepare_dir = Path(prepare_dir)
    candidates.extend([
        hcr_dir / f"{prepare_prefix}.{binsize}.norm.depth",
        hcr_dir / f"{prepare_prefix}.{binsize}.{binsize}.norm.depth",
        hcr_dir / f"{prepare_prefix}.norm.depth",
        prepare_dir / f"{prepare_prefix}.{binsize}.norm.depth",
        prepare_dir / f"{prepare_prefix}.norm.depth",
        prepare_dir / f"{prepare_prefix}.depth",
        prepare_dir / f"{prepare_prefix}.{binsize}.depth",
    ])

    seen = set()
    for candidate in candidates:
        candidate = Path(candidate)
        candidate_key = str(candidate)
        if candidate_key in seen:
            continue
        seen.add(candidate_key)
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate.absolute()
    return None


def _append_command_script(path, command, output_dir):
    """Append an executed command to a portable, executable stage script.

    ``cmd.sh`` files are intended to reproduce a pipeline stage, so commands
    executed outside the main Click command must be recorded as well.  Paths
    created inside the output directory are written relative to the script.
    """
    path = Path(path)
    script_dir = path.parent.absolute()
    needs_header = not path.is_file() or path.stat().st_size == 0
    portable_command = _portable_script_arguments(
        command, Path(output_dir).absolute(), script_dir
    )
    with open(path, "a") as stream:
        if needs_header:
            stream.write("#!/bin/bash\n")
            stream.write(command_script_preamble())
        quoted = [shlex.quote(str(item)) for item in portable_command]
        if len(quoted) > 6:
            chunks = [quoted[i:i + 6] for i in range(0, len(quoted), 6)]
            stream.write(" \\\n    ".join(" ".join(chunk) for chunk in chunks))
        else:
            stream.write(" ".join(quoted))
        stream.write("\n")
    os.chmod(path, 0o755)


def _validate_cluster_table(path):
    from ..core import ClusterTable

    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"Cluster table is missing or empty: {path}")
    try:
        table = ClusterTable(str(path))
        if not table.groups or not table.contigs:
            raise ValueError("the table contains no groups or contigs")
    except Exception as exc:
        raise ValueError(f"Malformed cluster table `{path}`: {exc}") from exc
    return str(path.absolute())


def _validate_agp(path):
    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"AGP file is missing or empty: {path}")

    records = 0
    with open(path) as stream:
        for line_number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(
                    f"Malformed AGP `{path}` at line {line_number}: expected 9 columns"
                )
            try:
                int(fields[1])
                int(fields[2])
                int(fields[3])
            except ValueError as exc:
                raise ValueError(
                    f"Malformed AGP `{path}` at line {line_number}: invalid coordinates"
                ) from exc
            records += 1
    if records == 0:
        raise ValueError(f"AGP file contains no records: {path}")
    return str(path.absolute())


def _publish_agp(source, destination):
    source = Path(_validate_agp(source))
    destination = Path(destination).absolute()
    if source != destination:
        shutil.copy2(source, destination)
    return _validate_agp(destination)


def _write_final_agp_stat(agp):
    agp = Path(_validate_agp(agp)).absolute()
    output = Path(f"{agp}.stat")
    try:
        statagp.main(
            args=[str(agp), "-o", str(output)],
            prog_name="statagp",
        )
    except SystemExit as error:
        exit_code = 0 if error.code is None else error.code
        if exit_code != 0:
            raise
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"Failed to generate final AGP statistics: {output}")
    return str(output)


def _write_final_fasta(agp, fasta, output, threads=4):
    agp = Path(_validate_agp(agp)).absolute()
    fasta = Path(fasta).absolute()
    output = Path(output).absolute()
    try:
        agp2fasta.main(
            args=[
                str(agp),
                str(fasta),
                "-o",
                str(output),
                "--threads",
                str(threads),
            ],
            prog_name="agp2fasta",
        )
    except SystemExit as error:
        exit_code = 0 if error.code is None else error.code
        if exit_code != 0:
            raise
    if not output.is_file() or output.stat().st_size == 0:
        raise RuntimeError(f"Failed to generate final scaffold FASTA: {output}")
    return str(output)


def _validate_scaffolding_stage_output(scaffolding_agp, corrected_agp=None):
    """Validate the AGP that is authoritative for the requested branch."""
    return _validate_agp(corrected_agp or scaffolding_agp)


def _resolve_resume_agp(workdir, corrected=False, reassembled=False,
                        duplicated=False):
    workdir = Path(workdir)
    stage_candidates = [
        "groups.reassemble.agp" if reassembled else None,
        "groups.corrected.agp" if corrected else None,
        "groups.scaffolding.agp",
    ]
    current_stage = None
    for candidate in stage_candidates:
        if not candidate:
            continue
        for parent in (workdir, workdir / "intermediate"):
            candidate_path = parent / candidate
            if candidate_path.is_file():
                _validate_agp(candidate_path)
                current_stage = candidate_path
                break
        if current_stage is not None:
            break

    final = workdir / "groups.final.agp"
    if final.is_file():
        _validate_agp(final)
        if (current_stage is None
                or final.stat().st_mtime_ns >= current_stage.stat().st_mtime_ns):
            return final.name
    if current_stage is not None:
        return os.path.relpath(current_stage, workdir)
    raise FileNotFoundError(
        f"No step-4 AGP is available for downstream steps in `{workdir}`."
    )


_SCAFFOLDING_INTERMEDIATE_FILES = (
    "groups.scaffolding.agp",
    "groups.scaffolding.agp.stat",
    "groups.scaffolding.agp.inversion.json",
    "groups.scaffolding.asm.fasta",
    "groups.corrected.agp",
    "groups.corrected.agp.stat",
    "groups.corrected.agp.inversion.json",
    "groups.reassemble.agp",
    "groups.reassemble.agp.stat",
    "groups.reassemble.agp.audit.json",
    "groups.reassemble.asm.fasta",
    "groups.dup.agp",
    "groups.dup.agp.stat",
    "groups.reference.unoriented.agp",
    "groups.reference.oriented.agp",
    "groups.reference.oriented.fasta",
    "groups.reference.oriented.rename.list",
    "groups.reference.oriented.reverse.list",
    "groups.reference.orientation.manifest.json",
    "groups.unrename.agp",
    "groups.standardized.agp",
    "groups.standardized.rename.list",
    "mono-reference-orientation.cmd.sh",
)


def _organize_scaffolding_outputs(workdir, command_script=None):
    """Move implementation details out of the public step-4 directory."""
    workdir = Path(workdir).absolute()
    sources = [
        workdir / name
        for name in _SCAFFOLDING_INTERMEDIATE_FILES
        if (workdir / name).is_file()
    ]
    if not sources:
        return []

    intermediate_dir = workdir / "intermediate"
    intermediate_dir.mkdir(exist_ok=True)
    if command_script is not None:
        _append_command_script(
            command_script,
            ["cphasing", "utils", "organize-scaffolding", "."],
            workdir.parent,
        )

    moved = []
    for source in sources:
        destination = intermediate_dir / source.name
        os.replace(source, destination)
        moved.append(destination)
    return moved


def _mono_prepartition_config(ref, query, aligner, min_mapq, min_identity):
    return {
        "schema_version": 2,
        "stage": "prepartition",
        "reference": _file_signature(ref),
        "query": _file_signature(query),
        "aligner": aligner,
        "min_mapq": min_mapq,
        "min_identity": min_identity,
    }


def _expose_mono_paf(workdir, ref, query):
    workdir = Path(workdir).absolute()
    source = workdir / f"{Path(ref).stem}.{Path(query).stem}.paf"
    link = workdir / "mono-reference.paf"
    if not source.is_file() or source.stat().st_size == 0:
        return None
    if link.is_symlink():
        if link.resolve() == source.resolve():
            return str(link.absolute())
        link.unlink()
    elif link.exists():
        raise FileExistsError(
            f"Cannot expose shared mono-reference PAF because `{link}` is not a symlink."
        )
    link.symlink_to(os.path.relpath(source, link.parent))
    return str(link.absolute())


def _find_compatible_mono_paf(workdir, ref, query, aligner, min_mapq,
                              min_identity):
    workdir = Path(workdir).absolute()
    manifest = workdir / "prepartition.manifest.json"
    expected = _mono_prepartition_config(
        ref, query, aligner, min_mapq, min_identity
    )
    if not _manifest_matches(manifest, expected):
        return None
    shared_paf = workdir / "mono-reference.paf"
    if shared_paf.is_file() and shared_paf.stat().st_size > 0:
        return str(shared_paf.absolute())
    return _expose_mono_paf(workdir, ref, query)


def _run_mono_prepartition(ref, query, workdir, aligner, min_mapq,
                           min_identity, force, threads):
    from ..prepartition import PrePartition

    workdir = Path(workdir).absolute()
    workdir.mkdir(parents=True, exist_ok=True)
    output = workdir / "prepartition.clusters.txt"
    manifest = workdir / "prepartition.manifest.json"
    expected = _mono_prepartition_config(
        ref, query, aligner, min_mapq, min_identity
    )

    if not force and _manifest_matches(manifest, expected):
        try:
            validated = _validate_cluster_table(output)
            _expose_mono_paf(workdir, ref, query)
            logger.info(f"Using compatible mono-reference prepartition: `{validated}`")
            return validated
        except ValueError:
            logger.warning("Existing mono-reference prepartition is invalid; regenerating.")

    if shutil.which(aligner) is None:
        raise RuntimeError(
            f"Configured mono-reference aligner `{aligner}` was not found in PATH."
        )

    start_dir = Path.cwd()
    try:
        os.chdir(workdir)
        script_ref = str(
            _portable_script_argument(ref, workdir.parent, workdir)
        )
        script_query = str(
            _portable_script_argument(query, workdir.parent, workdir)
        )
        _append_command_script(
            workdir / "mono-reference-prepartition.cmd.sh",
            [
                "python", "-c",
                (
                    "from cphasing.pipeline.pipeline import "
                    "_run_mono_prepartition; _run_mono_prepartition("
                    f"{script_ref!r}, {script_query!r}, '.', {aligner!r}, "
                    f"{min_mapq!r}, {min_identity!r}, {force!r}, {threads!r})"
                ),
            ],
            workdir,
        )
        prepartition = PrePartition(
            ref=ref,
            query=query,
            aligner=aligner,
            min_mapq=min_mapq,
            min_identity=min_identity,
            force=True,
            output=output.name,
            threads=threads,
            log_dir="logs",
        )
        prepartition.run()
    finally:
        os.chdir(start_dir)

    validated = _validate_cluster_table(output)
    _expose_mono_paf(workdir, ref, query)
    _write_manifest(manifest, expected)
    return validated


def _run_mono_alignment(ref, query, workdir, aligner, min_mapq,
                        min_identity, force, threads):
    """Create the shared PAF without enabling reference prepartition."""
    from ..prepartition import PrePartition

    workdir = Path(workdir).absolute()
    workdir.mkdir(parents=True, exist_ok=True)
    manifest = workdir / "mono-reference.manifest.json"
    expected = _mono_prepartition_config(
        ref, query, aligner, min_mapq, min_identity
    )
    expected["stage"] = "alignment"
    shared_paf = workdir / "mono-reference.paf"
    if (not force and _manifest_matches(manifest, expected)
            and shared_paf.is_file() and shared_paf.stat().st_size > 0):
        return str(shared_paf.absolute())

    if shutil.which(aligner) is None:
        raise RuntimeError(
            f"Configured mono-reference aligner `{aligner}` was not found in PATH."
        )

    start_dir = Path.cwd()
    try:
        os.chdir(workdir)
        script_ref = str(
            _portable_script_argument(ref, workdir.parent, workdir)
        )
        script_query = str(
            _portable_script_argument(query, workdir.parent, workdir)
        )
        _append_command_script(
            workdir / "mono-reference-alignment.cmd.sh",
            [
                "python", "-c",
                (
                    "from cphasing.pipeline.pipeline import _run_mono_alignment; "
                    "_run_mono_alignment("
                    f"{script_ref!r}, {script_query!r}, '.', {aligner!r}, "
                    f"{min_mapq!r}, {min_identity!r}, {force!r}, {threads!r})"
                ),
            ],
            workdir,
        )
        mapper = PrePartition(
            ref=ref,
            query=query,
            aligner=aligner,
            min_mapq=min_mapq,
            min_identity=min_identity,
            force=True,
            output="unused.prepartition.clusters.txt",
            threads=threads,
            log_dir="logs",
        )
        mapper.mapping()
    finally:
        os.chdir(start_dir)

    exposed = _expose_mono_paf(workdir, ref, query)
    if exposed is None:
        raise ValueError("Mono-reference alignment did not produce a usable PAF.")
    _write_manifest(manifest, expected)
    return exposed


def _run_mono_agp_orientation(
    ref,
    fasta,
    input_agp,
    workdir,
    aligner,
    force,
    threads,
    shared_paf=None,
    min_mapq=1,
    min_identity=0.90,
    output=None,
):
    """Orient and order scaffold groups from a reference without renaming them.

    The reference is used only to establish the final group order and to
    reverse groups whose AGP orientation disagrees with their strongest
    reference placement.  Canonical ``ChrNNgN`` names are assigned by the
    subsequent, reference-name-independent standardization stage.
    """
    from ..algorithms.scaffolding import Rename

    workdir = Path(workdir).absolute()
    workdir.mkdir(parents=True, exist_ok=True)
    input_agp = Path(_validate_agp(input_agp)).absolute()
    source = workdir / "groups.reference.unoriented.agp"
    output = (
        Path(output).absolute()
        if output is not None
        else workdir / "groups.reference.oriented.agp"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    manifest = workdir / "groups.reference.orientation.manifest.json"
    orientation_workdir = workdir / "mono_reference_workdir"
    orientation_workdir.mkdir(parents=True, exist_ok=True)
    orientation_paf = orientation_workdir / f"ref.{aligner}.paf"

    if input_agp != source:
        shutil.copy2(input_agp, source)

    shared_paf = Path(shared_paf).absolute() if shared_paf else None
    use_shared_paf = bool(
        shared_paf and shared_paf.is_file() and shared_paf.stat().st_size > 0
    )
    if use_shared_paf:
        if orientation_paf.exists() or orientation_paf.is_symlink():
            orientation_paf.unlink()
        orientation_paf.symlink_to(
            os.path.relpath(shared_paf, orientation_paf.parent)
        )
    elif orientation_paf.is_symlink():
        orientation_paf.unlink()

    config = {
        "schema_version": 1,
        "stage": "agp-orientation",
        "reference": _file_signature(ref),
        "fasta": _file_signature(fasta),
        "aligner": aligner,
        "min_mapq": min_mapq,
        "min_identity": min_identity,
        "shared_paf": _file_signature(shared_paf) if use_shared_paf else None,
        "rename_groups": False,
        "orient_groups": True,
        "order_groups": True,
    }
    expected = {
        "config": config,
        "source": _file_signature(source),
    }
    if not force and _manifest_matches(manifest, expected):
        try:
            validated = _validate_agp(output)
            logger.info(
                "Using compatible reference-oriented scaffold AGP: `%s`",
                validated,
            )
            return validated
        except ValueError:
            logger.warning(
                "Existing reference-oriented scaffold AGP is invalid; regenerating."
            )

    if not use_shared_paf and shutil.which(aligner) is None:
        raise RuntimeError(
            f"Configured mono-reference aligner `{aligner}` was not found in PATH."
        )

    command = [
        "cphasing", "rename", "--ref", str(Path(ref).absolute()),
        "--fasta", str(Path(fasta).absolute()), "--agp", str(source),
        "--aligner", aligner, "--threads", str(threads), "--output", str(output),
    ]
    with open(workdir / "mono-reference-orientation.cmd.sh", "w") as stream:
        stream.write(
            "# Internal post-scaffolding behavior: rename=False, "
            "orient=True, order_by_reference=True\n"
        )
        if use_shared_paf:
            stream.write(f"# Reusing PAF: {shared_paf}\n")
        stream.write("# Provenance command (the pipeline supplies the internal flags).\n")
        stream.write(" ".join(shlex.quote(str(item)) for item in command) + "\n")

    start_dir = Path.cwd()
    try:
        os.chdir(workdir)
        guidance = Rename(
            ref=ref,
            fasta=fasta,
            agp=source,
            output=output,
            threads=threads,
            force=not use_shared_paf,
            aligner=aligner,
            tmp_dir="mono_reference_workdir",
            log_dir="logs",
            hap_aligned=False,
            rename_groups=False,
            orient_groups=True,
            order_groups=True,
            preserve_unmapped=True,
            require_mapped_groups=True,
            reuse_alignment=use_shared_paf,
            min_mapq=min_mapq,
            min_identity=min_identity,
            disable_output_fasta=True,
        )
        guidance.run()
    finally:
        os.chdir(start_dir)

    validated = _validate_agp(output)
    _write_manifest(manifest, expected)
    return validated


def _uses_post_scaffolding_reference_guidance(
    mono_ref, step4_active, disable_mono_rename
):
    """Whether a final AGP should be oriented from the monoploid reference.

    This is intentionally independent of ``--disable-mono-guided-scaffolding``:
    that flag controls only reference PAF use *within* scaffold optimization.
    """
    return bool(mono_ref and step4_active and not disable_mono_rename)


def _natural_sort_key(value):
    return [
        (1, int(part)) if part.isdigit() else (0, part.lower())
        for part in re.split(r"(\d+)", str(value))
    ]


def _ploidy_from_group_spec(n):
    """Return the second-round ploidy in ``-n chromosomes:ploidy``.

    The final renaming path is deliberately independent of a reference
    genome.  ``n`` is the only layout information it uses; a one-level or
    omitted group specification is treated as one haplotype per chromosome.
    """
    if n is None:
        return 1
    parts = re.split(r":|x|\|", str(n))
    if len(parts) >= 2:
        try:
            ploidy = int(parts[1])
        except (TypeError, ValueError):
            ploidy = 1
        if ploidy > 0:
            return ploidy
    return 1


def _is_unplaced_agp_object(object_name, records):
    """Identify an AGP object that is a single unscaffolded contig."""
    component_records = [fields for fields in records if fields[4] not in {"N", "U"}]
    return (
        len(component_records) == 1
        and len(records) == 1
        and component_records[0][5] == object_name
    )


def _run_standard_agp_rename(
    input_agp, workdir, n, use_input_order=False, output=None
):
    """Standardize scaffold names without aligning or inspecting a reference.

    Existing ``Chr<index>g<haplotype>`` labels retain their chromosome/haplotype
    assignment and are only zero-padded and ordered.  Other scaffold objects
    are assigned in natural AGP-object order.  Single-contig unplaced objects
    remain untouched.  With ``use_input_order``, all placed objects are
    sequentially named according to their existing AGP order; this is used
    after the separate reference-orientation stage so final names never
    inherit raw reference identifiers.
    """
    input_agp = Path(_validate_agp(input_agp)).absolute()
    workdir = Path(workdir).absolute()
    workdir.mkdir(parents=True, exist_ok=True)
    source = workdir / "groups.unrename.agp"
    output = (
        Path(output).absolute()
        if output is not None
        else workdir / "groups.standardized.agp"
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    rename_list = output.with_suffix(".rename.list")

    if input_agp != source:
        shutil.copy2(input_agp, source)

    headers = []
    objects = {}
    with open(source) as stream:
        for line in stream:
            if not line.strip():
                continue
            if line.startswith("#"):
                headers.append(line)
                continue
            fields = line.rstrip("\n").split("\t")
            objects.setdefault(fields[0], []).append(fields)

    placed_objects = [
        object_name
        for object_name, records in objects.items()
        if not _is_unplaced_agp_object(object_name, records)
    ]
    if not placed_objects:
        raise ValueError(
            f"No scaffold groups were found in AGP for final standardization: {source}"
        )

    ploidy = _ploidy_from_group_spec(n)
    name_pattern = re.compile(r"^Chr(\d+)g(\d+)$", re.IGNORECASE)
    parsed_names = {
        object_name: name_pattern.fullmatch(object_name)
        for object_name in placed_objects
    }
    max_chromosome = (
        (len(placed_objects) - 1) // ploidy + 1
        if use_input_order
        else max(
            (int(match.group(1)) for match in parsed_names.values() if match),
            default=(len(placed_objects) - 1) // ploidy + 1,
        )
    )
    chromosome_width = max(2, len(str(max_chromosome)))

    rename_map = {}
    sort_key = {}
    if all(parsed_names.values()) and not use_input_order:
        for object_name, match in parsed_names.items():
            chromosome = int(match.group(1))
            haplotype = int(match.group(2))
            rename_map[object_name] = (
                f"Chr{chromosome:0{chromosome_width}d}g{haplotype}"
            )
            sort_key[object_name] = (chromosome, haplotype)
    else:
        ordered_input = (
            placed_objects
            if use_input_order
            else sorted(placed_objects, key=_natural_sort_key)
        )
        for index, object_name in enumerate(ordered_input):
            chromosome, haplotype_index = divmod(index, ploidy)
            chromosome += 1
            haplotype_index += 1
            rename_map[object_name] = (
                f"Chr{chromosome:0{chromosome_width}d}g{haplotype_index}"
            )
            sort_key[object_name] = (chromosome, haplotype_index)

    ordered_objects = sorted(
        placed_objects,
        key=lambda object_name: (sort_key[object_name], _natural_sort_key(object_name)),
    )
    ordered_objects.extend(
        object_name for object_name in objects if object_name not in rename_map
    )

    with open(output, "w") as stream:
        stream.writelines(headers)
        for object_name in ordered_objects:
            for fields in objects[object_name]:
                fields[0] = rename_map.get(object_name, object_name)
                stream.write("\t".join(fields) + "\n")

    with open(rename_list, "w") as stream:
        stream.write("# Reference-independent AGP name standardization\n")
        for object_name in ordered_objects:
            stream.write(
                f"{object_name}\t{rename_map.get(object_name, object_name)}\n"
            )

    if use_input_order:
        logger.info(
            "Standardized %d scaffold group names using the "
            "reference-oriented AGP order: `%s`",
            len(rename_map),
            output,
        )
    else:
        logger.info(
            "Standardized %d scaffold group names without a reference genome: `%s`",
            len(rename_map),
            output,
        )
    return _validate_agp(output)


@with_polars_threads
@single_threaded_numeric_libraries()
def run(fasta,
        gfa,
        ul_data,
        porec_data,
        paf,
        porec_table,
        pairs, 
        hic1=None,
        hic2=None,
        pattern="AAGCTT",
        mapper_k=15,
        mapper_w=10,
        aligner="minimap2",
        mm2_params="-x map-ont",
        mapping_quality=0,
        hic_aligner="_chromap",
        hic_mapper_k=None,
        hic_mapper_w=None,
        chimeric_correct=False,
        chimeric_corrected=False,
        hcr_flag=False,
        hcr_lower=0.1,
        hcr_upper=1.75,
        collapsed_contig_ratio=0.9,
        hcr_bs=10000,
        hcr_bed=None,
        hcr_invert=False,
        mode="phasing",
        hic=False,
        steps=set([0, 1, 2, 3, 4, 5]),
        skip_steps=set(),
        use_existed_hitig=False,
        alleles_kmer_size=19,
        alleles_window_size=19,
        alleles_minimum_similarity=0.2,
        alleles_diff_thres=0.1,
        alleles_trim_length=25000,
        kprune_norm_method="auto",
        scaffolding_method="precision",
        enable_haplotype_cluster=False,
        n="",
        use_pairs=False,
        edge_length=2e6,
        split_length='auto',
        resolution1=1,
        resolution2=1,
        init_resolution1=1,
        init_resolution2=1,
        first_cluster=None,
        mono_ref=None,
        mono_aligner="minigraph",
        mono_min_mapq=1,
        mono_min_identity=0.90,
        mono_force=False,
        disable_mono_prepartition=False,
        disable_mono_guided_scaffolding=False,
        disable_mono_rename=False,
        normalize=False,
        allelic_factor=-1,
        disable_merge_in_first=False,
        disable_merge_use_allele=True,
        allelic_positive_factor=3.0,
        exclude_group_to_second=None,
        exclude_group_from_first=None,
        allelic_similarity=0.85,
        min_allelic_overlap=0.3,
        min_weight=0.1,
        min_cis_weight=1.0,
        min_quality1=1,
        min_quality2=2,
        min_contacts=5,
        min_length=10000,
        Nx=100,
        min_scaffold_length=5e6,
        cluster_method="louvain",
        enable_misassembly_remove=False,
        disable_recluster_by_linkage=False,
        refine=False,
        whitelist=None,
        blacklist=None,
        collapsed_rescue=False,
        collapsed_contigs=None,
        disable_gfa_collapsed=False,
        disable_gfa_scaffolding=False,
        gfa_min_contact_count=5,
        gfa_min_best_buddy=1.2,
        disable_conflict_check=False,
        cn_offset=0.0,
        binsize="500k",
        colormap="viridis",
        whitered=False,
        balance=False,
        low_memory=False,
        output_hg=False,
        outdir="cphasing_output",
        threads=4,
        meth_bed=None, joint_rescue=True, joint_rescue_evidence=None, rescue_reassign=True,
        refine_inversions=True, collapsed_edge_factor=0.5, contact_only_first_round=False,
        defer_collapsed=True):

    from ..resume import PipelineResume, pipeline_specs, snapshot_options, signature
    if joint_rescue_evidence and not joint_rescue:
        raise ValueError("--joint-rescue-evidence cannot be used with --no-joint-rescue")
    if joint_rescue_evidence:
        joint_rescue_evidence = str(Path(joint_rescue_evidence).absolute())
    steps = set(map(str, steps))
    skip_steps = set(map(str, skip_steps))
    resume_options = snapshot_options(locals())

    from ..mapper import validate_meth_arguments
    validate_meth_arguments(mm2_params, meth_bed)

    if meth_bed:
        from ..mapper import validate_meth_pipeline
        validate_meth_pipeline(porec_data, meth_bed, aligner, steps, skip_steps,
                               paf, porec_table, pairs, hic1, hic2)
        meth_bed = str(Path(meth_bed).absolute())

    is_pairs2pqs = False
    start_time = time.time()
    logger.info(f"C-Phasing version: {__version__}")
    today = date.today().strftime("%Y-%m-%d")
    logger.info(f"Pipeline is started on {today}.")

    porec_table, pairs = _normalize_pipeline_contact_inputs(
        porec_table, pairs
    )
    explicit_inputs = bool(paf or porec_table or pairs)
    selected_paf = Path(paf).absolute() if paf else None
    selected_porec = Path(porec_table).absolute() if porec_table else None
    selected_pairs = Path(pairs).absolute() if pairs else None

    if mono_ref:
        mono_ref = Path(mono_ref).absolute()
        if not mono_ref.is_file():
            raise FileNotFoundError(
                f"Monoploid reference FASTA does not exist or is not a file: {mono_ref}"
            )
        if not os.access(mono_ref, os.R_OK):
            raise PermissionError(f"Monoploid reference FASTA is not readable: {mono_ref}")
        if (disable_mono_prepartition
                and disable_mono_guided_scaffolding
                and disable_mono_rename):
            raise ValueError(
                "--mono-ref is unused because all mono-reference stages are disabled"
            )
        if first_cluster and not disable_mono_prepartition:
            raise ValueError(
                "--mono-ref automatic prepartition conflicts with --first-cluster"
            )
        if (not disable_mono_prepartition
                and ("3" not in steps or "3" in skip_steps)):
            logger.warning(
                "Skipping mono-reference prepartition because pipeline step 3 "
                "is not selected."
            )
        if (not disable_mono_guided_scaffolding
                and ("4" not in steps or "4" in skip_steps)):
            logger.warning(
                "Skipping mono-reference scaffolding guidance because "
                "pipeline step 4 is not selected."
            )
    
    outdir = Path(outdir)
    if outdir.exists():
        logger.info(f"Working on existing directory: `{outdir}`")
    else:
        logger.info(f"Working on new directory: `{outdir}`")
        outdir.mkdir(parents=True, exist_ok=True)
    
    _n = re.split(":|x|\|", n) if n else None
    if _n is not None:
        if len(_n) == 2:
            try: 
                _n[1] = int(_n[1])
            except ValueError:
                if Path(_n[1]).exists():
                    _n[1] = str(Path(_n[1]).absolute())
                    n = ":".join(_n)

    if _n is not None:
        if len(_n) <= 1 and mode != "basal_withprune":
            mode = "haploid"
            logger.info("Mode is set to `haploid` because of the second `n` is not specified.")
    

    fasta_path = str(Path(fasta).absolute())
    fasta = str(Path(fasta).name)
    if gfa:
        gfa = str(Path(gfa).absolute())

    if ul_data:
        ul_data = str(Path(ul_data).absolute())
    
    if porec_data:
        porec_data = list(porec_data)
        for i, j in enumerate(porec_data):
            porec_data[i] = str(Path(j).absolute())
    
    if hic1 and hic2:
        hic1 = list(hic1) 
        hic2 = list(hic2)
        for i, j in enumerate(hic1):
            hic1[i] = str(Path(j).absolute())
        for i, j in enumerate(hic2):
            hic2[i] = str(Path(j).absolute())

    pipeline_porec_name = "input.concat.pqs" if paf else None
    
    if porec_table:
        porec_table_path = Path(porec_table).absolute()
        if porec_table_path.is_dir() and not _is_concat_pqs(porec_table_path):
            raise ValueError(
                f"Pore-C directory `{porec_table_path}` is not a concat.pqs/porec.pqs"
            )
        pipeline_porec_name = _porec_pipeline_name(porec_table_path)
    if hcr_bed:
        hcr_bed = str(Path(hcr_bed).absolute())

    if first_cluster:
        first_cluster = str(Path(first_cluster).absolute())
    
    if whitelist:
        whitelist = str(Path(whitelist).absolute())

    if blacklist:
        blacklist = str(Path(blacklist).absolute())

    if collapsed_contigs:
        collapsed_contigs = str(Path(collapsed_contigs).absolute())
        collapsed_rescued_contigs = f"{str(Path.cwd())}/{outdir}/3.hyperpartition/collapsed.rescue.contigs.list"

    _bind_pipeline_reference(fasta_path, outdir)
    os.chdir(outdir)
    output_dir = Path.cwd().absolute()

    try:
        Path(fasta).symlink_to(fasta_path)
    except FileExistsError:
        pass
    _append_command_script(
        "input.cmd.sh", ["ln", "-sfn", fasta_path, fasta], output_dir
    )

    def safe_remove(target):
        target_str = str(target)
        try:
            if not os.path.lexists(target_str):
                return
            
            if os.path.islink(target_str) or os.path.isfile(target_str):
                os.unlink(target_str)
            elif os.path.isdir(target_str):
                shutil.rmtree(target_str, ignore_errors=True)
        except Exception:
            pass
    
    mapper_dir = Path("0.mapper")
    mapper_dir.mkdir(exist_ok=True)
    Path("logs").mkdir(exist_ok=True)
    Path(f"{mapper_dir}/logs").mkdir(exist_ok=True, parents=True)

    
    for source, target_name in ((selected_paf, "input.paf.gz"),
                                (selected_porec, pipeline_porec_name),
                                (selected_pairs, "input.pairs.pqs" if selected_pairs and selected_pairs.is_dir()
                                 else "input.pairs.gz")):
        if source is not None:
            _link_pipeline_input(source, target_name)
            _append_command_script(
                "input.cmd.sh", ["ln", "-sfn", str(source), target_name], output_dir
            )

    log_dir = Path("logs")
    log_dir.mkdir(parents=True, exist_ok=True)
    steps = set(steps)

    raw_fasta = fasta

    mode = 'basal' if mode == 'haploid' else mode
    if mode == 'basal':
        skip_steps.add("1")
        allele_table = None
        logger.info("The mode is `haploid`, skip step '1. alleles.'")
    elif mode == "phasing":
        if "1" in steps:
            skip_steps.add("1")
            allele_table = None
            logger.info("The mode is `phasing`, the step '1. alleles' will be intergated into '3. hyperpartion'.")
        else:
            allele_table = None
    
    if mode == "basal_withprune":
        split_length = 'none'
        logger.warning("The mode is `basal_withprune`, the `split_length` is set to `none`. If you want to split contigs, please using the parameters `-n 1:x --mode phasing`")
        
         
    filtered_pairs = None
   
    if ul_data:
        from ..hitig.pipeline import run  as hitig_run
        input_fasta = str(Path(fasta).absolute())
        input_ul_data = str(Path(ul_data).absolute())              
        if not use_existed_hitig:
            Path("0.1.hitig").mkdir(exist_ok=True)
            os.chdir("0.1.hitig")
            _append_command_script(
                "hitig.cmd.sh",
                [
                    "cphasing", "hitig", "pipeline",
                    "-f", input_fasta,
                    "-i", input_ul_data,
                    "-a", "2000",
                    "-q", "2",
                    "-n", "4",
                    "-w", "5000",
                    "-m", "10",
                    "--step-size", "1000",
                    "-ms", "5",
                    "-e", "2000",
                    "-d", "1",
                    "-c", "0.75",
                    "-t", str(threads),
                    "-o", "output",
                    "-s", "1,2,3",
                ],
                output_dir,
            )
            hitig_run(input_fasta, input_ul_data, threads=threads)
           
            os.chdir("..")

            hcr_bed = Path("0.1.hitig/output.hcr_all.bed").absolute()
            # clean_fasta = "hitig/output.cleaned.fasta"
        else:
            logger.warning("Use existed hitig results.")
            hcr_bed = Path("0.1.hitig/output.hcr_all.bed").absolute()
            # clean_fasta = "hitig/output.cleaned.fasta"

        if not is_empty("0.1.hitig/output.breakPos.txt"):
            fasta = "0.1.hitig/output.corrected.fasta"
        # if Path(hcr_bed).exists() and Path(clean_fasta).exists():
        #     fasta = clean_fasta
        # else:
        #     logger.warning("Skipped hitig.")

            

    fasta_prefix = Path(Path(fasta).name).with_suffix("")
    while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
        fasta_prefix = fasta_prefix.with_suffix("")

    contigsizes = f"{fasta_prefix}.contigsizes"
    if (not Path(contigsizes).exists() or is_empty(contigsizes)
            or Path(fasta).stat().st_mtime_ns > Path(contigsizes).stat().st_mtime_ns):
        
        cmd = ["cphasing-rs", "chromsizes", fasta, "-o", contigsizes]
        flag = run_cmd(cmd, log=os.devnull)
        assert flag == 0, "Failed to execute command, please check log."
        _append_command_script("input.cmd.sh", cmd, output_dir)

    # if porec_data:
    #     porec_prefix = str(Path(porec_data[0]).name).replace(".gz", "").rsplit(".", 1)[0]
    #     pairs_prefix = str(Path(porec_data[0]).name).replace(".gz", "").rsplit(".", 1)[0]
    #     paf = f"{porec_prefix}.paf.gz"
    #     pairs = f"{pairs_prefix}.pairs.pqs"
    #     is_pairs2pqs = True
    #     pqs_file = f"{pairs_prefix}.pairs.pqs"
    #     hg_input = f"{porec_prefix}.porec.gz"
    #     hg_flag = ""
    #     porec_table = hg_input
    #     input_param = "--porec"
        
        
    #     if not Path(f"{mapper_dir}/{pairs}").exists() or not Path(f"{mapper_dir}/{porec_table}").exists() and "0" not in skip_steps:
    #         steps.add("0")

    #     if Path(paf).exists():
    #         if is_compressed_table_empty(paf):
    #             logger.info(f"The existing paf `{paf}` is empty, rerun step 0.mapper.")
    #             steps.add("0")
                
    #             os.remove(paf)

    #     if Path(porec_table).exists():
    #         if is_compressed_table_empty(porec_table):
    #             logger.info(f"The existing porec table `{porec_table}` is empty, rerun step 0.alignment.")
    #             steps.add("0")
                
    #             os.remove(porec_table)
    # elif paf:
    #     porec_prefix = paf.replace(".gz", "").rsplit(".", 1)[0]
    #     pairs_prefix = paf.replace(".gz", "").rsplit(".", 1)[0]

    #     expected_porec = f"{porec_prefix}.porec.gz"
    #     expected_pqs = f"{pairs_prefix}.pairs.pqs"
    #     original_porec_path = paf_path.parent / expected_porec
    #     original_pqs_path = paf_path.parent / expected_pqs

    #     if original_porec_path.exists():
    #         try:
    #             Path(expected_porec).symlink_to(original_porec_path)
    #             logger.info(f"Existing porec table found, linked: {expected_porec}")
    #         except FileExistsError:
    #             pass
        
    #     if original_pqs_path.exists():
    #         try:
    #             Path(expected_pqs).symlink_to(original_pqs_path)
    #             logger.info(f"Existing pairs pqs found, linked: {expected_pqs}")
    #         except FileExistsError:
    #             pass

    #     pqs_file = expected_pqs
    #     is_pairs2pqs = True
    #     hg_input = expected_porec
    #     hg_flag = ""
    #     porec_table = hg_input
    #     input_param = "--porec"
    #     skip_steps.add("0")
    #     pairs = pqs_file
    #     if not Path(porec_table).exists():
    #         logger.info(f"Generating porec table from existing paf: {paf}")
    #         cmd = ["cphasing-rs", "paf2concat", paf, "-o", porec_table]
    #         run_cmd(cmd, log=f"logs/paf2concat.log")
        
    
    # elif hic1 and hic2:
    #     pairs_prefix = Path(Path(hic1).stem).with_suffix('')
    #     hic1 = str(Path(hic1).absolute())
    #     hic2 = str(Path(hic2).absolute())
       
    #     while pairs_prefix.suffix in {'.fastq', 'gz', 'fq', '.fq', '.gz', '_R1', '_1', '_2'}:
    #         pairs_prefix = pairs_prefix.with_suffix('')

    #     pairs_prefix = str(pairs_prefix).replace('_R1', '').replace('_1', '')
       
    #     pairs = f"{pairs_prefix}.pairs.pqs"
    #     pqs_file = f"{pairs_prefix}.pairs.pqs"
    #     is_pairs2pqs = False
    #     hg_input = f"{pairs_prefix}.pairs.pqs"
    #     porec_table = None
    #     hg_flag = ""
    #     input_param = "--pairs"

    #     if not Path(f"{mapper_dir}/{pairs}").exists() and not Path(f"{mapper_dir}/{pqs_file}").exists() and "0" not in skip_steps:
    #         steps.add("0")
        
    #     if Path(pqs_file).exists() and not is_compressed_table_empty(pqs_file):
    #         pairs = pqs_file
    #         is_pairs2pqs = True
            

    #     if Path(pairs).exists():
    #         if is_compressed_table_empty(pairs):
    #             logger.info(f"The existing pairs `{pairs}` is empty, rerun step 0.mapper.")
    #             steps.add("0")
    #             shutil.rmtree(pairs)

    # else:
    #     if "0" in steps:
    #         if not paf:
    #             steps = steps - set("0")
    #             if "0" not in skip_steps:
    #                 logger.warning("Mapping step will not be run, because not specified porec data with `-pcd` or hic data with `-hic1` and `-hic2`")
    #     if porec_table:
    #         porec_prefix = porec_table.replace(".gz", "").rsplit(".", 1)[0]
    #         pairs_prefix = porec_table.replace(".gz", "").rsplit(".", 1)[0]
    #         hg_input = porec_table
    #         hg_flag = ""
    #         input_param = "--porec"
    #         if not pairs:
    #             _pqs = Path(f"{porec_prefix}.pairs.pqs")
    #             if _pqs.exists():
    #                 _pairs = _pqs
    #             elif Path(f"{porec_prefix}.pairs.gz").exists():
    #                 _pairs = Path(f"{porec_prefix}.pairs.gz")

    #             else:
    #                 _pairs = None

    #             pairs = _pairs
    #             if use_pairs:
    #                 hg_input = pairs
    #                 hg_flag = "--pairs"
    
    #     else:
    #         if pairs:
    #             pairs_prefix = Path(Path(pairs).name)
    #             while pairs_prefix.suffix in {'.pairs', '.gz', ".pqs"}:
    #                 pairs_prefix = pairs_prefix.with_suffix('')
    #             pairs_prefix = str(pairs_prefix)
    #             hg_input = pairs 
    #             hg_flag = "--pairs"
    #             input_param = hg_flag
    mapper_dir = Path("0.mapper")
    mapper_dir.mkdir(exist_ok=True)
    if not explicit_inputs:
        from ..mapper import mapper_output_prefix
        if porec_data:
            prefix = mapper_output_prefix(porec_data[0])
            selected_paf = (mapper_dir / f"{prefix}.paf.gz").absolute()
            selected_porec = (mapper_dir / f"{prefix}.concat.pqs").absolute()
            selected_pairs = (mapper_dir / f"{prefix}.pairs.pqs").absolute()
        elif hic1 and hic2:
            prefix = mapper_output_prefix(hic1[0], hic=True)
            selected_pairs = (mapper_dir / f"{prefix}.pairs.pqs").absolute()
    if not explicit_inputs and "0" not in skip_steps and "0" in steps:
        if not hic:
            logger.info("""#----------------------------------#
#      Running step 0. mapper      #
#----------------------------------#""")
         
            os.chdir(mapper_dir)
            if porec_data:
                mapper_args = [
                    f"../{fasta}",
                    *porec_data,
                    "-k", mapper_k,
                    "-w", mapper_w,
                    "-q", mapping_quality,
                    "--aligner", aligner,
                    "--mm2-params", mm2_params,
                    "-t", str(threads),
                ]
                if meth_bed:
                    mapper_args.extend(["--meth-bed", meth_bed])
                _append_command_script(
                    "pipeline.cmd.sh", ["cphasing", "mapper", *mapper_args],
                    output_dir,
                )
                try:
                    porec_mapper.main(args=mapper_args, prog_name='mapper')
                except SystemExit as e:
                    exc_info = sys.exc_info()
                    exit_code = e.code
                    if exit_code is None:
                        exit_code = 0
                    
                    if exit_code != 0:
                        raise e
                
            if hic1 and hic2 and not porec_data:
                hic1_args = []
                for h in hic1:
                    hic1_args.extend(["-1", h])
                hic2_args = []
                for h in hic2:
                    hic2_args.extend(["-2", h])
                hic_mapper_args = [
                    "-r", f"../{fasta}", *hic1_args, *hic2_args,
                    "-a", hic_aligner,
                    "-k", hic_mapper_k,
                    "-w", hic_mapper_w,
                    "-q", mapping_quality,
                    "-t", str(threads),
                ]
                _append_command_script(
                    "pipeline.cmd.sh",
                    ["cphasing", "hic", "mapper", *hic_mapper_args],
                    output_dir,
                )
                try:
                    hic_mapper.main(args=hic_mapper_args, prog_name='mapper')
                except SystemExit as e:
                    exc_info = sys.exc_info()
                    exit_code = e.code
                    if exit_code is None:
                        exit_code = 0
                    
                    if exit_code != 0:
                        raise e
                    
            os.chdir("..")

    porec_prefix = pairs_prefix = prepare_prefix = "input"
    selected_paf, selected_porec, selected_pairs = _prepare_pipeline_contacts(
        selected_paf, selected_porec, selected_pairs, contigsizes,
        mapping_quality, threads, output_dir,
    )
    paf = porec_table = None
    if selected_paf is not None:
        _link_pipeline_input(selected_paf, "input.paf.gz")
        _append_command_script("input.cmd.sh", ["ln", "-sfn", str(selected_paf), "input.paf.gz"], output_dir)
        paf = "input.paf.gz"
    if selected_porec is not None:
        pipeline_porec_name = _porec_pipeline_name(selected_porec)
        _link_pipeline_input(selected_porec, pipeline_porec_name)
        _append_command_script("input.cmd.sh", ["ln", "-sfn", str(selected_porec), pipeline_porec_name], output_dir)
        porec_table = pipeline_porec_name
    _link_pipeline_input(selected_pairs, "input.pairs.pqs")
    _append_command_script("input.cmd.sh", ["ln", "-sfn", str(selected_pairs), "input.pairs.pqs"], output_dir)
    pairs = pqs_file = "input.pairs.pqs"
    is_pairs2pqs = True
    hg_input = pairs if use_pairs or porec_table is None else porec_table

    resume_options["mode"] = mode
    if hcr_bed:
        resume_options["hcr_bed"] = signature(hcr_bed)
    specs = pipeline_specs(resume_options, fasta, (selected_paf, selected_porec, selected_pairs), __version__)
    requested = steps - skip_steps
    for stage in ("0.2", "filter", "0.3"):
        if specs[stage]["config"]["enabled"]:
            requested.add(stage)
    resume = PipelineResume(output_dir, specs, requested, skip_steps)
    if "0.3" in resume.dirty:
        for target in ("input.pairs.pqs", "input.concat.pqs"):
            _reset_pipeline_overlay(target)
    steps.update(resume.active - {"filter"})
    if "0.2" in resume.dirty and specs["0.2"]["config"]["enabled"]:
        chimeric_correct, chimeric_corrected = True, False

    corrected = False
    if "0.2" in skip_steps:
        chimeric_correct = False
        chimeric_corrected = True 
    if chimeric_correct or chimeric_corrected:
        resume.begin("0.2")
        logger.info("""#----------------------------------#
#      Running step 0.2 correct    #
#----------------------------------#""")
        from ..chimeric import run as chimeric_run 
        correct_dir = Path("0.2.correct")
        correct_dir.mkdir(exist_ok=True)
        correct_dir = str(correct_dir)
        os.chdir(correct_dir)
        if porec_table:
            corrected_porec = _porec_transform_output(
                f"../{porec_table}", porec_prefix, "corrected"
            )
            if chimeric_corrected:

                corrected_items = (f"{fasta_prefix}.chimeric.contigs.bed",
                                    f"{fasta_prefix}.corrected.fasta", 
                                   f"{pairs_prefix}.corrected.pairs.pqs")
                if not all(map(lambda x: Path(x).exists(), corrected_items)):
                    corrected_items = ()

                
                if corrected_items and not _porec_path_ready(corrected_porec):
                    break_bed, fasta, pairs = corrected_items
                    corrected = True
                    cmd = [
                        "cphasing-rs", "concat-break", f"../{porec_table}",
                        break_bed, "-o", corrected_porec,
                        "--threads", str(threads),
                    ]
                    safe_remove(corrected_porec)
                    flag = run_cmd(cmd, log="logs/porec-break.log")
                    assert flag == 0, "Failed to execute command, please check log."
                    _append_command_script("correct.cmd.sh", cmd, output_dir)
                    porec_table = corrected_porec
                    hg_input = porec_table

                if corrected_items:
                    logger.info("Using exists corrected results.")
                    break_bed, fasta, pairs = corrected_items
                    if is_pairs2pqs:
                        pqs_file = pairs
                    corrected = True
                    porec_table = corrected_porec
                    hg_input = porec_table

            else:
                chimeric_args = [
                    "cphasing", "chimeric", "-f", f"../{fasta}",
                    "-prs", f"../{pairs}", "-q", "0",
                    "-bp", "-o", str(fasta_prefix), "-t", str(threads),
                ]
                if low_memory:
                    chimeric_args.append("--low-memory")
                _append_command_script("correct.cmd.sh", chimeric_args, output_dir)
                corrected_items = chimeric_run(f"../{fasta}", f"../{pairs}", break_pairs=True, 
                                            outprefix=fasta_prefix, 
                                            low_memory=low_memory, threads=threads)
                
                if corrected_items:
                    corrected = True
                    break_bed, fasta, pairs = corrected_items
                    if is_pairs2pqs:
                        pqs_file = pairs
                    cmd = [
                        "cphasing-rs", "concat-break", f"../{porec_table}",
                        break_bed, "-o", corrected_porec,
                        "--threads", str(threads),
                    ]
                    safe_remove(corrected_porec)
                    flag = run_cmd(cmd, log="logs/porec-break.log")
                    assert flag == 0, "Failed to execute command, please check log."
                    _append_command_script("correct.cmd.sh", cmd, output_dir)
                    porec_table = corrected_porec
                    hg_input = porec_table

            fasta_prefix = Path(fasta).with_suffix("")
            while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
                fasta_prefix = fasta_prefix.with_suffix("")

            pairs_prefix = Path(Path(pairs).stem).with_suffix('')
            while pairs_prefix.suffix in {'.pairs', '.gz', '.pqs'}:
                pairs_prefix = pairs_prefix.with_suffix('')
            
            porec_prefix = Path(Path(porec_table).stem).with_suffix('')
            while porec_prefix.suffix in {'.porec', '.gz'}:
                porec_prefix = porec_prefix.with_suffix('')

        elif pairs:
            if chimeric_corrected:
                if is_pairs2pqs:
                    corrected_items = (f"{fasta_prefix}.chimeric.contigs.bed",
                                        f"{fasta_prefix}.corrected.fasta", 
                                        f"{pairs_prefix}.corrected.pairs.pqs")
                else:
                    corrected_items = (f"{fasta_prefix}.chimeric.contigs.bed",
                                        f"{fasta_prefix}.corrected.fasta", 
                                        f"{pairs_prefix}.corrected.pairs.gz")
                if not all(map(lambda x: Path(x).exists(), corrected_items)):
                    corrected_items = ()
                    logger.warning("The corrected files are not exists, please specify `--chimeric-correct`.")
                else:
                    logger.info("Using exists corrected results.")
                
            else:
                chimeric_args = [
                    "cphasing", "chimeric", "-f", f"../{fasta}",
                    "-prs", f"../{pairs}", "-q", "1",
                    "-bp", "-o", str(fasta_prefix), "-t", str(threads),
                ]
                if low_memory:
                    chimeric_args.append("--low-memory")
                _append_command_script("correct.cmd.sh", chimeric_args, output_dir)
                corrected_items = chimeric_run(f"../{fasta}", f"../{pairs}", break_pairs=True, 
                                                outprefix=fasta_prefix, min_mapq=1,
                                                low_memory=low_memory, threads=threads)
            
            if corrected_items:
                break_bed, fasta, pairs = corrected_items
                corrected = True
                hg_input = pairs
                # pqs_file = f"{pairs_prefix}.corrected.pairs.pqs"
                fasta_prefix = Path(Path(fasta).name).with_suffix("")
                while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
                    fasta_prefix = fasta_prefix.with_suffix("")

                pairs_prefix = Path(Path(pairs).stem).with_suffix('')
                while pairs_prefix.suffix in {'.pairs', '.gz', '.pqs'}:
                    pairs_prefix = pairs_prefix.with_suffix('')
        
        
        os.chdir("..")
        
        if corrected:
            if porec_table:
                target_porec = _porec_pipeline_name(Path(correct_dir) / porec_table)
                safe_remove("input.porec.gz")
                safe_remove("input.concat.pqs")
                run_cmd(["ln", "-sfn", f"{correct_dir}/{porec_table}", target_porec])
                _append_command_script(
                    Path(correct_dir) / "correct.cmd.sh",
                    ["ln", "-sfn", porec_table, f"../{target_porec}"],
                    output_dir,
                )
                porec_table = target_porec
                pipeline_porec_name = porec_table
                hg_input = porec_table

            if pairs:
                target_pairs = "input.pairs.pqs" if pairs.endswith(".pqs") else "input.pairs.gz"
                run_cmd(["ln", "-sfn", f"{correct_dir}/{pairs}", target_pairs])
                _append_command_script(
                    Path(correct_dir) / "correct.cmd.sh",
                    ["ln", "-sfn", pairs, f"../{target_pairs}"],
                    output_dir,
                )
                pairs = target_pairs
                if is_pairs2pqs: 
                    pqs_file = pairs
                
            if fasta:
                run_cmd(["ln", "-sfn", f"{correct_dir}/{fasta}", "input.corrected.fasta"])
                _append_command_script(
                    Path(correct_dir) / "correct.cmd.sh",
                    ["ln", "-sfn", fasta, "../input.corrected.fasta"],
                    output_dir,
                )
                fasta = "input.corrected.fasta"

            contigsizes = f"{fasta_prefix}.contigsizes"
            if "0.2" in resume.dirty:
                resume.archive(contigsizes)
            if not Path(contigsizes).exists() or is_empty(contigsizes):
                cmd = ["cphasing-rs", "chromsizes", fasta, "-o", contigsizes]
                flag = run_cmd(cmd, log=os.devnull)
                assert flag == 0, "Failed to execute command, please check log."
                _append_command_script("input.cmd.sh", cmd, output_dir)
            
            fasta_path = Path(fasta).absolute()
        else:
            pass
            # logger.info(f"Do not need correct, removed `{correct_dir}`")
            # shutil.rmtree(correct_dir)
    
    if chimeric_correct or chimeric_corrected:
        correction_outputs = [Path(correct_dir)]
        if corrected:
            correction_outputs = [Path(fasta).resolve(), Path(pairs).resolve()]
            if porec_table:
                correction_outputs.append(Path(porec_table).resolve())
        resume.finish("0.2", correction_outputs)
    if specs["filter"]["config"]["enabled"]:
        resume.begin("filter")

    ## filtered contig by min length
    filtered_contig_by_min_length = False
    if filtered_contig_by_min_length:
        cmd = f"seqkit seq -m {min_length} {fasta} 2>/dev/null > ml{min_length}.{fasta}"
        flag = os.system(cmd)
        assert flag == 0, "Failed to execute command, please check log."

        fasta = f"ml{min_length}.{fasta}"
        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
            fasta_prefix = fasta_prefix.with_suffix("")
        
        contigsizes = f"{fasta_prefix}.contigsizes"
        if not Path(contigsizes).exists() or is_empty(contigsizes):
            cmd = ["cphasing-rs", "chromsizes", fasta, "-o", contigsizes]
            flag = run_cmd(cmd, log=os.devnull)
            assert flag == 0, "Failed to execute command, please check log."
            _append_command_script("input.cmd.sh", cmd, output_dir)


    if Nx < 100 and Nx > 0:
        contigsizes_df = read_chrom_sizes(contigsizes)
        min_length = calculate_Nx_from_contigsizes(contigsizes_df, Nx)
        retain_contigs = contigsizes_df[contigsizes_df['length'] > min_length]
        retain_contigs = retain_contigs.index.tolist()
        
        if whitelist:
            whitelist_contigs = set(i.strip().split()[0] for i in open(whitelist) if i.strip())
            whitelist_contigs = set(retain_contigs).intersection(whitelist_contigs)
        else:
            whitelist_contigs = retain_contigs

        whitelist = f"N{Nx}.contigs.list"
        with open(whitelist, 'w') as out:
            out.write("\n".join(whitelist_contigs))
        logger.info(f"Filter `{len(contigsizes_df) - len(retain_contigs)}` contig which length < {min_length} (N{Nx})")


    if whitelist or blacklist:
        filtered_fasta = f"{fasta_prefix}.filtered.fasta"
        if "filter" in resume.dirty:
            resume.archive(filtered_fasta)
        if not Path(filtered_fasta).exists() or is_file_changed(fasta):
            logger.info(f"Generating filtered FASTA based on whitelist/blacklist: `{filtered_fasta}`")
            filter_cmd = ["seqkit", "grep"]
            if whitelist:
                filter_cmd.extend(["-f", str(whitelist)])
            if blacklist:
                filter_cmd.extend(["-v", "-f", str(blacklist)])
            
            filter_cmd.extend([fasta, "-o", filtered_fasta])
            
            flag = run_cmd(filter_cmd, log=os.devnull)
            assert flag == 0, "Failed to filter FASTA using seqkit."
            _append_command_script("input.cmd.sh", filter_cmd, output_dir)
        
        fasta = filtered_fasta
        fasta_path = Path(fasta).absolute()
        
        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
            fasta_prefix = fasta_prefix.with_suffix("")

        contigsizes = f"{fasta_prefix}.contigsizes"
        cmd = ["cphasing-rs", "chromsizes", fasta, "-o", contigsizes]
        flag = run_cmd(cmd, log=os.devnull)
        assert flag == 0, "Failed to update chromsizes for the filtered FASTA."
        _append_command_script("input.cmd.sh", cmd, output_dir)


    if specs["filter"]["config"]["enabled"]:
        resume.finish("filter", [fasta, contigsizes])

    hcr_wrkdir = "0.3.hcr"
    if hcr_flag and "0.3":
        steps.add("0.3")
    if (collapsed_rescue or "0.3" in steps) and "0.3" not in skip_steps:
        resume.begin("0.3")
        logger.info("""#----------------------------------#
#      Running step 0.3 hcr        #
#----------------------------------#""")
        Path(hcr_wrkdir).mkdir(exist_ok=True)
        os.chdir(hcr_wrkdir)
        Path("logs").mkdir(exist_ok=True)   
        with open("hcr.cmd.sh", 'w') as _out_sh:
            _out_sh.write(f"#!/bin/bash\n")
            _out_sh.write(command_script_preamble())
              
        os.chmod("hcr.cmd.sh", 0o755)

        if hcr_flag or collapsed_rescue or collapsed_contigs:
            run_hcr = hcr_flag or (not gfa)
            if run_hcr:
                hcr_invert_string = "-v" if hcr_invert else ""
                init_args = []
                hcr_pairs_link = None
                current_pattern = pattern

                if paf and not corrected:
                    init_args = ["-paf", f"../{paf}"]
                    current_pattern = None 
                elif pairs and not corrected and Path(f"../2.prepare/input.{hcr_bs}.depth").exists():
                    init_args = ["-prs", f"../2.prepare/input.{hcr_bs}.depth"]
                else:
                    real_pairs = str(Path(f"../{pairs}").resolve())
                    run_cmd(["ln", "-sfn", real_pairs, pairs])
                    hcr_pairs_link = ["ln", "-sfn", real_pairs, pairs]
                    init_args = ["-prs", pairs]
                                
        
                hcr_args = init_args + [
                    "-cs", f"../{contigsizes}",
                    "-f", f"../{fasta}",
                    "-u", hcr_upper,
                    "-l", hcr_lower,
                    "-cr", collapsed_contig_ratio,
                    "-bs", hcr_bs
                ]

                
                if hcr_invert_string:
                    hcr_args.append(hcr_invert_string)
                if hcr_bed:
                    hcr_args.extend(["-b", f"{hcr_bed}"])

                hcr_args.extend(["-p", current_pattern])


                with open("hcr.cmd.sh", 'w') as _out_sh:
                    _out_sh.write("#!/bin/bash\n")
                    _out_sh.write(command_script_preamble())
                    if hcr_pairs_link:
                        portable_hcr_pairs_link = _portable_script_arguments(
                            hcr_pairs_link, output_dir, Path.cwd()
                        )
                        _out_sh.write(shlex.join(map(str, portable_hcr_pairs_link)))
                        _out_sh.write("\n")
                    _out_sh.write("cphasing hcr \\")
                    _out_sh.write("\n")
                    _hcr_args = []
                    skip_next = False
                    for i in range(len(hcr_args)):
                        if skip_next:
                            skip_next = False
                            continue
                        
                        if i + 1 < len(hcr_args) and hcr_args[i+1] is None:
                            skip_next = True
                            continue
                        
                        if hcr_args[i] is not None:
                            _hcr_args.append(str(hcr_args[i]))
            
                    portable_hcr_args = _portable_script_arguments(
                        _hcr_args, output_dir, Path.cwd()
                    )
                    _out_sh.write(" ".join(pretty_cmd(map(str, portable_hcr_args))))
                    _out_sh.write("\n")

          
                try:
                    hcr.main(args=hcr_args, prog_name="hcr")

                except SystemExit as e:
                    exc_info = sys.exc_info()
                    exit_code = e.code
                    if exit_code is None:
                        exit_code = 0
                    
                    if exit_code != 0:
                        raise e
                    
                hcr_bed = str(Path(f"input.{hcr_bs}.hcr.bed").absolute())


            if gfa and not collapsed_contigs and not disable_gfa_collapsed:
                from_gfa_args = [f"{gfa}"]
                if corrected:
                    try:
                        from_gfa_args.extend(
                            ["--chimeric-bed", f"../0.2.correct/{break_bed}"]
                        )
                    except UnboundLocalError:
                        pass
                with open("hcr.cmd.sh", 'a') as _out_sh:
                    _out_sh.write("\n")
                    _out_sh.write("cphasing collapse from-gfa \\")
                    portable_from_gfa_args = _portable_script_arguments(
                        from_gfa_args, output_dir, Path.cwd()
                    )
                    _out_sh.write(" ".join(map(str, portable_from_gfa_args)))
                    _out_sh.write("\n")
                    _out_sh.write("\n")

                
                try:
                    collapsed_from_gfa.main(
                        args=from_gfa_args, prog_name="collapsed_from_gfa"
                    )
                except SystemExit as e:
                    exc_info = sys.exc_info()
                    exit_code = e.code
                    if exit_code is None:
                        exit_code = 0
                    
                    if exit_code != 0:
                        raise e
                

            if collapsed_rescue or collapsed_contigs:
                
                if collapsed_contigs is None:
                    collapsed_contigs = str(Path("contigs.collapsed.contig.list").absolute())
                    collapsed_dup_contigs = str(Path("contigs.collapsed.dup.contig.list").absolute())
                else:
                    collapsed_contigs = str(Path(collapsed_contigs).absolute())
                    collapsed_dup_contigs = str(Path("contigs.collapsed.dup.contig.list").absolute())
                    df = pd.read_csv(collapsed_contigs, header=None, sep="\t")
                    with open(collapsed_dup_contigs, 'w') as out:
                        for idx, row in df.iterrows():
                            contig = row[0]
                            cn = round(row[2])
                            if cn > 2:
                                for i in range(2, cn+1):
                                    out.write(f"{contig}\t{contig}_d{i}\n")


                if Path(collapsed_dup_contigs).exists() and Path(collapsed_dup_contigs).stat().st_size > 0:
                    if porec_table:
                        porec_source = f"../{porec_table}"
                        if _supports_cn_info(porec_source):
                            _ensure_private_pqs_cn_info(porec_source)
                            _append_command_script(
                                "hcr.cmd.sh",
                                _private_pqs_cn_info_command(porec_source),
                                output_dir,
                            )
                            porec_dup_cmd = [
                                "cphasing-rs", "concat-dup", porec_source,
                                collapsed_dup_contigs,
                                "--threads", str(threads),
                            ]
                            with open("hcr.cmd.sh", 'a') as _out_sh:
                                portable_porec_dup_args = _portable_script_arguments(
                                    porec_dup_cmd,
                                    output_dir, Path.cwd(),
                                )
                                _out_sh.write(" ".join(map(str, portable_porec_dup_args)))
                                _out_sh.write("\n")
                            flag = run_cmd(porec_dup_cmd, log="logs/porec-dup.log")
                            assert flag == 0, "Failed to update porec cn.info, please check log."
                        else:
                            logger.info(
                                "Skipping porec cn.info update for non-PQS input %s; "
                                "copy-number information will be stored in the pairs PQS.",
                                porec_source,
                            )
                    
                    pairs_source = f"../{pairs}"
                    _ensure_private_pqs_cn_info(pairs_source)
                    _append_command_script(
                        "hcr.cmd.sh",
                        _private_pqs_cn_info_command(pairs_source),
                        output_dir,
                    )
                    with open("hcr.cmd.sh", 'a') as _out_sh:
                        portable_pairs_dup_args = _portable_script_arguments(
                            ["cphasing-rs", "pairs-dup", pairs_source,
                             collapsed_dup_contigs, "-t", str(threads)],
                            output_dir, Path.cwd(),
                        )
                        _out_sh.write(" ".join(map(str, portable_pairs_dup_args)))
                        _out_sh.write("\n")

                    cmd = [
                        "cphasing-rs", "pairs-dup", pairs_source,
                        collapsed_dup_contigs, "-t", str(threads),
                    ]
                    flag = run_cmd(cmd, log="logs/pairs-dup.log")
                    assert flag == 0, "Failed to update pairs cn.info, please check log."


        os.chdir("../")
        _pipeline_cn_cache(hcr_wrkdir)
        hcr_outputs = [Path(hcr_wrkdir)]
        if hcr_bed and Path(hcr_bed).exists() and Path(hcr_bed).absolute().is_relative_to(output_dir):
            hcr_outputs.append(Path(hcr_bed).absolute())
        resume.finish("0.3", hcr_outputs)

    elif hcr_flag and "0.3" in skip_steps:
        hcr_bed_path = Path(f"{hcr_wrkdir}/input.{hcr_bs}.hcr.bed")
        if hcr_bed_path.exists():
            hcr_bed = str(hcr_bed_path.absolute())

    if "0.3" in skip_steps and specs["0.3"]["config"]["enabled"]:
        _pipeline_cn_cache(hcr_wrkdir, restore=True)

    try:
        pqs_path = Path("input.pairs.pqs")
        
        if _is_pairs_pqs(pqs_path):
            logger.info(f"Using existing PQS file: {pqs_path}")
            is_pairs2pqs = True
            pqs_file = pairs = str(pqs_path)
            if not porec_table or use_pairs:
                hg_input = pqs_file
                hg_flag = "--pairs"
        else:
            if pairs and Path(pairs).exists():
                _pairs = Pairs2(pairs)
                if _pairs.is_pairs():
                    if not pqs_path.exists() or is_file_changed(str(pairs)):
                        logger.info("Converting pairs or pairs.gz to pairs.pqs ...")
                        args = [str(pairs), "-t", str(threads), "-o", str(pqs_path)]
                        try:
                            pairs2pqs.main(args=args, prog_name='pairs2pqs')
                        except SystemExit as e:
                            if e.code != 0:
                                raise e
                        _append_command_script(
                            "input.cmd.sh", ["cphasing", "pairs2pqs", *args],
                            output_dir,
                        )
                    
                    is_pairs2pqs = True
                    pqs_file = pairs = str(pqs_path)
                    
                    if not porec_table or use_pairs:
                        hg_input = pqs_file
                        hg_flag = "--pairs"
    except IsNotPairs:
        pass

    prepare_input = pairs or "input.pairs.pqs"

    alleles_dir = str("1.alleles")
    
    genomesize = read_chrom_sizes(contigsizes)['length'].sum()
    logger.info(f"Total size of contig-level assembly: {to_humanized3(genomesize)}")
    if "1" not in skip_steps and "1" in steps:
        resume.begin("1")
        logger.info("""
#----------------------------------#
#      Running step 1. alleles     #
#----------------------------------#""")
        Path(alleles_dir).mkdir(exist_ok=True)
        os.chdir(alleles_dir)

        args = ["-f",
                f"../{fasta}",
                "-k",
                alleles_kmer_size,
                "-w",
                alleles_window_size,
                "-m",
                alleles_minimum_similarity,
                "-d",
                alleles_diff_thres,
                "-t",
                threads,
                "-tl",
                alleles_trim_length]
        
        with open('alleles.cmd.sh', 'w') as _out_sh:
            _out_sh.write("#!/bin/bash\n")
            _out_sh.write(command_script_preamble())
            _out_sh.write("cphasing alleles ")
            _out_sh.write(" ".join(map(str, args)))
            _out_sh.write("\n")
        os.chmod('alleles.cmd.sh', 0o755)
        
        try:
            alleles.main(args=args,
                            prog_name='alleles')
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e
        
        os.chdir("../")

    if "1" not in skip_steps and "1" in steps:
        resume.finish("1", [Path(alleles_dir) / f"{fasta_prefix}.allele.table"])

    allele_table_basename = f"{fasta_prefix}.allele.table"
    allele_table = None if mode in {"basal", "hapaware"} else f"{alleles_dir}/{allele_table_basename}" 

    prepare_prefix = Path(Path(prepare_input).name)
    while prepare_prefix.suffix in {".pairs", ".gz", ".pqs"}:
        prepare_prefix = prepare_prefix.with_suffix("")

    prepare_dir = str("2.prepare")
    
    if "2" not in skip_steps and "2" in steps:
        resume.begin("2")
        logger.info("""
#----------------------------------#
#       Running step 2. prepare    #
#----------------------------------#""")
        Path(prepare_dir).mkdir(exist_ok=True)
        os.chdir(prepare_dir)

        args = [f"../{fasta}",
                f"../{prepare_input}", 
                "-p",
                pattern, 
                "-bs",
                hcr_bs,
                "-q",
                mapping_quality,
                "-t",
                threads,
                "--skip-pairs2contacts"]
        
        with open("prepare.cmd.sh", 'w') as _out_sh:
            _out_sh.write("#!/bin/bash\n")
            _out_sh.write(command_script_preamble())
            _out_sh.write("cphasing prepare ")
            _out_sh.write(" ".join(map(str, args)))
            _out_sh.write("\n")
        
        os.chmod("prepare.cmd.sh", 0o755)
                
        try:
            prepare.main(args=args,
                        prog_name='prepare')
            
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e


        os.chdir("..")
    
    if pattern is None:
        pattern = DEFAULT_PATTERN
    
    pattern = pattern.upper().replace("^", "").replace(",", "_")
    count_re = f"{prepare_dir}/{prepare_prefix}.counts_{pattern}.txt"
    clm = f"{prepare_dir}/{prepare_prefix}.clmb"
    
    
    split_contacts = f"{prepare_dir}/{prepare_prefix}.split.contacts.gz"

    if "2" not in skip_steps and "2" in steps:
        resume.finish("2", [count_re, clm, split_contacts])

    output_cluster = "final.clusters.txt"
    
    hyperpartition_normalize = "-norm" if normalize else None
    enable_misassembly_remove = "--enable-misassembly-remove" if enable_misassembly_remove else None 

        
    if use_pairs or not porec_table:
        hg_input = pairs
        input_param = "--pairs"
        hg_flag = "--pairs"
    else:
        hg_input = porec_table
        input_param = "--porec"
        hg_flag = ""

    hyperpartition_contacts = None
    

    hyperpartition_dir = str("3.hyperpartition")
    collapsed_rescued_contigs = None
    mono_shared_paf = None
    if "3" not in skip_steps and "3" in steps:
        resume.begin("3")
        logger.info("""
#----------------------------------#
#  Running step 3. hyperpartition  #
#----------------------------------#""")
        Path(hyperpartition_dir).mkdir(exist_ok=True)
        os.chdir(hyperpartition_dir)
        _output_cluster = "output.clusters.txt"
        _mode = mode
        _mode = "phasing" if _mode in {"hapaware", "phasing2"} else _mode

        if mono_ref and not disable_mono_prepartition:
            logger.info("Running monoploid-reference prepartition before hyperpartition.")
            first_cluster = _run_mono_prepartition(
                ref=mono_ref,
                query=fasta_path,
                workdir=Path.cwd(),
                aligner=mono_aligner,
                min_mapq=mono_min_mapq,
                min_identity=mono_min_identity,
                force=mono_force,
                threads=threads,
            )
            mono_shared_paf = _find_compatible_mono_paf(
                workdir=Path.cwd(),
                ref=mono_ref,
                query=fasta_path,
                aligner=mono_aligner,
                min_mapq=mono_min_mapq,
                min_identity=mono_min_identity,
            )

        hyperpartition_args = [
                                f"../{hg_input}",
                                f"../{contigsizes}",
                                _output_cluster,
                                input_param,
                                "--mode",
                                _mode,
                                "-e",
                                edge_length,
                                "-sl",
                                split_length,
                                "-c",
                                hyperpartition_contacts,
                                "-r1",
                                resolution1,
                                "-ir1",
                                init_resolution1,
                                "-r2",
                                resolution2,
                                "-ir2",
                                init_resolution2,
                                "-fc",
                                first_cluster,
                                "--exclude-group-to-second",
                                exclude_group_to_second,
                                "--exclude-group-from-first",
                                exclude_group_from_first,
                                "-as",
                                allelic_similarity,
                                "-mao",
                                min_allelic_overlap,
                                "-mw",
                                min_weight,
                                "-mcw",
                                min_cis_weight,
                                "-q1",
                                min_quality1,
                                "-q2",
                                min_quality2,
                                "-mc",
                                min_contacts,
                                "-ml",
                                min_length,
                                "-ms",
                                min_scaffold_length,
                                "-wl",
                                whitelist,
                                "-t",
                                threads,
                                "-n",
                                n,
                            ]
        hyperpartition_args.extend(["--collapsed-edge-factor", str(collapsed_edge_factor)])

        if kprune_norm_method != "auto":
            hyperpartition_args.extend(["-knm", kprune_norm_method])
            if kprune_norm_method == "re":
                logger.info(f"Using `re` kprune norm method.")
                hyperpartition_args.extend(["-cr", f"../{count_re}"])

        if first_cluster:
            if allelic_positive_factor != 1.0:
                logger.info(
                    "Setting `-apf` to 1.0 because a first-cluster table was provided."
                )
            allelic_positive_factor = 1.0

        if allelic_factor != -1:
            hyperpartition_args.extend(["-af", allelic_factor])
        
        if contact_only_first_round:
            hyperpartition_args.append("--contact-only-first-round")

        if disable_merge_in_first:
            hyperpartition_args.append("--disable-merge-in-first")
        
        if disable_merge_use_allele:
            hyperpartition_args.append("--disable-merge-use-allele")
        
        if allelic_positive_factor:
            hyperpartition_args.extend(["-apf", str(allelic_positive_factor)])
            
        if enable_misassembly_remove:
            hyperpartition_args.append(enable_misassembly_remove)
        if disable_recluster_by_linkage:
            hyperpartition_args.append("--disable-recluster-by-linkage")
        if refine:
            hyperpartition_args.append("--refine")
        if hyperpartition_normalize:
            hyperpartition_args.append(hyperpartition_normalize)

        if blacklist:
            hyperpartition_args.extend(["--blacklist", f"{blacklist}"])
        if collapsed_rescue and collapsed_contigs is None:
            detected_collapsed = Path("../0.3.hcr/contigs.collapsed.contig.list")
            if detected_collapsed.is_file():
                collapsed_contigs = str(detected_collapsed.absolute())
        if defer_collapsed and collapsed_contigs:
            collapsed_table = Path(collapsed_contigs)
            if not collapsed_table.is_file():
                raise ValueError(
                    f"--defer-collapsed could not find {collapsed_table}. "
                    "Run collapsed-contig detection or supply --collapsed-contigs TABLE."
                )
            with collapsed_table.open() as _stream:
                if not any(line.strip() for line in _stream):
                    logger.info("The collapsed-contig table is empty. Continuing with ordinary partitioning.")
                    collapsed_contigs = None
        if defer_collapsed and collapsed_contigs:
            logger.info("Applying the collapsed-contig list %s only to second-round partitioning.", collapsed_contigs)
            hyperpartition_args.extend(["--second-round-blacklist", collapsed_contigs])

        if hcr_bed:
            hyperpartition_args.extend(["--hcr-bed", f"{hcr_bed}"])
            if hcr_invert:
                hyperpartition_args.append("--hcr-invert")

        if mode == "phasing":
            hyperpartition_args.extend(["-f", fasta_path])
            hyperpartition_args.extend(["--alleles-k", alleles_kmer_size, 
                                        "--alleles-w", alleles_window_size,
                                        "--alleles-minimum-similarity", alleles_minimum_similarity,
                                        "--alleles-diff-thres", alleles_diff_thres,
                                        "--alleles-trim-length", alleles_trim_length])

        else:
            hyperpartition_args.extend(["-at",
                         f"../{allele_table}" if allele_table else None,])
        
        if cluster_method != CLUSTER_METHOD:
            hyperpartition_args.extend(["-cm", cluster_method])

        if output_hg:
            hyperpartition_args.extend(["--output-hg"])
            
        with open("hyperpartition.cmd.sh", 'w') as _out_sh:
            _out_sh.write("#!/bin/bash\n")
            _out_sh.write(command_script_preamble())
            if mono_ref and not disable_mono_prepartition:
                _out_sh.write("bash mono-reference-prepartition.cmd.sh\n")
            _out_sh.write('cphasing hyperpartition \\\n    ')
            _hyperpartition_args = []
            remove_index = []
            for i in range(4, len(hyperpartition_args), 2):
                try:
                    if hyperpartition_args[i+1] is None:
                        remove_index.append(i)
                        remove_index.append(i+1)
                except IndexError:
                    continue
            
            for i, j in enumerate(hyperpartition_args):
                if i not in remove_index:
                    _hyperpartition_args.append(j)

            portable_hyperpartition_args = _portable_script_arguments(
                _hyperpartition_args, output_dir, Path.cwd()
            )
            _out_sh.write(
                " ".join(pretty_cmd(map(str, portable_hyperpartition_args)))
            )
            _out_sh.write("\n")

        os.chmod("hyperpartition.cmd.sh", 0o755)

        try:
            hyperpartition.main(args=hyperpartition_args,
                            prog_name='hyperpartition')
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e


        if collapsed_contigs:
            _fp = Path(fasta_path).name
            while Path(_fp).suffix in {".fasta", ".gz", ".fa"}:
                _fp = Path(_fp).stem
            if mode == "phasing":
                actual_allele_table = f"{_fp}.allele.table" 
            elif mode == "base_withprune":
                actual_allele_table = f"{_fp}.allele.table" if allele_table else None
            else:
                actual_allele_table = None
            
            rescue_contact_input, rescue_contact_param = (
                _collapsed_rescue_contact_input(hg_input, input_param)
            )
            collapsed_rescue_args = [
                rescue_contact_input,
                f"../{contigsizes}",
                _output_cluster,
                collapsed_contigs,
                *_collapsed_rescue_limit_args(_n, joint_rescue),
                "-at", actual_allele_table,
                "-mw", str(min_weight),
                "-q",  str(min_quality2),
                "-mcw", str(min_cis_weight),
                "-mc", str(min_contacts),
                "-as", str(allelic_similarity),
                "-t", str(threads),
                rescue_contact_param,
                "--use-cn",
            ]

            if disable_conflict_check:
                collapsed_rescue_args.append("--disable-conflict-check")

            collapsed_rescue_args.append("--joint-rescue" if joint_rescue else "--no-joint-rescue")
            collapsed_rescue_args.append("--rescue-reassign" if rescue_reassign else "--no-rescue-reassign")
            if joint_rescue_evidence:
                collapsed_rescue_args.extend(["--joint-rescue-evidence", joint_rescue_evidence])
            if Path("first.clusters.txt").is_file():
                collapsed_rescue_args.extend(["--first-clusters", "first.clusters.txt"])

            if cn_offset:
                collapsed_rescue_args.extend(["--cn-offset", str(cn_offset)])
            logger.info("Rescuing collapsed contigs ...")

            with open("hyperpartition.cmd.sh", 'a') as _out_sh:
                _out_sh.write("\n")
                _out_sh.write("cphasing collapse rescue \\\n    ")
                _collapsed_rescue_args = []
                remove_index = []
                for i in range(4, len(collapsed_rescue_args), 2):
                    try:
                        if collapsed_rescue_args[i+1] is None:
                            remove_index.append(i)
                            remove_index.append(i+1)
                    except IndexError:
                        continue
                for i, j in enumerate(collapsed_rescue_args):
                    if i not in remove_index:
                        _collapsed_rescue_args.append(j)
                
                portable_collapsed_rescue_args = _portable_script_arguments(
                    _collapsed_rescue_args, output_dir, Path.cwd()
                )
                _out_sh.write(
                    " ".join(
                        pretty_cmd(map(str, portable_collapsed_rescue_args))
                    )
                )
                _out_sh.write("\n")

            try:
                collapsed_rescue_cli.main(args=collapsed_rescue_args,
                                      prog_name="rescue")
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0
                
                if exit_code != 0:
                    raise e
            
            _output_cluster = "collapsed.rescue.clusters.txt"

            collapsed_rescued_contigs = str(Path("collapsed.rescue.contigs.list").absolute())


        if Path(_output_cluster).exists():
            logger.info(f"Renaming `{_output_cluster}` to `final.clusters.txt` ...")
            shutil.copy(_output_cluster, "final.clusters.txt")
            with open("hyperpartition.cmd.sh", 'a') as _out_sh:
                _out_sh.write("\n")
                _out_sh.write(f"cp {_output_cluster} final.clusters.txt\n")
            output_cluster = "final.clusters.txt"

        os.chdir("../")

    if "3" not in skip_steps and "3" in steps:
        resume.finish("3", [Path(hyperpartition_dir) / output_cluster])

    scaffolding_agp = "groups.scaffolding.agp"
    out_agp = scaffolding_agp
    generated_corrected_agp = out_agp.replace(".agp", ".corrected.agp")
    generated_corrected_stat = f"{generated_corrected_agp}.stat"
    corrected_agp = "groups.corrected.agp"
    corrected_stat = f"{corrected_agp}.stat"
    reassemble_agp = "groups.reassemble.agp"
    dup_agp = "groups.dup.agp"
    current_agp = None

    scaffolding_dir = str("4.scaffolding")
    step4_active = "4" not in skip_steps and "4" in steps
    if step4_active:
        resume.begin("4")
    gfa_block_scaffolding = bool(
        gfa
        and not disable_gfa_scaffolding
        and scaffolding_method in (
            "fast", "haphic", "haphic_fast", "precision", "allhic"
        )
    )

    reference_guided_scaffolding = bool(
        mono_ref and step4_active and not disable_mono_guided_scaffolding
    )
    reference_guided_finalization = _uses_post_scaffolding_reference_guidance(
        mono_ref, step4_active, disable_mono_rename
    )
    if reference_guided_scaffolding:
        if scaffolding_method == "cphasing":
            raise ValueError(
                "Mono-reference guided scaffolding currently supports the "
                "precision, allhic, and fast scaffolding methods."
            )
        if mono_shared_paf is None and not mono_force:
            mono_shared_paf = _find_compatible_mono_paf(
                workdir=hyperpartition_dir,
                ref=mono_ref,
                query=fasta_path,
                aligner=mono_aligner,
                min_mapq=mono_min_mapq,
                min_identity=mono_min_identity,
            )
        if mono_shared_paf is None:
            logger.info(
                "Generating mono-reference alignment for scaffold tour initialization."
            )
            mono_shared_paf = _run_mono_alignment(
                ref=mono_ref,
                query=fasta_path,
                workdir=hyperpartition_dir,
                aligner=mono_aligner,
                min_mapq=mono_min_mapq,
                min_identity=mono_min_identity,
                force=mono_force,
                threads=threads,
            )

    if step4_active:
        logger.info("""
#----------------------------------#
#    Running step 4. scaffolding   #
#----------------------------------#""")
        Path(scaffolding_dir).mkdir(exist_ok=True)
        os.chdir(scaffolding_dir)
        if mode == "phasing":
            _fp = Path(fasta_path).name
            while Path(_fp).suffix in {".fasta", ".gz", ".fa"}:
                _fp = Path(_fp).stem
            allele_table = f"{hyperpartition_dir}/{_fp}.allele.table"
        if corrected:
            args = [
                f"../{hyperpartition_dir}/{output_cluster}",
                f"../{count_re}",
                "--clm",
                f"../{clm}",
                "-sc",
                f"../{split_contacts}",
                "-f",
                f"../{raw_fasta}",
                "-t",
                threads,
                "-o",
                out_agp,
                "-m",
                scaffolding_method,
                "--corrected"]

        else:
            args=[
                f"../{hyperpartition_dir}/{output_cluster}",
                f"../{count_re}",
                "--clm",
                f"../{clm}",
                "-sc",
                f"../{split_contacts}",
                "-f",
                f"../{fasta}",
                "-t",
                threads,
                "-o",
                out_agp,
                "-m",
                scaffolding_method]

        if refine_inversions:
            args.extend([
                "--refine-inversions", "--inversion-contacts", str(Path("..") / pairs),
                "--inversion-min-mapq", str(mapping_quality),
            ])

        if allele_table:
            args.extend(["-at",
                        f"../{allele_table}"])

        if gfa_block_scaffolding:
            args.extend([
                "--gfa", gfa,
                "--gfa-min-contact-count", str(gfa_min_contact_count),
                "--gfa-min-best-buddy", str(gfa_min_best_buddy),
            ])
            if corrected:
                try:
                    args.extend(
                        ["--gfa-chimeric-bed", f"../0.2.correct/{break_bed}"]
                    )
                except UnboundLocalError:
                    pass

        # The pipeline publishes one FASTA from the final AGP after every
        # enabled AGP transformation has completed.
        args.append("--disable-output-fasta")

        if reference_guided_scaffolding and mono_shared_paf:
            args.extend([
                "--ref-guided-paf", str(Path(mono_shared_paf).absolute()),
                "--ref-guided-min-mapq", str(mono_min_mapq),
                "--ref-guided-min-identity", str(mono_min_identity),
            ])
            
        if enable_haplotype_cluster:
            args.append("--enable-haplotype-cluster")
            
        with open("scaffolding.cmd.sh", "w") as _out_sh:
            _out_sh.write("#!/bin/bash\n")
            _out_sh.write(command_script_preamble())
            if reference_guided_scaffolding:
                _out_sh.write(
                    f"bash ../{hyperpartition_dir}/mono-reference-alignment.cmd.sh\n"
                )
            _out_sh.write("cphasing scaffolding \\\n    ")
            _scaffolding_args = []
            remove_index = []
            for i in range(4, len(args), 2):
                try:
                    if args[i+1] is None:
                        remove_index.append(i)
                        remove_index.append(i+1)
                except IndexError:
                    continue
            for i, j in enumerate(args):
                if i not in remove_index:
                    _scaffolding_args.append(j)
            portable_scaffolding_args = _portable_script_arguments(
                _scaffolding_args, output_dir, Path.cwd()
            )
            _out_sh.write(
                " ".join(pretty_cmd(map(str, portable_scaffolding_args)))
            )
            _out_sh.write("\n")
        os.chmod("scaffolding.cmd.sh", 0o755)

        args = list(filter(lambda x: x != " ", args))

        try:
            scaffolding.main(args=args,
                            prog_name='scaffolding')
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e

        if corrected:
            _validate_scaffolding_stage_output(
                scaffolding_agp, generated_corrected_agp
            )
            os.replace(generated_corrected_agp, corrected_agp)
            _append_command_script(
                "scaffolding.cmd.sh",
                ["mv", generated_corrected_agp, corrected_agp],
                output_dir,
            )
            if Path(generated_corrected_stat).is_file():
                os.replace(generated_corrected_stat, corrected_stat)
                _append_command_script(
                    "scaffolding.cmd.sh",
                    ["mv", generated_corrected_stat, corrected_stat],
                    output_dir,
                )
            _validate_agp(corrected_agp)
            current_agp = corrected_agp
            if refine_inversions:
                generated_protection = f"{generated_corrected_agp}.inversion.json"
                corrected_protection = f"{corrected_agp}.inversion.json"
                os.replace(generated_protection, corrected_protection)
                _append_command_script(
                    "scaffolding.cmd.sh", ["mv", generated_protection, corrected_protection], output_dir,
                )
        else:
            _validate_scaffolding_stage_output(scaffolding_agp)
            current_agp = scaffolding_agp

        if gfa:
            from ..gfa_cli import reassemble
            logger.info("Reassembling scaffolds based on GFA ...")

            input_args = [current_agp, gfa, "-o", reassemble_agp,
                          "--split-contacts", f"../{split_contacts}",
                          "--contig-sizes", f"../{contigsizes}"]
            if refine_inversions:
                input_args.extend(["--inversion-protection", f"{current_agp}.inversion.json"])
            if corrected:
                try:
                    input_args.extend(["--chimeric-bed", f"../0.2.correct/{break_bed}"])
                except UnboundLocalError:
                    pass

            with open("scaffolding.cmd.sh", 'a') as _out_sh:
                _out_sh.write("\n")
                _out_sh.write("cphasing gfa reassemble \\\n    ")

                portable_input_args = _portable_script_arguments(
                    input_args, output_dir, Path.cwd()
                )
                _out_sh.write(" ".join(pretty_cmd(map(str, portable_input_args), n=2)))
                _out_sh.write("\n")
            try:
                reassemble.main(args=input_args,
                                prog_name='scaffolding')
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0
                
                if exit_code != 0:
                    raise e
            
            _validate_agp(reassemble_agp)
            current_agp = reassemble_agp


        if collapsed_contigs and not is_empty(collapsed_rescued_contigs):
            with open("scaffolding.cmd.sh", 'a') as _out_sh:
                _out_sh.write("\n")
                _out_sh.write("cphasing collapse agp-dup \\\n    ")
                portable_agp_dup_args = _portable_script_arguments(
                    [current_agp, "-o", dup_agp], output_dir, Path.cwd()
                )
                _out_sh.write(
                    " ".join(pretty_cmd(map(str, portable_agp_dup_args), n=2))
                )
                _out_sh.write("\n")
            try:
                agp_dup.main(args=[current_agp,
                                   "-o",
                                   dup_agp,],
                                prog_name='scaffolding')
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0
                
                if exit_code != 0:
                    raise e
                pass

            logger.info("Renamed rescued collapsed contigs to AGP ...")
            _validate_agp(dup_agp)
            # Keep the renamed duplicate AGP as an intermediate artifact only.
            # The public final AGP must retain repeated original component IDs
            # so downstream tools can infer copy number from their occurrence.

        os.chdir("..")

    if binsize == "auto" or binsize is None:
        init_binsize, binsize = recommend_binsize_by_genomesize(genomesize)
        
        logger.info(f"Recommended cool's binsize: `{to_humanized2(init_binsize)}`, heatmap's binsizs: `{to_humanized2(binsize)}`")
    else:
        init_binsize = 10000
        binsize = humanized2numeric(binsize)

    input_agp = "groups.final.agp"
    needs_final_agp = step4_active or any(
        step in steps and step not in skip_steps for step in ("5", "6")
    )
    if not step4_active and needs_final_agp:
        current_agp = _resolve_resume_agp(
            scaffolding_dir,
            corrected=corrected,
            reassembled=bool(gfa),
            duplicated=bool(collapsed_contigs),
        )

    if step4_active and not disable_mono_rename:
        rename_input = Path(scaffolding_dir) / current_agp
        if reference_guided_finalization:
            logger.info(
                "Orienting and ordering final scaffold groups from the "
                "monoploid reference after scaffolding."
            )
            if mono_shared_paf is None and not mono_force:
                mono_shared_paf = _find_compatible_mono_paf(
                    workdir=hyperpartition_dir,
                    ref=mono_ref,
                    query=fasta_path,
                    aligner=mono_aligner,
                    min_mapq=mono_min_mapq,
                    min_identity=mono_min_identity,
                )
            if mono_shared_paf is None:
                mono_shared_paf = _run_mono_alignment(
                    ref=mono_ref,
                    query=fasta_path,
                    workdir=hyperpartition_dir,
                    aligner=mono_aligner,
                    min_mapq=mono_min_mapq,
                    min_identity=mono_min_identity,
                    force=mono_force,
                    threads=threads,
                )
            scaffolding_workdir = output_dir / scaffolding_dir
            orientation_input = os.path.relpath(
                str(rename_input), start=str(scaffolding_workdir)
            )
            orientation_fasta = str(_portable_script_argument(
                Path(fasta).absolute(), output_dir, scaffolding_workdir
            ))
            orientation_paf = str(_portable_script_argument(
                mono_shared_paf, output_dir, scaffolding_workdir
            ))
            orientation_command = [
                "cphasing", "utils", "orient-agp", orientation_input,
                "--ref", str(mono_ref),
                "--fasta", orientation_fasta,
                "--aligner", mono_aligner,
                "--threads", str(threads),
                "--shared-paf", orientation_paf,
                "--min-mapq", str(mono_min_mapq),
                "--min-identity", str(mono_min_identity),
                "--output", "groups.reference.oriented.agp",
            ]
            if mono_force:
                orientation_command.append("--force")
            if not reference_guided_scaffolding:
                _append_command_script(
                    Path(scaffolding_dir) / "scaffolding.cmd.sh",
                    [
                        "bash",
                        f"../{hyperpartition_dir}/mono-reference-alignment.cmd.sh",
                    ],
                    output_dir,
                )
            _append_command_script(
                Path(scaffolding_dir) / "scaffolding.cmd.sh",
                orientation_command,
                output_dir,
            )
            rename_input = Path(_run_mono_agp_orientation(
                ref=mono_ref,
                fasta=Path(fasta).absolute(),
                input_agp=rename_input,
                workdir=scaffolding_dir,
                aligner=mono_aligner,
                force=mono_force,
                threads=threads,
                shared_paf=mono_shared_paf,
                min_mapq=mono_min_mapq,
                min_identity=mono_min_identity,
            ))

        logger.info(
            "Standardizing final scaffold group names after scaffolding."
        )
        scaffolding_workdir = output_dir / scaffolding_dir
        standardize_input = os.path.relpath(
            str(rename_input), start=str(scaffolding_workdir)
        )
        standardize_command = [
            "cphasing", "utils", "standardize-agp", standardize_input,
            "-n", str(n), "-o", "groups.standardized.agp",
        ]
        if reference_guided_finalization:
            standardize_command.append("--use-input-order")
        _append_command_script(
            Path(scaffolding_dir) / "scaffolding.cmd.sh",
            standardize_command,
            output_dir,
        )
        standardized_agp = _run_standard_agp_rename(
            input_agp=rename_input,
            workdir=scaffolding_dir,
            n=n,
            use_input_order=reference_guided_finalization,
        )
        current_agp = Path(standardized_agp).name

    if needs_final_agp:
        final_agp = _publish_agp(
            Path(scaffolding_dir) / current_agp,
            Path(scaffolding_dir) / "groups.final.agp",
        )
        _write_final_agp_stat(final_agp)
        if step4_active:
            _write_final_fasta(
                final_agp,
                Path(fasta).absolute(),
                Path(scaffolding_dir) / "groups.final.asm.fasta",
                threads=threads,
            )
        scaffolding_script = Path(scaffolding_dir) / "scaffolding.cmd.sh"
        if scaffolding_script.is_file():
            _append_command_script(
                scaffolding_script,
                ["cp", "-p", current_agp, "groups.final.agp"],
                output_dir,
            )
            if step4_active:
                _append_command_script(
                    scaffolding_script,
                    [
                        "cphasing", "agp2fasta", "groups.final.agp",
                        f"../{fasta}", "-o", "groups.final.asm.fasta",
                        "--threads", str(threads),
                    ],
                    output_dir,
                )
            _append_command_script(
                scaffolding_script,
                [
                    "cphasing", "utils", "statagp", "groups.final.agp",
                    "-o", "groups.final.agp.stat",
                ],
                output_dir,
            )
        input_agp = Path(final_agp).name

    if step4_active:
        start_dir = Path.cwd()
        try:
            os.chdir(scaffolding_dir)
            generate_to_hic_cmd(
                input_agp,
                f"../{fasta}",
                f"../{pairs}",
                n=n,
            )
        finally:
            os.chdir(start_dir)

        _organize_scaffolding_outputs(
            scaffolding_dir,
            command_script=Path(scaffolding_dir) / "scaffolding.cmd.sh",
        )

    if step4_active:
        resume.finish("4", [Path(scaffolding_dir) / "groups.final.agp",
                            Path(scaffolding_dir) / "groups.final.asm.fasta"])

    plot_mapq = min_quality2
    plot_dir = str("5.plot")
    plot_contact_cool = (
        f"{pairs_prefix}.q{plot_mapq}.{to_humanized2(init_binsize)}.cool"
    )
    plot_chromosome_cool = (
        f"{Path(input_agp).stem}.{pairs_prefix}.q{plot_mapq}."
        f"{to_humanized2(binsize)}.chrom.cool"
    )
    mono_dotplot_paf = None
    if mono_ref:
        paf_candidates = [
            mono_shared_paf,
            Path(hyperpartition_dir) / "mono-reference.paf",
            Path(scaffolding_dir) / "mono_reference_workdir" / f"ref.{mono_aligner}.paf",
        ]
        for candidate in paf_candidates:
            if not candidate:
                continue
            candidate = Path(candidate).absolute()
            if candidate.is_file() and candidate.stat().st_size > 0:
                mono_dotplot_paf = candidate
                break

    if "5" not in skip_steps and "5" in steps:
        resume.begin("5")
        logger.info("""
#----------------------------------#
#      Running step 5. plot        #
#----------------------------------#""")
        Path(plot_dir).mkdir(exist_ok=True)

        os.chdir(plot_dir)
   

        out_small_cool = plot_contact_cool

        if not is_file_changed(f"../{pairs}") and Path(out_small_cool).exists():
            logger.warning(f"`{out_small_cool}` exists, skipped `pairs2cool`.")
        else:
            if filtered_pairs:
                pairs = filtered_pairs
            
            args = [
                    f"../{pairs}",
                    f"../{contigsizes}",
                    out_small_cool,
                    "-q", 
                    plot_mapq,
                    "-bs",
                    init_binsize,
                    "-t",
                    str(threads),
                    ]

            try:
                
                pairs2cool.main(args=args,
                                prog_name='pairs2cool')
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0
                
                if exit_code != 0:
                    raise e

        generate_plot_cmd(f"../{pairs}",
                        f"{pairs_prefix}",
                        f"../{contigsizes}",
                        f"../{scaffolding_dir}/{input_agp}", 
                        plot_mapq, init_binsize,
                        binsize, colormap, 
                        whitered, balance, mode, threads=threads)
        args = [
                "-a",
                f"../{scaffolding_dir}/{input_agp}",
                "-m",
                out_small_cool,
                "-o",
                f"groups.q{plot_mapq}.{to_humanized2(binsize)}.wg.png",
                "-o",
                f"groups.q{plot_mapq}.{to_humanized2(binsize)}.wg.pdf",
                "-bs",
                binsize,
                "-oc",
                ]
        
        if colormap != "redp1_r":
            args.extend(["--colormap", colormap])
        if whitered:
            args.append("--whitered")
        if balance:
            args.append("--balance")

        if mode == "phasing":
            args.extend(["--add-hap-border", "--no-lines"])

        try:
            plot.main(args=args,
                            prog_name='plot')
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e

        if not Path(plot_chromosome_cool).is_file():
            raise FileNotFoundError(
                "Step 5 did not produce the expected chromosome-level "
                f"COOL file: {Path(plot_chromosome_cool).absolute()}"
            )

        if mono_ref and mono_dotplot_paf:
            final_agp_path = Path(f"../{scaffolding_dir}/{input_agp}").absolute()
            dotplot_outputs = [
                "mono-reference.dotplot.png",
                "mono-reference.dotplot.pdf",
            ]
            dotplot_args = [
                str(mono_dotplot_paf),
                str(final_agp_path),
                "--min-mapq", str(mono_min_mapq),
                "--min-identity", str(mono_min_identity),
                "--hap-pattern", r"^(Chr\d+)(?:g\d+)?$",
            ]
            for output in dotplot_outputs:
                dotplot_args.extend(["-o", output])

            with open("plot.cmd.sh", "a") as stream:
                stream.write("\n# Monoploid-reference dotplot\n")
                portable_dotplot_args = _portable_script_arguments(
                    dotplot_args, output_dir, Path.cwd()
                )
                stream.write(
                    shlex.join(
                        ["cphasing", "dotplot", *map(str, portable_dotplot_args)]
                    )
                )
                stream.write("\n")
            os.chmod("plot.cmd.sh", 0o755)

            try:
                dotplot.main(args=dotplot_args, prog_name="dotplot")
            except SystemExit as e:
                exit_code = 0 if e.code is None else e.code
                if exit_code != 0:
                    raise
        elif mono_ref:
            logger.warning(
                "No reusable mono-reference PAF was found; skipping the reference dotplot."
            )

        os.chdir("../")

    if "5" not in skip_steps and "5" in steps:
        resume.finish("5", [Path(plot_dir) / plot_contact_cool,
                            Path(plot_dir) / plot_chromosome_cool])

    if "6" not in skip_steps and "6" in steps:
        resume.begin("6")
        logger.info("""
#----------------------------------#
#    Running step 6. curation      #
#        (only generated cmd)      #
#----------------------------------#""")
        curation_dir = str("6.curation")
        cstudio_depth = _select_cstudio_coverage(
            gfa, hcr_wrkdir, prepare_dir, prepare_prefix, hcr_bs
        )
        Path(curation_dir).mkdir(exist_ok=True)
        os.chdir(curation_dir)

        cstudio_depth = _portable_script_argument(
            cstudio_depth, output_dir, Path.cwd()
        )
        cstudio_gfa = _portable_script_argument(gfa, output_dir, Path.cwd())
        cstudio_reference_paf = _portable_script_argument(
            mono_dotplot_paf, output_dir, Path.cwd()
        )
        cstudio_reference_fasta = _portable_script_argument(
            mono_ref, output_dir, Path.cwd()
        )
        
        cmd_output = generate_curation_cmd(
                        f"{input_agp}",
                        f"../{fasta}",
                        f"../{pairs}",
                        binsize,
                        init_binsize,
                        plot_mapq,
                        scaffolding_dir,
                        plot_dir,
                        n,
                        skip_chromosome_sort=bool(mono_ref),
                        chromosome_cool=(
                            f"../{plot_dir}/{plot_chromosome_cool}"
                        ),
                        contact_cool=f"../{plot_dir}/{plot_contact_cool}",
                        cstudio_contigsizes=f"../{contigsizes}",
                        cstudio_depth=cstudio_depth,
                        cstudio_gfa=cstudio_gfa,
                        cstudio_reference_paf=cstudio_reference_paf,
                        cstudio_reference_fasta=cstudio_reference_fasta,
                    )
        
        logger.info("Output curation command script.")

        os.chdir("..")

    if "6" not in skip_steps and "6" in steps:
        resume.finish("6", [Path(curation_dir) / "curation.JBAT.cmd.sh",
                            Path(curation_dir) / "curation.c-studio.cmd.sh"])

    today = date.today().strftime("%Y-%m-%d")
    end_time = time.time() - start_time
    monitor.join()
    if monitor.memory_buffer:
        peak_memory = max(monitor.memory_buffer) / 1024 / 1024 / 1024
    else:
        peak_memory = 0.0

    columns = shutil.get_terminal_size((80, 20)).columns
    logger.info("\n")
    today = datetime.today().strftime("%Y-%m-%d %H:%M:%S")
    logger.info(f"The pipeline finished in {today}")
    logger.info(f"    Elapsed time: {end_time:.2f} s")
    logger.info(f"    Peak memory: {peak_memory:.2f} Gb")
   
    logger.info("=" * (columns // 2))
    logger.info(f"Results are store in `{outdir}/`")
    
    if ("4" in steps or "5" in steps) and ("4" not in skip_steps or "5" not in skip_steps):
        logger.info("Please check these results:")
    if "4" in steps and "4" not in skip_steps:
        logger.info(f"    {outdir}/4.scaffolding/{input_agp}")
    if "5" in steps and "5" not in skip_steps:
        if corrected:
            logger.info(f"    {outdir}/5.plot/groups.q{plot_mapq}.{to_humanized2(binsize)}.wg.png")
        else:
            logger.info(f"    {outdir}/5.plot/groups.q{plot_mapq}.{to_humanized2(binsize)}.wg.png")
        if mono_dotplot_paf:
            logger.info(f"    {outdir}/5.plot/mono-reference.dotplot.png")


    if "6" in steps and "6" not in skip_steps:
        logger.info("\n")
        logger.info("-" * (columns // 2))
        logger.info("If you want to curate the assembly, please check:")
        logger.info(f"    {outdir}/6.curation/curation.JBAT.cmd.sh")
        logger.info(f"OR:")
        logger.info(f"    {outdir}/6.curation/curation.c-studio.cmd.sh")
