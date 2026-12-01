"""Native backend for the public pairs2cool command."""
import logging
import os
import shlex
import subprocess
from pathlib import Path

import click

from .pqs_validation import validate_pqs
from .utilities import rust_binary_candidate, select_pairs2cool_low_memory, xopen

logger = logging.getLogger("cphasing")


def _has_chromsize_header(pairs):
    with xopen(pairs) as stream:
        for line in stream:
            if line.startswith("#chromsize:"):
                return True
            if line.strip() and not line.startswith("#"):
                break
    return False


def convert_with_rust(pairs, chromsize, outcool, binsize, min_mapq, use_cn,
                      threads, chunk_size=None):
    """Return False when the installed Rust binary lacks the required command."""
    is_pqs = Path(pairs).is_dir()
    if use_cn and not is_pqs:
        raise click.UsageError("--use-cn is only supported for pairs.pqs input")
    binary = rust_binary_candidate()
    if not binary:
        return False
    try:
        probe = subprocess.run([binary, "pairs2cool", "--help"], capture_output=True,
                               text=True, timeout=10)
    except (OSError, subprocess.TimeoutExpired) as error:
        if os.environ.get("CPHASING_RS"):
            raise click.ClickException(f"Cannot run {binary}: {error}") from error
        return False
    help_text = " ".join(probe.stdout.split())
    if (probe.returncode or "Usage: cphasing-rs pairs2cool" not in help_text
            or "Atomically replaces an existing file" not in help_text
            or (use_cn and "--use-cn" not in help_text)
            or (not is_pqs and "--cphasing-text" not in help_text)):
        logger.info("Installed cphasing-rs lacks the required pairs2cool options; using Python.")
        return False

    args = [binary, "pairs2cool", str(pairs), "--bin-size", str(binsize),
            "--threads", str(threads)]
    if is_pqs:
        archive = validate_pqs(pairs, expected_format="pairs")
        if not archive.valid:
            raise click.ClickException(f"Invalid pairs PQS {pairs}: {archive.error}")
        if not archive.with_mapq:
            min_mapq = 0
        if use_cn:
            args.append("--use-cn")
    elif select_pairs2cool_low_memory(pairs, chromsize, binsize, min_mapq):
        # cooler cload uses one-based positions and the external chromosome order.
        args.extend(["--contigsizes", str(chromsize)])
    else:
        # Pairs2 uses header chromosome sizes and floors the original positions.
        args.append("--cphasing-text")
        if not _has_chromsize_header(pairs):
            args.extend(["--contigsizes", str(chromsize)])
    args.extend(["--min-mapq", str(min_mapq)])
    if chunk_size is not None:
        args.extend(["--chunk-size", str(chunk_size)])

    command = [*args, "-o", str(Path(outcool).resolve())]
    logger.info("Running %s", shlex.join(command))
    try:
        subprocess.run(command, check=True, stderr=subprocess.PIPE, text=True)
    except subprocess.CalledProcessError as error:
        raise click.ClickException(f"cphasing-rs pairs2cool failed: {error.stderr.strip()}") from error
    except OSError as error:
        raise click.ClickException(f"Could not generate {outcool}: {error}") from error
    logger.info("Wrote contact matrix to %s", outcool)
    return True
