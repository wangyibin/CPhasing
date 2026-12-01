#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
utility libraries
"""

import logging
import math
import os
import os.path as op
import shutil
import sys
import re
import shlex
import time

import cooler
import numpy as np
import pandas as pd
import polars as pl
import psutil

from Bio import SeqIO 
from collections import OrderedDict
from contextlib import contextmanager
from pathlib import Path, PosixPath

from psutil import Process, NoSuchProcess
from threading import RLock, Thread
from ._threads import configure_polars_threads, PolarsLimitedLokyBackend

logger = logging.getLogger(__name__)

def rust_binary_candidate():
    bundled = Path(__file__).resolve().parent.parent / "bin" / "cphasing-rs"
    return (
        os.environ.get("CPHASING_RS")
        or (str(bundled) if bundled.is_file() else None)
        or shutil.which("cphasing-rs")
    )


## https://joblib.readthedocs.io/en/latest/auto_examples/parallel_generator.html#sphx-glr-auto-examples-parallel-generator-py
class MemoryMonitor(Thread):
    """Monitor the memory usage in MB in a separate thread.

    Note that this class is good enough to highlight the memory profile of
    Parallel in this example, but is not a general purpose profiler fit for
    all cases.
    """
    def __init__(self):
        super().__init__()
        self.stop = False
        self.memory_buffer = []
        self.daemon = True
        self.start()

    def get_memory(self):
        "Get memory of a process and its children."
        p = Process()
        memory = p.memory_info().rss
        for c in p.children():
            memory += c.memory_info().rss
        return memory

    def run(self):
        memory_start = self.get_memory()
        while not self.stop:
            try:
                self.memory_buffer.append(self.get_memory() - memory_start)
            except NoSuchProcess:
                continue 
            time.sleep(0.2)

    def join(self):
        self.stop = True
        super().join()


GIB = 1024 ** 3
AUTO_MEMORY_FRACTION = 0.70
MINIMUM_MEMORY_RESERVE = 2 * GIB
CGROUP_UNLIMITED_THRESHOLD = 1 << 60


def _read_integer(path):
    try:
        value = path.read_text().strip()
    except (OSError, UnicodeError):
        return None
    if value == "max":
        return None
    try:
        value = int(value)
    except ValueError:
        return None
    if value < 0 or value >= CGROUP_UNLIMITED_THRESHOLD:
        return None
    return value


def _cgroup_directories(cgroup_root, proc_cgroup):
    """Yield likely current-process cgroup directories for v2 and v1."""
    entries = []
    try:
        lines = proc_cgroup.read_text().splitlines()
    except (OSError, UnicodeError):
        lines = []

    for line in lines:
        fields = line.split(":", 2)
        if len(fields) != 3:
            continue
        controllers = fields[1].split(",") if fields[1] else []
        relative = Path(fields[2].lstrip("/"))
        if not controllers:
            entries.append((cgroup_root / relative, "v2"))
        elif "memory" in controllers:
            entries.append((cgroup_root / "memory" / relative, "v1"))
            entries.append((cgroup_root / relative, "v1"))

    # In a cgroup namespace, the mount root can already represent the
    # process's cgroup, so retain direct-root fallbacks.
    entries.extend([
        (cgroup_root, "v2"),
        (cgroup_root / "memory", "v1"),
    ])

    seen = set()
    for directory, version in entries:
        key = (str(directory), version)
        if key not in seen:
            seen.add(key)
            yield directory, version


def cgroup_memory_headroom(
        cgroup_root=Path("/sys/fs/cgroup"),
        proc_cgroup=Path("/proc/self/cgroup")):
    """Return remaining bytes in the tightest finite cgroup memory limit."""
    headrooms = []
    for directory, version in _cgroup_directories(
            Path(cgroup_root), Path(proc_cgroup)):
        if version == "v2":
            limit_names = ("memory.max", "memory.high")
            usage_name = "memory.current"
        else:
            limit_names = ("memory.limit_in_bytes",)
            usage_name = "memory.usage_in_bytes"

        limits = [
            value
            for value in (
                _read_integer(directory / name) for name in limit_names
            )
            if value is not None
        ]
        usage = _read_integer(directory / usage_name)
        if limits and usage is not None:
            headrooms.append(max(0, min(limits) - usage))

    return min(headrooms) if headrooms else None


def scheduler_memory_limit(environ=None):
    """Return a Slurm allocation limit in bytes when cgroups are unavailable."""
    environ = os.environ if environ is None else environ
    memory_per_node = environ.get("SLURM_MEM_PER_NODE")
    if memory_per_node:
        try:
            value = int(memory_per_node)
        except ValueError:
            pass
        else:
            return value * 1024 ** 2 if value > 0 else None

    memory_per_cpu = environ.get("SLURM_MEM_PER_CPU")
    cpus_on_node = environ.get("SLURM_CPUS_ON_NODE")
    if memory_per_cpu and cpus_on_node:
        cpu_match = re.match(r"\d+", cpus_on_node)
        try:
            value = int(memory_per_cpu)
        except ValueError:
            return None
        if value > 0 and cpu_match:
            return value * int(cpu_match.group()) * 1024 ** 2
    return None


def effective_available_memory(
        host_available=None,
        cgroup_root=Path("/sys/fs/cgroup"),
        proc_cgroup=Path("/proc/self/cgroup"),
        environ=None):
    """Return effective available bytes and the values used to derive it."""
    if host_available is None:
        host_available = int(psutil.virtual_memory().available)
    cgroup_available = cgroup_memory_headroom(cgroup_root, proc_cgroup)
    scheduler_limit = scheduler_memory_limit(environ)
    limits = [int(host_available)]
    limits.extend(
        value
        for value in (cgroup_available, scheduler_limit)
        if value is not None
    )
    available = min(limits)
    return available, {
        "host_available": int(host_available),
        "cgroup_available": cgroup_available,
        "scheduler_limit": scheduler_limit,
    }


def memory_budget(available):
    """Reserve both 30% and at least 2 GiB outside the fast-mode budget."""
    fractional_budget = int(available * AUTO_MEMORY_FRACTION)
    reserved_budget = max(0, available - MINIMUM_MEMORY_RESERVE)
    return min(fractional_budget, reserved_budget)


def _count_bins(chromsize, binsize):
    bins = 0
    with open(chromsize) as stream:
        for line_number, line in enumerate(stream, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 2:
                raise ValueError(
                    f"Malformed chromosome-size row {line_number}: {line!r}"
                )
            length = int(fields[1])
            bins += (length + binsize - 1) // binsize
    return bins


def _sample_unique_pixel_ratio(files, binsize, min_mapq, sample_rows=300000):
    """Estimate pixel uniqueness from evenly spaced Parquet shards."""
    indexes = sorted({0, len(files) // 2, len(files) - 1})
    rows_per_file = max(1, sample_rows // len(indexes))
    columns = ["chrom1", "pos1", "chrom2", "pos2"]
    if min_mapq > 1:
        columns.append("mapq")

    samples = []
    for index in indexes:
        frame = pl.read_parquet(
            files[index], columns=columns, n_rows=rows_per_file
        )
        if min_mapq > 1:
            frame = frame.filter(pl.col("mapq") >= min_mapq).drop("mapq")
        if frame.height:
            samples.append(frame)

    if not samples:
        return 1.0, 0

    sample = pl.concat(samples, rechunk=False).select(
        pl.col("chrom1"),
        (pl.col("pos1") // binsize).alias("local_bin1"),
        pl.col("chrom2"),
        (pl.col("pos2") // binsize).alias("local_bin2"),
    )
    unique_rows = sample.n_unique(
        subset=["chrom1", "local_bin1", "chrom2", "local_bin2"]
    )
    return unique_rows / sample.height, sample.height


def _evenly_spaced_indexes(length, count):
    if length <= 0:
        return []
    if count <= 1:
        return [0]
    if length <= count:
        return list(range(length))
    return sorted({
        round(index * (length - 1) / (count - 1))
        for index in range(count)
    })


def _estimate_parquet_rows(files, max_metadata_shards=16):
    """Estimate rows without opening every footer of a large sharded PQS."""
    from pyarrow import parquet as pq

    indexes = _evenly_spaced_indexes(len(files), max_metadata_shards)
    sampled_counts = [
        pq.ParquetFile(files[index]).metadata.num_rows for index in indexes
    ]
    if len(indexes) == len(files):
        return sum(sampled_counts), len(indexes), True

    average_rows = sum(sampled_counts) / len(sampled_counts)
    # Allow for uneven MAPQ filtering and a larger final or outlier shard.
    estimated_rows = math.ceil(average_rows * len(files) * 1.15)
    return estimated_rows, len(indexes), False


def _pqs_quality_partition(pairs, min_mapq):
    if min_mapq > 0 and (pairs / "q1").is_dir():
        return "q1"
    return "q0"


def _estimate_pqs_peak_memory(pairs, chromsize, binsize, min_mapq):
    quality = _pqs_quality_partition(pairs, min_mapq)
    target = pairs / quality
    files = sorted(target.glob("*.parquet"))
    if not files:
        raise ValueError(f"No Parquet shards found in {target}")

    compressed_bytes = sum(path.stat().st_size for path in files)
    rows, metadata_shards, rows_exact = _estimate_parquet_rows(files)
    bins = _count_bins(chromsize, binsize)
    try:
        unique_ratio, sampled_rows = _sample_unique_pixel_ratio(
            files, binsize, min_mapq
        )
    except Exception as error:
        logger.debug("Could not sample PQS pixel uniqueness: %s", error)
        unique_ratio, sampled_rows = 1.0, 0

    # A sampled uniqueness ratio generally falls as more shards are combined.
    # Inflating it by 25% keeps the extrapolation deliberately conservative.
    adjusted_ratio = min(1.0, unique_ratio * 1.25)
    unique_pixels = min(rows, math.ceil(rows * adjusted_ratio))
    id_width = 8 if bins >= 2 ** 31 - 1 else 4

    row_working_bytes = rows * (2 * id_width + 8)
    pixel_working_bytes = unique_pixels * (2 * id_width + 48)
    bin_table_bytes = bins * 64
    structural_estimate = (
        GIB + row_working_bytes + pixel_working_bytes + bin_table_bytes
    )

    # Retain the old compressed-size heuristic as a lower bound while the
    # row/pixel model is calibrated against more datasets.
    estimate = math.ceil(
        max(structural_estimate, compressed_bytes * 10) * 1.25
    )
    return estimate, {
        "input_type": "PQS",
        "quality": quality,
        "compressed_bytes": compressed_bytes,
        "rows": rows,
        "rows_exact": rows_exact,
        "metadata_shards": metadata_shards,
        "shards": len(files),
        "bins": bins,
        "sampled_rows": sampled_rows,
        "sample_unique_ratio": unique_ratio,
        "estimated_unique_pixels": unique_pixels,
    }


def _fofn_input_size(path):
    size = 0
    with open(path) as stream:
        for line in stream:
            value = line.strip()
            if value:
                size += Path(value).stat().st_size
    return size


def estimate_pairs2cool_peak_memory(
        pairs, chromsize, binsize, min_mapq, fofn=False):
    """Estimate peak bytes for the global fast-mode aggregation."""
    pairs = Path(pairs)
    if pairs.is_dir():
        try:
            return _estimate_pqs_peak_memory(
                pairs, chromsize, binsize, min_mapq
            )
        except Exception as error:
            quality = _pqs_quality_partition(pairs, min_mapq)
            files = list((pairs / quality).glob("*.parquet"))
            compressed_bytes = sum(path.stat().st_size for path in files)
            logger.warning(
                "Could not inspect PQS metadata (%s); falling back to the "
                "compressed-size memory estimate.",
                error,
            )
            return max(2 * GIB, compressed_bytes * 10), {
                "input_type": "PQS fallback",
                "quality": quality,
                "compressed_bytes": compressed_bytes,
                "shards": len(files),
            }

    input_bytes = _fofn_input_size(pairs) if fofn else pairs.stat().st_size
    return max(2 * GIB, input_bytes * 20), {
        "input_type": "pairs",
        "input_bytes": input_bytes,
    }


def _gib(value):
    return value / GIB


def select_pairs2cool_low_memory(
        pairs, chromsize, binsize, min_mapq,
        requested=None, fofn=False):
    """Resolve explicit or automatic pairs2cool memory mode."""
    if requested is True:
        logger.info("pairs2cool memory mode: forced low-memory.")
        return True
    if requested is False:
        logger.info("pairs2cool memory mode: forced fast.")
        return False

    available, memory_details = effective_available_memory()
    budget = memory_budget(available)
    estimate, input_details = estimate_pairs2cool_peak_memory(
        pairs, chromsize, binsize, min_mapq, fofn=fofn
    )
    low_memory = estimate > budget
    selected = "low-memory" if low_memory else "fast"

    cgroup_available = memory_details["cgroup_available"]
    cgroup_text = (
        "unlimited"
        if cgroup_available is None
        else f"{_gib(cgroup_available):.1f} GiB"
    )
    scheduler_limit = memory_details["scheduler_limit"]
    scheduler_text = (
        "unspecified"
        if scheduler_limit is None
        else f"{_gib(scheduler_limit):.1f} GiB"
    )
    input_text = input_details["input_type"]
    if input_details["input_type"].startswith("PQS"):
        input_text += (
            f" {input_details['quality']}, "
            f"{input_details['shards']} shards"
        )
        if "rows" in input_details:
            approximation = "" if input_details["rows_exact"] else "~"
            input_text += (
                f", {approximation}{input_details['rows']:,} rows "
                f"from {input_details['metadata_shards']} metadata shards"
            )

    logger.info(
        "pairs2cool memory mode: auto -> %s; estimated fast-mode peak "
        "%.1f GiB, safety budget %.1f GiB, effective available %.1f GiB "
        "(host %.1f GiB, cgroup %s, scheduler %s); input: %s.",
        selected,
        _gib(estimate),
        _gib(budget),
        _gib(available),
        _gib(memory_details["host_available"]),
        cgroup_text,
        scheduler_text,
        input_text,
    )
    return low_memory


_COOLER_DTYPE_LOCK = RLock()
_UNSIGNED_DTYPES = (np.uint8, np.uint16, np.uint32, np.uint64)


def smallest_uint_dtype(max_value):
    """Return the smallest unsigned NumPy dtype that can hold ``max_value``."""
    max_value = int(max_value)
    if max_value < 0:
        raise ValueError("Cooler identifiers and coordinates cannot be negative")

    for dtype in _UNSIGNED_DTYPES:
        if max_value <= np.iinfo(dtype).max:
            return np.dtype(dtype)

    raise ValueError(f"Value {max_value} exceeds the uint64 storage range")


def adaptive_storage_dtypes(bins):
    """Choose compact, lossless integer dtypes for a Cooler bin table."""
    if bins.empty:
        raise ValueError("Cannot create a Cooler file from an empty bin table")

    max_bin_id = len(bins) - 1
    max_coordinate = max(int(bins["start"].max()), int(bins["end"].max()))
    return {
        "bin_id": smallest_uint_dtype(max_bin_id),
        "coordinate": smallest_uint_dtype(max_coordinate),
    }


def _infer_cooler_binsize(bins):
    """Infer bin size without a Pandas operation for every chromosome.

    Like Cooler, exclude the last bin of each observed chromosome, even
    when rows are interleaved.  Singleton chromosomes provide no evidence
    of a fixed bin size.  Keep Cooler's handling of unusual column dtypes
    and missing or non-finite coordinates.
    """
    starts = bins["start"].to_numpy()
    ends = bins["end"].to_numpy()
    if (starts.dtype.kind not in "iuf" or ends.dtype.kind not in "iuf"
            or not np.isfinite(starts).all() or not np.isfinite(ends).all()):
        return cooler.util.get_binsize(bins)

    keep = bins["chrom"].duplicated(keep="last") & bins["chrom"].notna()
    widths = (ends - starts)[keep.to_numpy()]
    if not len(widths):
        return None
    return widths[0] if np.all(widths == widths[0]) else None


@contextmanager
def adaptive_cooler_storage(bins, threads=1):
    """Apply compact dtypes, bin-size inference and optional parallel writing.

    Cooler exposes pixel dtypes through ``create_cooler`` but currently
    hard-codes bin coordinates and chromosome lengths to int32.  CPhasing
    therefore scopes the required internal overrides to a lock-protected
    context and restores every value after creation.
    """
    from cooler.create import _create
    from .cooler_io import parallel_cooler_writer

    selected = adaptive_storage_dtypes(bins)
    bin_id_dtype = selected["bin_id"].type
    coordinate_dtype = selected["coordinate"].type

    with _COOLER_DTYPE_LOCK:
        original = {
            "BIN_DTYPE": _create.BIN_DTYPE,
            "CHROMSIZE_DTYPE": _create.CHROMSIZE_DTYPE,
            "COORD_DTYPE": _create.COORD_DTYPE,
            "PIXEL_DTYPES": _create.PIXEL_DTYPES,
            "get_binsize": _create.get_binsize,
        }
        _create.BIN_DTYPE = bin_id_dtype
        _create.CHROMSIZE_DTYPE = coordinate_dtype
        _create.COORD_DTYPE = coordinate_dtype
        _create.PIXEL_DTYPES = tuple(
            (name, bin_id_dtype if name in {"bin1_id", "bin2_id"} else dtype)
            for name, dtype in _create.PIXEL_DTYPES
        )
        _create.get_binsize = _infer_cooler_binsize
        try:
            with parallel_cooler_writer(threads):
                yield selected
        finally:
            for name, value in original.items():
                setattr(_create, name, value)


def export_log(logfile):
    from . import console, console_html
    from rich.terminal_theme import MONOKAI
    
    try:
        console.save_text(logfile.replace(".txt", ""), styles=True)
        console_html.save_text(logfile)
        # out_html = logfile.replace(".txt", ".html")
        # console_html.save_html(out_html, theme=MONOKAI)

    except AssertionError:
        pass 

def listify(item):
    """
    To return a list or tuple value.
    From https://github.com/tanghaibao/jcvi/blob/master/jcvi/apps/base.py listify
    """
    return item if (isinstance(item, list) or 
                   isinstance(item, tuple)) else [item]


def tail(infile, n, offset=0):
    """
    output n lines in file tail

    Params:
    --------
    infile: str
        input file
    n: int
        number of lines
    offset: int
        offset number [0]

    Returns:
    --------
    lines: list
        list of per line

    Examples:
    --------
    >>> tail("sample.txt", 1)
    ["hello"]
    """

    from subprocess import Popen, PIPE
    p = Popen(['tail', '-n', f'{n + offset}', infile], stdout=PIPE)
    lines = p.stdout.readlines()
    lines = list(map(lambda x: str(x, "utf-8"), lines))

    return lines

def cmd_exists(program):
    """
    Check program is exists.
    """
    from shutil import which
    return which(program) is not None

def choose_compressor():
    if not cmd_exists('crabz') and not cmd_exists('pigz'):
            raise ValueError(f"pigz or crabz: command not found")
    
    if cmd_exists('crabz'):
        return 'crabz'
    else:
        if cmd_exists('pigz'):
            return 'pigz'
        else:
            raise ValueError(f"pigz: command not found")

def compress_cmd(infile, threads=10):
    compressor = choose_compressor()

    if not Path(infile).exists():
        raise FileNotFoundError(f"File `{infile}` not found")

    if not Path(infile).is_file():
        raise ValueError(f"File `{infile}` is not a file")

    if compressor == 'crabz':
        cmd = ["crabz", "-p", str(threads), infile]
    else:
        cmd = ["pigz", "-c", "-p", str(threads), infile]

    return cmd 

def decompress_cmd(infile, threads=10):
    compressor = choose_compressor()

    if infile.endswith(".gz"):
        if compressor == "crabz":
            cmd = ["crabz", "-d", "-p", str(threads), infile]
        else:
            cmd = ["pigz", "-c", "-d", "-p", str(threads), infile]
    else:
        cmd = ["cat", infile]

    return cmd


def run_cmd(command, log=sys.stderr, out2err=False, log_command=True):
    """
    run command on shell

    Params:
    --------
    command: list or tuple
        command list
    log: str, default sys.stderr
        the file of log
    out2err: bool, default False
    log_command: bool, default True
        whether to report the command through the logger
    Returns:
    --------
    None

    Examples:
    --------
    >>> command = ["ls", "-l"]
    >>> run_cmd(command)
    example.txt result.txt
    0
    """
    from subprocess import Popen, PIPE
    import _io

    if log_command:
        logger.info('Running command:')
        logger.info('\t' + ' '.join(command))

    if not isinstance(log, _io.TextIOWrapper):
        errout = open(log, 'w')
    else:
        errout = log
    
    pipelines = []
    try:
        if out2err:
            pipelines.append(
                Popen(command, 
                        stderr=errout,
                        stdout=errout,
                        bufsize=-1)
            )
        else:
            pipelines.append(
                Popen(command, 
                        stderr=errout,
                        bufsize=-1)
            )
        pipelines[-1].wait()
    except:
        return 2
    finally:
        for p in pipelines:
            if p.poll() is None:
                p.terminate()
    
    return pipelines[-1].returncode

def is_empty(_file):
    if _file is None:
        return True

    if not Path(_file).exists():
        return True
    
    if os.path.getsize(_file) == 0:
        return True 
    else:
        return False

def is_compressed_table_empty(_file):
    from .pqs_validation import validate_pqs
    if Path(_file).is_dir():
        # Historical contract: for PQS this means unusable, not zero records.
        # A complete zero-record archive must not trigger repeated conversion.
        return not validate_pqs(_file).valid
    else:
        try:
            pd.read_csv(_file, chunksize=1, comment="#")
        except EOFError:
            return True 
        except pd.errors.EmptyDataError:
            return True 
        except UnicodeDecodeError:
            raise ValueError(f"File `{_file}` is compressed file, you should add `.gz` suffix.")

    return False

def is_file_changed(input_file):
    from .pqs import PQS
    if input_file is None:
        return False
    
    if not Path(input_file).exists():
        return True 

    if Path(input_file).is_dir():
        p = PQS()
        if p.is_pqs(input_file):
            return p.is_changed(input_file)
        else:
            return True

    input_file_path = Path(input_file).absolute().parent
    file_name = Path(input_file).name
    prefix = Path(input_file).stem

    if Path(f"{input_file_path}/.{prefix}.md5.txt").exists():
        text = os.popen(f"md5sum -c {input_file_path}/.{prefix}.md5.txt 2>/dev/null").read()
        if not text.strip():
            return True
        if text.strip().split()[-1] == "OK":
            return False
        else:
            os.system(f"md5sum {input_file_path}/{file_name} > {input_file_path}/.{prefix}.md5.txt")
            return True
    else:
        os.system(f"md5sum {input_file_path}/{file_name} > {input_file_path}/.{prefix}.md5.txt")
        return True


def needs_cache_rebuild(cache_file, *input_files):
    """Return early when a cache is absent, before hashing large inputs."""
    if not Path(cache_file).exists():
        return True
    return any(is_file_changed(input_file) for input_file in input_files)


def xopen(infile, mode='r'):
    """
    open file 

    Params:
    --------
    infile: `str`, input file
    mode: `str`, mode of open ["r"]

    Returns:
    --------
    handle: `_io.TextIOWrapper`

    Examples:
    --------
    >>> xopen('input.fastq.gz', 'r')
    
    """
    import gzip

    if not isinstance(infile, PosixPath):
        infile = Path(infile)

    if infile.suffix == ".gz":
        # try:
        #     import mgzip 
        # except ImportError:
        handle = gzip.open(infile, mode + 't')
        # finally:
            # handle = mgzip.open(str(infile), mode + 't', thread=8)
    else:
        handle = open(infile, mode)
    return handle

def gz_reader():
    from shutil import which 
    if which('pigz'):
        return 'pigz'
    else:
        return 'gzip'

def list_flatten(list_2d):
    """
    convert 2d list into 1d list

    Params:
    --------
    list_2d: `list` or `array-like`
            2d list [[1, 2, 3], [4, 5, 6]]
    
    Returns:
    --------
    1d list 

    Examples:
    --------
    >>> l = [[1, 2, 3], [4, 5, 6]]
    >>> list_flatten(l)
    [1, 2, 3, 4, 5, 6]
    """

    return [i for item in list_2d for i in item]

def rm_orientation(contig):
    """
    remove orientation in the suffix with contig

    Params:
    --------
    contig: str
        contig with orientation
    
    Returns:
    --------
    str:
        contig without orientation

    Examples:
    --------
    >>> contig = 'utg001+'
    >>> rm_orientation(contig)
    'utg001'

    """
    import re
    return re.sub('[+-]$', '', contig)

def digest(fasta_records, enzyme):
    """
    Divide a genome into restriction fragments. 

    Params:
    --------
    fasta_records: dict
        Dictionary of chromosome names to sequence records.
    enzyme: str
        Name of restriction enzyme. i.e. HindIII, MboI, Arima
    
    Returns:
    --------
    Dataframe with columns: "chrom", "start", "end".

    Examples:
    --------
    >>> fasta_records = {'Chr1': 'AAGCAAAGCGGGATCGATC', 
                        'Chr2': 'AAGCTTGATCGATC'}
    >>> digest(fasta_records, "MboI")
      chrom  start  end
    0  Chr1      0   13
    1  Chr1     13   17
    2  Chr1     17   19
    3  Chr2      0    8
    4  Chr2      8   12
    5  Chr2     12   14
    """
    from Bio import Restriction, Seq


    chroms = fasta_records.keys()
    try:
        if enzyme.lower() == 'arima':
            cut_finder = (
                Restriction.RestrictionBatch(['MboI', 'HinfI'])
                .search
                )
        else:
            cut_finder = getattr(Restriction, enzyme).search
    
    except AttributeError:
        raise ValueError(f'Unknown enzyme name: {enzyme}')
    
    def _each(chrom):
        seq = Seq.Seq(str(fasta_records[chrom]))
        cut_res = cut_finder(seq)
        if isinstance(cut_res, list):
            cut_sites = cut_res
        elif isinstance(cut_res, dict):
            cut_sites = []
            for enzyme in cut_res:
                cut_sites.extend(cut_sites[enzyme])
            
            cut_sites.sort()

        cuts = np.r_[0, np.array(cut_sites) + 1, len(seq)].astype(int)
        n_frags = len(cuts) - 1
        
        fragments = pd.DataFrame(
            {'chrom': [chrom] * n_frags, 
            'start': cuts[:-1],
            'end': cuts[1:]},
            columns=['chrom', 'start', 'end']
        )

        return fragments

    fragments_res_df = pd.concat(map(_each, chroms), axis=0, ignore_index=True)
    
    return fragments_res_df

def restriction_site(enzyme):
    """
    Get the restriction site pattern.

    enzyme: str
        restriction enzyme, i.e. MboI, HindIII.
    
    Returns:
    --------
    list:
        list of ligation sites

    Examples:
    --------
    >>> ligation_site("MboI")
    ['GATC']
    >>> ligation_site("Arima")
    ['GATCGATC', 'GATCGANT', 'GANTGATC', 'GANTGANT']
    """
    from Bio import Restriction, Seq
    
    sites = []
    if isinstance(enzyme, str):
        if enzyme.lower() == 'arima':
            site_pattern = ['GATCGATC', 'GATCGANT', 
                            'GANTGATC', 'GANTGANT']
            return site_pattern
        elif enzyme.lower() == 'dnpii':
            enzyme = 'MboI'
            
        enzyme = getattr(Restriction, enzyme)
        site_pattern = enzyme.site
        sites.append(site_pattern)
    else:
        site_pattern = enzyme.site
        sites.append(site_pattern)

    return sites
    
def ligation_site(enzyme):
    """
    Get the ligation site.

    Params:
    --------
    enzyme: str
        restriction enzyme, i.e. MboI, HindIII.
    
    Returns:
    --------
    list:
        list of ligation sites

    Examples:
    --------
    >>> ligation_site("MboI")
    ['GATCGATC']
    >>> ligation_site("Arima")
    ['GATCGATC', 'GATCGANT', 'GANTGATC', 'GANTGANT']
    """
    from Bio import Restriction

    sites = []
    if isinstance(enzyme, str):
        if enzyme.lower() == 'arima':
            ligated_site = ['GATCGATC', 'GATCGANT', 
                            'GANTGATC', 'GANTGANT']
            return ligated_site
        elif enzyme.lower() == 'dnpii':
            enzyme = 'MboI'
            
        enzyme = getattr(Restriction, enzyme)
        cut_pattern = enzyme.elucidate()
        sites.append(cut_pattern)
    else:
        cut_pattern = enzyme.elucidate()
        sites.append(cut_pattern)

    ligated_sites = []
    for pattern in sites:
        left_side = []
        right_side = []
        for character in pattern:
            if not(len(left_side) > 0 and left_side[-1] == '_'):
                if not character == '^':
                    left_side.append(character)
            
            if character == '^' or len(right_side) > 0:
                if not character == '_':
                    right_side.append(character)
        
        left_side_re = ''.join(left_side[:-1]).strip("N")
        right_side_re = ''.join(right_side[1:]).strip("N")

        ligated_site = left_side_re + right_side_re
        ligated_sites.append(ligated_site)
    
    return ligated_sites

def is_fastx(fastx):
    """
    Check if the file is in FASTA or FASTQ format.
    """
    try:
        from needletail import parse_fastx_file, NeedletailError
    except ImportError:
        return True 
    try:
        for record in parse_fastx_file(fastx):
            return True
    except NeedletailError:
        return False




def get_genome_size(fasta):
    """
    Get the size of genome.

    Params:
    --------
    fasta: str
        genome in fasta format.
    
    Returns:
    --------
    int:
        size of genome
    
    Examples:
    --------
    >>> get_genome_size("sample.fasta")
    100000
    """

    try:
        from needletail import parse_fastx_file, NeedletailError
    except ImportError:
        handle = xopen(fasta)
        fasta = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
        sizes = [len(fasta[record]) for record in fasta]
    else:
        try:
            sizes = []
            for record in parse_fastx_file(fasta):
                sizes.append(len(record.seq))
        except NeedletailError:
            handle = xopen(fasta)
            fasta = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
            sizes = [len(fasta[record]) for record in fasta]
    return sum(sizes)


def get_contigs(fasta):
    """
    get contigs from fasta
    """
    length_db = get_contig_length(fasta)
    contigs = list(length_db.keys())

    return contigs

def get_contig_length(fasta):
    """
    get contig length database from fasta
    """
    from pyfaidx import Fasta
    fasta = Fasta(fasta)
    contigs = list(map(lambda x: x.name, fasta))
    lengths = list(map(len, list(fasta)))
    length_db = OrderedDict(zip(contigs, lengths))

    return length_db 

def get_contig_idx(fasta):
    """
    get contigs and it's idx
    """
    contigs = get_contigs(fasta)
    return dict(zip(contigs, range(len(contigs))))

def read_chrom_sizes(chrom_size):
    """
    read chrom size file

    Params:
    --------
    chrom_size: str
        path of chrom size (two columns)
    
    Returns:
    --------
    chrom_sizes: pd.DataFrame
        dataframe of chromsizes
    
    Examples:
    --------
    >>> df = read_chrom_sizes("sample.chromsizes")
    """
    # logger.info(f"Loading contig sizes `{chrom_size}`...")
    df = pd.read_csv(chrom_size, sep='\t', header=None, index_col=0, names=['chrom', 'length'],
                     usecols=[0, 1])

    return df 

def get_contig_size_from_fasta(fasta, force=False, output=None):
    fasta_path = Path(fasta)
    if output is not None:
        contigsizes = Path(output)
    else:
        contigsizes = Path(f"{fasta_path.stem}.contigsizes")

    if contigsizes.exists() and force is False:
        logger.info(f"Load exists contigsizes: `{str(contigsizes)}`")
        return contigsizes
        
    cmd = ["cphasing-rs", "chromsizes", str(fasta_path), 
                "-o", str(contigsizes)]
    
    flag = run_cmd(cmd, log=os.devnull)
    assert flag == 0, "Failed to execute command, please check log."           

    return contigsizes  

def calculate_Nx_from_contigsizes(contigsizes: pd.DataFrame, Nx: int) -> int:
    """
    calculate N10-N90 from a contigsizes dataframe

    Params:
    --------
    contigsizes: pd.DataFrame

    Nx: int
        value of Nx
    
    Returns:
    --------
    int
    """
    
    total_length = contigsizes['length'].sum()
    
    length_array = contigsizes['length'].values
    length_array.sort()
    length_array = length_array[::-1]
    
    N_length = int(total_length * (Nx / 100))

    sum_length = 0
    for length in length_array:
        sum_length += length 
        if sum_length >= N_length:
            return length

def stat_contigsizes(contigsizes: pd.DataFrame) -> pd.DataFrame:
    """
    stat the summary of contigs fasta from a contigsizes
        include the Nx, min, max, total length.
    
    Params:
    ---------
    contigsizes: `pd.DataFrame`

    Returns:
    --------
    pd.DataFrame

    """

    Nx_items = list(range(10, 100, 10))
    Nx_results = []
    for Nx_item in Nx_items:
        Nx_results.append(calculate_Nx_from_contigsizes(contigsizes, Nx_item))
    
    min_length, max_length = min(contigsizes['length']), max(contigsizes['length'])
    total_length = sum(contigsizes['length'])

    Nx_items = [f"N{item}" for item in Nx_items]
    
    result_dict = OrderedDict(zip(Nx_items, Nx_results))
   
    result_dict['Max'] = max_length
    result_dict['Min'] = min_length
    result_dict['Total'] = total_length
    

    df = pd.DataFrame.from_dict(result_dict, orient='index')

    return df 
    
def parse_corrected_contig(contig):
    try:
        contig, ranges = contig.split(":")
        start, end = ranges.split("-")
        start, end = int(start), int(end)

        return contig, start, end
    
    except:
        return None 

def check_platform():
    import platform
    machine = platform.uname().machine

    return machine.split("_")[0]

def choose_software_by_platform(software):
    if check_platform() == 'arm':
        return f'{software}'
    else:
        return software

def check_allhic_version():
    from shutil import which
    allhic = choose_software_by_platform('allhic')
    assert which(allhic) is not None, "No such command of `allhic`" 
    
    for i in os.popen(f'{allhic} --version'):
        version = i.strip().split()[-1]
    
    def version_check(version):
        first_version, second_version, thrid_version =\
                list(map(int, version.split(".")))

        if first_version == 0:
            if second_version == 9:
                if thrid_version >= 14:
                    return True
                else:
                    return False 
            elif second_version < 9:
                return False
            else:
                return True
        else:
            return True
    
    assert version_check(version), "the version of `allhic` must be >= 0.9.14."


def ensure_plain_clm(clm, output=None):
    """Prepare text CLM for external ALLHiC, including pre-split inputs."""
    import tempfile

    source = Path(clm)
    if source.name.endswith(".clm"):
        return str(source)
    suffix = next((s for s in (".clm.gz", ".clmb") if source.name.endswith(s)), None)
    if suffix is None:
        raise ValueError(f"Unsupported CLM input `{source}`; expected .clm, .clm.gz, or .clmb")
    destination = Path(output) if output is not None else Path.cwd() / (source.name[:-len(suffix)] + ".clm")
    with tempfile.NamedTemporaryFile(dir=destination.parent, prefix=".clm-", suffix=".clm", delete=False) as stream:
        temporary = Path(stream.name)
    try:
        flag = run_cmd(["cphasing-rs", "clm", "convert", str(source), "-o", str(temporary)], out2err=True)
        if flag != 0:
            raise RuntimeError(f"Failed to convert `{source}` to text CLM for ALLHiC (exit status {flag})")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    return str(destination)


def read_fasta(fasta: str) -> OrderedDict:
    """
    Create a directory of fasta record.

    Params:
    --------
    fasta: str
        Path of fasta file.
    
    Returns:
    --------
    OrderedDict:
        {"seq_id", Seq()}
    
    Examples:
    --------
    >>> read_fasta('sample.fasta')
    OrderedDict(('ctg1', 1000))
    """
    from Bio.SeqIO.FastaIO import SimpleFastaParser
    from Bio.Seq import Seq

    logger.info(f'Load fasta file: `{fasta}`.')
    db = OrderedDict()
    
    try:
        from needletail import parse_fastx_file, NeedletailError
    except ImportError:
        with xopen(fasta) as handle:
            for title, seq in SimpleFastaParser(handle):
                seq_id = title.split(None, 1)[0]
                if seq_id not in db:
                    db[seq_id] = Seq(seq)
    else:
        try:
            for record in parse_fastx_file(fasta):
                seq_id = record.name
                if seq_id not in db:
                    db[seq_id] = Seq(record.seq)
        except NeedletailError:
            logger.error(f"NeedletailError: File `{fasta}` may be corrupted.")
            sys.exit(-1)
 
    return db

def read_fasta_yield(fasta: str):
    from Bio.SeqIO.FastaIO import SimpleFastaParser
    from Bio.Seq import Seq
    logger.info(f'Load fasta file: `{fasta}`.')
    try:
        from needletail import parse_fastx_file, NeedletailError
    except ImportError:
        with xopen(fasta) as handle:
            for title, seq in SimpleFastaParser(handle):
                seq_id = title.split(None, 1)[0]
                yield seq_id, Seq(seq)
    else:
        try:
            for record in parse_fastx_file(fasta):
                seq_id = record.name
                yield seq_id, Seq(record.seq)
        except NeedletailError:
            logger.error(f"NeedletailError: File `{fasta}` may be corrupted.")
            sys.exit(-1)


def _zero_diags(chunk, n_diags):
    """
    zero diag in cool pixels table
    """
    if n_diags > 0:
        if n_diags > 0:
            mask = np.abs(chunk['pixels']['bin1_id'] 
                            - chunk['pixels']['bin2_id']) < n_diags
            chunk['pixels']['count'][mask] = 0

    return chunk

def delete_row_lil(mat, i):
    """
    https://stackoverflow.com/questions/13077527/is-there-a-numpy-delete-equivalent-for-sparse-matrices
    """
    from scipy.sparse import lil_matrix
    
    if not isinstance(mat, lil_matrix):
        raise ValueError("works only for LIL format -- use .tolil() first")
    mat.rows = np.delete(mat.rows, i)
    mat.data = np.delete(mat.data, i)
    mat._shape = (mat._shape[0] - 1, mat._shape[1])


def humanized2numeric(size):
    """
    convert the humanized to chromosome size
    >>> humanized2numeric("10k")
    10000
    """
    if isinstance(size, int):
        return size
    elif isinstance(size, float):
        return int(size)

    elif not isinstance(size, str):
        logger.error("Please input correct string")
        raise ValueError("Value error")
    
    size = size.lower()
    size = size.replace(" ", "")

    try:
        if size[-1] == "k":
            res_size = float(size[:-1]) * 1000
        elif size[-1] == "m":
            res_size = float(size[:-1]) * 1000000
        elif size[-1] == "g":
            res_size = float(size[:-1]) * 1000000000
        else:
            res_size = float(size) 
    
    except ValueError:
        logger.error("Please input correct string")
        raise ValueError("Value error")
    
    res_size = int(res_size)

    return res_size

def to_humanized(size):
    """
    Convert the unit of chromosome size to suitable unit.
    >>> chrom_size_convert(100000)
    100 Kbp
    >>> chrom_size_convert(1000000)
    1 Mbp
    """
    size = int(size)
    if size <= 1e3:
        label = "{:,.0f}".format((size)) + ""
    elif size < 1e6:
        label = "{:,.0f}".format((size / 1e3)) + "k"
    elif size < 1e9:
        label = "{:,.1f}".format((size / 1e6)) + "m"
    
    else:
        label = "{:,.0f}".format((size / 1e9)) + "g"

    return label

def to_humanized2(size):
    """
    Convert the unit of chromosome size to suitable unit.
    >>> chrom_size_convert(100000)
    100 Kbp
    >>> chrom_size_convert(1000000)
    1 Mbp
    """
    size = int(size)
    if size < 1e3:
        label = "{:,.0f}".format((size)) + ""
    elif size < 1e6:
        label = "{:,.0f}".format((size / 1e3)) + "k"
    elif size < 1e9:
        label = "{:,.0f}".format((size / 1e6)) + "m"
    
    else:
        label = "{:,.0f}".format((size / 1e9)) + "g"

    return label

def to_humanized3(size):
    """
    Convert the unit of chromosome size to suitable unit.
    >>> chrom_size_convert(100000)
    100 Kbp
    >>> chrom_size_convert(1000000)
    1 Mbp
    """
    size = int(size)
    if size <= 1e3:
        label = "{:,.0f}".format((size)) + ""
    elif size < 1e6:
        label = "{:,.2f}".format((size / 1e3)) + "k"
    elif size < 1e9:
        label = "{:,.2f}".format((size / 1e6)) + "m"
    
    else:
        label = "{:,.2f}".format((size / 1e9)) + "g"

    return label

def chrom_ticks_convert(ticks, add_suffix=True):
    """
    Convert a list of  chromosome size to suitable unit.
    >>> ticks = [10000, 20000, 30000]
    >>> chrom_ticks_convert(ticks)
    ['10', '20', '30Kbp']
    """
    if ticks[-1]  - ticks[1] <= 1e3:
        labels = ["{:,.0f}".format((x)) 
                  for x in ticks] 
        if add_suffix:
            labels[-1] += " bp"
    elif ticks[-1]  - ticks[1] <= 4e5:
        labels = ["{:,.0f}".format((x / 1e3)) 
                  for x in ticks]
        if add_suffix:
            labels[-1] += 'Kbp'
    elif ticks[-1]  - ticks[1] <= 1e10:
        labels = ["{:,.1f}".format((x / 1e6)) 
                  for x in ticks]
        if add_suffix:
            labels[-1] = f"      {labels[-1]} Mbp"
    else:
        labels = ["{:,.2f}".format((x / 1e9)) 
                  for x in ticks]
        if add_suffix:
            labels[-1] = f"      {labels[-1]} Gbp"
    
    return labels

def cool2depth(coolfile, output, remove_cis=False):
    cool = cooler.Cooler(coolfile)
    binsize = cool.binsize
    
    bins = cool.bins()[:]
    
    contigsizes = cool.chromsizes
    matrix = cool.matrix(balance=False, sparse=True)[:]
    
    matrix = matrix + matrix.T
    if remove_cis:
        cis_bins = bins.reset_index().groupby('chrom').apply(lambda x: x.index.tolist())

        ## calculate cis sum

        matrix = matrix.tocsr()
        for chrom, idxes in cis_bins.items():
            res = matrix[idxes, :][:, idxes].sum(axis=1)
            bins.loc[idxes, 'values'] = res

        matrix = matrix.tocoo()

        sum_values = np.array(matrix.sum(axis=1).T[0])
        bins['values2'] = sum_values[0]
        bins['values'] = bins['values2'] - bins['values']
        bins = bins.drop(columns=['values2'])

    else:
        sum_values = np.array(matrix.sum(axis=1).T[0])
        sum_values = sum_values - matrix.diagonal() / 2
        bins['values'] = sum_values[0]

    bins.to_csv(output, sep='\t', header=None, index=None)

def merge_matrix(coolfile, 
                outcool, 
                min_contacts=3,
                no_mask_nan=False,
                symmetric_upper=True,
                balance=False,
                no_dia=True):
    """
    merge slidewindows matrix into whole contig matrix.
    
    INPUT_COOL_PATH : Path to COOL file.

    OUTPUT_COOL_PATH : Path to output COOL file.

    """
    from scipy.sparse import coo_matrix, dia_matrix, triu

    logger.info(f'Load `{coolfile}` ...')
    cool = cooler.Cooler(coolfile)

    pixels = cool.matrix(balance=balance, sparse=True, 
                            as_pixels=True, join=True)[:]
    if balance:
        pixels['count'] = pixels['count'] * pixels['balanced']
    if no_mask_nan:
        matrix = cool.matrix(balance=balance, sparse=True)

    logger.info('Merging matrix ...')
    pix_counts = pixels.groupby(by=['chrom1', 'chrom2'], 
                            observed=True)['count'].sum().dropna()
    
    pix_counts = pix_counts.to_frame().reset_index()
    
    pix_counts = pix_counts[pix_counts['count'] >= min_contacts]
    
    ## reset chromosome into bin id
    pix_counts['chrom1'] = pix_counts['chrom1'].cat.codes.values
    pix_counts['chrom2'] = pix_counts['chrom2'].cat.codes.values
    pix_counts.columns = ['bin1_id', 'bin2_id', 'count']
    
    ## create sparse matrix 
    row = pix_counts['bin1_id']
    col = pix_counts['bin2_id']
    data = pix_counts['count']
    
    m, n = len(cool.chromnames), len(cool.chromnames)
    matrix = coo_matrix((data, (row, col)), shape=(m, n))
    dia = dia_matrix(([matrix.diagonal()], [0]), shape=matrix.shape)
    
    if no_dia:
        matrix = matrix + matrix.T - (2 * dia)
    else:
        matrix = matrix + matrix.T - dia
    
    if symmetric_upper:
        matrix = triu(matrix).tocoo()
    
        new_pixels = dict(zip(['bin1_id', 'bin2_id', 'count'],
                            [matrix.row, matrix.col, matrix.data]))
    
    ## new bins 
    new_bins = pd.DataFrame(cool.chromsizes)
    new_bins = new_bins.reset_index()
    new_bins.columns = ['chrom', 'end']
    new_bins['start'] = 0
    new_bins = new_bins[['chrom', 'start', 'end']]
    
    cooler.create_cooler(outcool, new_bins, new_pixels, 
                            dtypes=dict(count='float64'),
                            symmetric_upper=symmetric_upper)
    logger.info(f'Successful merge matrix into whole contig: `{outcool}`')


def extract_matrix(coolfile, chrom_list, out):
    """
    Extract matrix from a cool by chrom list.
    """
    from hicmatrix import HiCMatrix as hm
    num = len(chrom_list)
    hic_matrix = hm.hiCMatrix(coolfile)
    hic_matrix.reorderChromosomes(chrom_list)
    hic_matrix.save(out)
    logger.info(f'Extract {num} chromosomes into `{out}`.') 

def prune_matrix(coolfile, prunepairs, outcool):
    """
    Prune matrix by a chrom/contig pairs.
    """
    cool = cooler.Cooler(coolfile)
   
    chrom_index = cool.bins()[:]['chrom'].reset_index()
    chrom_index.set_index('chrom', inplace=True)
    chrom_index = chrom_index.to_dict()['index']
    bins = cool.bins()[:]
    bins.set_index('chrom')
    pairs = list(set(prunepairs))

    new_pairs = []
    for i, pair in enumerate(pairs):
        try:
            if chrom_index[pair[0]] > chrom_index[pair[1]]:
                pairs = pairs[::-1] 
        except KeyError:
            continue

        new_pairs.append(pair)

    new_pairs = list(set(new_pairs))

    pixels = cool.matrix(balance=False, sparse=True, as_pixels=True, join=True)
    pixels = pixels[:]

    pixels = pixels.reset_index(drop=False).set_index(['chrom1', 'chrom2'])

    pruned_idx = []
    for pair in new_pairs:
        try:
            pruned_idx.extend(pixels.loc[pair]['index'].values.tolist())
        except KeyError:
            continue

    pixels = cool.matrix(balance=False, sparse=True, as_pixels=True)[:]

    pixels.loc[pruned_idx] = 0
    pixels = pixels[pixels['count'] != 0]
  
    cooler.create_cooler(outcool, cool.bins()[:], pixels)

def rename_cool_chroms(coolfile, chrom_mapping, outcool):
    """
    Rename chromosomes in a cool file based on a mapping dictionary.

    Params:
    --------
    coolfile: str
        Input cool file path
    chrom_mapping: dict
        Dictionary of {old_chrom: new_chrom}
    outcool: str
        Output cool file path
    """
    import cooler

    logger.info(f"Loading `{coolfile}` for renaming ...")
    cool = cooler.Cooler(coolfile)
    
    bins = cool.bins()[:]
    bins['chrom'] = bins['chrom'].astype(str).map(lambda x: chrom_mapping.get(x, x))

    pixels = cool.pixels()[:]

    logger.info(f"Creating new cool file: `{outcool}` ...")
    cooler.create_cooler(outcool, bins, pixels)
    logger.info("Renaming chromosomes finished.")


def trim_axes(axes, N):
    """
    little helper to message the axs list to have correct length...

    Params:
    --------
    axes: `list`
            list of axes
    N: `int`
            number of axes to return
    
    Returns:
    --------
    axes: `list`
            list of trimed axes
    
    Examples:
    --------
    >>> fig, axes = plt.subplots(5, 2)
    >>> axes = trim_axes(axes, 7)
    array([<matplotlib.axes._subplots.AxesSubplot object at 0x7f5f48365198>,
       <matplotlib.axes._subplots.AxesSubplot object at 0x7f5f49275438>,
       <matplotlib.axes._subplots.AxesSubplot object at 0x7f5f4712e320>, ...]
    """

    axes = axes.flat
    for ax in axes[N:]:
        ax.remove()
    
    return axes[:N]

def pretty_cmd(cmd_list, n=4):
    new_cmd = []

    for i, item in enumerate(cmd_list):
        if i % n == 0 and i != 0:
            new_cmd.append("\\\n    ")
            
        new_cmd.append(item)
    
    return list(map(str, new_cmd ))


def command_script_preamble():
    """Return shell code that makes a command script independent of its caller.

    Pipeline command scripts contain paths relative to the stage directory.  A
    user should therefore be able to invoke one through an absolute path after
    moving the complete result directory, without first changing directory.
    """
    return (
        "# Run relative paths from this script's directory.\n"
        'SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"\n'
        'cd "$SCRIPT_DIR"\n'
    )


def generate_to_hic_cmd(agp, fasta, pairs, mapq=1, n=0, _3ddna_path="~/software/3d-dna", 
                        output="to_hic.cmd.sh"):

    pairs_prefix = str(Path(pairs).name).replace(".gz", "").replace(".pairs", "").replace(".pqs", "")
    agp_prefix = str(Path(agp).name).replace(".agp", "")
    cmd = f"""#!/usr/bin/bash
{command_script_preamble()}
## Please submit the following command in yourself

export LC_ALL=C
export LANG=C
unset LANGUAGE

_3ddna_path={_3ddna_path}
min_quality={mapq}

cphasing-rs pairs2mnd -q ${{min_quality}} {pairs} -o {pairs_prefix}.mnd.txt
cphasing utils agp2assembly {agp} -o {agp_prefix}.assembly
bash $_3ddna_path/visualize/run-assembly-visualizer.sh -p true -q ${{min_quality}} -c -r 2500000,1000000,500000,250000,100000,50000,25000,10000,5000 {agp_prefix}.assembly {pairs_prefix}.mnd.txt

## After curation, convert review.assembly to new agp 
# cphasing utils assembly2agp groups.review.assembly -o groups.review -n {n}
# cphasing utils agp2fasta groups.review.agp {fasta} -o groups.review.fasta
    """


    if output is not None:
        with open(output, 'w') as out:
            out.write(cmd)
        os.chmod(output, 0o755)
    else:
        return cmd


def generate_cstudio_import_cmd(
        pairs, contigsizes, mapq=1, coverage=None, gfa=None,
        reference_paf=None, assembly_fasta=None, reference_fasta=None,
        agp="groups.final.agp", fallback_agp=None,
        output="curation.c-studio.cmd.sh"):
    """Generate a script that assembles the C-Studio import directory."""
    reference_fasta = reference_fasta or "/path/to/reference.fa"
    assembly_fasta = assembly_fasta or "/path/to/assembly.fa"
    minimap2_command = (
        shlex.join([
            "minimap2", "-x", "asm5", "-t", "16",
            str(reference_fasta), str(assembly_fasta),
        ])
        + " > c-studio_import/ref.align.paf"
    )
    minigraph_command = (
        shlex.join([
            "minigraph", "-x", "asm", "-t", "16",
            str(reference_fasta), str(assembly_fasta),
        ])
        + " > c-studio_import/ref.align.paf"
    )
    pairs2cool_command = shlex.join([
        "cphasing", "pairs2cool", str(pairs), str(contigsizes),
        "c-studio_import/input.1k.cool", "-q", str(mapq),
        "-bs", "1000",
    ])
    cool2mcool_command = shlex.join([
        "cphasing-rs", "cool2mcool", "c-studio_import/input.1k.cool",
        "c-studio_import/input.mcool", "--force",
    ])
    pairs2depth_command = shlex.join([
        "cphasing", "pairs2depth", str(pairs), "-b", "10000",
        "-q", str(mapq), "-t", "10", "-o",
        "c-studio_import/coverage.bg",
    ])
    readme = f"""# C-Studio Import Directory Guide

This directory was generated by the C-Phasing `curation.c-studio.cmd.sh`
script. Run the commands below from the `6.curation` directory. Available
input paths have been filled in from the current analysis. If a command still
contains `/path/to/reference.fa`, replace it with the actual reference genome.

## Generate ref.align.paf

The PAF file lets C-Studio display the relationship between the assembly and a
reference genome. Put the reference genome first and the current assembly FASTA
second. Minimap2 is recommended:

```bash
rm -f c-studio_import/ref.align.paf
{minimap2_command}
```

Alternatively, use minigraph:

```bash
rm -f c-studio_import/ref.align.paf
{minigraph_command}
```

If the script has already linked a valid `ref.align.paf`, it does not need to
be regenerated.

## Generate input.mcool separately

`cool2mcool` requires a fixed 1 kb COOL input. First generate a temporary
`input.1k.cool` from the pairs file, then convert it to a multi-resolution
MCOOL file:

```bash
{pairs2cool_command}
{cool2mcool_command}
rm -f c-studio_import/input.1k.cool
```

`--force` atomically replaces an existing `input.mcool`. A 1 kb contact matrix
can require substantial disk space, so check the available space first.

## Generate coverage.bg separately

When C-Phasing populates `coverage.bg` automatically, it prefers depth derived
from the input GFA, then normalized `*.norm.depth`, and finally the regular
prepare-stage depth.

The following command generates a four-column bedGraph from the pairs file
using 10 kb windows. Change `-b` to use another window size:

```bash
{pairs2depth_command}
```

After generating or replacing a file, import this directory into C-Studio
again.
"""
    coverage_block = ""
    if coverage is not None:
        coverage_block = f"""
source_coverage={shlex.quote(str(coverage))}
if [ -f "$source_coverage" ]; then
    cp -- "$source_coverage" "$project_dir/coverage.bg"
else
    echo "Skipping coverage: file not found: $source_coverage" >&2
fi
"""

    gfa_block = ""
    if gfa is not None:
        gfa_lower = str(gfa).lower()
        if gfa_lower.endswith(".gfa1.gz"):
            gfa_name = "input.gfa1.gz"
        elif gfa_lower.endswith(".gfa.gz"):
            gfa_name = "input.gfa.gz"
        elif gfa_lower.endswith(".gfa1"):
            gfa_name = "input.gfa1"
        else:
            gfa_name = "input.gfa"
        gfa_block = f"""
source_gfa={shlex.quote(str(gfa))}
if [ -f "$source_gfa" ]; then
    case "$source_gfa" in
        /*) absolute_gfa="$source_gfa" ;;
        *) absolute_gfa="$SCRIPT_DIR/$source_gfa" ;;
    esac
    ln -s -- "$absolute_gfa" "$project_dir/{gfa_name}"
else
    echo "Skipping GFA: file not found: $source_gfa" >&2
fi
"""

    reference_paf_block = ""
    if reference_paf is not None:
        reference_name = (
            "ref.align.paf.gz"
            if str(reference_paf).lower().endswith(".gz")
            else "ref.align.paf"
        )
        reference_paf_block = f"""
source_reference_paf={shlex.quote(str(reference_paf))}
if [ -f "$source_reference_paf" ]; then
    case "$source_reference_paf" in
        /*) absolute_reference_paf="$source_reference_paf" ;;
        *) absolute_reference_paf="$SCRIPT_DIR/$source_reference_paf" ;;
    esac
    ln -s -- "$absolute_reference_paf" "$project_dir/{reference_name}"
else
    echo "Skipping reference PAF: file not found: $source_reference_paf" >&2
fi
"""

    fallback_agp = fallback_agp or agp
    cmd = f"""#!/usr/bin/env bash
{command_script_preamble()}set -eu

if [ "$#" -ne 0 ]; then
    echo "Usage: $0" >&2
    exit 2
fi

source_agp={shlex.quote(str(agp))}
fallback_agp={shlex.quote(str(fallback_agp))}
active_agp_record=".c-studio.active-agp"
source_pairs={shlex.quote(str(pairs))}
source_contigsizes={shlex.quote(str(contigsizes))}
min_quality={mapq}
project_dir="c-studio_import"
base_cool="$project_dir/.input.1k.cool"

if [ -s "$active_agp_record" ]; then
    IFS= read -r source_agp < "$active_agp_record"
fi
if [ ! -f "$source_agp" ] && [ -f "$fallback_agp" ]; then
    source_agp="$fallback_agp"
fi
if [ ! -f "$source_agp" ]; then
    echo "Curation AGP not found: $source_agp (fallback: $fallback_agp)" >&2
    exit 1
fi
if [ ! -e "$source_pairs" ]; then
    echo "Pairs input not found: $source_pairs" >&2
    exit 1
fi
if [ ! -f "$source_contigsizes" ]; then
    echo "Contig sizes not found: $source_contigsizes" >&2
    exit 1
fi
if [ -e "$project_dir" ]; then
    echo "Refusing to overwrite existing C-Studio project directory: $project_dir" >&2
    exit 1
fi

mkdir -- "$project_dir"
case "$source_agp" in
    /*) absolute_agp="$source_agp" ;;
    *) absolute_agp="$SCRIPT_DIR/$source_agp" ;;
esac
ln -s -- "$absolute_agp" "$project_dir/input.agp"
{coverage_block}{gfa_block}{reference_paf_block}
cphasing pairs2cool \\
    "$source_pairs" "$source_contigsizes" "$base_cool" \\
    -q "$min_quality" -bs 1000
cphasing-rs cool2mcool "$base_cool" "$project_dir/input.mcool"
rm -f -- "$base_cool"

cat > "$project_dir/README.md" <<'CSTUDIO_README_EOF'
{readme}CSTUDIO_README_EOF

echo "C-Studio project is ready: $project_dir"
"""

    if output is None:
        return cmd

    output = Path(output)
    with open(output, 'w') as out:
        out.write(cmd)
    os.chmod(output, 0o755)
    return str(output)


def generate_curation_cmd(agp, fasta,
                        pairs, binsize, cool_binsize,
                        mapq=1, scaffolding_dir="4.scaffolding", 
                        plot_dir="5.plot",
                        n=0, _3ddna_path="~/software/3d-dna", 
                        output="curation.JBAT.cmd.sh",
                        skip_chromosome_sort=False,
                        chromosome_cool=None,
                        contact_cool=None,
                        cstudio_contigsizes=None,
                        cstudio_depth=None,
                        cstudio_gfa=None,
                        cstudio_reference_paf=None,
                        cstudio_reference_fasta=None):

    pairs_prefix = str(Path(pairs).name).replace(".gz", "").replace(".pairs", "").replace(".pqs", "")
    agp_prefix = str(Path(agp).name).replace(".agp", "")
    binsize_str = to_humanized2(binsize)
    cool_binsize_str = to_humanized2(cool_binsize)
    if chromosome_cool is None:
        chromosome_cool = (
            f"../{str(plot_dir)}/{agp_prefix}.{pairs_prefix}."
            f"q${{min_quality}}.{binsize_str}.chrom.cool"
        )
    if contact_cool is None:
        contact_cool = (
            f"../{str(plot_dir)}/{pairs_prefix}.q${{min_quality}}."
            f"{cool_binsize_str}.cool"
        )
    if skip_chromosome_sort:
        skip_sort_setting = ""
        sort_block = f"""## Step 1: keep mono-reference chromosome order
active_prefix="${{agp_prefix}}"
active_agp="${{active_prefix}}.agp"
cp ../{str(scaffolding_dir)}/{agp} ${{active_agp}}
"""
    else:
        skip_sort_setting = "skip_sort=true # Set to false to run sort-chromosomes\n"
        sort_block = f"""## Step 1 [Optional]: sort chromosomes based on interaction map, which may help the curation
if [ "$skip_sort" = "true" ]; then
    active_prefix="${{agp_prefix}}"
    active_agp="${{active_prefix}}.agp"
    echo "Skipping sort-chromosomes, copying original agp..."
    cp ../{str(scaffolding_dir)}/{agp} ${{active_agp}}
else
    active_prefix="${{agp_prefix}}.sorted"
    active_agp="${{active_prefix}}.agp"
    echo "Running sort-chromosomes..."
    cphasing sort-chromosomes -a ../{str(scaffolding_dir)}/{agp} -m {chromosome_cool} -o ${{active_agp}} --rename
    cphasing plot -a ${{active_agp}} -m {contact_cool} -o ${{active_prefix}}.{pairs_prefix}.q${{min_quality}}.{binsize_str}.wg.png -bs {binsize_str} --add-hap-border --no-lines --disable-natural-sort -oc
fi
"""
    cmd = f"""#!/usr/bin/bash
{command_script_preamble()}
## Please submit the following command in yourself

_3ddna_path={_3ddna_path}
min_quality={mapq}
{skip_sort_setting}

agp_prefix={agp_prefix}

{sort_block}
printf '%s\\n' "${{active_agp}}" > .c-studio.active-agp

## Step 2: visualize the interaction map and curate the assembly
cphasing-rs pairs2mnd -q ${{min_quality}} {pairs} -o {pairs_prefix}.mnd.txt
cphasing utils agp2assembly ${{active_agp}} -o ${{active_prefix}}.assembly

### Step2.1: you can seperately curation each homologous group
cphasing utils split-agp ${{active_agp}} -o separate_groups

cd separate_groups
printf '%s\n' '#!/usr/bin/bash' '# Run relative paths from this script' 'SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"' 'cd "$SCRIPT_DIR"' 'export LC_ALL=C' 'export LANG=C' 'unset LANGUAGE' > to_hic_separate.cmd.sh
for group_agp in `ls *.agp | sort -V`; do
    cphasing utils agp2assembly $group_agp -o $(basename $group_agp .agp).assembly
    echo "bash $_3ddna_path/visualize/run-assembly-visualizer.sh -p true -q ${{min_quality}} -c -r 2500000,1000000,500000,250000,100000,50000,25000,10000,5000 $(basename $group_agp .agp).assembly ../{pairs_prefix}.mnd.txt" 
done >> to_hic_separate.cmd.sh
chmod 755 to_hic_separate.cmd.sh
cd ..

### Step2.2: or directly curate the whole assembly

printf '%s\n' '#!/usr/bin/bash' '# Run relative paths from this script' 'SCRIPT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"' 'cd "$SCRIPT_DIR"' 'export LC_ALL=C' 'export LANG=C' 'unset LANGUAGE' > to_hic.cmd.sh
echo "bash $_3ddna_path/visualize/run-assembly-visualizer.sh -p true -q ${{min_quality}} -c -r 2500000,1000000,500000,250000,100000,50000,25000,10000,5000 ${{active_prefix}}.assembly {pairs_prefix}.mnd.txt" >> to_hic.cmd.sh
chmod 755 to_hic.cmd.sh
echo
echo -e "\\e[1mPlease submit the command 'to_hic.cmd.sh' or 'seperate_groups/to_hic_separate.cmd.sh' for manually adjust assembly in Juicbox\\e[0m"

### Step 2.3: prepare a project directory for C-Studio
echo -e "\\e[1mFor C-Studio, run 'bash curation.c-studio.cmd.sh' and import the resulting c-studio_import directory.\\e[0m"



## Step 3: After curation, convert review.assembly to new agp 
# cphasing utils assembly2agp ${{active_prefix}}.review.assembly -o ${{active_prefix}}.review -n {n}
# cphasing utils agp2fasta ${{active_prefix}}.review.agp {fasta} -o ${{active_prefix}}.review.fasta
    """


    if output is not None:
        with open(output, 'w') as out:
            out.write(cmd)
        os.chmod(output, 0o755)
        if cstudio_contigsizes is None:
            fasta_prefix = Path(fasta)
            while fasta_prefix.suffix in {".fasta", ".fa", ".gz"}:
                fasta_prefix = fasta_prefix.with_suffix("")
            cstudio_contigsizes = f"{fasta_prefix}.contigsizes"
        generate_cstudio_import_cmd(
            pairs,
            cstudio_contigsizes,
            mapq=mapq,
            coverage=cstudio_depth,
            gfa=cstudio_gfa,
            reference_paf=cstudio_reference_paf,
            assembly_fasta=fasta,
            reference_fasta=cstudio_reference_fasta,
            agp=agp,
            fallback_agp=f"../{str(scaffolding_dir)}/{agp}",
            output=Path(output).with_name("curation.c-studio.cmd.sh"),
        )
        return output
    else:
        return cmd


def generate_plot_cmd(pairs, pairs_prefix, contigsizes, agp, 
                        min_quality, init_binsize,
                      binsize, colormap, whitered, balance, mode,
                      output="plot.cmd.sh", *, threads=None):

    thread_arg = f" -t {threads}" if threads is not None else ""
    out_heatmap =  f"groups.q${{min_quality}}.${{heatmap_binsize}}.wg.png"
    out_heatmap2 =  f"groups.q${{min_quality}}.${{heatmap_binsize}}.wg.pdf"
    plot_another_args = ""
    if colormap != "redp1_r":
        plot_another_args += f" -cm {colormap}"
    if whitered:
        plot_another_args += " --whitered"
    if balance:
        plot_another_args += " --balance"

    if mode == "phasing":
        plot_another_args += " --add-hap-border --no-lines"
    
    cmd = f"""#!/usr/bin/bash
{command_script_preamble()}

min_quality={min_quality}
cool_binsize={to_humanized2(init_binsize)}
heatmap_binsize={to_humanized2(binsize)}

if [ ! -f {pairs_prefix}.q${{min_quality}}.${{cool_binsize}}.cool ]; then
    cphasing pairs2cool {pairs} \\
        {contigsizes} {pairs_prefix}.q${{min_quality}}.${{cool_binsize}}.cool \\
        -q ${{min_quality}} -bs ${{cool_binsize}}{thread_arg}
fi
cphasing plot -a {agp} \\
    -m {pairs_prefix}.q${{min_quality}}.${{cool_binsize}}.cool \\
        -o {out_heatmap} -o {out_heatmap2} \\
        -bs ${{heatmap_binsize}} -oc \\
            {plot_another_args}
    """

    with open(output, 'w') as out:
        out.write(cmd)
    
    os.chmod(output, 0o755)

def recommend_binsize_by_genomesize(genomesize):
    """
    Recommend the binsize by genome size.
    """
    
    if genomesize < 5e8:
        binsize = 100000 
        init_binsize = 10000

    elif genomesize < 5e9:
        binsize = 500000
        init_binsize = 10000
    
    elif genomesize < 2e10:
        binsize = 1000000
        init_binsize = 20000
    
    elif genomesize < 5e10:
        binsize = 5000000
        init_binsize = 100000

    else:
        binsize = 10000000
        init_binsize = 200000
    
    return init_binsize, binsize



def is_pairs_with_mapq(pairs):
    """
    Check if the pairs file contains mapq.
    """
    with xopen(pairs) as fp:
        for line in fp:
            if line.startswith("#"):
                continue
            line_list = line.strip().split("\t")
            if len(line_list) <= 7:
                return False 
            else:
                if line_list[7].isdigit():
                    return True
                else:
                    return False

def _vectorized_bins(chromsizes, binsize, *, sort_contigs):
    """Build fixed-width bins, or return None for inputs requiring the caller's fallback."""
    if (not isinstance(binsize, (int, np.integer)) or not 0 < binsize <= 2**53
            or chromsizes.empty or not chromsizes.index.is_unique):
        return None
    if sort_contigs:
        ordered = sorted(chromsizes.items(), key=lambda item: item[0])
        lengths = np.array([length for _, length in ordered])
        codes = chromsizes.index.get_indexer([chrom for chrom, _ in ordered])
    else:
        lengths = chromsizes.to_numpy()
        codes = np.arange(len(chromsizes))
    # Outside float64's exact integer range, preserve the caller's ceil semantics.
    if lengths.dtype.kind not in "iu" or np.any(lengths < 0) or np.any(lengths > 2**53):
        return None
    binsize = int(binsize)
    lengths = lengths.astype(np.int64, copy=False)
    counts = lengths // binsize + (lengths % binsize != 0)
    total = sum(counts.tolist())
    if not 0 < total <= np.iinfo(np.intp).max:
        return None
    offsets = np.cumsum(counts) - counts
    starts = (np.arange(total, dtype=np.int64) - np.repeat(offsets, counts)) * binsize
    ends = np.minimum(starts + binsize, np.repeat(lengths, counts))
    chroms = pd.Categorical.from_codes(
        np.repeat(codes, counts), categories=list(chromsizes.index), ordered=True,
    )
    return pd.DataFrame({"chrom": chroms, "start": starts, "end": ends})


def binnify(chromsizes, binsize, trim_length=0):
    """
    Divide a genome into evenly sized bins.

    Parameters
    ----------
    chromsizes : Series
        pandas Series indexed by chromosome name with chromosome lengths in bp.
    binsize : int
        size of bins in bp
    trim_length: int
        length to trim at the termini of the contig
    Returns
    -------
    bins : `pandas.DataFrame`
        Dataframe with columns: ``chrom``, ``start``, ``end``.

    """

    binsize = int(binsize)
    if not trim_length:
        bins = _vectorized_bins(chromsizes, binsize, sort_contigs=True)
        if bins is not None:
            return bins

    chrom_list = []
    start_list = []
    end_list = []
    for chrom, clen in sorted(chromsizes.items(), key=lambda x: x[0]):
        n_bins = int(np.ceil(clen / binsize))
        binedges = np.arange(0, (n_bins + 1)) * binsize
        binedges[-1] = clen
        chrom_list.extend([chrom] * n_bins)
        if trim_length:
            if clen > trim_length * 3:
                # binedges[0] = binedges[0] + trim_length
                # if (binedges[-1] - binedges[-2]) > trim_length:
                #     binedges[-2] = binedges[-2] - trim_length
                binedges = np.clip(binedges, trim_length, clen - trim_length)

        start_list.extend(binedges[:-1])
        end_list.extend(binedges[1:])
        

    bintable = pd.DataFrame({
        "chrom": chrom_list,
        "start": start_list,
        "end": end_list
    })

    # if trim_length:
    #     bintable = bintable[bintable['start'] < bintable['end']]

    # bintable = bintable.sort_values(["chrom", "start"]).reset_index(drop=True)
    bintable["chrom"] = pd.Categorical(
        bintable["chrom"], categories=list(chromsizes.index), ordered=True
    )

    return bintable


def porec_downsample(porec_table, n, threads=10):
    import polars as pl

    configure_polars_threads(threads)

    HEADER = ["read_idx", "read_length",
              "read_start", "read_end", 
              "strand", "chrom", "start", 
              "end", "mapping_quality", 
              "identity", "filter_reason"]
    df = pl.read_csv(porec_table, separator='\t', 
                        has_header=False, 
                        new_columns=HEADER)

    total_read_idxes = df.unique("read_idx")['read_idx']
   
    total_read_count = len(total_read_idxes)
    df_grouped_nuinque = df.groupby(['read_idx']).agg(pl.col("chrom").count().alias("n_unique"))

    df_grouped_nuinque_db = df_grouped_nuinque.to_pandas()
    df_grouped_nuinque_db.set_index('read_idx', inplace=True)
    df_grouped_nuinque_db = df_grouped_nuinque_db.to_dict()['n_unique']
    total_read_idxes = total_read_idxes.to_pandas().to_frame()

    total_read_idxes['count'] = total_read_idxes['read_idx'].map(df_grouped_nuinque_db.get)
    total_pairs = (total_read_idxes['count'] * (total_read_idxes['count'] - 1) / 2).sum()
    median_count = int(total_read_idxes['count'].median())
    random_state = np.random.RandomState(12345)

    for n in listify(n):
        if n == 0:
            continue
        logger.debug(f"Total read count: {total_read_count}")
        if (n // median_count) >= total_read_count:
            read_idxes = total_read_idxes
        else:
            read_idxes = total_read_idxes.sample(n // median_count, random_state=random_state)
        read_idxes = read_idxes.sort_values(by='read_idx')

        read_idxes.set_index('read_idx', inplace=True)
        

        m = int((read_idxes['count'] * (read_idxes['count'] - 1) // 2).sum())
    
        logger.info(f"Initially generated {m} pairs")
        while  m > n and not read_idxes.empty:
            old_m = m
            
            batch_size = (m - n) // 10
            logger.debug(f"Batch size {batch_size}")
            read_idx = read_idxes.sample(batch_size, random_state=random_state).index
            logger.debug(f"Remove {len(read_idx)}")
            read_idxes.drop(read_idx, inplace=True)
        
            m = int((read_idxes['count'] * (read_idxes['count'] - 1) / 2).sum())
            logger.debug(f"Generated {m} pairs")
            if m == old_m:
                break

        read_idxes = set(read_idxes.index.tolist())

        _df = df.filter(pl.col("read_idx").is_in(read_idxes))
        with xopen(f"random.{n}.{porec_table}", 'w') as out:
            _df.write_csv(out, separator='\t', include_header=False)


def pairs_pqs_downsample(pairs, n, min_mapq=0, threads=10):
    import polars as pl
    pl.enable_string_cache()
    from joblib import Parallel, delayed
    from pytools import natsorted
    from .pqs import PQS 
    from .core import Pairs2

    configure_polars_threads(threads)
    
    if Path(pairs).is_dir():
        p = PQS(pairs)
        p.init_read()
        chunksize = p._metadata['chunksize']
        chunks = natsorted(p.read(pairs, min_mapq=min_mapq, return_as="files"), key=str)

        if min_mapq == 0:
           
            last_file = pl.read_parquet(chunks[-1])
            last_file_length = len(last_file)

            length = chunksize * len(chunks[:-1]) + last_file_length

            np.random.seed(12345)
            for _n in listify(n):
                if length > _n:
                    
                    idxes = np.random.choice(length, size=_n, replace=False)
                    idxes.sort()

                    output_dir = f"random.{_n}.pairs.pqs"
                    Path(output_dir).mkdir(exist_ok=True)
                    Path(f"{output_dir}/q0").mkdir(parents=True, exist_ok=True)
                    Path(f"{output_dir}/q1").mkdir(parents=True, exist_ok=True)

                    shutil.copy(f"{pairs}/_metadata", output_dir)
                    shutil.copy(f"{pairs}/_readme", output_dir)
                    shutil.copy(f"{pairs}/_contigsizes", output_dir)
                    

                    def process_parquet(parquet_path, idxes, chunksize, output_dir):
                        parquet_idx = int(Path(parquet_path).stem)
                        local_idxes = idxes[(idxes >= parquet_idx * chunksize) & (idxes < (parquet_idx + 1) * chunksize)] - (parquet_idx * chunksize)
                        df = pl.read_parquet(parquet_path)
                        res_df = df[local_idxes]

                        res_df.write_parquet(f"{output_dir}/q0/{parquet_idx}.parquet")
                        res_df.filter(pl.col("mapq") > 0).write_parquet(f"{output_dir}/q1/{parquet_idx}.parquet")

                    args = [(parquet, idxes, chunksize, output_dir) for parquet in chunks]

                    Parallel(n_jobs=threads, backend=PolarsLimitedLokyBackend())(
                        delayed(process_parquet)(*i) for i in args
                    )
                                    
                else:
                    logger.warning(f"The total length of the input pairs is not enough to sample {_n} records, exit")
                    sys.exit(-1)
                    
        else:
            df = pl.scan_parquet(f"{pairs}/q1/*.parquet")
            length = len(df.collect())

            np.random.seed(12345)

            for _n in listify(n):
                if length > _n:
                    idxes = np.random.choice(length, size=_n, replace=False)
                    idxes.sort()

                    output_dir = f"random.{_n}.pairs.pqs"
                    Path(output_dir).mkdir(exist_ok=True)
                    Path(f"{output_dir}/q0").mkdir(parents=True, exist_ok=True)
                    Path(f"{output_dir}/q1").mkdir(parents=True, exist_ok=True)

                    shutil.copy(f"{pairs}/_metadata", output_dir)
                    shutil.copy(f"{pairs}/_readme", output_dir)
                    shutil.copy(f"{pairs}/_contigsizes", output_dir)

                    for parquet in chunks:
                        df = pl.read_parquet(parquet)
                        length = len(df)
                        res_df = df[idxes[idxes < length]]

                        res_df.write_parquet(f"{output_dir}/q0/{Path(parquet).stem}.parquet")
                        res_df.write_parquet(f"{output_dir}/q1/{Path(parquet).stem}.parquet")

                        idxes = idxes - length
                        idxes = idxes[idxes >= 0]
                else:
                    logger.warning(f"The total length of the input pairs is not enough to sample {_n} records, exit")
                    sys.exit(-1)
                
    else:

        p = Pairs2(pairs) 
        
        for n in listify(n):
            if n == 0:
                continue
        
            cmd = ["cphasing-rs", "pairs-downsample", str(pairs),
                    "-n", str(n), "-o", f"random.{n}.{pairs}"] 
            
            flag = run_cmd(cmd)



def parse_split_contigs(contig):
    contig, _range = contig.rsplit("|", 1)
    start, end = _range.split("_")
    start, end = int(start), int(end)

    return contig, start, end

def iter_split_fasta_records(fasta, contigsizes):
    """Yield split FASTA records without materializing a temporary FASTA."""
    from collections import defaultdict

    regions = defaultdict(list)
    for raw_contig in contigsizes.index:
        contig, start, end = parse_split_contigs(raw_contig)
        if start != end:
            regions[contig].append((raw_contig, start, end))

    for contig, seq in read_fasta_yield(fasta):
        for raw_contig, start, end in regions.get(contig, ()):
            yield raw_contig, seq[start:end]


def get_fasta_from_split_contig(fasta, contigsizes, output):
    # fasta_dict = read_fasta(fasta)
    
    # raw_contigs = contigsizes.index.tolist()
    # contigs = contigsizes.index.map(parse_split_contigs).tolist()
    # with open(output, 'w') as out:
    #    for raw_contig, (contig, start, end) in zip(raw_contigs, contigs):
    #        if start == end:
    #             continue
    #        out.write(f">{raw_contig}\n{fasta_dict[contig][start: end]}\n")

    with open(output, 'w') as out:
        for raw_contig, sub_seq in iter_split_fasta_records(fasta, contigsizes):
            out.write(f">{raw_contig}\n{sub_seq}\n")


    # with xopen(fasta) as handle, open(output, 'w') as out:
    #     for title, seq in SimpleFastaParser(handle):
    #         contig = title.split(None, 1)[0]
            
    #         if contig in regions:
    #             for raw_contig, start, end in regions[contig]:
    #                 sub_seq = seq[start:end]
    #                 out.write(f">{raw_contig}\n{sub_seq}\n")
                
    
    return output 


def determine_split_length(
    contigsizes_df: pd.DataFrame,
    max_split_len: int = 20_000_000,
    min_split_len: int = 1_000_000,
    outlier_factor: float = 5.0 # 3.0
):
    if contigsizes_df.empty:
        logger.warning("Contig sizes data is empty. Cannot determine split_length.")
        return None

    lengths = contigsizes_df['length']
    
    if len(lengths) < 10: 
        logger.info("Too few contigs to perform automatic splitting.")
        return None

    max_len = lengths.max()
    p95_len = lengths.quantile(0.95)
    median_len = lengths.median()

    logger.info(f"Contig length stats: Max={max_len/1e6:.2f}Mb, 95th-percentile={p95_len/1e6:.2f}Mb, Median={median_len/1e3:.2f}Kb.")

   
    if max_len > p95_len * outlier_factor and max_len > max_split_len:

        split_len = int(min(p95_len, max_split_len))
        split_len = int(max(split_len, min_split_len))
        split_len = (split_len // 1000_000 + 1) * 1000_000 
        logger.info(f"Outlier contig detected (max: {max_len/1e6:.2f}Mb). Activating splitting.")
        logger.info(f"Automatic split_length set to: {split_len/1e6:.2f}Mb.")
        return split_len
    else:
        logger.info("Contig length distribution is relatively uniform. Deactivating splitting.")
        return None


def cluster_from_hifiasm_haps(fasta, pattern=r'(h\d+)tg.*'):
    """
    Cluster contigs based on hifiasm haplotig names.
    """
    import re
    from collections import defaultdict

    cluster_dict = defaultdict(list)


    for title, seq in read_fasta_yield(fasta):
        match = re.match(pattern, title)
        if match:
            cluster_id = match.group(1)
            cluster_dict[cluster_id].append((title))
        else:
            logger.warning(f"Contig {title} does not match the expected pattern and will be skipped.")

    return dict(cluster_dict)


def rename_cool(coolfile, chrom_mapping, outcool):
    """
    Rename and optionally invert chromosomes in a cool file based on a mapping dictionary.

    Params:
    --------
    coolfile: str
        Input cool file path
    chrom_mapping: dict
        Dictionary of {old_chrom: (new_chrom, strand)} or {old_chrom: new_chrom}.
        Strand can be '+' or '-'. If '-', the contact matrix for that chromosome will be reversed (flipped).
    outcool: str
        Output cool file path
    """
    import cooler
    import numpy as np
    
    logger.info(f"Loading `{coolfile}` for renaming and/or flipping ...")
    cool = cooler.Cooler(coolfile)
    
    bins = cool.bins()[:]
    pixels = cool.pixels()[:]

    bins['chrom'] = bins['chrom'].astype(str)

    bin_mapping_array = np.arange(len(bins))
    
    for chrom in bins['chrom'].unique():
        if chrom in chrom_mapping:
            val = chrom_mapping[chrom]
            if isinstance(val, (tuple, list)) and len(val) >= 2:
                new_chrom, strand = val[0], val[1]
            else:
                new_chrom, strand = val, '+'
            
            if strand == '-':
                c_bins = bins[bins['chrom'] == chrom].index.values
                if len(c_bins) > 0:
                    S, E = c_bins.min(), c_bins.max()
                    bin_mapping_array[S:E+1] = E - (bin_mapping_array[S:E+1] - S)

    if not np.array_equal(bin_mapping_array, np.arange(len(bins))):
        logger.info("Flipping specific chromosomes ...")
        b1 = bin_mapping_array[pixels['bin1_id'].values]
        b2 = bin_mapping_array[pixels['bin2_id'].values]
        
        mask = b1 > b2
        pixels['bin1_id'] = np.where(mask, b2, b1)
        pixels['bin2_id'] = np.where(mask, b1, b2)
        
        logger.info("Sorting pixels ...")
        pixels = pixels.sort_values(by=['bin1_id', 'bin2_id']).reset_index(drop=True)

    def _get_new_chrom(x):
        if x in chrom_mapping:
            val = chrom_mapping[x]
            return val[0] if isinstance(val, (tuple, list)) else val
        return x

    bins['chrom'] = bins['chrom'].map(_get_new_chrom)

    logger.info(f"Creating new cool file: `{outcool}` ...")
    cooler.create_cooler(outcool, bins, pixels)
    logger.info("Renaming (and flipping) chromosomes finished.")


def merge_assemblies(input_files, output_file):
    """
    Merge multiple .assembly files into one while properly renumbering the contig IDs.

    Params:
    --------
    input_files: list
        List of input .assembly file paths.
    output_file: str
        Output merged .assembly file path.
    """
    new_id = 1
    merged_contigs = []
    merged_paths = []

    logger.info(f"Merging {len(input_files)} assembly files into `{output_file}` ...")

    for file_path in input_files:
        id_mapping = {}
        with open(file_path, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                
                if line.startswith('>'):
                    parts = line.split()
                    contig_name = parts[0]
                    old_id = parts[1]
                    length = parts[2]
                    
                    id_mapping[old_id] = str(new_id)
                    merged_contigs.append(f"{contig_name} {new_id} {length}")
                    new_id += 1
                
                else:
                    new_path = []
                    for item in line.split():
                        sign = "-" if item.startswith("-") else ""
                        abs_val = item.lstrip("-")
                        if abs_val in id_mapping:
                            new_path.append(f"{sign}{id_mapping[abs_val]}")
                        else:
                            new_path.append(item)
                    merged_paths.append(" ".join(new_path))
    
    with open(output_file, 'w') as out:
        for contig in merged_contigs:
            out.write(contig + '\n')
        for path in merged_paths:
            out.write(path + '\n')
            
    logger.info("Merging assemblies finished.") 
