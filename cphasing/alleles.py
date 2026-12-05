#!/usr/bin/env python
# -*- coding:utf-8 -*-


import logging
import json
import math
import os
import os.path as op
import sys
import re

import pandas as pd
import numpy as np
from scipy import sparse

from Bio import SeqIO
from collections import Counter, defaultdict, OrderedDict
from joblib import Parallel, delayed
from itertools import combinations, permutations
from io import StringIO
from subprocess import PIPE, Popen
from shutil import which
from pathlib import Path
from pyfaidx import Fasta

from .core import AlleleTable
from .utilities import (
    list_flatten,
    parse_split_contigs,
    read_fasta,
    read_fasta_yield,
    xopen,
)


from .utilities import (
    cmd_exists, 
    choose_software_by_platform,
    run_cmd, 
    get_genome_size,
    humanized2numeric
)

logger = logging.getLogger(__name__)


class PartigLine:
    def __init__(self, line):
        line_list = line.strip().split()
        if line_list[0] == "C":
            self.type = line_list[0]
            self.seqName = line_list[1]
            self.seqLen = line_list[2]
            self.minimizerConsidered = line_list[3]
            self.mzUnique = line_list[4]
        else:
            self.type = line_list[0]
            self.seqName1 = line_list[1]
            self.seqName2 = line_list[2]
            self.strand = line_list[3]
            self.mzConsidered1 = line_list[4]
            self.mzConsidered2 = line_list[5]
            self.mzShared = line_list[6]
            self.kmerSimilarity = line_list[7]

class PartigRecords:
    def __init__(self, infile, symmetric=True):
        self._file = infile
        # logger.info(f'Load file `{self._file}`.')
        self.symmetric = symmetric
        self.parse()

    def parse(self):
        self.C = []
        self.S = []
        with open(self._file) as fp:
            for line in fp:
                line = PartigLine(line)
                if line.type == 'C':
                    self.C.append(line)
                else:
                    self.S.append(line)
    
    @property
    def nSeq(self):
        return len(self.C)

    @property
    def seqNames(self):
        names = [name.seqName for name in self.C]

        return names

    @property
    def pairs(self):
        if self.symmetric:
            return [(i.seqName1, i.seqName2) for i in self.S]
        else:
            return [(i.seqName1, i.seqName2) for i in self.S 
                                if i.seqName1 < i.seqName2]
    
    @property
    def orientation(self):
        if self.symmetric:
            return {(i.seqName1, i.seqName2): i.strand for i in self.S}
        else:
            return {(i.seqName1, i.seqName2): i.strand for i in self.S 
                                            if i.seqName1 < i.seqName2}

    def convert(self, fasta: OrderedDict):
        """
        convert ID to contig name.

        """

        fastadb = dict(zip(self.seqNames, fasta))
    
        for i in range(len(self.C)):
            self.C[i].seqName = fastadb[self.C[i].seqName]
        
        for i in range(len(self.S)):
            self.S[i].seqName1 = fastadb[self.S[i].seqName1]
            self.S[i].seqName2 = fastadb[self.S[i].seqName2]

    def convertToIndex(self):
        """
        convert ID to index.
        """
        db = {}
        for i in range(len(self.C)):
            db[self.C[i].seqName] = i  
            self.C[i].seqName = i 

        for i in range(len(self.S)):
            self.S[i].seqName1 = db[self.S[i].seqName1]
            self.S[i].seqName2 = db[self.S[i].seqName2]
    
    def get_minimizerConsidered_dict(self):
        """
        get a dictionary that contains the minimizerConsidered informations.

        Returns:
        --------
        db: dict

        Examples:
        --------
        >>> pr.convert(fasta_db)
        >>> pr.get_minimizerConsidered_dict()
        Ordereddict(('utg0000001l', 33333))
        
        """
        db = OrderedDict()
        for i in self.C:
            db[i.seqName] = int(i.minimizerConsidered)
        
        return db

    def to_alleletable(self, fasta_db, output, fmt="allele2", k=0, 
                       is_filter=True,
                       filter_value=5000):
        """
        convert partig table to allele table

        Params:
        --------
        fasta: str
            path of fasta file
        output: _io.TextIOWrapper
            writable object of output file
        fmt: str, [default: 'allele2']
            the format of alleletable, must in {'allele1', 'allele2'}

        Examples:
        --------
        >>> out = open('output.allele.table', 'w')
        >>> pr.to_alleletable('sample.fasta', out)
        """
        self.convert(fasta_db)
        i = 0

        if fmt == "allele2":
            for record in self.C:
                print(f"#{record.seqName} "
                      f"{record.seqLen} "
                      f"{record.minimizerConsidered} "
                      f"{record.mzUnique}", file=output) 
            
        
        for record in self.S:
            i += 1
            
            if fmt == "allele1":
                print(i, i, record.seqName1, 
                            record.seqName2, sep='\t', file=output)
            elif fmt == "allele2":
                strand = 1 if record.strand == "+" else -1
                # if k:
                #     if int(record.mzShared) * k * float(record.kmerSimilarity) < filter_value:
                #         continue 
                if is_filter:
                    record.kmerSimilarity = float(record.kmerSimilarity)
                    similarity1 = int(record.mzShared) / int(record.mzConsidered1)
                    similarity2 = int(record.mzShared) / int(record.mzConsidered2)
                    if similarity1 > record.kmerSimilarity or similarity2 > record.kmerSimilarity:
                        record.kmerSimilarity = max([similarity1, similarity2])
                        if record.kmerSimilarity  > 1.0:
                            record.kmerSimilarity = 1.0

                    if record.kmerSimilarity < 0.80:
                        continue

                    record.kmerSimilarity = f"{record.kmerSimilarity:.4}"

                print(i, i, record.seqName1, 
                            record.seqName2, 
                            record.mzConsidered1,
                            record.mzConsidered2,
                            record.mzShared,
                            record.kmerSimilarity, 
                            strand, sep='\t', file=output)


class PartigAllele:
    def __init__(self,
                    fasta,
                    k=19,
                    w=19,
                    c=100,
                    n=5,
                    m=0.8,
                    d=0.2,
                    filter_value=1000,
                    output='Allele.ctg.table',
                    threads=4,
                    log_dir='logs'):
        self.fasta = fasta
        
        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
            fasta_prefix = fasta_prefix.with_suffix("")
        self.prefix = fasta_prefix
        self.partig_res = f"{self.prefix}.similarity.res"

        if Path(f"{fasta}.fai").exists():
            self.fasta_db = pd.read_csv(f"{fasta}.fai", sep='\t', header=None)[0].tolist()
        elif Path(f"{self.prefix}.contigsizes").exists():
            self.fasta_db = pd.read_csv(f"{self.prefix}.contigsizes", sep='\t', header=None, index_col=0)[0].to_dict()
        else:
            # self.fasta_db = list(x[0] for x in read_fasta_yield(fasta))
            self.fasta_db = []
            with xopen(fasta, 'rt') as f:
                for line in f:
                    if line.startswith('>'):
                        self.fasta_db.append(line[1:].strip().split()[0])

        ## parameters for partig
        self.k = k
        self.w = w
        self.c = c 
        self.n = n
        self.m = m 
        self.d = d
        self.filter_value = filter_value
        self.slide_window = 100_000_000

        self.output = output
        self.threads = threads
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self.path = choose_software_by_platform('partig')
        if not cmd_exists(self.path):
            logger.error(f'No such command of `{self.path}`.')
            sys.exit()

    def split_contig(self):
        """
        Split contig when contig > 130 Mb to fix error of partig
        """
        from .utilities import get_contig_length

        contigsize = get_contig_length(self.fasta)
        if any(list(map(lambda x: x > 130_000_000, contigsize.values()))):
            
            cmd = ["cphasing-rs", "slidefastq", "-w", str(self.slide_window), str(self.fasta),
                    "-o", f"tmp.{self.prefix}.slide.fasta"]
            flag = run_cmd(cmd, log=f"logs/{self.prefix}.fasta.slide.log")
            assert flag == 0, "Failed to execute command, please check log."
            
            self.fasta = f"tmp.{self.prefix}.slide.fasta"

            return True 
    
        else:
            return False
        
    def partig(self):
        """
        get partig record
        """
        cmd = [self.path, f'-k{self.k}', f'-w{self.w}',
                f'-m{self.m}', f'-c{self.c}', f'-n{self.n}',
                f'-d{self.d}', f'-t{self.threads}', self.fasta]
        
        logger.info('Calculating the similarity of sequences ...')
        pipelines = []
        try:
            pipelines.append(
                Popen(cmd, stdout=open(self.partig_res, 'w'),
                stderr=open(f"{self.log_dir}/{self.prefix}.alleles.core.log", 'w'),
                bufsize=-1)
            )
            pipelines[-1].wait()
        except:
            raise Exception('Failed to execute command:' 
                                f'\t{cmd}.')
        finally:
            for p in pipelines:
                if p.poll() is None:
                    p.terminate()
                else:
                    assert pipelines != [], \
                        "Failed to execute command, please check log."
                if p.returncode != 0:
                    raise Exception('Failed to execute command:' 
                                        f'\t{" ".join(cmd)}.')

    def get_pr(self):
        self.pr = PartigRecords(self.partig_res)
        self.pr.convert(self.fasta_db)

    def to_alleletable(self, fmt="allele2"):
        
        if self.is_split:
            with open(f"tmp.{self.prefix}.allele.table", 'w') as output:
                self.pr.to_alleletable(self.fasta_db, output, fmt, self.k, 
                                       is_filter=True)
            
            header_lines = []
            lines = []
            with open(f"tmp.{self.prefix}.allele.table", 'r') as fp:
                for line in fp:
                    if line.strip().startswith("#"):
                        header_lines.append(line.strip().split())
                    else:
                        lines.append(line.strip().split())
            header = pd.DataFrame(header_lines).astype({1: np.int64, 2: np.int64, 3: np.int64})
            if len(lines) != 0:
                data = pd.DataFrame(lines).astype({4: np.int64, 5: np.int64,
                                                6: np.int64, 7: np.float64,
                                                8: np.int8})
                
                data[2] = data[2].str.rsplit('_', n=1).map(lambda x: x[0])
                data[3] = data[3].str.rsplit('_', n=1).map(lambda x: x[0])
                data = data[(data[4] > 1000) & (data[5] > 1000)]
                max_idx = data.groupby([2, 3, 8], as_index=False).agg({6: "sum"})
                
                max_idx = max_idx.loc[max_idx.groupby([2, 3])[6].idxmax()].drop(6, axis=1)
                max_idx.set_index([2, 3], inplace=True)
                data = data.groupby([2, 3]).agg(
                                                {4: "sum", 5: "sum",
                                                6: "sum", 7: "mean", 
                                                })

                data = pd.concat([data, max_idx], axis=1).reset_index()
                data = data[data[6] > 500]
                data = data[data[7] > 0.8]
                data[7] = data[7].map(lambda x: f'{x: .4f}')
                header[0] = header[0].str.rsplit('_', n=1).map(lambda x: x[0])
                header = header.groupby([0]).agg("sum").reset_index()

                header.to_csv(self.output, sep=' ', header=None, index=None)
                data.reset_index().reset_index().to_csv(self.output, mode='a', sep='\t', header=None, index=None)    
            else:
                with open(self.output, 'w') as out:
                    pass 

            if Path(f"tmp.{self.prefix}.allele.table").exists():
                    os.remove(f"tmp.{self.prefix}.allele.table")
        else:
            with open(self.output, 'w') as output:
                self.pr.to_alleletable(self.fasta_db, output, fmt, self.k, 
                                       is_filter=True, filter_value=self.filter_value)
        logger.info(f'Successful output allele table in `{self.output}`.')

    def run(self):
        # self.is_split = self.split_contig()
        self.is_split = False
        self.partig()
        self.get_pr()
        self.to_alleletable()

        if self.is_split:
            if Path(f"tmp.{self.prefix}.slide.fasta").exists():
                os.remove(f"tmp.{self.prefix}.slide.fasta")
            if Path(f"tmp.{self.prefix}.slide.fasta.fai").exists():
                os.remove(f"tmp.{self.prefix}.slide.fasta.fai")


class CPhasingRsAllele:
    """Run the native ``cphasing-rs alleles`` backend.

    The constructor mirrors :class:`PartigAllele` so callers can select either
    backend without changing the surrounding trim, split, or merge workflow.
    The Rust backend already writes the CPhasing allele-table format directly,
    so no intermediate partig table or Python conversion is required.
    """

    def __init__(self,
                    fasta,
                    k=19,
                    w=19,
                    c=100,
                    n=5,
                    m=0.8,
                    d=0.2,
                    filter_value=1000,
                    output='Allele.ctg.table',
                    threads=4,
                    log_dir='logs',
                    trim_length=0,
                    log_prefix=None,
                    split_regions=None):
        self.fasta = fasta
        self.k = k
        self.w = w
        self.c = c
        self.n = n
        self.m = m
        self.d = d
        self.filter_value = filter_value
        self.output = output
        self.threads = threads
        self.trim_length = trim_length
        self.split_regions = split_regions
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
            fasta_prefix = fasta_prefix.with_suffix("")
        self.prefix = Path(log_prefix) if log_prefix is not None else fasta_prefix

        self.path = choose_software_by_platform('cphasing-rs')
        if not cmd_exists(self.path):
            raise FileNotFoundError(
                f"Required command `{self.path}` was not found. "
                "Install cphasing-rs and ensure it is available on PATH."
            )

    def run(self, stdin_writer=None):
        cmd = [
            self.path,
            'alleles',
            '-k', str(self.k),
            '-w', str(self.w),
            '-c', str(self.c),
            '-n', str(self.n),
            '-m', str(self.m),
            '-d', str(self.d),
            '--trim-length', str(self.trim_length),
            '-t', str(self.threads),
            '-o', str(self.output),
        ]
        if self.split_regions is not None:
            cmd.extend(['--split-regions', str(self.split_regions)])
        cmd.append(str(self.fasta))
        logger.info('Calculating sequence similarity ...')
        log = self.log_dir / f"{self.prefix}.alleles.core.log"
        if stdin_writer is None:
            flag = run_cmd(cmd, log=str(log), log_command=False)
        else:
            # logger.info('Running command:')
            # logger.info('\t' + ' '.join(cmd))
            with open(log, 'w') as errout:
                process = Popen(
                    cmd,
                    stdin=PIPE,
                    stderr=errout,
                    bufsize=1024 * 1024,
                )
                try:
                    stdin_writer(process.stdin)
                    process.stdin.close()
                    flag = process.wait()
                except Exception:
                    if process.stdin is not None and not process.stdin.closed:
                        try:
                            process.stdin.close()
                        except (BrokenPipeError, OSError):
                            pass
                    if process.poll() is None:
                        process.terminate()
                    process.wait()
                    raise
        if flag != 0:
            raise RuntimeError(
                "Failed to execute command: "
                f"`{' '.join(cmd)}`. Check `{log}` for details."
            )
        logger.info(f'Successful output allele table in `{self.output}`.')


def _parent_codes(column):
    """Split each distinct region name once; assign codes in parent name order."""
    split_codes, split_names = pd.factorize(column)
    if split_codes.min() < 0 or not all(isinstance(name, str) for name in split_names):
        return None
    parents = [name.partition("|")[0] for name in split_names]
    # Use the pandas CSV path for labels requiring special quoting.
    if any(not name or any(char in name for char in '\t\n\r"') for name in parents):
        return None
    parent_codes, names = pd.factorize(np.asarray(parents, dtype=object), sort=True)
    return parent_codes[split_codes], names


def _try_write_split_allele_rows(frame, out):
    """Merge integer minimizer counts for the standard numeric allele2 schema."""
    import polars as pl

    counts = ('mz1', 'mz2', 'mzShared', 'strand')
    if any(frame[c].dtype != np.dtype('int64') for c in counts):
        return False
    scores = frame['similarity'].to_numpy()
    if scores.dtype not in (np.dtype('float64'), np.dtype('int64')):
        return False
    if scores.dtype.kind == 'f' and (np.isnan(scores).any()
                                      or np.any((scores == 0) & np.signbit(scores))):
        return False
    left_data, right_data = _parent_codes(frame[1]), _parent_codes(frame[2])
    if left_data is None or right_data is None:
        return False
    left, left_names = left_data
    right, right_names = right_data
    strand = frame['strand'].to_numpy()
    # This order matches the original sorted groupby on (left, right, strand).
    order = np.lexsort((strand, right, left))
    left, right, strand = left[order], right[order], strand[order]
    pair_change = (left[1:] != left[:-1]) | (right[1:] != right[:-1])
    pair_starts = np.r_[0, np.flatnonzero(pair_change) + 1]
    strand_starts = np.r_[0, np.flatnonzero(pair_change | (strand[1:] != strand[:-1])) + 1]
    shared = frame['mzShared'].to_numpy()[order]
    by_strand = np.add.reduceat(shared, strand_starts)

    # Ties in the original function depend on pandas' sort over ALL strand
    # groups. Sorting tied pairs separately would change some selected strands.
    sorted_groups = pd.Series(by_strand).sort_values().index.to_numpy()
    ranks = np.empty_like(sorted_groups)
    ranks[sorted_groups] = np.arange(len(sorted_groups))
    best_rank = np.maximum.reduceat(ranks, np.searchsorted(strand_starts, pair_starts))
    winners = strand[strand_starts[sorted_groups[best_rank]]]

    similarity = np.maximum.reduceat(scores[order], pair_starts)
    # Use the same decimal rendering as pandas (including scientific notation).
    sim_codes, sim_values = pd.factorize(similarity)
    sim_text = pl.Series(sim_values.astype(str).tolist()).gather(sim_codes)
    row_ids = np.arange(len(pair_starts))
    rows = pl.DataFrame({
        "index1": row_ids, "index2": row_ids,
        "left": pl.Series(left_names).gather(left[pair_starts]),
        "right": pl.Series(right_names).gather(right[pair_starts]),
        "mz1": np.add.reduceat(frame['mz1'].to_numpy()[order], pair_starts),
        "mz2": np.add.reduceat(frame['mz2'].to_numpy()[order], pair_starts),
        "mzShared": np.add.reduceat(shared, pair_starts),
        "similarity": sim_text, "strand": winners,
    })
    out.flush()
    rows.write_csv(out, separator="\t", include_header=False)
    return True


def merge_split_allele_table(output_split, output):
    """Merge a split-contig allele table back to original contig names."""
    allele_df = AlleleTable(output_split, sort=False, fmt="allele2").data
    if allele_df.empty:
        logger.error(f"Couldn't load any allelic information from `{output_split}`")
        return False

    contig_totals = {}
    with open(output_split) as fp:
        for line in fp:
            if not line.startswith("#"):
                continue
            fields = line[1:].strip().split(" ")
            split_contig, split_length, minimizers, unique_minimizers = fields
            contig, _, _ = parse_split_contigs(split_contig)
            totals = contig_totals.setdefault(contig, [0, 0, 0])
            totals[0] += int(split_length)
            totals[1] += int(minimizers)
            totals[2] += int(unique_minimizers)

    logger.info("Merging allele table from split contigs ...")
    with open(output, 'w') as out:
        for contig, totals in contig_totals.items():
            print(f"#{contig} {totals[0]} {totals[1]} {totals[2]}", file=out)

        if _try_write_split_allele_rows(allele_df, out):
            logger.info(f"Merged allele table saved to `{output}`.")
            return True

        allele_df[1] = allele_df[1].str.split("|", n=1).str[0]
        allele_df[2] = allele_df[2].str.split("|", n=1).str[0]
        grouped = allele_df.groupby([1, 2, 'strand'], as_index=False).agg({
            'mz1': 'sum',
            'mz2': 'sum',
            'mzShared': 'sum',
            'similarity': 'max',
        })
        max_strand = (
            grouped.sort_values('mzShared')
            .drop_duplicates(subset=[1, 2], keep='last')
            .set_index([1, 2])['strand']
        )
        allele_df = grouped.groupby([1, 2]).agg({
            'mz1': 'sum',
            'mz2': 'sum',
            'mzShared': 'sum',
            'similarity': 'max',
        })
        allele_df['strand'] = max_strand
        allele_df.reset_index().reset_index().reset_index().to_csv(
            out,
            sep='\t',
            header=None,
            index=None,
        )

    logger.info(f"Merged allele table saved to `{output}`.")
    return True


def run_split_alleles_regions(
        fasta,
        contigsizes,
        k=19,
        w=19,
        c=60,
        n=5,
        m=0.5,
        d=0.2,
        trim_length=0,
        output='Allele.ctg.table',
        threads=4,
        log_dir='logs'):
    """Let Rust split the original FASTA from a four-column regions table."""
    import hashlib
    import json

    source_path = Path(fasta)
    output_path = Path(output)
    output_split = Path(str(output_path).replace(
        ".allele.table",
        ".split.allele.table",
    ))
    region_lines = []
    for split_name in contigsizes.index:
        source_contig, start, end = parse_split_contigs(split_name)
        if start != end:
            region_lines.append(
                f"{split_name}\t{source_contig}\t{start}\t{end}\n"
            )
    region_payload = ''.join(region_lines)
    regions_path = Path(str(output_path).replace(
        ".allele.table",
        ".split.regions.tsv",
    ))
    if regions_path == output_path:
        regions_path = Path(f"{output_path}.split.regions.tsv")
    existing_regions = None
    try:
        existing_regions = regions_path.read_text()
    except OSError:
        pass
    if existing_regions != region_payload:
        regions_path.write_text(region_payload)
    try:
        source_stat = source_path.stat()
        source_identity = {
            'path': str(source_path.absolute()),
            'size': source_stat.st_size,
            'mtime_ns': source_stat.st_mtime_ns,
        }
    except OSError:
        source_identity = {'path': str(source_path.absolute())}
    backend_path = Path(choose_software_by_platform('cphasing-rs'))
    try:
        backend_stat = backend_path.stat()
        backend_identity = {
            'path': str(backend_path.absolute()),
            'size': backend_stat.st_size,
            'mtime_ns': backend_stat.st_mtime_ns,
        }
    except OSError:
        backend_identity = {'path': str(backend_path)}
    current_params = {
        'fasta': source_identity,
        'regions_sha256': hashlib.sha256(region_payload.encode()).hexdigest(),
        'k': k,
        'w': w,
        'c': c,
        'n': n,
        'm': m,
        'd': d,
        'trim_length': trim_length,
        'backend': backend_identity,
        'transport': 'rust-split-regions-v1',
    }
    param_hash = hashlib.md5(
        json.dumps(current_params, sort_keys=True).encode()
    ).hexdigest()
    cache_info = output_split.with_name(f".{output_split.name}.regions.params")

    if (output_split.exists() and output_path.exists()
            and regions_path.exists() and cache_info.exists()):
        try:
            with open(cache_info) as fp:
                cached_data = json.load(fp)
            if cached_data.get('param_hash') == param_hash:
                logger.info(
                    f"Found existing split-regions allele table `{output_split}` "
                    "with the same input regions and parameters, skipping."
                )
                return str(output_split)
        except (OSError, ValueError, TypeError):
            pass

    fasta_prefix = source_path.name
    for suffix in ('.gz', '.fasta', '.fa'):
        if fasta_prefix.endswith(suffix):
            fasta_prefix = fasta_prefix[:-len(suffix)]

    logger.info(
        "Passing split regions to cphasing-rs for native FASTA slicing ..."
    )
    runner = CPhasingRsAllele(
        fasta,
        k=k,
        w=w,
        c=c,
        n=n,
        m=m,
        d=d,
        output=output_split,
        threads=threads,
        log_dir=log_dir,
        trim_length=trim_length,
        log_prefix=f"{fasta_prefix}.split",
        split_regions=regions_path,
    )
    runner.run()
    logger.info(f"Processed {len(region_lines):,} split FASTA regions.")

    if merge_split_allele_table(output_split, output_path):
        with open(cache_info, 'w') as fp:
            json.dump(
                {'param_hash': param_hash, 'params': current_params},
                fp,
                indent=4,
            )
    return str(output_split)

class GmapAllele:
    def __init__(self, 
                    fasta,
                    cds, 
                    bed,
                    ploidy,
                    skip_index=False,
                    output='Allele.ctg.table',
                    output_gff3='gmap.gff3',
                    threads=4, 
                    log_dir='logs'):
    
        self.cds = cds
        self.bed = bed
        self.fasta = fasta
        self.ploidy = ploidy
        self.skip_index = skip_index
        self.output = output
        self.output_gff3 = output_gff3
        self.threads = threads
        self.dbname = 'DB'

        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self.genome_size = get_genome_size(self.fasta)
        if self.genome_size < 4e9:
            self.gmap_cmd = 'gmap'
        else:
            self.gmap_cmd = 'gmapl'
        
        if not cmd_exists('gmap'):
            logger.error('No such command of `gmap`.')
            sys.exit()
        
    def build_index(self):
        cmd = ['gmap_build', '-D', '.', '-d', 
                self.dbname,
                self.fasta]
        
        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/gmap_build.log', out2err=True)
        assert flag == 0, "Failed to execute command, please check log."

    def gmap(self):
        cmd = [self.gmap_cmd, 
                '-d', self.dbname,
                '-D', '.', 
                '-f', '2', 
                '-n', str(self.ploidy),
                '-t', str(self.threads),
                self.cds
                ]
        
        errout = open(f'{self.log_dir}/gmap.log', 'w')
        out = open(f'{self.output_gff3}', 'w')

        logger.info("Running command:")
        logger.info("\t" + " ".join(cmd) + f"> {self.output_gff3}" )
        pipelines = []
        try:
            pipelines.append(
                Popen(cmd, stderr=errout,
                stdout=out, bufsize=-1)
            )
            pipelines[-1].wait()
        except:
            raise Exception('Failed to execute command:' 
                                f'\t{" ".join(cmd)}.')
        finally:
            for p in pipelines:
                if p.poll() is None:
                    p.terminate()
                
                if p.returncode != 0:
                    raise Exception('Failed to execute command:' 
                                        f'\t{" ".join(cmd)}.')
    
    def to_alleletable(self):
        def get_gene_id(attributes, key='Name'):
            db = dict(map(lambda x: x.split('='), 
                        [i for i in attributes.split(';') if i]))
            return db[key]
        
        
        db = defaultdict(list)
        with open(self.output_gff3) as fp:
            for line in fp:
                if line[0] == '#':
                    continue
                line_list = line.strip().split()
                if line_list[2] != 'gene':
                    continue
                
                gene = get_gene_id(line_list[8])

                db[gene].append(line_list[0])
        
        with open(self.bed) as fp, open(self.output, 'w') as out:
            for line in fp:
                if not line.strip():
                    continue
                line_list = line.strip().split()

                chrom, start, end, gene = line_list[:4]
                if gene not in db:
                    continue
            
                print('\t'.join([chrom, gene] + db[gene]), 
                        file=out)
        
        logger.info(f"Successful output allele table in `{self.output}`")

    def run(self):
        if self.skip_index:
            if not Path(self.dbname).exists():
                logger.error(f'No such file of `{self.dbname}` for gmap.')
                sys.exit()
        else:
            self.build_index()      
        self.gmap()
        self.to_alleletable()

class AlignmentAlleles:
    PAF_HADER = ["contig1", "length1", "start1", "end1", "strand",
                 "contig2", "length2", "start2", "end2", "mismatch",
                 "matches", "mapq", "identity"]
    PAF_HADER2 = ["contig2", "length2", "start2", "end2", "strand",
                 "contig1", "length1", "start1", "end1", "mismatch",
                 "matches", "mapq", "identity"]
    def __init__(self, fasta, ploidy, k=19, w=19,
                  s="5k", l="10k", p=98, 
                 H=10.0, no_raw_table=True,
                 output=None, log_dir="logs", threads=4):
        self.file = fasta 
        self.fasta = fasta 
        
        self.ploidy = ploidy 
        self.k = k
        self.w = w 
        self.s = s 
        self.l = l 
        self.p = p
        self.H = H 
        
        self.no_raw_table = no_raw_table
        self.threads = threads
        
        self.n = self.ploidy - 1 

        if not cmd_exists("wfmash"):
            logger.error(f'No such command of `wfmash`.')
            sys.exit()

        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
            fasta_prefix = fasta_prefix.with_suffix("")

        self.prefix = fasta_prefix

        self.paf = f"{self.prefix}.selfalign.paf"

        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        if not output:
            self.output = f"{self.prefix}.allele.table"
        else:
            self.output = output

    def align(self):
        # cmd = ["wfmash", self.fasta, "-m", "-t", str(self.threads),
        #        "-H", "0.001", "-n", f"{self.n}", "-l", f"{self.l}",
        #         "-L",
                #  "-Y", "#", "-s", f"{self.s}", "-p", f"{self.p}" ]
        cmd = ["wfmash", self.fasta, "-m", "-t", str(self.threads),
               "-H", f"{self.H}", "-n", f"{self.n}", "-l", f"{self.l}",
                "-k", f"{self.k}", 
                  "-Y", "'#'", "-s", f"{self.s}", "-p", f"{self.p}",
                   ">", self.paf, f"2>{str(self.log_dir)}/alleles.align.log" ]
        
        logger.info("Self mapping ...")
        os.system(" ".join(cmd))

        
        # pipelines = []
        # try:
        #     pipelines.append(
        #         Popen(cmd, stdout=open(self.paf, "w"),
        #               stderr=open(f"{self.log_dir}/alleles.align.log", "w"),
        #               bufsize=-1)
        #     )
        #     pipelines[-1].wait()
        # except:
        #     raise Exception('Failed to execute command:' 
        #                         f'\t{cmd}.')
        # finally:
        #     for p in pipelines:
        #         if p.poll() is None:
        #             p.terminate()
        #         else:
        #             assert pipelines != [], \
        #                 "Failed to execute command, please check log."
        #         if p.returncode != 0:
        #             raise Exception('Failed to execute command:' 
        #                                 f'\t{" ".join(cmd)}.')
                
    def read_paf(self):
        logger.info(f"Load alignments results `{self.paf}`")
        df = pd.read_csv(self.paf, sep='\t', header=None, usecols=range(13),
                         names=self.PAF_HADER, index_col=None)
        df['identity'] = df['identity'].map(lambda x: x.replace("id:f:", ""))
        df1 = df[df['contig1'] < df['contig2']]
        df2 = df[df['contig1'] > df['contig2']]
        df2.columns = self.PAF_HADER2
        df = pd.concat([df1, df2], axis=0)

        # df = df[df['matches'] >= 50000]
        df = df.sort_values(['contig1', 'start1', 'contig2', 'start2'])
        self.paf_df = df 

        return df 
        
    def remove_subset(self, allele_lines):
        allele_lines = [frozenset(allele_line) for allele_line in allele_lines]
        new_allele_lines = set(allele_lines)
        
        for allele_line in allele_lines:
            if len(allele_line) < self.ploidy:
                subsets = {other for other in allele_lines if other != allele_line and allele_line.issubset(other)}
                if subsets:
                    new_allele_lines.difference_update({allele_line})

        return [list(allele_line) for allele_line in new_allele_lines]

    def pairwise(self, allele_lines):
        
        pairs = set()
        for allele_line in allele_lines:
            pairs.update(combinations(allele_line, 2))
        
        return pairs

    def paf2allele(self):
        logger.info("Convert alignments to allele table ...")
        allele_lines = []
        ss = humanized2numeric(self.s)

        

        def func(contig, tmp_df):

            def process_row(row, ss, i):
                start1, end1 = row['start1'], row['end1']
                contig2 = row['contig2']
                a.loc[(start1 + ss//5) / ss: (end1 - ss/5)/ss, i] = contig2


            tmp_allele_lines = []
            if len(tmp_df) <= self.n:
                tmp_allele_lines.append([contig, *tmp_df['contig2']])
            else:
                length = tmp_df.head(1)['length1'].values[0]
                
                a = np.zeros((length // ss , 1))
                a = pd.DataFrame(a)
                a[0] = contig 
                i = 0

                for idx, row in tmp_df.iterrows():
                    i += 1
                    start1, end1 = row['start1'], row['end1']
                    contig2 = row['contig2']
                    a.loc[(start1 + ss//5) / ss: (end1 - ss/5)/ss, i] = contig2
                # tmp_df.apply(process_row, axis=1, args=(ss, i))
                a = a.drop_duplicates()

                res = a.apply(lambda x: x.dropna().values.tolist(), axis=1)
                res = list(filter(lambda x: len(x) > 1, res))
                tmp_allele_lines.extend(res)

            return tmp_allele_lines
        

        args = [(contig, tmp_df) for contig, tmp_df in self.paf_df.groupby('contig1')]
        allele_lines = Parallel(n_jobs=min(self.threads, len(args)))(
            delayed(func)(i, j) for i, j in args
        )
        allele_lines = list_flatten(allele_lines)
        allele_lines = self.remove_subset(allele_lines)
        # self.contig_pairs = self.pairwise(allele_lines)
         

        res_df = pd.DataFrame(allele_lines)
        res_df = res_df.drop_duplicates().sort_values(by=0).reset_index(drop=True)
        
        return res_df

    def export_allele2(self):
        df = self.paf_df[['contig1', 'contig2', 'length1', 'length2', 'matches', 'identity', 'strand']]
        df = df.drop_duplicates(['contig1', 'contig2'])
        df2 = df.copy()
        df2.columns = ['contig2', 'contig1', 'length1', 'length2', 'matches', 'identity',  'strand']
        df = pd.concat([df, df2], axis=0)
        df = df.dropna()
        df['matches'] = df['matches'].astype(int)

        # df = df.set_index(['contig1', 'contig2'])
        
        # unmap_contig_pairs = set(self.contig_pairs).difference(set(map(tuple, df.index.tolist())))
        # self.supplementary_align(unmap_contig_pairs)

        # df = df.reindex(self.contig_pairs)

        df = df.reset_index(drop=True).reset_index().reset_index()
        
        df['strand'] = df['strand'].map(lambda x: 1 if x == "+" else -1)
        if not self.output:
            output = f"{self.prefix}.allele.table"
        else:
            output = self.output
        df.to_csv(output, sep='\t', 
                  index=None, header=None)
        logger.info(f"Export the allele table `{output}`")
        
        return df 

    def supplementary_align(self, unmap_contig_pairs):
        fasta_db = read_fasta(self.fasta)
        with open(f"{self.prefix}.unmap.contig1.fasta", "w") as out1, \
                open(f"{self.prefix}.unmap.contig2.fasta", "w") as out2:
        
            for contig1, contig2 in unmap_contig_pairs:
                if contig1 > contig2:
                    continue
                seq1, seq2 = fasta_db[contig1], fasta_db[contig2]
                print(f">{contig1}\n{seq1}", file=out1)
                print(f">{contig2}\n{seq2}", file=out2)


    def save(self, output):
        self.allele_table.reset_index().reset_index().to_csv(
            output, header=None, index=None, sep='\t'
        )
        logger.info(f"Successful output raw allele table in `{self.output}`")

    def run(self):
        # if not Path(self.paf).exists():
        #     logger.info(f"No such file of `{self.paf}`")
        self.align()

        self.paf_df = self.read_paf()

        if not self.no_raw_table:
            self.allele_table = self.paf2allele()
            output = self.output.replace(".allele.table", ".raw.allele.table")
            self.save(output)
       
        self.export_allele2()


class AlignmentAlleles2:
    PAF_HADER = ["contig1", "length1", "start1", "end1", "strand",
                 "contig2", "length2", "start2", "end2", "matches",
                 "alignment", "mapq", "dv"]
    META = {
        "contig1": "object",
        "length1": int,
        "start1": int,
        "end1": int,
        "strand": "category",
        "contig2": "object",
        "length2": int,
        "start2": int,
        "end2": int,
        "matches": int,
        "aligns": int,
        "mapq": int,
        "dv": "object"
    }
    def __init__(self, fasta, k=19, w=19, c=100,
                 output=None, log_dir="logs", threads=4):
                 
        self.file = fasta
        self.fasta = fasta

        self.k = k
        self.w = w

        self.c = c 

        self.threads = threads
        if not cmd_exists("minigraph"):
            logger.error(f'No such command of `minigraph`.')
            sys.exit()

        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
            fasta_prefix = fasta_prefix.with_suffix("")

        self.prefix = fasta_prefix

        self.paf = f"{self.prefix}.selfalign.paf"
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        if not output:
            self.output = f"{self.prefix}.allele.table"
        else:
            self.output = output

    def align(self):
        cmd = ["minigraph", "-x", "asm", "-k", str(self.k), "-w", str(self.w),
               "-N", str(self.c), "-t", str(self.threads), "--secondary=yes",
                 self.fasta, self.fasta,
              f"2>{str(self.log_dir)}/alleles.align.log", ">", self.paf ]
        
        logger.info("Self mapping ...")
        os.system(" ".join(cmd))
    
    def read_paf(self):
        logger.info(f"Load alignments results `{self.paf}`")
        df = pd.read_csv(self.paf, sep='\t', header=None, usecols=list(range(12)) + [16],
                         names=self.PAF_HADER, index_col=None, dtype=self.META)

        df = df[df['contig1'] < df['contig2']]
        df = df[df['matches'] > 5000]
        df['dv'] = df['dv'].str.split(":").map(lambda x: x[-1]).astype(np.float64)
        df['identity'] = df['matches'] / df['alignment']
        df.reset_index(drop=True, inplace=True)


        def func(df):
            strand = df.groupby(['strand']).apply(lambda x: x['matches'].sum()).idxmax()
            tmp_df = df.sort_values('matches', ascending=False).head(1)
            tmp_df['dv'] = df['dv'].mean()
            tmp_df['matches'] = df['matches'].sum()
            tmp_df['alignment'] = df['alignment'].sum()
            tmp_df['start1'] = df['start1'].min()
            tmp_df['end1'] = df['end1'].max()
            tmp_df['mapq'] = df['mapq'].max()
            tmp_df['start2'] = df['start2'].min()
            tmp_df['end2'] = df['end2'].max()
            tmp_df['identity'] = tmp_df['matches'] / tmp_df['alignment']
            tmp_df['strand'] = strand
            
            return tmp_df

        df = df.groupby(['contig1', 'contig2']).apply(func).reset_index(drop=True)
        df['identity'] = 1- df['dv']

        return df 
    

    def export_allele(self):
        
        df = self.paf_df[['contig1', 'contig2', 'length1', 'length2', 'matches', 'strand', 'identity']]
        df2 = df.copy()
        df2.columns = ['contig2', 'contig1', 'length2', 'length1', 'matches', 'strand', 'identity']
        df = pd.concat([df, df2], axis=0)
        df = df.dropna()


        df = df.reset_index(drop=True).reset_index().reset_index()
        df['strand'] = df['strand'].map(lambda x: 1 if x == "+" else -1)
        if not self.output:
            output = f"{self.prefix}.allele.table"
        else:
            output = self.output

        df.to_csv(output, sep='\t',
                    index=None, header=None)
        logger.info(f"Export the allele table `{output}`")


    def run(self):
        self.paf_df = self.read_paf()
        self.export_allele() 


class ANIAlleles:
    def __init__(self, fasta, ploidy, percent,
                 output=None, log_dir="logs", threads=4):
        self.file = fasta 
        self.fasta = fasta 
        
        self.ploidy = ploidy 
        self.percent = percent  
        if not cmd_exists("skani"):
            logger.error(f'No such command of `skani`.')
            sys.exit()

        self.threads = threads

        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", ".fa", ".gz"}:
            fasta_prefix = fasta_prefix.with_suffix("")

        self.prefix = fasta_prefix

        self.ani_table = f"{self.prefix}.ani"

        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        if not output:
            self.output = f"{self.prefix}.allele.table"
        else:
            self.output = output


    def align(self):
        cmd = ["skani", "dist", "-t", str(self.threads), 
               "--ri", "-r", self.fasta, "--qi", "-q", self.fasta,
               "-s", str(self.percent), "-n", str(self.ploidy * 10),
               "-o", self.ani_table]
        
        logger.info("Self comparison ...")
        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/alleles.ani.log', out2err=True)
        assert flag == 0, "Failed to execute command, please check log."

    def read_ani_table(self):
        logger.info(f"Load alignments results `{self.ani_table}`")
        df = pd.read_csv(self.ani_table, sep='\t', header=None, usecols=range(2, 7),
                         skiprows=1,
                         names=['identity', 'frac1', 'frac2', 'contig1', 'contig2',], index_col=None)

        df = df[df['contig1'] != df['contig2']]
        df2 = df.copy()
        df2.columns = ['identity', 'frac2', 'frac1', 'contig2', 'contig1']
        df = pd.concat([df, df2], axis=0)
        df.drop_duplicates(inplace=True)
        df.query('frac1 > 1.0 and frac2 > 1.0', inplace=True)

        df = df.sort_values(['contig1', 'contig2'])
        self.ani_df = df 


        return df
    
    def to_alleletable(self):
        
        df = self.ani_df[['contig1', 'contig2', 'frac1', 'frac2', 'identity']]
        df = df.dropna()
        df['identity'] = df['identity'].map(lambda x: f"{x/100:.4}")
       
        df2 = df.copy()
        df2.columns = ['contig2', 'contig1', 'frac2', 'frac1', 'identity']
        df = pd.concat([df, df2], axis=0)
        df = df[['contig1', 'contig2', 'frac1', 'frac2', 'identity', 'identity']]
        df['strand'] = 1
        df = df.reset_index(drop=True).reset_index().reset_index()
        if not self.output:
            output = f"{self.prefix}.allele.table"
        else:
            output = self.output
        df.to_csv(output, sep='\t', 
                  index=None, header=None)
        logger.info(f"Export the allele table `{output}`")
        
        return df

    def run(self):
        self.align()
        self.read_ani_table()
        self.to_alleletable()


def filter_high_similarity_contigs(alleletable, contacts, min_values, output):
    at = AlleleTable(alleletable, fmt='allele2', sort=False)
    tmp_data = at.data[at.data[1] < at.data[2]]

    db = pd.read_csv(contacts, sep='\t', index_col=(0, 1), header=None,
                     names=['contig1', 'contig2', 'count'], 
                     dtype={'contig1': 'U', 'contig2': 'U'}).query('contig1 <= contig2').to_dict()['count']
    
    def func(row):
        contig1, contig2 = row[1], row[2]
        try:
            cis1 = db[(contig1, contig1)]
            cis2 = db[(contig2, contig2)]
            trans = db[(contig1, contig2)]
        except KeyError:
            return None

        value = trans / ((cis1 * cis2) ** (1/2))

        return value 

    tmp_res = tmp_data.apply(func, axis=1).dropna() >= min_values
    res = tmp_data.loc[tmp_res.index[tmp_res]][[1, 2]]
  
    res = set(res.values.flatten().tolist())

    print("\n".join(res), file=output)


# Experimental scoring and application of high-allelic-signal group splits.
# Scores are considered-minimizer chain proxies, not positional unions.
def original(name):
    return name.split('|')[0]


def pair(a, b):
    return tuple(sorted((a, b)))


def read_evidence(names, allele_path, prune_path):
    nodes = set(names)
    counts, shared, blocked, trusted = {}, {}, set(), set()
    for path in (allele_path, prune_path):
        if not Path(path).is_file():
            raise ValueError(f"Allelic split audit requires an existing table: {path}")
    for line_number, line in enumerate(Path(prune_path).open(), 1):
        if not line.strip() or line.startswith('#'):
            continue
        fields = line.split()
        try:
            a, b = fields[:2]
            similarity, kind = float(fields[-2]), int(fields[-1])
            if len(fields) < 4 or not math.isfinite(similarity):
                raise ValueError()
        except (ValueError, IndexError) as exc:
            raise ValueError(f"Malformed prune table {prune_path}:{line_number}") from exc
        if a in nodes and b in nodes:
            blocked.add(pair(a, b))
            if kind == 0 and similarity >= .95 and original(a) != original(b):
                trusted.add(pair(a, b))
    for line_number, line in enumerate(Path(allele_path).open(), 1):
        if not line.strip():
            continue
        if line.startswith('#'):
            fields = line[1:].split()
            if len(fields) >= 3 and fields[0] in nodes:
                try:
                    _ = int(fields[1])
                    count = int(fields[2])
                except ValueError:
                    continue
                if count >= 0:
                    node = fields[0]
                    if node in counts and counts[node] != count:
                        raise ValueError(f"Inconsistent minimizer denominator for {node}")
                    counts[node] = count
            continue
        fields = line.split()
        try:
            a, b = fields[2:4]
            n1, n2, mass = map(int, fields[4:7])
            if min(n1, n2, mass) < 0:
                raise ValueError()
        except (ValueError, IndexError) as exc:
            raise ValueError(f"Malformed allele table {allele_path}:{line_number}") from exc
        for node, count in ((a, n1), (b, n2)):
            if node in nodes:
                if node in counts and counts[node] != count:
                    raise ValueError(f"Inconsistent minimizer denominator for {node}")
                counts[node] = count
        key = pair(a, b)
        if key in trusted:
            shared[key] = max(shared.get(key, 0), mass)
    if trusted - shared.keys():
        raise ValueError("Trusted prune pairs are missing from the allele table")
    # Counts can only be summed over nonoverlapping slices.
    intervals = defaultdict(list)
    for node in nodes:
        if '|' in node:
            try:
                start, end = map(int, node.rsplit('|', 1)[1].split('_'))
            except ValueError as exc:
                raise ValueError(f"Invalid slice coordinates: {node}") from exc
            if end <= start:
                raise ValueError(f"Invalid slice coordinates: {node}")
            intervals[original(node)].append((start, end))
    for contig, spans in intervals.items():
        spans.sort()
        if contig in nodes or any(a[1] > b[0] for a, b in zip(spans, spans[1:])):
            raise ValueError(f"Overlapping minimizer denominator intervals: {contig}")
    return counts, shared, blocked


def score_group(members, names, counts, shared):
    fragments = [n for n in names if original(n) in members]
    known = [n for n in fragments if n in counts]
    denominator = sum(counts[n] for n in known)
    strongest, participants, pairs = Counter(), set(), set()
    endpoint_mass = Counter()
    mass = 0
    for (a, b), value in shared.items():
        if original(a) in members and original(b) in members:
            strongest[a] = max(strongest[a], value)
            strongest[b] = max(strongest[b], value)
            participants.update((original(a), original(b)))
            pairs.add(pair(original(a), original(b)))
            mass += 2 * value
            endpoint_mass[original(a)] += value
            endpoint_mass[original(b)] += value
    return {
        'score': sum(min(counts[n], v) for n, v in strongest.items()) / denominator
        if denominator else None,
        'denominator': denominator,
        'denominator_coverage': len(known) / len(fragments) if fragments else 0,
        'participating_contigs': len(participants), 'original_pairs': len(pairs),
        'internal_endpoint_mass': mass,
        'largest_contig_mass_fraction': max(endpoint_mass.values(), default=0) / mass if mass else 0,
    }


def weakest_mask(low, names, blocked, shared):
    """Frozen triangle and three-hop rule evaluated in the full first group."""
    idx = {n: i for i, n in enumerate(names)}
    coo = sparse.triu(low, k=1).tocoo()
    diagonal = low.diagonal()
    weights = {pair(names[a], names[b]): float(w)
               for a, b, w in zip(coo.row, coo.col, coo.data)
               if w > 0 and pair(names[a], names[b]) not in blocked}
    normalized = {p: w / math.sqrt((diagonal[idx[p[0]]] + 1) *
                                  (diagonal[idx[p[1]]] + 1))
                  for p, w in weights.items()}
    adjacent = defaultdict(set)
    for a, b in weights:
        adjacent[a].add(b)
        adjacent[b].add(a)
    cuts = set()
    for a, b in sorted(shared):
        for c in adjacent[a] & adjacent[b]:
            if original(c) not in {original(a), original(b)}:
                cuts.update((pair(a, c), pair(b, c)))
        for c in adjacent[a]:
            for d in adjacent[c] & adjacent[b]:
                if len({a, b, c, d}) != 4:
                    continue
                choices = [pair(u, v) for u, v in ((a, c), (c, d), (d, b))
                           if original(u) != original(v)]
                if choices:
                    cuts.add(min(choices, key=lambda p: (normalized[p], p)))
    return {p: normalized[p] for p in cuts}


def binary_candidate(matrix, seed):
    """Approximate binary modularity optimum, including nonempty weak splits."""
    rng = np.random.default_rng(seed)
    n = len(matrix)
    offdiag = matrix.copy()
    np.fill_diagonal(offdiag, 0)
    _, vectors = np.linalg.eigh(matrix - np.diag(matrix.sum(axis=1)))
    starts = [np.where(vectors[:, -1] >= 0, 1., -1.)]
    starts.extend(rng.choice([-1., 1.], size=n) for _ in range(5))
    best = None
    for labels in starts:
        if abs(labels.sum()) == n:
            labels[rng.integers(n)] *= -1
        field = offdiag @ labels
        for _ in range(100 * n):
            gains = -2 * labels * field
            if sum(labels > 0) == 1:
                gains[labels > 0] = -np.inf
            if sum(labels < 0) == 1:
                gains[labels < 0] = -np.inf
            maximum = gains.max()
            if maximum <= 1e-8:
                break
            choices = np.flatnonzero(np.isclose(gains, maximum, rtol=1e-12, atol=1e-10))
            i = int(rng.choice(choices))
            old = labels[i]
            labels[i] = -old
            field -= 2 * old * offdiag[:, i]
        else:
            raise ValueError("Allelic split optimizer did not converge")
        value = float(labels @ matrix @ labels)
        if best is None or value > best[0]:
            best = (value, labels.copy())
    return best[1]


def audit_groups(names, groups, sizes, high, low, allele_path, prune_path,
                 output_dir, threshold=.30, max_contigs=1000,
                 levels=(0., .25, .5, .75, 1.), seeds=(42, 7, 19, 73, 101)):
    """Write candidate partitions; groups and input matrices remain untouched.

    groups maps local group labels to original contigs. high and low cover the
    entire first-round graph, before pruning. sizes are original-contig lengths.
    """
    if not 0 <= threshold <= 1 or max_contigs < 2:
        raise ValueError("Audit threshold must be in [0, 1] and max_contigs >= 2")
    names = list(names)
    flat = [n for members in groups.values() for n in members]
    if len(flat) != len(set(flat)) or len(names) != len(set(names)):
        raise ValueError("Allelic split groups or graph contain duplicate members")
    if any(n not in sizes or sizes[n] <= 0 for n in flat):
        raise ValueError("Original contig sizes are missing or nonpositive")
    sizes = {n: int(sizes[n]) for n in flat}
    # A clipped terminal bin can retain graph contacts but has no sequence
    # for minimizer scoring. Keep graph indices and fragment ownership intact.
    allele_names = []
    for name in names:
        if '|' in name:
            coordinates = name.rsplit('|', 1)[1]
            try:
                start, end = map(int, coordinates.split('_'))
            except ValueError as exc:
                raise ValueError(f"Invalid slice coordinates: {name}") from exc
            if start == end and start >= 0:
                continue
        allele_names.append(name)
    counts, shared, blocked = read_evidence(allele_names, allele_path, prune_path)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    report = {'mode': 'audit', 'applied': False, 'threshold': threshold,
              'scope': 'caller-provided groups; fixed first-round background',
              'score_kind': 'strongest-partner considered-minimizer proxy',
              'candidate_label_map': {f'g{i}': g for i, g in enumerate(groups, 1)},
              'acceptance': 'Candidates generated; application is a separate policy step.',
              'groups': {}}
    for label, members in groups.items():
        row = score_group(members, allele_names, counts, shared)
        row['status'] = ('unknown_denominator' if row['score'] is None else
                         'incomplete_denominator' if row['denominator_coverage'] < .95 else
                         'below_threshold' if row['score'] < threshold else
                         'too_few_contigs' if len(members) < 2 else
                         'size_limit' if len(members) > max_contigs else 'candidate')
        report['groups'][label] = row
    selected = [g for g, r in report['groups'].items() if r['status'] == 'candidate']
    if selected:
        high = high() if callable(high) else high
        low = low() if callable(low) else low
        if high.shape != (len(names), len(names)) or low.shape != high.shape:
            raise ValueError("Allelic split matrices and node names have different sizes")
        mask = weakest_mask(low, names, blocked, shared)
        coo = sparse.triu(high, k=1).tocoo()
        edges = [(names[a], names[b], float(w)) for a, b, w in
                 zip(coo.row, coo.col, coo.data)
                 if w > 0 and pair(names[a], names[b]) not in blocked]
        degree = Counter()
        for a, b, w in edges:
            degree[original(a)] += w
            degree[original(b)] += w
        total_weight = sum(degree.values())
        for group_number, label in enumerate(selected, 1):
            row = report['groups'][label]
            members = sorted(groups[label])
            idx = {n: i for i, n in enumerate(members)}
            if total_weight <= 0:
                row['status'] = 'no_contacts'
                continue
            adjacency = np.zeros((len(members), len(members)))
            eligible = []
            for a, b, w in edges:
                u, v = original(a), original(b)
                if u in idx and v in idx:
                    i, j = idx[u], idx[v]
                    adjacency[i, j] += w
                    adjacency[j, i] += w
                    if pair(a, b) in mask:
                        eligible.append((mask[pair(a, b)], pair(a, b), i, j, w))
            eligible.sort(key=lambda x: (x[0], x[1]))
            d = np.array([degree[n] for n in members])
            raw = adjacency - np.outer(d, d) / total_weight
            runs = []
            for level in levels:
                a, dd = adjacency.copy(), d.copy()
                removed = 0.
                count = int(math.ceil(level * len(eligible)))
                for _, _, i, j, w in eligible[:count]:
                    a[i, j] -= w
                    a[j, i] -= w
                    dd[i] -= w
                    dd[j] -= w
                    removed += w
                remaining = total_weight - 2 * removed
                if remaining <= 0:
                    continue
                edited = a - np.outer(dd, dd) / remaining
                assignments = []
                level_runs = []
                for seed in seeds:
                    labels = binary_candidate(edited, seed)
                    children = [{n for n, i in idx.items() if labels[i] == sign}
                                for sign in (1, -1)]
                    child_rows = []
                    for child in children:
                        value = score_group(child, allele_names, counts, shared)
                        value['bp'] = sum(sizes[n] for n in child)
                        child_rows.append(value)
                    cross_mass = sum(2 * mass for (u, v), mass in shared.items()
                                     if original(u) in idx and original(v) in idx and
                                     labels[idx[original(u)]] != labels[idx[original(v)]])
                    filename = f'group{group_number}.level{int(level * 100):03d}.seed{seed}.clusters.tsv'
                    with (output / filename).open('w') as handle:
                        # Use opaque labels: caller labels need not be safe filenames.
                        for number, (g, ns) in enumerate(groups.items(), 1):
                            outputs = children if g == label else [ns]
                            for child_number, ns in enumerate(outputs, 1):
                                handle.write(f'g{number}.s{child_number}\t{len(ns)}\t' +
                                             ' '.join(sorted(ns)) + '\n')
                    assignments.append(labels)
                    offdiag = adjacency.copy()
                    np.fill_diagonal(offdiag, 0)
                    ambiguous = [n for n, i in idx.items()
                                 if offdiag[i, labels == labels[i]].sum() <=
                                 1.1 * offdiag[i, labels != labels[i]].sum()]
                    level_runs.append({
                        'level': level, 'seed': seed, 'children': child_rows,
                        'max_child_score': max((c['score'] for c in child_rows
                                                if c['score'] is not None), default=None),
                        'weighted_child_score': sum(c['score'] * c['bp'] for c in child_rows) /
                        sum(c['bp'] for c in child_rows)
                        if all(c['score'] is not None for c in child_rows) else None,
                        'deleted_edges': count, 'removed_weight': removed,
                        'removed_internal_weight_fraction': 2 * removed / adjacency.sum()
                        if adjacency.sum() else 0,
                        'raw_cross_contact_fraction': adjacency[labels[:, None] != labels].sum() /
                        adjacency.sum() if adjacency.sum() else 0,
                        'raw_modularity_gain': float((labels @ raw @ labels - raw.sum()) /
                                                     (2 * total_weight)),
                        'edited_modularity_gain': float((labels @ edited @ labels - edited.sum()) /
                                                        (2 * remaining)),
                        'allele_mass_cross_fraction': cross_mass / row['internal_endpoint_mass']
                        if row['internal_endpoint_mass'] else 0,
                        'ambiguous_contigs': ambiguous, 'new_unplaced_bp': 0,
                        'ambiguous_bp': sum(sizes[n] for n in ambiguous),
                        'partition': filename, 'applied': False,
                    })
                agreement = []
                bp = np.array([sizes[n] for n in members], dtype=float)
                denom = bp.sum() ** 2 - np.square(bp).sum()
                for left, right in combinations(assignments, 2):
                    disagreement = ((left[:, None] == left) != (right[:, None] == right))
                    agreement.append(1 - float(bp @ disagreement @ bp) / denom)
                for value in level_runs:
                    value['mean_pair_agreement'] = float(np.mean(agreement)) if agreement else None
                runs.extend(level_runs)
            row['candidates'] = runs
    report['status'] = 'complete'
    report['triggered_groups'] = len(selected)
    (output / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    return report


def audit_partition(names, clusters, fragment_sizes, original_sizes, high, low,
                    allele_path, prune_path, output_dir, threshold=.30, max_contigs=1000):
    """Project fragment assignments by largest assigned length, without mutation."""
    support = defaultdict(Counter)
    for group, indices in enumerate(clusters):
        for i in indices:
            support[original(names[i])][group] += fragment_sizes[i]
    groups = defaultdict(set)
    for name, weights in support.items():
        groups[f'group{max(weights, key=weights.get) + 1}'].add(name)
    return audit_groups(names, groups, original_sizes, high, low, allele_path,
                        prune_path, output_dir, threshold, max_contigs)


def select_candidate(row):
    """Experimental acceptance policy; raw modularity is diagnostic, not a veto."""
    eligible = []
    for candidate in row.get('candidates', []):
        children = candidate['children']
        total = sum(c['bp'] for c in children)
        if (len(children) == 2 and total > 0 and row['score'] is not None and
                all(c['score'] is not None and c['denominator_coverage'] >= .95 and
                    c['score'] <= .5 * row['score'] and
                    c['bp'] >= max(10000000, .1 * total) for c in children) and
                candidate['allele_mass_cross_fraction'] >= .5 and
                candidate['edited_modularity_gain'] > 0 and
                candidate.get('mean_pair_agreement') is not None and
                candidate['mean_pair_agreement'] >= .9 and
                candidate['new_unplaced_bp'] == 0):
            eligible.append(candidate)
    return min(eligible, key=lambda c: (c['max_child_score'], c['removed_weight'],
                                        c['level'], c['seed'])) if eligible else None


def apply_partition(names, clusters, fragment_sizes, report, output_dir):
    """Apply reviewed-policy candidates to placed fragments, without member loss.

    A contig's baseline owner is the largest assigned fragment length, matching
    merge_split. Moving its already-placed slices together must not change any
    other original contig's owner. Nothing unplaced is rescued here.
    """
    support = defaultdict(Counter)
    placed = [i for group in clusters for i in group]
    if len(placed) != len(set(placed)):
        raise ValueError('Cannot apply split: fragment memberships overlap')
    for group, indices in enumerate(clusters):
        for i in indices:
            support[original(names[i])][group] += fragment_sizes[i]
    owner = {n: max(weights, key=weights.get) for n, weights in support.items()}
    baseline = defaultdict(set)
    for n, group in owner.items():
        baseline[f'group{group + 1}'].add(n)
    selections = {}
    directory = Path(output_dir)
    # Validate every selected partition before changing the returned membership.
    for group, row in report['groups'].items():
        selected = select_candidate(row)
        row['application_status'] = 'no_eligible_candidate'
        if selected is None:
            continue
        path = directory / selected['partition']
        parsed = {}
        for line in path.read_text().splitlines():
            label, count, members = line.split('\t')
            if label in parsed:
                raise ValueError(f'Duplicate candidate label in {path}')
            parsed[label] = set(members.split())
            if len(parsed[label]) != int(count):
                raise ValueError(f'Invalid candidate member count in {path}')
        key = next(k for k, v in report['candidate_label_map'].items() if v == group)
        children = [parsed.get(key + '.s1', set()), parsed.get(key + '.s2', set())]
        if not all(children) or children[0] & children[1] or set.union(*children) != baseline[group]:
            raise ValueError(f'Candidate does not preserve parent membership: {path}')
        for opaque, actual in report['candidate_label_map'].items():
            if actual != group and parsed.get(opaque + '.s1') != baseline[actual]:
                raise ValueError(f'Candidate changes another group: {path}')
        all_members = [n for ns in parsed.values() for n in ns]
        if len(all_members) != len(set(all_members)) or set(all_members) != set(owner):
            raise ValueError(f'Candidate adds or loses members: {path}')
        selections[group] = (selected, children)
    if selections:
        destinations = {}
        for n, group in owner.items():
            label = f'group{group + 1}'
            if label in selections:
                children = selections[label][1]
                destinations[n] = (group, 0 if n in children[0] else 1)
            else:
                destinations[n] = (group, 0)
        merged = defaultdict(list)
        for i in placed:
            merged[destinations[original(names[i])]].append(i)
        result = [merged[k] for k in sorted(merged)]
        if sorted(i for ns in result for i in ns) != sorted(placed):
            raise ValueError('Applied split did not preserve placed fragments')
    else:
        result = clusters
    report['mode'] = 'apply'
    report['scope'] = 'after second-round member refinement; before final split merging'
    report['applied'] = bool(selections)
    report['applied_groups'] = len(selections)
    report['acceptance'] = ('Experimental: each child score <= half parent; coverage >=95%; '
                            'each child >=10Mb and >=10% parent; allele mass across >=50%; '
                            'edited modularity gain >0; seed agreement >=90%; no member loss.')
    for group, (candidate, _) in selections.items():
        candidate['applied'] = True
        report['groups'][group]['application_status'] = 'applied'
        report['groups'][group]['selected_partition'] = candidate['partition']
    (directory / 'report.json').write_text(json.dumps(report, indent=2) + '\n')
    return result
