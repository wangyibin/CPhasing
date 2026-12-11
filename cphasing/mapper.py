#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
mapper of Pore-C/CiFi and Hi-C data.
"""

import logging
from .pqs_validation import validate_pqs
import json
import shlex
import os
import os.path as op
import sys
import uuid
import subprocess
import shutil
import pandas as pd 

from pathlib import Path
from shutil import which
from subprocess import Popen, PIPE

from ._config import *
from .resume import signature, executable_signature, cache_matches, write_record
from .utilities import (
    is_compressed_table_empty,
    is_empty,
    run_cmd,
    ligation_site,
    to_humanized,
    command_script_preamble,
)

logger = logging.getLogger(__name__)


def check_outdated(output, inputs) -> bool:
    out_p = Path(output)
    if not out_p.exists():
        return True
    if out_p.stat().st_size == 0:
        return True
    
    out_mtime = out_p.stat().st_mtime
    
    if isinstance(inputs, (str, Path)):
        inputs = [inputs]
        
    for inp in inputs:
        if not inp:
            continue
        inp_p = Path(inp)
        if inp_p.exists() and inp_p.stat().st_mtime > out_mtime:
            return True
            
    return False


def mapper_output_prefix(read, hic=False):
    """Shared output naming for mapper execution and pipeline resume."""
    prefix = Path(Path(read).stem).with_suffix('')
    suffixes = {'.fastq', 'gz', 'fq', 'fasta', 'fa', 'bam'}
    if hic:
        suffixes = {'.fastq', 'gz', 'fq', '.fq', '.gz', '_R1', '_1', '_2', '.fasta', 'fasta', '.fa'}
    while prefix.suffix in suffixes:
        prefix = prefix.with_suffix('')
    if hic:
        prefix = Path(str(prefix).replace('_R1', '').replace('_1', ''))
    return prefix


def _cached_mapper_stage(record, config, outputs, action, force=False, validator=None):
    if validator is None:
        validator = lambda p: Path(p).exists() and not is_compressed_table_empty(str(p))
    expected = {"config": config, "outputs": [signature(p) for p in outputs]}
    ready = all(validator(p) for p in outputs)
    if not force and ready and cache_matches(record, expected):
        return False
    write_record(record, {})
    action()
    if not all(validator(p) for p in outputs):
        raise RuntimeError(f"Mapper stage did not produce complete outputs: {outputs}")
    write_record(record, {"config": config, "outputs": [signature(p) for p in outputs]})
    return True


def _hic_mapping_config(mapper):
    return {"backend": executable_signature(mapper._path),
            "reference": signature(mapper.reference),
            "read1": [signature(p) for p in mapper.read1],
            "read2": [signature(p) for p in mapper.read2],
            "arguments": mapper.additional_arguments,
            "k": getattr(mapper, "kmer_size", None),
            "w": getattr(mapper, "window_size", None)}


def _binary_ready(path):
    return Path(path).is_file() and Path(path).stat().st_size > 0


def pairs_pqs_complete(path):
    """Compatibility wrapper for the shared PQS integrity check."""
    return validate_pqs(path, expected_format="pairs").valid


def _remove_mapper_output(path):
    path = Path(path)
    if path.is_symlink() or path.is_file():
        path.unlink()
    elif path.exists():
        shutil.rmtree(path)


class HisatMapper(object):
    """
    single ends mapping by hisat2

    Params:
    --------

    Returns:
    --------

    Examples:
    --------
    >>> mapper = HisatMapper('reference.fasta', 'sample_R1.fastq.gz')
    """
    def __init__(self, index, fastq, enzyme, 
                    min_quality=10, 
                    threads=4, 
                    additional_arguments=(),
                    # additional_arguments=("-B" "5" "-O" "2" "-E" "1"),
                    hisat2_path='hisat2', 
                    log_dir='logs'):

        self.index = index
        self.fastq = Path(fastq)
        self.enzyme = enzyme
        self.ligation_site = ligation_site(self.enzyme)[0]
        self.threads = threads
        self.min_quality = min_quality
        self.additional_arguments = additional_arguments
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self._path = hisat2_path
        if which(self._path) is None:
            raise ValueError(f"{self._path}: command not found.")

        self.prefix = self.fastq.with_suffix('')
        while self.prefix.suffix in {'.fastq', 'gz', 'fq', '.fq', '.gz'}:
            self.prefix = self.prefix.with_suffix('')

        self.global_bam = Path(f'{self.prefix}.global.bam')
        self.unmap_fastq = Path(f'{self.prefix}.unmap.fastq')
        self.trimmed_fastq = Path(f'{self.prefix}.trimed.fastq')
        self.local_bam = Path(f'{self.prefix}.local.bam')
        self.merge_bam = Path(f'{self.prefix}.merge.bam')
        self.sorted_bam = Path(f'{self.prefix}.sorted.bam')

    def global_mapping(self):
       

        map_command = [f'{self._path}', '-x', self.index, '-U', str(self.fastq), 
                    '-k', '1', '--no-spliced-alignment', 
                    '--un', str(self.unmap_fastq),
                    '--no-softclip', '--threads', str(self.threads)]

        bam_command = ['samtools', 'view', '-bS', '-@', '4', '-F', '4', '-']
        
        logger.info('Running command:')
        logger.info('\t' + ' '.join(map_command) + ' | ' + ' '.join(bam_command)
                    + ' > ' + str(self.global_bam))

        pipelines = []
        try:
            pipelines.append(
                Popen(map_command, stdout=PIPE, 
                        stderr=open(f'{self.log_dir}/{self.prefix}'
                        '.global_mapping.log','w'), 
                        bufsize=-1)
            )

            pipelines.append(
                Popen(bam_command, stdin=pipelines[-1].stdout,
                        stdout=open(self.global_bam, 'wb'), 
                        stderr=open(f'{self.log_dir}/{self.prefix}'
                        '.global_mapping.log','w'),
                        bufsize=-1)
            )

            pipelines[-1].wait()
        
        finally:
            for p in pipelines:
                if p.poll() is None:
                    p.terminate()

    def trim_fastq(self):
        
        # command = ['../bin/cutsite_trimming', '--fastq', fastq, '--cutsite', 
        #             cutsite, '--out', self.trimed_fastq]
        
        # run_cmd(command)

        from .hic.cutsite import cutsite_trimming
        cutsite_trimming(self.unmap_fastq, self.ligation_site, self.trimmed_fastq)

    def trimmed_mapping(self):
        
        map_command = [self._path, '-x', self.index, '-U', str(self.trimmed_fastq), 
                    '-k', '1', '--no-spliced-alignment', '--no-softclip',
                    '--threads', str(self.threads)]
        bam_command = ['samtools', 'view', '-@', '4', '-bS', '-']

        logger.info('Running command:')
        logger.info('\t' + ' '.join(map_command) + ' | ' + ' '.join(bam_command)
                    + ' > ' + str(self.local_bam))

        pipelines = []
        try:
            pipelines.append(
                Popen(map_command, stdout=PIPE, 
                        stderr=open(f'{self.log_dir}/{self.prefix}'
                        '.trimmed_mapping.log','w'), 
                        bufsize=-1)
            )

            pipelines.append(
                Popen(bam_command, stdin=pipelines[-1].stdout,
                        stdout=open(self.local_bam, 'wb'), 
                        stderr=open(f'{self.log_dir}/{self.prefix}'
                        '.global_mapping.log','w'),
                        bufsize=-1)
            )

            pipelines[-1].wait()
        
        finally:
            for p in pipelines:
                if p.poll() is None:
                    p.terminate()


    def combine(self):
        command = ['samtools', 'merge', '-f', '-@', str(self.threads), 
                    str(self.merge_bam), str(self.global_bam), str(self.local_bam)]
        

        run_cmd(command, log=f'{self.log_dir}/{self.prefix}.bam_merge.log')

    def sort(self):
        command = ['samtools', 'sort', '-@', str(self.threads), 
                    '-n', str(self.merge_bam), '-o', str(self.sorted_bam)]
        
        
        run_cmd(command, log=f'{self.log_dir}/{self.prefix}.bam_sort.log')

    def clean(self):
        self.global_bam.unlink()
        self.trimmed_fastq.unlink()
        self.unmap_fastq.unlink()
        self.local_bam.unlink()
        self.merge_bam.unlink()

    def run(self):
        self.global_mapping()
        self.trim_fastq()
        self.trimmed_mapping()
        self.combine()
        self.sort()

    @classmethod
    def pair():
        command = []

    @classmethod
    def create_index(self, reference):
        cmd = [f'{self._path}-build', '-p', str(self.threads),
                str(self.index.parent), str(self.index)]
        
        run_cmd(cmd)

class ChromapMapper:
    """
    Mapper for Hi-C reads using chromap.

    Params:
    --------
    reference: str
        contig-level assembly.
    read1: list
        Hi-C paired-end read1.
    read2: list
        Hi-C paired-end read2.
    min_quality: int, default 0
        minimum number of mapping quality
    threads: int, default 4
        number of threads.
    additional_arguments: tuple, default None
        additional arguments of chromap.
    path: str, default "_chromap"
        The default checks the current Python prefix's libexec/cphasing before PATH.
    log_dir: str, default "logs"
        directory of logs.
    
    Returns:
    --------
    object:
        object of ChromapMapper
    
    Examples:
    --------
    >>> cm = ChromapMapper(reference, read1, read2, 
                min_quality=mapq, threads=threads)
    >>> cm.run()
    """
    def __init__(self, reference, read1, read2, output_format='pairs.pqs',
                    kmer_size=17, window_size=7, min_quality=0, 
                    threads=4, additional_arguments=None, 
                    path='_chromap', log_dir='logs', force=False):
        

        self.reference = Path(reference)
        self.index_path = Path(f'{self.reference.stem}.index')
        self.contigsizes = Path(f'{self.reference.stem}.contigsizes')
        self.read1 = read1
        self.read2 = read2
        self.output_format = output_format
        self.threads = threads
        self.kmer_size = kmer_size
        self.window_size = window_size

        try:
            genome_size = self.get_genome_size()
            if genome_size > 8e9:
                if self.kmer_size == 17 and self.window_size == 7:
                    self.kmer_size = 27
                    self.window_size = 14
                    logger.info(f"Genome size (> 8 Gb) detected: {genome_size / 1e9:.2f} Gb. "
                                f"Automatically adjusted chromap parameters to k={self.kmer_size}, w={self.window_size} to avoid crash.")
        except Exception as e:
            logger.warning(f"Failed to auto-detect genome size for chromap parameters adjustment: {e}")

        self.min_quality = min_quality
        self.additional_artuments = additional_arguments
        
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self.force = force
        self._path = os.fspath(path)
        if self._path == '_chromap':
            private_chromap = Path(sys.prefix) / 'libexec' / 'cphasing' / '_chromap'
            if private_chromap.is_file() and os.access(private_chromap, os.X_OK):
                self._path = str(private_chromap)
        if which(self._path) is None:
            if self._path == '_chromap' and which('chromap'):
                self._path = 'chromap'
                logger.warning("_chromap unavailable; using official chromap.")
            else:
                raise ValueError(f"{self._path}: command not found")

        self.native_pqs = False
        if Path(self._path).name == 'chromap':
            self.min_quality = max(1, self.min_quality)
        elif self.output_format == 'pairs.pqs':
            # Help advertises the flag even in builds without PQS support.
            probe = subprocess.run([self._path, '--pairs-pqs'],
                                   capture_output=True, text=True, timeout=30)
            diagnostic = probe.stdout + probe.stderr
            if '--pairs-pqs requires paired-end reads' in diagnostic:
                self.native_pqs = True
            elif ('WITH_PQSIO=1' in diagnostic
                  or 'not recognised' in diagnostic
                  or 'not recognized' in diagnostic
                  or 'unrecognized option' in diagnostic):
                logger.warning("%s lacks native PQS support; using pairs conversion.", self._path)
            else:
                raise RuntimeError(f"Cannot determine PQS support for {self._path}: "
                                   f"{diagnostic.strip()} (exit {probe.returncode}). "
                                   "Check the executable and its shared libraries.")

        self.compressor = 'crabz' if which('crabz') else 'pigz'
        if (not self.native_pqs or any(str(r).endswith('.gz') for r in (*read1, *read2))):
            if which(self.compressor) is None:
                raise ValueError("Install pigz or crabz to process compressed pairs/reads.")
            if (len(read1) > 1 or len(read2) > 1) and which('pigz') is None:
                raise ValueError("Install pigz to decompress multiple input read files.")

        self.prefix = mapper_output_prefix(self.read1[0], hic=True)

        self.output_pairs = Path(f'{self.prefix}.pairs')

    def get_contig_sizes(self):
        if not check_outdated(self.contigsizes, self.reference) and not getattr(self, "force", False):
            return

        tmp_contigsizes = self.contigsizes.with_suffix(f'.tmp_{uuid.uuid4().hex}')
        
        cmd = ["cphasing-rs", "chromsizes", str(self.reference), 
                "-o", str(tmp_contigsizes)]
        
        flag = run_cmd(cmd, log=f"{self.log_dir}/{self.prefix}.contigsizes.log")
        
        if flag == 0:
            try:
                logger.info(f"Moving temporary contigsizes file {tmp_contigsizes} to {self.contigsizes}")
                os.replace(tmp_contigsizes, self.contigsizes)
            except OSError:
                if tmp_contigsizes.exists():
                    tmp_contigsizes.unlink()
        else:
            if tmp_contigsizes.exists():
                tmp_contigsizes.unlink()
            assert flag == 0, f"Failed to generate {self.contigsizes}, please check log."
            
    def get_genome_size(self):
        from .utilities import get_genome_size

        return get_genome_size(self.reference)

    def index(self):
        """
        Create chromap index.
        """
        cmd = [self._path, '-t', str(self.threads), 
                '-k', str(self.kmer_size), '-w', str(self.window_size),
                '-i', '-r', str(self.reference), '-o', 
                str(self.index_path)]
        with open("hicmapper.index.cmd.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(command_script_preamble())
            f.write(shlex.join(cmd) + "\n")
        os.chmod("hicmapper.index.cmd.sh", 0o755)
        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/{self.index_path}.log')
        assert flag == 0, "Failed to execute command, please check log."

        if not Path(self.index_path).exists():
            logger.error(f"Failed to create index of `{self.index_path}`.")
            sys.exit(1)

    def mapping(self):
        reads_1 = " ".join(self.read1)
        reads_2 = " ".join(self.read2)
        is_compressed = str(self.read1[0]).endswith('.gz')
        if is_compressed:
            if getattr(self, 'compressor', 'pigz') == 'crabz' and len(self.read1) == 1 and len(self.read2) == 1:
                decomp_cmd = "crabz -d -p 8"
            else:
                decomp_cmd = "pigz -dc -p 8"
        else:
            decomp_cmd = "cat"
            
        cmd = f"{shlex.quote(self._path)} -t {self.threads} " \
                f"--preset hic "\
                f"-q {self.min_quality} " \
                f"-x {str(self.index_path)} " \
                f"--remove-pcr-duplicates " \
                f"-r {str(self.reference)} " \
                 f"-1 <({decomp_cmd} {reads_1} 2>/dev/null) " \
                f"-2 <({decomp_cmd} {reads_2} 2>/dev/null) " \
                f"{'--pairs-pqs ' if self.native_pqs else ''}" \
                f"-o {str(self.output_pairs)}{'.pqs' if self.native_pqs else ''} " \
                f"2>{self.log_dir}/{self.prefix}.mapping.log"

        with open("hicmapper.cmd.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(command_script_preamble())
            f.write(cmd + "\n")
        os.chmod("hicmapper.cmd.sh", 0o755)
        logger.info('Running command:')
        logger.info('\t' + cmd)
        subprocess.run(cmd, shell=True, executable='/bin/bash', check=True)


        if self.native_pqs:
            if not pairs_pqs_complete(f"{self.output_pairs}.pqs"):
                raise RuntimeError(f"Incomplete PQS output: {self.output_pairs}.pqs; check mapping log and rerun.")
            logger.info("Done.")
            return

        if not Path(self.output_pairs).exists():
            logger.error(f"Failed to create pairs of `{self.output_pairs}`.")
            sys.exit(1)

        if is_empty(self.output_pairs):
            logger.error(f"Empty pairs of `{self.output_pairs}`.")
            sys.exit(1)    

        logger.info("Done.")

    def compress(self):
        if self.compressor == 'crabz':
            cmd = ['crabz', '-I', '--format', 'mgzip', '-p', str(self.threads), f'{str(self.output_pairs)}']
        else:
            cmd = ['pigz', '-f', '-p', str(self.threads), f'{str(self.output_pairs)}']

        with open("hicmapper.cmd.sh", "+a") as f:
            f.write(" ".join(cmd) + "\n")

        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/{self.prefix}.compress.log')
        assert flag == 0, "Failed to execute command, please check log."
        logger.info("Done.")

    def pairs2pqs(self):
        from .cli import pairs2pqs
        
        logger.info('Converting pairs to pairs.pqs ...')

        args = [str(self.output_pairs) + ".gz", "-t", str(self.threads)]
        with open("hicmapper.cmd.sh", "+a") as f:
            f.write("cphasing pairs2pqs " + " ".join(args) + "\n")
        
        try:
            pairs2pqs.main(args=args, prog_name='pairs2pqs')
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e
        
        
        logger.info(f"Successfully converted pairs to `{str(self.output_pairs)}.pqs`")
            

    def run_old(self):
        if not Path(f"{self.prefix}.contigsizes").exists():
            self.get_contig_sizes()
        else:
            logger.warning(f"The contigsizes of `{self.prefix}.contigsizes "
                           "existing, skipped ...")
        
        if not self.index_path.exists():
            self.index()
        else:
            logger.warning(f'The index of `{self.index_path}` was exisiting, skipped ...')

        compressed_pairs = Path(f"{self.output_pairs}.gz")
        if not compressed_pairs.exists():
            self.mapping()
            self.compress()
        else:
            if is_compressed_table_empty(str(compressed_pairs)):
                logger.warning(f"Empty existing mapping result: `{compressed_pairs}`, force rerun mapper.")
                self.mapping()
                self.compress()
            else:
                logger.warning(f"The mapping result `{compressed_pairs}` existing, skipped `reads mapping` ...")

        if self.output_format == 'pairs.pqs':
            outpqs = Path(f"{self.output_pairs}.pqs")
            if not outpqs.exists():
                self.pairs2pqs()
            else:
                logger.warning(f"The pairs archive `{outpqs}` existing, skipped `pairs2pqs` ...")

    def run(self):
        self.get_contig_sizes()
        executable = executable_signature(self._path)
        index_config = {"reference": signature(self.reference), "backend": executable,
                        "k": self.kmer_size, "w": self.window_size}
        index_record = Path(f"{self.index_path}.index.json")
        index_state = {"config": index_config, "output": signature(self.index_path)}
        index_ran = self.force or not Path(self.index_path).exists() or not cache_matches(index_record, index_state)
        if index_ran:
            write_record(index_record, {})
            self.index()
            if not Path(self.index_path).is_file():
                raise RuntimeError(f"Chromap did not produce its index: {self.index_path}")
            write_record(index_record, {"config": index_config, "output": signature(self.index_path)})

        config = {"index": signature(self.index_path), "index_config": index_config,
                  "read1": [signature(p) for p in self.read1],
                  "read2": [signature(p) for p in self.read2],
                  "mapq": self.min_quality, "native_pqs": self.native_pqs,
                  "remove_pcr_duplicates": True}
        output = Path(f"{self.output_pairs}.pqs" if self.native_pqs else f"{self.output_pairs}.gz")
        record = Path(f"{self.output_pairs}.mapping.json")
        expected = {"config": config, "output": signature(output)}
        complete = pairs_pqs_complete(output) if self.native_pqs else output.exists() and not is_compressed_table_empty(str(output))
        mapping_ran = self.force or index_ran or not complete or not cache_matches(record, expected)
        if mapping_ran:
            write_record(record, {})
            _remove_mapper_output(output)
            _remove_mapper_output(f"{output}.partial")
            self.mapping()
            if not self.native_pqs:
                self.compress()
            complete = pairs_pqs_complete(output) if self.native_pqs else output.exists() and not is_compressed_table_empty(str(output))
            if not complete:
                raise RuntimeError(f"Incomplete Chromap output: {output}")
            write_record(record, {"config": config, "output": signature(output)})
        if self.native_pqs:
            return
        if self.output_format == 'pairs.pqs':
            outpqs = Path(f"{self.output_pairs}.pqs")
            conversion_record = Path(f"{outpqs}.conversion.json")
            conversion = {"input": signature(output), "backend": executable_signature("cphasing-rs")}
            expected = {"config": conversion, "output": signature(outpqs)}
            if self.force or mapping_ran or not pairs_pqs_complete(outpqs) or not cache_matches(conversion_record, expected):
                write_record(conversion_record, {})
                _remove_mapper_output(outpqs)
                _remove_mapper_output(f"{outpqs}.partial")
                self.pairs2pqs()
                if not pairs_pqs_complete(outpqs):
                    raise RuntimeError(f"Incomplete PQS output: {outpqs}; check conversion log and rerun.")
                write_record(conversion_record, {"config": conversion, "output": signature(outpqs)})


class MinimapMapper:
    """
    Mapper for Hi-C reads using minimap2.

    Params:
    --------
    reference: str
        contig-level assembly.
    read1: str
        Hi-C paired-end read1.
    read2: str
        Hi-C paired-end read2.
    min_quality: int, default 0
        minimum number of mapping quality
    threads: int, default 4
        number of threads.
    additional_arguments: tuple, default None
        additional arguments of chromap.
    path: str, default "chromap"
        Path of chromap.
    log_dir: str, default "logs"
        directory of logs.
    
    Returns:
    --------
    object:
        object of ChromapMapper
    
    Examples:
    --------
    >>> cm = ChromapMapper(reference, read1, read2, 
                min_quality=mapq, threads=threads)
    >>> cm.run()
    """
    def __init__(self, reference, read1, read2, 
                    kmer_size=21, window_size=11, min_quality=0, 
                    threads=4, additional_arguments="", 
                    output_format='pairs.pqs',
                    path='minimap2', log_dir='logs', force=False):
        

        self.force = force
        self.reference = Path(reference)
        self.contigsizes = Path(f'{self.reference.stem}.contigsizes')
        self.read1 = read1 
        self.read2 = read2
        self.threads = threads
        self.kmer_size = kmer_size
        self.window_size = window_size
        self.min_quality = min_quality
        self.output_format = output_format
        self.additional_arguments = additional_arguments
        
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self._path = path

        self.prefix = mapper_output_prefix(self.read1[0], hic=True)


        self.get_contig_sizes()
        if self.get_genome_size_from_contig_sizes() > 16e9:
            self.batchsize = to_humanized(self.get_genome_size())
            self.batchsize = str(int(self.batchsize[:-1]) + 1) + self.batchsize[-1]
        else:
            self.batchsize = "16g"


        if which('crabz') is None and which('pigz') is None:
            raise ValueError(f"pigz: command not found")
    
        if which('crabz') is None:
            self.compressor = 'pigz'
        else:
            self.compressor = 'crabz'

        self.output_pairs = Path(f'{self.prefix}.{self.output_format}')

    def get_contig_sizes(self):
        if not check_outdated(self.contigsizes, self.reference) and not getattr(self, "force", False):
            return

        tmp_contigsizes = self.contigsizes.with_suffix(f'.tmp_{uuid.uuid4().hex}')
        
        cmd = ["cphasing-rs", "chromsizes", str(self.reference), 
                "-o", str(tmp_contigsizes)]
        
        flag = run_cmd(cmd, log=f"{self.log_dir}/{self.prefix}.contigsizes.log")
        
        if flag == 0:
            try:
                logger.info(f"Moving temporary contigsizes file {tmp_contigsizes} to {self.contigsizes}")
                os.replace(tmp_contigsizes, self.contigsizes)
            except OSError:
                if tmp_contigsizes.exists():
                    tmp_contigsizes.unlink()
        else:
            if tmp_contigsizes.exists():
                tmp_contigsizes.unlink()
            assert flag == 0, f"Failed to generate {self.contigsizes}, please check log."

    def get_genome_size_from_contig_sizes(self):
        from .utilities import read_chrom_sizes
        df = read_chrom_sizes(self.contigsizes)
        return df['length'].sum()


    def get_genome_size(self):
        from .utilities import get_genome_size

        return get_genome_size(self.reference)

   
    def mapping(self):
        decomp_threads = 4 
        comp_threads = 8
        is_compressed = str(self.read1[0]).endswith('.gz')
        if is_compressed:
            if self.compressor == 'crabz' and len(self.read1) == 1 and len(self.read2) == 1:
                decompress_cmd = f'crabz -d -p {decomp_threads} 2>{self.log_dir}/{self.prefix}.hic.mapping.decompress.log'
            else:
                decompress_cmd = f'pigz -dc -p 8 2>{self.log_dir}/{self.prefix}.hic.mapping.decompress.log'
        else:
            decompress_cmd = 'cat'

        if self.compressor == 'crabz' and len(self.read1) == 1 and len(self.read2) == 1:
            compress_cmd = f'crabz -p {comp_threads} --format mgzip 2>{self.log_dir}/{self.prefix}.hic.mapping.compress.log'
        else:
            compress_cmd = f'pigz -c -p 8 2>{self.log_dir}/{self.prefix}.hic.mapping.compress.log'
        self.secondary = "no"

        additional_arguments = self.additional_arguments
        if "-N" not in additional_arguments:
            additional_arguments += f" -N 500"
        if "-p" not in additional_arguments:
            additional_arguments += f" -p 1.0"


        reads_1 = " ".join(self.read1)
        reads_2 = " ".join(self.read2)
        # rename_filter = r"""awk -F'\t' 'BEGIN{OFS="\t"} {while(sub(/\/[12]$/, "", $1)); print $0}'"""
        rename_filter = r"sed -E 's/(\/[12])+([[:blank:]])/\2/g'"
        cmd = f"{self._path} -t {self.threads} -c -x sr " \
                f"-I {self.batchsize} " \
                f"-k {self.kmer_size} -w {self.window_size} " \
                f"--secondary={self.secondary} " \
                f"{additional_arguments} " \
                f"{str(self.reference)} " \
                f"<({decompress_cmd} {reads_1}) <({decompress_cmd} {reads_2}) " \
                f"2>{self.log_dir}/{self.prefix}.hic.mapping.log | " \
                f"{rename_filter} | " \
                f"{compress_cmd} > {str(self.prefix)}.paf.gz"
        
        self.output_paf = f"{str(self.prefix)}.paf.gz"
        with open("hicmapper.cmd.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(command_script_preamble())
            f.write(cmd + "\n")
        os.chmod("hicmapper.cmd.sh", 0o755)
        logger.info('Running command:')
        logger.info('\t' + cmd)

        cmd = "bash -o pipefail hicmapper.cmd.sh"
        subprocess.run(cmd, shell=True, executable='/bin/bash', check=True)


    def paf2pairs(self):
        cmd = ['cphasing-rs', 'paf2pairs',
               "-l", str(30),
               "-p", str(0.99),
               '-q', str(self.min_quality),
               str(self.output_paf), str(self.contigsizes),
               '-o', str(self.output_pairs)]
        
        with open("hicmapper.cmd.sh", "a") as f:
            f.write(" ".join(cmd) + "\n")

        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/{self.prefix}.paf2pairs.log')
        assert flag == 0, "Failed to execute command, please check log."
        self.output_porec = f'{self.prefix}.porec.gz'

        if not Path(self.output_pairs).exists():
            logger.error(f"Failed to create pairs of `{self.output_pairs}`.")
            sys.exit(1)

        if is_empty(self.output_pairs):
            logger.error(f"Empty pairs of `{self.output_pairs}`.")
            sys.exit(1)    
        # if Path(self.output_paf).exists():
        #     Path(self.output_paf).unlink()
            
        #     logger.info(f"Removed intermediate file: `{self.output_paf}`.")

        if Path(self.output_porec).exists():
            Path(self.output_porec).unlink()
            if Path(f"{self.prefix}.porec.read.summary").exists():
                Path(f"{self.prefix}.porec.read.summary").unlink()
            if Path(f"{self.prefix}.pairs.concatemer.summary").exists():
                Path(f"{self.prefix}.pairs.concatemer.summary").unlink()
            logger.info(f"Removed intermediate file: `{self.output_porec}`.")

        logger.info("Done.")         

    def run(self):
        self.get_contig_sizes()
        self.output_paf = Path(f"{self.prefix}.paf.gz")
        mapped = _cached_mapper_stage(
            f"{self.output_paf}.mapping.json", _hic_mapping_config(self),
            [self.output_paf], self.mapping, self.force,
        )
        _cached_mapper_stage(
            f"{self.output_pairs}.conversion.json",
            {"paf": signature(self.output_paf), "mapq": self.min_quality,
             "reference": signature(self.reference), "backend": executable_signature("cphasing-rs")},
            [self.output_pairs], self.paf2pairs, self.force or mapped,
        )


class BwaMapper:
    """
    Mapper for Hi-C reads using bwa-mem2.

    Params:
    --------
    reference: str
        contig-level assembly.
    read1: list
        Hi-C paired-end read1.
    read2: list
        Hi-C paired-end read2.
    min_quality: int, default 0
        minimum number of mapping quality
    threads: int, default 4
        number of threads.
    path: str, default "bwa-mem2"
        Path of bwa-mem2.
    log_dir: str, default "logs"
        directory of logs.
    """
    def __init__(self, reference, read1, read2, 
                    min_quality=0, threads=4, 
                    additional_arguments=(), 
                    output_format='pairs.pqs',
                    path='bwa-mem2', log_dir='logs', force=False):
        
        self.force = force
        self.reference = Path(reference)
        self.contigsizes = Path(f'{self.reference.stem}.contigsizes')
        self.read1 = read1 
        self.read2 = read2
        self.threads = threads
        self.min_quality = min_quality
        self.output_format = output_format
        self.additional_arguments = additional_arguments
        
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self._path = path
        if which(self._path) is None:
             raise ValueError(f"{self._path}: command not found")
        
        if which('samtools') is None:
            raise ValueError("samtools: command not found")

        if which('crabz') is None and which('pigz') is None:
            raise ValueError(f"pigz: command not found")
    
        if which('crabz') is None:
            self.compressor = 'pigz'
        else:
            self.compressor = 'crabz'

        self.prefix = mapper_output_prefix(self.read1[0], hic=True)

        self.output_bam = Path(f'{self.prefix}.bam')
        self.output_pairs = Path(f'{self.prefix}.{self.output_format}')

    def get_contig_sizes(self):
        if not check_outdated(self.contigsizes, self.reference) and not getattr(self, "force", False):
            return

        tmp_contigsizes = self.contigsizes.with_suffix(f'.tmp_{uuid.uuid4().hex}')
        
        cmd = ["cphasing-rs", "chromsizes", str(self.reference), 
                "-o", str(tmp_contigsizes)]
        
        flag = run_cmd(cmd, log=f"{self.log_dir}/{self.prefix}.contigsizes.log")
        
        if flag == 0:
            try:
                logger.info(f"Moving temporary contigsizes file {tmp_contigsizes} to {self.contigsizes}")
                os.replace(tmp_contigsizes, self.contigsizes)
            except OSError:
                if tmp_contigsizes.exists():
                    tmp_contigsizes.unlink()
        else:
            if tmp_contigsizes.exists():
                tmp_contigsizes.unlink()
            assert flag == 0, f"Failed to generate {self.contigsizes}, please check log."

    def get_genome_size_from_contig_sizes(self):
        from .utilities import read_chrom_sizes
        df = read_chrom_sizes(self.contigsizes)
        return df['length'].sum()

    def index(self):
        """
        Create bwa-mem2 index.
        """
        cmd = [self._path, 'index', str(self.reference)]
        
        with open("hicmapper.index.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(" ".join(cmd) + "\n")

        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/{self.reference.name}.index.log', out2err=True)
        assert flag == 0, "Failed to execute command, please check log."

    def mapping(self):
        is_compressed = str(self.read1[0]).endswith('.gz')
        if is_compressed:
            if self.compressor == 'crabz' and len(self.read1) == 1 and len(self.read2) == 1:
                decompress_cmd = f'crabz -d -p 8 2>{self.log_dir}/{self.prefix}.hic.mapping.decompress.log'
            else:
                decompress_cmd = f'pigz -dc -p 8 2>{self.log_dir}/{self.prefix}.hic.mapping.decompress.log'
        else:
            decompress_cmd = 'cat'

        reads_1 = " ".join(self.read1)
        reads_2 = " ".join(self.read2)
        
        cmd = f"{self._path} mem -t {self.threads} -5SP " \
              f"{self.reference} " \
              f"<({decompress_cmd} {reads_1}) <({decompress_cmd} {reads_2}) " \
              f"2>{self.log_dir}/{self.prefix}.hic.mapping.log | " \
              f"samblaster 2>{self.log_dir}/{self.prefix}.hic.samblaster.log | " \
              f"samtools view -@ 12 -bS -F 3340 - > {self.output_bam}"

        with open("hicmapper.cmd.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(command_script_preamble())
            f.write(cmd + "\n")
        os.chmod("hicmapper.cmd.sh", 0o755)
        logger.info('Running command:')
        logger.info('\t' + cmd)

        subprocess.run(["/bin/bash", "-o", "pipefail", "-c", cmd], check=True)

        if not self.output_bam.exists():
            logger.error(f"Failed to create bam of `{self.output_bam}`.")
            sys.exit(1)

    def bam2pairs(self):
        cmd = ['cphasing-rs', 'bam2pairs',
               '-q', str(self.min_quality),
               str(self.output_bam),
                '-o', f'{str(self.output_pairs)}',
               ]
        
        cmd = cmd + [f"2>{str(self.log_dir)}/{str(self.prefix)}.bam2pairs.log"]
        
        with open("hicmapper.cmd.sh", "a") as f:
            f.write(" ".join(cmd) + "\n")

        logger.info('Running command:')
        logger.info('\t' + " ".join(cmd))
    
        flag = subprocess.run(" ".join(cmd), shell=True, executable='/bin/bash')
        assert flag.returncode == 0, "Failed to execute command, please check log."
        if not Path(self.output_pairs).exists():
            logger.error(f"Failed to create pairs of `{self.output_pairs}`.")
            sys.exit(1)

        if is_empty(self.output_pairs):
            logger.error(f"Empty pairs of `{self.output_pairs}`.")
            sys.exit(1)

        logger.info("Done.")

    def run(self):
        self.get_contig_sizes()
        indexes = [f"{self.reference}.{suffix}" for suffix in ("0123", "bwt.2bit.64", "pac", "ann", "amb")]
        indexed = _cached_mapper_stage(
            f"{self.reference}.bwa.index.json",
            {"reference": signature(self.reference), "backend": executable_signature(self._path)},
            indexes, self.index, self.force, validator=_binary_ready,
        )
        mapped = _cached_mapper_stage(
            f"{self.output_bam}.mapping.json", _hic_mapping_config(self),
            [self.output_bam], self.mapping, self.force or indexed, validator=_binary_ready,
        )
        _cached_mapper_stage(
            f"{self.output_pairs}.conversion.json",
            {"bam": signature(self.output_bam), "mapq": self.min_quality,
             "backend": executable_signature("cphasing-rs")},
            [self.output_pairs], self.bam2pairs, self.force or mapped,
        )


class MinibwaMapper:
    """
    Mapper for Hi-C reads using minibwa.

    Params:
    --------
    reference: str
        contig-level assembly.
    read1: list
        Hi-C paired-end read1.
    read2: list
        Hi-C paired-end read2.
    min_quality: int, default 0
        minimum number of mapping quality.
    threads: int, default 4
        number of threads.
    additional_arguments: str, default ""
        additional arguments for minibwa.
    path: str, default "minibwa"
        Path of minibwa.
    log_dir: str, default "logs"
        directory of logs.
    """
    def __init__(self, reference, read1, read2, 
                    min_quality=0, threads=4, additional_arguments="", 
                    output_format='pairs.pqs',
                    path='minibwa', log_dir='logs', force=False):
        
        self.reference = Path(reference)
        self.contigsizes = Path(f'{self.reference.stem}.contigsizes')
        self.read1 = read1 
        self.read2 = read2
        self.threads = threads
        self.min_quality = min_quality
        self.output_format = output_format
        self.additional_arguments = additional_arguments
        self.force = force
        
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self._path = path
        if which(self._path) is None:
             raise ValueError(f"{self._path}: command not found")
        
        if which('crabz') is None and which('pigz') is None:
            raise ValueError(f"pigz: command not found")
    
        if which('crabz') is None:
            self.compressor = 'pigz'
        else:
            self.compressor = 'crabz'

        self.prefix = mapper_output_prefix(self.read1[0], hic=True)

        self.get_contig_sizes()
        self.output_paf = Path(f'{self.prefix}.paf.gz')
        self.output_pairs = Path(f'{self.prefix}.{self.output_format}')

    def get_contig_sizes(self):
        if not check_outdated(self.contigsizes, self.reference) and not self.force:
            return

        tmp_contigsizes = self.contigsizes.with_suffix(f'.tmp_{uuid.uuid4().hex}')
        
        cmd = ["cphasing-rs", "chromsizes", str(self.reference), 
                "-o", str(tmp_contigsizes)]
        
        flag = run_cmd(cmd, log=f"{self.log_dir}/{self.prefix}.contigsizes.log")
        
        if flag == 0:
            try:
                os.replace(tmp_contigsizes, self.contigsizes)
            except OSError:
                if tmp_contigsizes.exists():
                    tmp_contigsizes.unlink()
        else:
            if tmp_contigsizes.exists():
                tmp_contigsizes.unlink()
            assert flag == 0, f"Failed to generate {self.contigsizes}, please check log."

    def index(self):
        """
        Create minibwa index, generating .l2b and .mbw indexes.
        """
        l2b_index = Path(f"{self.reference}.l2b")
        mbw_index = Path(f"{self.reference}.mbw")
        cmd = [self._path, 'index', str(self.reference)]
        
        with open("hicmapper.index.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(" ".join(cmd) + "\n")

        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/{self.reference.name}.index.log', out2err=True)
        assert flag == 0, "Failed to execute minibwa index, please check log."

    def mapping(self):
        decomp_threads = 4 
        comp_threads = 8
        is_compressed = str(self.read1[0]).endswith('.gz')
        if is_compressed:
            if self.compressor == 'crabz' and len(self.read1) == 1 and len(self.read2) == 1:
                decompress_cmd = f'crabz -d -p {decomp_threads} 2>{self.log_dir}/{self.prefix}.hic.mapping.decompress.log'
            else:
                decompress_cmd = f'pigz -dc -p 8 2>{self.log_dir}/{self.prefix}.hic.mapping.decompress.log'
        else:
            decompress_cmd = 'cat'

        if self.compressor == 'crabz' and len(self.read1) == 1 and len(self.read2) == 1:
            compress_cmd = f'crabz -p {comp_threads} --format mgzip 2>{self.log_dir}/{self.prefix}.hic.mapping.compress.log'
        else:
            compress_cmd = f'pigz -c -p 8 2>{self.log_dir}/{self.prefix}.hic.mapping.compress.log'

        rename_filter = r"sed -E 's/(\/[12])+([[:blank:]])/\2/g'"


        reads_1 = " ".join(self.read1)
        reads_2 = " ".join(self.read2)
        
        cmd = f"{self._path} map --hic -f -t {self.threads} " \
              f"{self.additional_arguments} " \
              f"{str(self.reference)} " \
              f"<({decompress_cmd} {reads_1}) <({decompress_cmd} {reads_2}) " \
              f"2>{self.log_dir}/{self.prefix}.hic.mapping.log | " \
              f"{rename_filter} | " \
              f"{compress_cmd} > {self.output_paf}"
        
        with open("hicmapper.cmd.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(command_script_preamble())
            f.write(cmd + "\n")
        os.chmod("hicmapper.cmd.sh", 0o755)
        logger.info('Running command:')
        logger.info('\t' + cmd)

        subprocess.run("bash -o pipefail hicmapper.cmd.sh", shell=True, executable='/bin/bash', check=True)

        if not self.output_paf.exists():
            logger.error(f"Failed to create paf of `{self.output_paf}`.")
            sys.exit(1)

    def paf2pairs(self):
        cmd = ['cphasing-rs', 'paf2pairs',
               "-l", str(30),
               "-p", str(0.99),
               '-q', str(self.min_quality),
               str(self.output_paf), str(self.contigsizes),
               '-o', str(self.output_pairs)]
        
        with open("hicmapper.cmd.sh", "a") as f:
            f.write(" ".join(cmd) + "\n")

        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/{self.prefix}.paf2pairs.log')
        assert flag == 0, "Failed to execute paf2pairs, please check log."

        if not Path(self.output_pairs).exists():
            logger.error(f"Failed to create pairs of `{self.output_pairs}`.")
            sys.exit(1)

        if is_empty(self.output_pairs):
            logger.error(f"Empty pairs of `{self.output_pairs}`.")
            sys.exit(1)    

        logger.info("Done.")

    def run(self):
        self.get_contig_sizes()
        indexed = _cached_mapper_stage(
            f"{self.reference}.minibwa.index.json",
            {"reference": signature(self.reference), "backend": executable_signature(self._path)},
            [f"{self.reference}.l2b", f"{self.reference}.mbw"], self.index,
            self.force, validator=_binary_ready,
        )
        mapped = _cached_mapper_stage(
            f"{self.output_paf}.mapping.json", _hic_mapping_config(self),
            [self.output_paf], self.mapping, self.force or indexed,
        )
        _cached_mapper_stage(
            f"{self.output_pairs}.conversion.json",
            {"paf": signature(self.output_paf), "mapq": self.min_quality,
             "backend": executable_signature("cphasing-rs")},
            [self.output_pairs], self.paf2pairs, self.force or mapped,
        )


def validate_meth_arguments(arguments, meth_bed):
    tokens = shlex.split(arguments)
    if not meth_bed and any(token.startswith("--meth-") for token in tokens):
        raise ValueError("Methylation options in --mm2-params require --meth-bed as a separate option.")
    if any(token.split("=", 1)[0] == "--meth-bed" for token in tokens):
        raise ValueError("Pass --meth-bed as a separate option, not inside --mm2-params.")


def validate_meth_inputs(reads, meth_bed, aligner="minimap2"):
    if aligner not in ("minimap2", "c3align", "cphasing-rs"):
        raise ValueError("--meth-bed requires the native cphasing-rs align backend.")
    if not reads or any(Path(read).suffix.lower() not in (".bam", ".sam") for read in reads):
        raise ValueError("--meth-bed requires original unaligned BAM/SAM reads with MM/ML tags; FASTQ/FASTA cannot retain methylation tags.")
    if not Path(meth_bed).is_file():
        raise ValueError(f"Reference methylation bedGraph does not exist: {meth_bed}")
    paths = [Path(read).resolve() for read in reads]
    if len(set(paths)) != len(paths):
        raise ValueError("--meth-bed input BAM/SAM files must be distinct (including symlink aliases).")
    for path in paths:
        if not path.is_file():
            raise ValueError(f"Input BAM/SAM does not exist or is not a file: {path}")


def validate_meth_pipeline(reads, meth_bed, aligner, steps, skip_steps,
                           paf=None, porec_table=None, pairs=None, hic1=None, hic2=None):
    """Validate methylation inputs only when the mapper step is requested."""
    if "0" not in set(map(str, steps)) or "0" in set(map(str, skip_steps)):
        return
    validate_meth_inputs(reads, meth_bed, aligner)
    if any(value is not None for value in (paf, porec_table, pairs)):
        raise ValueError("--meth-bed cannot be combined with --paf, --porectable or --pairs; supply original BAM/SAM reads only.")
    if hic1 or hic2:
        raise ValueError("--meth-bed cannot be combined with Hi-C inputs (--hic1/--hic2).")


class PoreCMapper:
    def __init__(self, reference, reads, pattern="GATC", is_bam=False,
                    k=15, w=10, min_quality=1, 
                    min_identity=0.8, min_length=150, 
                    max_edge=0, secondary=False, realign=False,
                    additional_arguments="-x map-ont", outprefix=None,
                    threads=4, path='minimap2', log_dir='logs',
                    force=False, meth_bed=None):
        self.meth_bed = str(Path(meth_bed).absolute()) if meth_bed else None
        validate_meth_arguments(additional_arguments, self.meth_bed)
        if self.meth_bed:
            validate_meth_inputs(reads, self.meth_bed, path)
            if realign:
                raise ValueError("--meth-bed cannot be combined with a second --realign pass.")
            path = "cphasing-rs"
        self.native_align = path == "cphasing-rs"
        self.reference = Path(reference)
        self.index_path = Path(f'{self.reference.stem}.index')
        self.contigsizes = Path(f'{self.reference.stem}.contigsizes')
        self.reads = reads
        self.pattern = pattern
        self.additional_arguments = additional_arguments
        self.secondary = secondary
        self.realign = realign
        self.is_bam = is_bam
        if self.realign:
            self.secondary = True


        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)

        self._path = path
        if which(self._path) is None:
            raise ValueError(f"{self._path}: command not found")
        
        if not self.native_align and which('crabz') is None and which('pigz') is None:
            raise ValueError(f"pigz: command not found")
    
        if which('crabz') is None:
            self.compressor = 'pigz'
        else:
            self.compressor = 'crabz'

        if which('cphasing-rs') is None:
            raise ValueError(f"cphasing-rs: command not found")


        self.threads = threads
        self.min_quality = min_quality
        self.min_identity = min_identity
        self.min_length = min_length
        self.max_edge = max_edge
        self.k = k 
        self.w = w
        self.force = force


        self.prefix = mapper_output_prefix(self.reads[0])
        self.prefix = Path(str(self.prefix)) if not outprefix else outprefix


        self.get_contig_sizes()

        if self.get_genome_size_from_contig_sizes() > 16e9:
            self.batchsize = to_humanized(self.get_genome_size())
            self.batchsize = str(int(self.batchsize[:-1]) + 1) + self.batchsize[-1]
        else:
            self.batchsize = "16g"

  
        self.outpaf = f'{self.prefix}.paf.gz'
        self.realign_outpaf = f'{self.prefix}.realign.paf.gz'
        if realign:
            self.outporec = f'{self.prefix}.realign.concat.pqs'
            self.outpairs = f'{self.prefix}.realign.pairs.pqs'
        else:
            self.outporec = f'{self.prefix}.concat.pqs'
            self.outpairs = f'{self.prefix}.pairs.pqs'
        

    def get_genome_size(self):
        from .utilities import get_genome_size

        return get_genome_size(self.reference)

    def get_contig_sizes(self):
        if not check_outdated(self.contigsizes, self.reference) and not self.force:
            return

        tmp_contigsizes = self.contigsizes.with_suffix(f'.tmp_{uuid.uuid4().hex}')
        
        cmd = ["cphasing-rs", "chromsizes", str(self.reference), 
                "-o", str(tmp_contigsizes)]
        
        flag = run_cmd(cmd, log=f"{self.log_dir}/{self.prefix}.contigsizes.log")
        
        if flag == 0:
            try:
                logger.info(f"Moving temporary contigsizes file {tmp_contigsizes} to {self.contigsizes}")
                os.replace(tmp_contigsizes, self.contigsizes)
            except OSError:
                if tmp_contigsizes.exists():
                    tmp_contigsizes.unlink()
        else:
            if tmp_contigsizes.exists():
                tmp_contigsizes.unlink()
            assert flag == 0, f"Failed to generate {self.contigsizes}, please check log."

    def get_genome_size_from_contig_sizes(self):
        from .utilities import read_chrom_sizes
        df = read_chrom_sizes(self.contigsizes)
        return df['length'].sum()

    def get_digest_bed(self):
        cmd = ["cphasing-rs", "digest", str(self.reference), "-p", str(self.pattern), 
                    "-o", f"{self.reference.stem}.slope.{self.pattern}.bed" ]
        flag = run_cmd(cmd, log=f"{self.log_dir}/{self.prefix}.digest.log")
        assert flag == 0, "Failed to execute command, please check log."

    def index(self):
        """
        Create minimap2 index
        """
        cmd = [self._path, "-t", str(self.threads), 
                "-k", str(self.k),
                "-w", str(self.w),
                "-I", self.batchsize,
                "-d", str(self.index_path),
                str(self.reference)]

        flag = run_cmd(cmd, log=f'{str(self.log_dir)}/{self.index_path}.log')
        assert flag == 0, "Failed to execute command, please check log."


    def mapping(self):
        if self.native_align:
            return self.mapping_native()

        secondary = self.secondary 
        
        secondary = "--secondary=yes" if secondary else "--secondary=no"
        if "secondary" in self.additional_arguments:
            secondary = ""

        additional_arguments = self.additional_arguments
        if "-N" not in additional_arguments:
            additional_arguments += f" -N 500"
        if "-p" not in additional_arguments:
            additional_arguments += f" -p .99999"
        
        if self.is_bam:
            decompress_cmd = "cphasing-rs bam2fastq"
        else:
            is_compressed = str(self.reads[0]).endswith('.gz')
            if is_compressed:
                if self.compressor == 'crabz' and len(self.reads) == 1:
                    decompress_cmd = f'crabz -d -p 8 2>{self.log_dir}/{self.prefix}.mapping.decompress.log'
                else:
                    decompress_cmd = f'pigz -dc -p 8 2>{self.log_dir}/{self.prefix}.mapping.decompress.log'
            else:
                decompress_cmd = 'cat'

        if self.compressor == 'crabz' and len(self.reads) == 1:
            compress_cmd = f'crabz -p 8 --format mgzip 2>{self.log_dir}/{self.prefix}.mapping.compress.log'
        else:
            compress_cmd = f'pigz -c -p 8 2>{self.log_dir}/{self.prefix}.mapping.compress.log'

        reads = ' '.join(self.reads)
        cmd = f"{self._path} -t {self.threads} " \
                f"-I {self.batchsize} " \
                f"-c {secondary} " \
                f"{additional_arguments} -k {self.k} -w {self.w} " \
                f"{str(self.reference)} " \
                f"<({decompress_cmd} {reads}) "\
                f" 2> {self.log_dir}/{self.prefix}.mapping.log " \
                f"| {compress_cmd} > {str(self.outpaf)}"

        with open(f"{self.prefix}.mapper.cmd.sh", "w") as f:
            f.write("#!/bin/bash\n")
            f.write(command_script_preamble())
            f.write(cmd + "\n")
        os.chmod(f"{self.prefix}.mapper.cmd.sh", 0o755)
        logger.info('Running command:')
        logger.info('\t' + cmd)
        subprocess.run(["/bin/bash", "-o", "pipefail", "-c", cmd], check=True)
    
    def mapping_native(self):
        # Keep MM/ML tags on the original BAM/SAM records; never use bam2fastq.
        arguments = shlex.split(self.additional_arguments)
        forbidden = ("-o", "--output", "--meth-bed", "-a", "--bam")
        if any(arg.split("=", 1)[0] in forbidden or
               (arg.startswith("-o") and not arg.startswith("--"))
               for arg in arguments):
            raise ValueError("Do not override output format/path or --meth-bed in --mm2-params.")
        temporary = Path(f"{self.prefix}.mapping.partial.paf.gz")
        cmd = ["cphasing-rs", "align", *arguments,
               "-t", str(self.threads), "-k", str(self.k), "-w", str(self.w),
               "-I", self.batchsize, "-c"]
        if not any(arg.startswith("--secondary") for arg in arguments):
            cmd.append(f"--secondary={'yes' if self.secondary else 'no'}")
        if self.meth_bed:
            cmd += ["--meth-bed", self.meth_bed]
        cmd += ["-o", str(temporary), str(self.reference), *map(str, self.reads)]
        script = Path(f"{self.prefix}.mapper.cmd.sh")
        with script.open("w") as stream:
            stream.write("#!/bin/bash\n" + command_script_preamble())
            stream.write(shlex.join(cmd) + "\n")
            stream.write(shlex.join(["mv", str(temporary), str(self.outpaf)]) + "\n")
        script.chmod(0o755)
        try:
            temporary.unlink(missing_ok=True)
            flag = run_cmd(cmd, log=f"{self.log_dir}/{self.prefix}.mapping.log")
            if flag != 0:
                detail = " With --meth-bed, use unaligned BAM/SAM carrying MM/ML tags." if self.meth_bed else ""
                raise RuntimeError("Native align failed; check the mapping log and cphasing-rs build." + detail)
            if not temporary.is_file() or is_compressed_table_empty(str(temporary)):
                raise RuntimeError("Native align produced no PAF alignments; check the mapping log and inputs.")
            os.replace(temporary, self.outpaf)
        finally:
            temporary.unlink(missing_ok=True)

    def mapping_config(self):
        return {"backend": executable_signature(self._path),
                "native_align": self.native_align,
                "meth_bed": signature(self.meth_bed) if self.meth_bed else None,
                "arguments": self.additional_arguments,
                "k": self.k, "w": self.w, "secondary": self.secondary,
                "is_bam": self.is_bam, "batchsize": self.batchsize,
                "reference": signature(self.reference),
                "reads": [signature(read) for read in self.reads]}

    def run_realign(self):
        cmd = ["cphasing-rs", "realign", f"{self.outpaf}", "-o", f"{self.realign_outpaf}"]
        flag = run_cmd(cmd, log=f'{self.log_dir}/{self.prefix}.realign.log')
        assert flag == 0, "Failed to execute command, please check log."

    def paf2porec(self):
        paf = self.realign_outpaf if self.realign else self.outpaf
        if Path(self.outporec).is_dir():
            shutil.rmtree(self.outporec)
        if self.pattern:
            cmd = ["cphasing-rs", "paf2concat", f"{paf}", "-b",
                   f"{self.reference.stem}.slope.{self.pattern}.bed", "-q", 
                    f"{self.min_quality}", "-l", f"{self.min_length}", 
                    "-e", f"{self.max_edge}", "-p", f"{self.min_identity}",
                    "-o", f"{self.outporec}", "--threads", str(self.threads),
                ]
        else:
            cmd = ["cphasing-rs", "paf2concat", f"{paf}", "-q", 
                    f"{self.min_quality}", "-l", f"{self.min_length}",
                    "-e", f"{self.max_edge}", "-p", f"{self.min_identity}",
                      "-o", f"{self.outporec}", "--threads", str(self.threads)]

        with open(f"{self.prefix}.mapper.cmd.sh", "a") as f:
            f.write(" ".join(cmd) + "\n")
        
        flag = run_cmd(cmd, log=f'{self.log_dir}/{self.prefix}.paf2porec.log')
        assert flag == 0, "Failed to execute command, please check log."

    def porec2pairs(self):
        cmd = ["cphasing-rs", "concat2pairs", f"{self.outporec}", 
               str(self.contigsizes), "-q", f"{self.min_quality}",
               "-o", f"{self.outpairs}", "--threads", str(self.threads)]
        with open(f"{self.prefix}.mapper.cmd.sh", "a") as f:
            f.write(" ".join(cmd) + "\n")
        flag = run_cmd(cmd, log=f'{self.log_dir}/{self.prefix}.porec2pairs.log')
        assert flag == 0, "Failed to execute command, please check log."
    
    def run_old(self):
        # if not self.index_path.exists() or self.force:
        #     self.index()
        # else:
        #     logger.warning(f'The index of `{self.index_path}` was exisiting, skipped ...')
        
        if self.pattern:
            if not op.exists(f"{self.prefix}.slope.{self.pattern}.bed") or self.force:
                self.get_digest_bed()
            else:
                logger.warning(f"The digest bed of `{self.prefix}.slope.{self.pattern}.bed "
                               "existing, skipped ...")

        if not op.exists(self.outpaf) or self.force:
            self.mapping()
            if is_compressed_table_empty(self.outpaf):
                logger.error(f"Empty mapping result: `{self.outpaf}`, please check log.")
                sys.exit(1)
        else:
            if is_compressed_table_empty(self.outpaf):
                logger.warning(f"Empty existing mapping result: `{self.outpaf}`, force rerun mapper.")
                self.mapping()
            else:
                logger.warning(f"The paf of `{self.outpaf} existing, skipped `reads mapping` ...")

        if self.realign:
            if not op.exists(self.realign_outpaf) or self.force:
                self.run_realign()
            else:
                logger.warning(f"The realign paf of `{self.realign_outpaf} existing, skipped `realign` ...")

        if not op.exists(self.outporec) or self.force:
            self.paf2porec()
        else:
            logger.warning(f"The porec table of {self.outporec} existing, skipped `paf2porec`...")
        
        if not op.exists(self.outpairs) or self.force:
            self.porec2pairs()
        else:
            if is_compressed_table_empty(self.outpairs):
                logger.warning(f"Empty existing pairs result: `{self.outpairs}`, force rerun porec2pairs.")
                self.porec2pairs()
            else:
                logger.warning(f"The pairs of {self.outpairs} existing, skipped `porec2pairs` ...")

        logger.info("Mapping done.")

    def run(self):
        if self.pattern:
            slope_bed = Path(f"{self.reference.stem}.slope.{self.pattern}.bed")
            _cached_mapper_stage(
                f"{slope_bed}.digest.json",
                {"reference": signature(self.reference), "pattern": self.pattern,
                 "backend": executable_signature("cphasing-rs")},
                [slope_bed], self.get_digest_bed, self.force,
            )
        mapping_ran = _cached_mapper_stage(
            f"{self.outpaf}.mapping.json", self.mapping_config(),
            [self.outpaf], self.mapping, self.force,
        )
        paf_source = self.outpaf
        if self.realign:
            _cached_mapper_stage(
                f"{self.realign_outpaf}.realign.json",
                {"paf": signature(self.outpaf), "backend": executable_signature("cphasing-rs")},
                [self.realign_outpaf], self.run_realign, self.force or mapping_ran,
            )
            paf_source = self.realign_outpaf
        concat_config = {"paf": signature(paf_source), "pattern": self.pattern,
                         "digest": signature(slope_bed) if self.pattern else None,
                         "min_quality": self.min_quality, "min_identity": self.min_identity,
                         "min_length": self.min_length, "max_edge": self.max_edge,
                         "backend": executable_signature("cphasing-rs")}
        concat_ran = _cached_mapper_stage(
            f"{self.outporec}.conversion.json", concat_config,
            [self.outporec], self.paf2porec, self.force or mapping_ran,
        )
        _cached_mapper_stage(
            f"{self.outpairs}.conversion.json",
            {"concat": signature(self.outporec), "contigsizes": signature(self.contigsizes),
             "mapq": self.min_quality, "backend": executable_signature("cphasing-rs")},
            [self.outpairs], self.porec2pairs, self.force or concat_ran,
        )
        logger.info("Mapping done.")


class C3alignMapper(PoreCMapper):
    """Compatibility entry point backed by ``cphasing-rs align``."""

    def __init__(self, reference, reads,
                 k=19, w=19, min_quality=1, min_identity=0.8, min_length=150,
                 max_edge=0, secondary=False, realign=False,
                 threads=4, additional_arguments="-x porec", outprefix=None,
                 path="c3align", log_dir="logs", force=False, meth_bed=None):
        # Native align performs refinement internally, as the old c3align did.
        # Keep the legacy path argument for callers, but use the native backend.
        super().__init__(
            reference, reads, pattern=None, k=k, w=w,
            min_quality=min_quality, min_identity=min_identity,
            min_length=min_length, max_edge=max_edge, secondary=secondary,
            realign=False, threads=threads,
            additional_arguments=additional_arguments, outprefix=outprefix,
            path="cphasing-rs", log_dir=log_dir, force=force, meth_bed=meth_bed,
        )
