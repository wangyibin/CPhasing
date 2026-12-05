#!/usr/bin/env python



import logging
import sys 
import os
import os.path as op
import psutil 
import re
import shlex

import numpy as np
import pandas as pd
import polars as pl

import rich_click as click
from rich_click import RichCommand as _RichCommand
from click.core import ParameterSource
from click_didyoumean import DYMGroup, DYMCommandCollection

from collections import defaultdict
from datetime import datetime
from pathlib import Path
from pytools import natsorted
from shutil import which

from . import __version__, __epilog__
from ._config import *
from ._threads import configure_polars_threads, polars_thread_budget
from ._numeric_threads import single_threaded_numeric_libraries
from .core import (
    ClusterTable, 
    CountRE, 
)
from .utilities import (
    select_pairs2cool_low_memory,
    compress_cmd,
    decompress_cmd,
    export_log,
    run_cmd,
    humanized2numeric,
    to_humanized2,
    to_humanized3,
    is_compressed_table_empty,
    )

logger = logging.getLogger("cphasing")
LOG_LEVEL = logging.INFO


class RichCommand(_RichCommand):
    """Set the Polars budget before callbacks validate or read contact inputs."""

    def invoke(self, ctx):
        threads = ctx.params.get("threads")
        if threads is not None:
            try:
                configure_polars_threads(threads)
            except ValueError as exc:
                raise click.UsageError(str(exc)) from exc
            with polars_thread_budget(threads):
                return super().invoke(ctx)
        return super().invoke(ctx)


banner = """
   ____      ____  _               _             
  / ___|    |  _ \| |__   __ _ ___(_)_ __   __ _ 
 | |   _____| |_) | '_ \ / _` / __| | '_ \ / _` |
 | |__|_____|  __/| | | | (_| \__ \ | | | | (_| |
  \____|    |_|   |_| |_|\__,_|___/_|_| |_|\__, |
                                           |___/ 
"""

HIDDEN = True


click_version = tuple(map(int, click.__version__.split('.')[:2]))
if click_version >= (1, 9):
    context_settings = {
        "help_to_stderr": True,
        "help_option_names": ["-h", "--help", "-help"],
    }
else:
    context_settings = {
        "help_option_names": ["-h", "--help", "-help"],
    }

click.rich_click.USE_MARKDOWN = True
click.rich_click.STYLE_COMMANDS_TABLE_SHOW_LINES = False
click.rich_click.STYLE_COMMANDS_TABLE_PAD_EDGE = True
click.rich_click.STYLE_COMMANDS_TABLE_BOX = "SIMPLE"
click.rich_click.STYLE_COMMANDS_TABLE_BORDER_STYLE = "red"
click.rich_click.STYLE_USAGE_COMMAND = "bold red"
# click.rich_click.STYLE_COMMANDS_TABLE_ROW_STYLES = ["yellow", "green", "cyan"]
click.rich_click.MAX_WIDTH = 128

click.rich_click.SHOW_ARGUMENTS = True
click.rich_click.APPEND_METAVARS_HELP = True
click.rich_click.SHOW_METAVARS_COLUMN = False
click.rich_click.STYLE_ERRORS_SUGGESTION = "magenta italic"
click.rich_click.ERRORS_SUGGESTION = "Try running the '--help' flag for more information."
click.rich_click.ERRORS_EPILOGUE = f"Version: {__version__} | To find out more, visit [https://wangyibin.github.io/CPhasing](https://wangyibin.github.io/CPhasing)"

click.rich_click.COMMAND_GROUPS = {
    "cphasing": [
        {
            "name": "Pipe (Recommended)",
            "commands": ["pipeline"],
            "table_styles": {
                "row_styles": ["yellow"],
            }
        },
        {
            "name": "Main Commands",
            "commands": ["hitig", "methalign", "mapper", "chimeric", 
                         "collapse", "prepare",
                         "alleles", "prepartition", 
                         "hyperpartition", "scaffolding",
                          "rename", "pairs2cool", "plot"]
        },
        {
            "name": "Formats Converter (link to cphasing-rs)",
            "commands": ["bam2pairs", "bam2paf", 
                         "paf2depth",
                         "paf2concat", "paf2pairs",
                         "concat-merge", "concat2pairs",
                        "pairs2pqs",
                         "pairs-merge", "pairs-filter",
                         "pairs2mnd", "pairs2cool",]

        },
        {
            "name": "Other Useful Commands",
            "commands": ["gfa", "hic", "alignments", "hcr", "alleles2", 
                         "kprune", "hypergraph", "build", "statagp", 
                         "agp2fasta", "dotplot", "utils", "evaluator"]
        }
    ],

    "cphasing hitig": [
        {
           "name": "Main Commands",
            "commands": ["pipeline"],
            "table_styles": {
                "row_styles": ["yellow"],
            } 
        }
    ],
    "hitig": [
        {
           "name": "Main Commands",
            "commands": ["pipeline"],
            "table_styles": {
                "row_styles": ["yellow"],
            } 
        }
    ]
}

PIPE_OPTION_GROUPS = [
        {
            "name": "Options of Input Files",
            "options": ["--fasta", "--gfa", "--porec-data", "--paf", "--porectable", 
                            "--pairs", "--hic1", "--hic2", "--mono-ref", "--meth-bed"]
        },
        {
            "name": "Options of Monoploid-reference Guidance",
            "options": ["--mono-aligner", "--mono-min-mapq",
                        "--mono-min-identity", "--mono-force",
                        "--disable-mono-prepartition",
                        "--disable-mono-guided-scaffolding",
                        "--disable-mono-rename"]
        },
        {
            "name": "Advance Options of Pipeline",
            "options": ["--mode", "--steps", "--skip-steps"]
        },
        {
            "name": "Options of Hitig (UL or HiFi)",
            "options": ["--ul-data", "--use-existed-hitig"]
        },
        {
            "name": "Options of Pore-C/CiFi Mapper",
            "options": [
                        # "--mapper-k", "--mapper-w", 
                        "--mapping-quality", "--aligner", "--mm2-params",
                        ]
        },
         {
            "name": "Options of Hi-C Mapper",
            "options": ["--hic-aligner", "--hic-mapper-k", "--hic-mapper-w", "--mapping-quality"]
        },
        {   "name": "Options of chimeric correction",
            "options": ["--chimeric-correct", "--chimeric-corrected"]

        },
        {
            "name": "Options of collapsed rescue",
            "options": ["--collapsed-rescue", "--defer-collapsed", "--collapsed-contigs", 
                        "--joint-rescue", "--joint-rescue-evidence", "--rescue-reassign",
                        "--disable-gfa-collapsed", "--disable-conflict-check", "--cn-offset"]
        },
        {
            "name": "Options of HCR",
            "options": ["--hcr", "--pattern", "--hcr-lower", "--hcr-upper",
                         "--collapsed-contigs-ratio", "--hcr-binsize",
                         "--hcr-bed", "--hcr-invert"]
        },
        {
            "name": "Options of Alleles",
            "options": ["--alleles-k", "--alleles-w", "--alleles-m", "--alleles-d",
                        "--alleles-trim-length"]
        },
        {
            "name": "Options of HyperPartition",
            "options": ["-n", "--use-pairs", "--edge-length", 
                        "--split-length", "--min-contacts",
                        "--Nx", "--min-length", "--min-weight",
                        "--min-cis-weight", "--whitelist",
                        "--resolution1", "--resolution2",
                         "--init-resolution1",  "--init-resolution2",
                          "--first-cluster", "--kprune-norm-method", "--normalize", 
                          "--min-quality1", "--min-quality2", "--cluster-method",
                           "--min-scaffold-length", "--allelic-factor",
                          "--allelic-similarity", "--min-allelic-overlap",
                          "--contact-only-first-round", "--disable-merge-in-first", "--disable-merge-use-allele",
                          "--allelic-positive-factor", "--exclude-group-from-first",
                          "--exclude-group-to-second", "--enable-misassembly-remove",
                          "--refine", "--disable-recluster-by-linkage", "--output-hg", "--collapsed-edge-factor"
                          ]
        },
        {
            "name": "Options of Scaffolding",
            "options": ["--scaffolding-method", "--enable-haplotype-cluster",
                        "--refine-inversions",
                        "--disable-gfa-scaffolding", "--gfa-min-contact-count",
                        "--gfa-min-best-buddy"]
        },
        {
            "name": "Options of Plot",
            "options": ["--binsize", "--colormap", "--whitered", "--balance"]
        },
        {
            "name": "Global Options",
            "options": ["--preset", "--threads", "--help"]
        }  
]

click.rich_click.OPTION_GROUPS = {
    "cphasing pipeline": PIPE_OPTION_GROUPS,
    "cphasing pipe": PIPE_OPTION_GROUPS,
    "cphasing plot": [
        {
            "name": "Options of Matrix Operation",
            "options": ["--matrix", "--binsize", 
                        "--only-coarsen",
                        "--balance", "--balanced"]
        },
        {
            "name": "Options of AGP Adjustment",
            "options": ["--agp", "--only-adjust", "--auto-copy"]
        },
        {
            "name": "Options of Heatmap",
            "options": [
                        "--chromosomes", 
                        "--regex",
                        "--disable-natural-sort",
                        "--per-chromosomes",
                        "--only-chr", "--chr-prefix",
                        "--group-by-homolog",
                        "--chrom-per-row",
                        "--vmin", "--vmax", 
                        "--scale", 
                        "--triangle",
                        "--lower-left",
                        "--width", "--height",
                        "--fontsize",
                        "--dpi", "--cmap", "--whitered", "--cbar-bottom",
                        "--plot-cis-only", "--plot-hap-only",
                        "--hap-pattern", "--add-hap-border",
                        "--hap-border-color", "--hap-border-width",
                        "--add-hap-shadow", "--hap-shadow-color",
                        "--hap-shadow-alpha", "--yticks-as-hap",
                        "--add-chrom-border",
                        "--no-lines", "--line-color", "--line-width", 
                        "--line-style", "--no-x-ticks", 
                        "--no-y-ticks", "--no-ticks", 
                        "--rotate-xticks", "--rotate-yticks",
                        "--avoid-overlap-yticks", "--ytick-min-dist"]
            
        },
        {
            "name": "Global Options",
            "options": ["--output", "--threads", "--help"]
        }
    ]
}


def log_full_command(logger_obj=None):
    """
    Log the exact command line as invoked by user.
    """
    def _is_help_arg(a: str) -> bool:
        return a in ("-h", "--help", "-help")

    def _is_version_arg(a: str) -> bool:
        return a in ("-V", "--version")


    if len(sys.argv) <= 4:
        return

    sys.argv[0] = op.basename(sys.argv[0])

    if any(_is_help_arg(a) for a in sys.argv[1:]):
        return
    if any(_is_version_arg(a) for a in sys.argv[1:]):
        return



    if logger_obj is None:
        logger_obj = logging.getLogger("cphasing")
    try:
        cmd = shlex.join(sys.argv)
    except AttributeError:
        cmd = " ".join(shlex.quote(x) for x in sys.argv)

    logger_obj.info("CLI: \n    %s", cmd)

class CommandGroup(DYMGroup, click.RichGroup, RichCommand):
    """
    List subcommand in the order there were added.
    """
    def list_commands(self, ctx):
        return list(self.commands)

    def get_command(self, ctx, cmd_name):
        """
        Alias command, https://stackoverflow.com/questions/46641928/python-click-multiple-command-names
        """
        try:
            cmd_name = ALIASES[cmd_name].name 
        except KeyError:
            pass 
        return super().get_command(ctx, cmd_name)


@click.version_option(__version__, "-V", "--version")
@click.group(context_settings=context_settings,
             cls=CommandGroup,
             epilog=__epilog__, no_args_is_help=True)
@click.option(
    "-v", 
    "--verbose", 
    count=True, 
    help="Increase level of logging information, eg. -vvv"
)
@click.option(
    "--quiet", 
    is_flag=True, 
    default=False, 
    help="Turn off all logging.", 
    show_default=True
)
def cli(verbose, quiet):
    """
    **Phasing** and scaffolding polyploid genomes based on Pore-**C**, HiFi-**C**, Ultra-long, or Hi-**C** data.    
    --------------------

    \f

    :param click.core.Context ctx: Click context.
    """
    if quiet:
        logger.setLevel(logging.CRITICAL)
        LOG_LEVEL = logging.CRITICAL
    elif verbose > 0:
        LOG_LEVELS = [logging.CRITICAL, logging.ERROR, 
                        logging.WARNING, logging.INFO, 
                        logging.DEBUG]
        offset = 2 
        idx = min(len(LOG_LEVELS) - 1, offset + verbose)
        logger.setLevel(LOG_LEVELS[idx])
        LOG_LEVEL = LOG_LEVELS[idx]
    else:
        logger.setLevel(logging.INFO)
        LOG_LEVEL= logging.INFO

    log_full_command(logger)

@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, context_settings=context_settings)
@click.option(
    '-f',
    '--fasta',
    metavar="FASTA",
    help="Path to draft assembly",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    '-gfa',
    '--gfa',
    'gfa',
    metavar="GFA",
    help="Path to draft assembly in GFA format, which can be used to rescue the collapsed contigs by `--collapsed-rescue`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-ul',
    '--ul-data',
    '-ul-data',
    metavar="Ul Data",
    help="Provide UL or HiFi data to run hitig",
    default=None,
    show_default=True
)
@click.option(
    '-pcd',
    '--porec-data',
    'porec_data',
    metavar="PoreC/CiFi Data",
    multiple=True,
    help="Pore-C/CiFi data (FASTX[.gz] or BAM). Multiple files use multiple options, such as -pcd read1.fq.gz -pcd read2.fq.gz. "
    "However, the prefix of subsequence output files use the read1. "
    "If you want to run parallel of multi porec data, you can run `cphasing mapper` for each cell. "
    "And then use `cphasing-rs concat-merge` to merge porec table into a single file",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-paf',
    '--paf',
    metavar="PAF",
    help="PAF file generated from `cphasing mapper`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-pct',
    '--porectable',
    metavar="PoreC-Table",
    help=("Pore-C alignment table or alignment-level "
          "concat.pqs/porec.pqs directory"),
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-prs',
    '--pairs',
    metavar="Pairs",
    help=("4DN pairs file or pairs.pqs directory. PQS types are detected from "
          "metadata; misplaced -pct/-prs inputs are corrected automatically."),
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-hic1',
    '--hic1',
    metavar="R1 Reads",
    multiple=True,
    help="Input hic read1 to run the pipeline by hic data, must be paired with `-hic2`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-hic2',
    '--hic2',
    metavar="R2 Reads",
    multiple=True,
    help="Input hic read2 to run the pipeline by hic data, must be paired with `-hic1`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-p',
    '--pattern',
    help="Pattern of restriction enzyme. Comma separated for multiple pattern."
    " Restriction enzyme used to normalization the hcr bins, if not use the `-hcr`, do not need specified.",
    metavar="STR",
    default=None,
    show_default=True,
    # hidden=True,
)
@click.option(
    '-mapper-k',
    "--mapper-k",
    "mapper_k",
    metavar="INT",
    help="kmer size for mapper",
    default=MAPPER_K,
    show_default=True,
    hidden=True,
)
@click.option(
    '-mapper-w',
    "--mapper-w",
    "mapper_w",
    metavar="INT",
    help="window size for mapper",
    default=MAPPER_W,
    show_default=True,
    hidden=True
)
@click.option(
    "-a",
    "--aligner",
    help="Aligner for Pore-C/CiFi data; c3align uses cphasing-rs align.",
    type=click.Choice(['minimap2', 'c3align']),
    default=DEFAULT_ALIGNER,
    show_default=True
)
@click.option(
    "--mm2-params",
    "--mm2-opts",
    "mm2_params",
    metavar="STR",
     help="Additional parameters passed directly to minimap2 or c3align. "
         "(e.g., '-x porec' translates to '-x lr:hq' for minimap2; "
         "'-x cifi' translates to '-x map-hifi' for minimap2).",
    default="-x porec",
    show_default=True
)
@click.option(
    '-q',
    '--mapping-quality',
    'mapping_quality',
    metavar='INT',
    help='minimum mapping quality of mapper or hicmapper, also control the minimum mapping quality for scaffolding.',
    default=0,
    show_default=True,
    type=click.IntRange(0, 60),
)
@click.option(
    '-hic-aligner',
    '--hic-aligner',
    help='Aligner executable. `_chromap` is the modified version in `C-Phasing`, '
    'if you want to use the offical version you can set aligner to `chromap`',
    type=click.Choice(['_chromap', 'chromap', 'minimap2', 'bwa-mem2', 'minibwa']),#, 'hisat2']),
    default=DEFAULT_HIC_ALIGNER,
    show_default=True
)
@click.option(
    '-hic-mapper-k',
    "--hic-mapper-k",
    "hic_mapper_k",
    metavar="INT",
    help="kmer size for mapper, default 17 for chromap and 21 for minimap2",
    default=None,
    show_default=True
)
@click.option(
    '-hic-mapper-w',
    "--hic-mapper-w",
    "hic_mapper_w",
    metavar="INT",
    help="window size for mapper, default 7 for chromap and 11 for minimap2",
    default=None,
    show_default=True
)
@click.option(
    "--chimeric-correct",
    is_flag=True,
    default=False,
    help="Correct the chimeric contigs by contacts.",
    show_default=True
)
@click.option(
    "--chimeric-corrected",
    is_flag=True,
    default=False,
    help="Use existed results of correction, overwrite of the `--chimeric-correct`",
    show_default=True
)
@click.option(
    "-hcr",
    "--hcr",
    is_flag=True,
    default=False,
    help="Only retain high confidence regions to subsequence analysis by contacts.",
    show_default=True
)
@click.option(
    "-hcr-l",
    "-hcr-lower",
    "--hcr-lower",
    "hcr_lower",
    help="Lower value of peak value.",
    type=float,
    default=HCR_LOWER,
    show_default=True,
)
@click.option(
    "-hcr-u",
    "-hcr-upper",
    "--hcr-upper",
    "hcr_upper",
    help="Upper value of peak value.",
    type=float,
    default=HCR_UPPER,
    show_default=True,
)
@click.option(
    "-cr",
    "--collapsed-contigs-ratio",
    "collapsed_contig_ratio",
    metavar="FLOAT",
    help="minimum regions of the collapsed contig, "
    " which mean the region of a contig higher than upper "
    "value will be regarded as collapsed and remove the whole contigs",
    type=click.FloatRange(0.0, 1.0),
    default=0,
    show_default=True,
)
@click.option(
    "-hcr-bs",
    "--hcr-binsize",
    "hcr_bs",
    metavar="INT",
    help="Bin size for HCRs identification, only support for hcr by contacts",
    default=10000,
    type=int,
    show_default=True,
)
@click.option(
    "-hcr-bed",
    "--hcr-bed",
    "hcr_bed",
    metavar="STR",
    default=None,
    help="Only retain high confidence regions to subsequence analysis by input bed.",
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-hcr-invert",
    "--hcr-invert",
    "hcr_invert",
    is_flag=True,
    default=False,
    help="Invert table by hcr bed.",
    show_default=True,
)
@click.option(
    '-m',
    '--mode',
    metavar="STR",
    help="mode of hyperpartition, the basal equal to haploid. "
    "`['basal', 'haploid', 'phasing', 'hapaware', 'basal_withprune']` \n\n"
    "--- \n"
     "- `basal` (`haploid`): monoploid scaffolding (single-round partition; no haplotype separation).\n"
        "- `basal_withprune`: single-round partition with pruning/reweighting using allelic/cross-allelic signals; "
        "often cleaner than `basal` for polyploid data when allelic information is available.\n"
        "- `phasing`: polyploid phasing + scaffolding using two rounds of partitioning (coarse grouping, then refinement).\n"
        "- `hapaware`: haplotype-aware two-round phasing/scaffolding; typically used when pre-separated haplotypes "
        "are provided (e.g., `-fc hap.clusters.txt` from hifiasm hap1/hap2). This mode skips pruning in the second round.\n",
    default='phasing',
    show_default=True,
    type=click.Choice(['basal', 'haploid', 'phasing', "hapaware", 'phasing2', 'basal_withprune']),
)
@click.option(
    '-s',
    '--steps',
    metavar='STR',
    help="steps, comma seperate",
    default="0,1,2,3,4,5,6",
    show_default=True
)
@click.option(
    '-ss',
    '--skip-steps',
    'skip_steps',
    metavar="STR",
    help="skip following steps, comma seperate.",
    default=None,
    show_default=True
)
@click.option(
    '--use-existed-hitig',
    help="Use existed hitig results.",
    is_flag=True,
    default=False,
    show_default=True 
)
@click.option(
    '-alleles-k',
    '--alleles-k',
    '--alleles-kmer-size',
    'alleles_kmer_size',
    metavar="INT",
    help="kmer size for `alleles` similarity calculation.",
    default=ALLELES_K,
    show_default=True,
)
@click.option(
    '-alleles-w',
    '--alleles-w',
    '--alleles-window-size',
    'alleles_window_size',
    metavar="INT",
    help="minimizer window size for `alleles` similarity calculation.",
    default=ALLELES_W,
    show_default=True,
)
@click.option(
    '-alleles-m',
    '--alleles-m',
    '--alleles-minimum-similarity',
    'alleles_minimum_similarity',
    metavar="FLOAT",
    help="minimum k-mer similarity for `alleles` similarity calculation.",
    default=0.5,
    show_default=True,
)
@click.option(
    "-alleles-d",
    '--alleles-d',
    '--alleles-diff-thres',
    "alleles_diff_thres",
    help="minimum different threshold between contig pairs.",
    type=click.FloatRange(0, 1),
    default=.1,
    show_default=True
)
@click.option(
    "-alleles-tl",
    "--alleles-trim-length",
    help="Trim sequences in the both end of contig when run `alleles`, "
    "which aim to remove the effect of the overlapping of unitig in the assembly graph from hifiasm or other assembler. "
    "If set to 0, will not trim.",
    type=int,
    default=ALLELES_TRIM_LENGTH,
)
@click.option(
    '-knm',
    '--kprune-norm-method',
    'kprune_norm_method',
    metavar="STR",
    help="Normalization method of contacts for kprune",
    default="cis",
    show_default=True,
    type=click.Choice(["none", "re", "cis", "cis_density"])
)
@click.option(
    "--use-pairs",
    "use_pairs",
    help="""
    Use pairs instead of porec table to construct the hypergraph/graph.
    """,
    default=False,
    is_flag=True
)
@click.option(
    '-e',
    '--edge-length',
    'edge_length',
    help='Only load contacts that in the both ends of contigs to construct hypergraph',
    metavar="STR",
    default=EDGE_LENGTH,
    show_default=True
)
@click.option(
    '-sl',
    '--split-length',
    default="auto",
    metavar="STR|INT",
    help="""
    Split-length of the contig, which can be set to `auto` or a integer.
    If set to `auto`, the split-length will be set to the average length of contigs.
    If set to a integer, the contigs will be split by the length.
    If set to `None` or `no`, the contigs will not be split.
    """,
    show_default=True,
)
@click.option(
    "-n",
    help="""
    Number of groups. If set to 0 or None, the partition will be run automatically.
    If in phasing mode, you can set to n1:n2, 
    which meaning that generate n1 groups in the first round partition
    and generate n2 groups in the second round partition. 
    Also, you can set `-n 8:0` to set the second round partition to automatical mode.
    A positive n2 also caps joint-rescue groups per chromosome family; n2=0 leaves
    joint group count automatic while retaining the rescue CN cutoff of 4.
     The n2 parameter also can be set a file, which containing two columns, 
      the firse column repersent the group index from `first.clusters.txt`, and the 
       second column repersent the n2 groups in each n1 group. [default: 0]
    """,
    default=None,
    show_default=True,
)
@click.option(
    "-r1",
    "--resolution1",
    metavar="FLOAT",
    help="Resolution of the first partition",
    type=click.FloatRange(-1.0, MAX_RESOLUTION),
    default=-1.0,
    show_default=True
)
@click.option(
    "-r2",
    "--resolution2",
    metavar="FLOAT",
    help="Resolution of the second partition",
    type=click.FloatRange(-1.0, MAX_RESOLUTION),
    default=-1.0,
    show_default=True
)
@click.option(
    "-ir1",
    "--init-resolution1",
    "init_resolution1",
    metavar="FLOAT",
    help="Initial resolution of the automatic search resolution in first partition"
    ", only used when `--resolution1=-1`.",
    type=float,
    default=1.0,
    show_default=True
)
@click.option(
    "-ir2",
    "--init-resolution2",
    "init_resolution2",
    metavar="FLOAT",
    type=float,
    help="Initial resolution of the automatic search resolution in second partition"
    ", only used when `--resolution2=-1`.",
    default=1.0,
    show_default=True
)
@click.option(
    '-fc',
    '--first-cluster',
    'first_cluster',
    metavar="PATH",
    help='Use existing first-cluster results for the second clustering round; '
         'sets -apf to 1.0 automatically.',
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    '--mono-ref',
    metavar='PATH',
    type=click.Path(exists=True, file_okay=True, dir_okay=False, readable=True),
    default=None,
    help='Monoploid or closely related reference FASTA used to guide '
         'prepartition and scaffolding.',
)
@click.option(
    '--mono-aligner',
    type=click.Choice(['minimap2', 'minigraph', 'wfmash']),
    default='minigraph',
    show_default=True,
    help='Aligner used by monoploid-reference guidance stages.',
)
@click.option(
    '--mono-min-mapq',
    type=click.IntRange(min=0),
    default=1,
    show_default=True,
    help='Minimum mapping quality for reference-guided prepartition.',
)
@click.option(
    '--mono-min-identity',
    type=click.FloatRange(min=0.0, max=1.0),
    default=0.90,
    show_default=True,
    help='Minimum alignment identity for reference-guided prepartition.',
)
@click.option(
    '--mono-force',
    is_flag=True,
    default=False,
    help='Regenerate monoploid-reference alignments and derived outputs.',
)
@click.option(
    '--disable-mono-prepartition',
    is_flag=True,
    default=False,
    help='Disable automatic reference-guided first-cluster generation.',
)
@click.option(
    '--disable-mono-guided-scaffolding',
    is_flag=True,
    default=False,
    help='Disable reference guidance during scaffolding only; final reference orientation and naming still run.',
)
@click.option(
    '--disable-final-rename',
    '--disable-mono-rename',
    'disable_mono_rename',
    is_flag=True,
    default=False,
    help='Skip final post-scaffolding reference orientation and group-name standardization.',
)
@click.option(
    '--contact-only-first-round', is_flag=True,
    help='Use the previous first-round phasing method. Skips joint contact/allele review; '
         'the existing allelic weighting and merging options still apply.',
)
@click.option(
    '--disable-merge-in-first',
    '--disable-merge-first',
    help="""
    disable merge function in first round cluster results, if set the `n` that
     program select `n` group to second round cluster.
    """,
    default=False, 
    is_flag=True
)
@click.option(
    '--disable-merge-use-allele',
    '--disable-merge-first-use-allele',
    'disable_merge_use_allele',
    is_flag=True,
    default=False,
    help='disable using allele table to merge clusters in first round cluster.',
)
@click.option(
    '-apf',
    '--allelic-positive-factor',
    'allelic_positive_factor',
    help="factor of inter-allelic for reweight edges to merge homolog clusters in first round cluster.",
    type=str, 
    default=ALLELIC_POSITIVE_FACTOR,
    show_default=True,
)
@click.option(
    '--exclude-from-first',
    '--exclude-group-from-first',
    'exclude_group_from_first',
    metavar="STR",
    help='exclude several groups in first rount cluster, do not retain it to any group, comma seperate. 1-base.'
    '[default: None]',
    default=None,
    show_default=True
)
@click.option(
    '--exclude-to-second',
    '--exclude-group-to-second',
    'exclude_group_to_second',
    metavar="STR",
    help='exclude several groups that do not run in second round cluster, comma seperate. 1-base.'
    '[default: None]',
    default=None,
    show_default=True
)
@click.option(
    "-norm",
    "--normalize",
    help="Normalize expanded edges by contig length",
    is_flag=True,
    show_default=True,
    default=False,
)
@click.option(
    "-af",
    "--allelic-factor",
    "allelic_factor",
    metavar="INT",
    help="Factor of inter-allelic weight.",
    default=ALLELIC_FACTOR,
    type=float,
    show_default=True
)
@click.option(
    "-as",
    "--allelic-similarity",
    "allelic_similarity",
    metavar="FLOAT",
    help="The similarity of allelic, which used to merge clusters",
    default=0.85,
    type=click.FloatRange(0.0, 1.0),
    show_default=True
)
@click.option(
    '-mao',
    '--min-allelic-overlap',
    "min_allelic_overlap",
    metavar="FLOAT",
    help="Minimum overlap ratio bewteen two group when merging different groups",
    default=0.3,
    type=click.FloatRange(0.0, 1.0),
    show_default=True
)
@click.option(
    "-mw",
    "--min-weight",
    "min_weight",
    help="Minimum weight of graph",
    type=float,
    default=MIN_WEIGHT,
    show_default=True
)
@click.option(
    "-mcw",
    "--min-cis-weight",
    "min_cis_weight",
    help="Minimum conitg's cis weight of graph",
    type=float,
    default=MIN_CIS_WEIGHT,
    show_default=True
)
@click.option(
    "-q1",
    "--min-quality1",
    "min_quality1",
    help="Minimum quality of hyperedge in first cluster.",
    type=click.IntRange(0, 60),
    default=MAPQ1,
    show_default=True, 
)
@click.option(
    "-q2",
    "--min-quality2",
    "min_quality2",
    help="Minimum quality of hyperedge in second cluster, , also control the minimum mapping quality of plotting heatmap.",
    type=click.IntRange(0, 60),
    default=MAPQ2,
    show_default=True,
)
@click.option(
    "-mc",
    "--min-contacts",
    "min_contacts",
    help="Minimum contacts of contigs",
    metavar="INT",
    type=int,
    default=MIN_CONTACTS,
    show_default=True
)
@click.option(
    "-ml",
    "--min-length",
    "min_length",
    help="Minimum length of contigs",
    metavar="INT",
    type=int,
    default=MIN_LENGTH,
    show_default=True
)
@click.option(
    "-Nx",
    "--Nx",
    metavar="INT",
    help="Only retain contigs which length longer than Nx.",
    type=click.IntRange(0, 100),
    default=100,
    show_default=True, 
)
@click.option(
    "-ms",
    "--min-scaffold-length",
    "min_scaffold_length",
    help="The minimum length of the output scaffolding.",
    type=float,
    default=MIN_SCAFFOLD_LENGTH,
    show_default=True
)
@click.option(
    "-cm",
    "--cluster-method",
    help="Clustering method, louvain or leiden.",
    type=click.Choice(["louvain", "leiden"]),
    default=CLUSTER_METHOD,
    show_default=True,
)
@click.option(
    "--enable-misassembly-remove",
    "enable_misassembly_remove",
    help="Correct allelic contig assignments after second round partition.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    "--disable-recluster-by-linkage",
    "disable_recluster_by_linkage",
    help="disable recluster contigs by linkage",
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    "--refine",
    help="Refine the allelic contig cluster into one group, only support for second partition of phasing mode",
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    "-wl",
    "--whitelist",
    metavar="PATH",
    help="""
    Path to 1-column list file containing
    contigs to include in hypergraph to partition.  
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-bl",
    "--blacklist",
    metavar="PATH",
    help="""
    Path to 1-column list file containing
    contigs to exclude from hypergraph to partition.  
    [default: None]
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True),
    hidden=True
)
@click.option(
    "--collapsed-rescue",
    "collapsed_rescue",
    help="""
    Rescue collapsed contigs after partitioning. Combine with --no-defer-collapsed to keep
    collapsed contigs in both rounds and still rescue missing copies.
    """,
    is_flag=True,
    default=False,
)
@click.option(
    "--defer-collapsed/--no-defer-collapsed",
    default=True,
    show_default=True,
    help="Include collapsed contigs in first-round chromosome grouping. Exclude them and "
         "their split segments from second-round haplotype grouping, then rescue copies "
         "using the full contact data.",
)
@click.option(
    "--collapsed-contigs",
    "collapsed_contigs",
    help="Path of collapsed contigs (three column tsv file, chrom coverage CN), if set, the `--collapsed-rescue` will be automatically enabled.",
    type=click.Path(exists=True),
    default=None,
    show_default=True,
    hidden=True,
)
@click.option(
    "--joint-rescue/--no-joint-rescue",
    default=True,
    show_default=True,
    help="Jointly group collapsed-rescue copies before scaffolding. Supports Hi-C pairs PQS "
         "or native concat PQS with complete global read IDs. Use --no-joint-rescue for legacy rescue.",
)
@click.option(
    "--joint-rescue-evidence",
    type=click.Path(exists=True, file_okay=False, resolve_path=True),
    default=None,
    help="Reuse a verified joint-rescue contact cache; otherwise build it from the input PQS.",
)
@click.option(
    "--rescue-reassign/--no-rescue-reassign",
    default=True,
    show_default=True,
    help="Correct supported cross-chromosome assignments before collapsed rescue. "
         "Uses native PQS contacts and requires joint rescue.",
)
@click.option(
    "--disable-gfa-collapsed",
    "disable_gfa_collapsed",
    is_flag=True,
    default=False,
    help="Do not generate collapsed contigs from GFA file even if `--gfa` is provided.",
    show_default=True
)
@click.option(
    "--disable-gfa-scaffolding",
    is_flag=True,
    default=False,
    help="Use GFA for collapsed-contig handling and reassembly, but do not "
         "contract GFA blocks during scaffold ordering and orientation.",
    show_default=True,
)
@click.option(
    "--gfa-min-contact-count",
    type=click.IntRange(min=0),
    default=5,
    show_default=True,
    help="Minimum split-contact count required to contract a GFA link.",
)
@click.option(
    "--gfa-min-best-buddy",
    type=click.FloatRange(min=0.0),
    default=1.2,
    show_default=True,
    help="Minimum contact best-buddy ratio required to contract a GFA link.",
)
@click.option(
    '--disable-conflict-check',
    help="Disable the conflict check of rescued contigs, which may cause more contigs be rescued but also may cause more mis-rescue.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-cb',
    '--cn-offset',
    help="Copy number offset of collapsed contigs, default to 0.25, which means the contigs with copy number more than 1.75 will be considered as collapsed contigs in diploid genome.",
    metavar="FLOAT",
    type=float,
    default=0.0,
    show_default=True
)
@click.option(
    "--refine-inversions/--no-refine-inversions",
    default=True,
    help="Audit and refine scaffold inversions before HaplotypeAlign (experimental).",
    show_default=True,
)
@click.option(
    '-scaf-method',
    '--scaffolding-method',
    'scaffolding_method',
    metavar='STR',
    help="""
    Scaffolding methods: precision is cphasing-rs end-hierarchical + GA;
    fast is the same initializer without GA; haphic is HapHiC fastsort +
    ALLHiC optimize; haphic_fast is HapHiC fastsort only.
    It is worth noting that `allhic` in `C-Phasing` is parameterized to 
    achieve better results than the previous version
    """,
    default="precision",
    type=click.Choice(["precision", "fast", "haphic", "haphic_fast", "cphasing", "allhic"]),
    show_default=True
)
@click.option(
    "-ehc",
    "--enable-haplotype-cluster",
    "enable_haplotype_cluster",
    help="Enable the HaplotypeCluster in `scaffolding`, directly output followed the input ",
    default=False,
    is_flag=True,
    show_default=True 
)
@click.option(
    '-bs',
    '--binsize',
    metavar='STR',
    help='Bin size of the heatmap you want to plot. Enabled suffix with [k, m].',
    default='auto',
    show_default=True
)
@click.option(
    '-cmap',
    '--cmap',
    "--colormap",
    help="""
    Colormap of heatmap. 
    Available values can be seen : 
    https://pratiman-91.github.io/colormaps/ 
    and http://matplotlib.org/examples/color/colormaps_reference.html and `whitered` .
    """,
    default=COLORMAP,
    show_default=True
)
@click.option(
    '-wr',
    '--whitered',
    help="""
    Preset of `--scale none --colormap whitered`
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--balance',
    help="""
    balance the matrix.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-x',
    '--preset',
    metavar='STR',
    help="""Preset of the pipeline:  
    &emsp; **precision**: -msc 20 -mc 25 -mw 2.0 (default)  
    &emsp; sensitive: -msc 5 -mc 5 -mw 1.0  
    &emsp; very-sensitive -msc 1.0 -mc 5 -mw 0.1  
    &emsp; nofilter: -msc 0 -mc 5 -mw 0.1 --alleles-tl 0  
    
    > This parameter will overwrite the aboving parameters.  
    \<precision\>  for remove more low quality contigs to increase the precision of the result;  
    \<sensitive\> for cluster more low signal or fragmented contigs;  
    \<very-sensitive\> for cluster more low signal and fragmented contigs, and it is very sensitive;  
    \<nofilter\> for simulation data in our study which is simulated from chromosome-level assembly.    

    ["precision", "sensitive", "very-sensitive", "nofilter"]
    """,
    default="precision",
    show_default=True,
    type=click.Choice(["precision", "sensitive", "very-sensitive", "nofilter"]),
)
@click.option(
    '--low-memory',
    help="Reduce memory usage. Only used in chimeric correct and hyperpartition, depend on input data size.",
    is_flag=True,
    default=False,
    hidden=True
)
@click.option(
    "--output-hg",
    "output_hg",
    is_flag=True,
    default=False,
    help="Output the hypergraph file.",
)
@click.option(
    '-o',
    '--output',
    '--outdir',
    'outdir',
    hidden=True,
    help="Output directory of the pipeline",
    metavar="STR",
    default="cphasing_output",
    type=str,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
@click.option("--meth-bed", type=click.Path(exists=True, dir_okay=False),
              help="Reference methylation bedGraph; align unaligned BAM/SAM with MM/ML tags using cphasing-rs align.")
@click.option('--collapsed-edge-factor', type=click.FloatRange(min=0, max=1, min_open=True),
              default=0.5, show_default=True,
              help='Second-round edge multiplier for PQS cn.info contigs with CN>1. '
                   'Use 1 to disable. Benefits vary by dataset; rescue evidence is unchanged.')
def pipeline(fasta, 
             gfa,
             ul_data,
            porec_data, 
            paf,
            porectable, 
            pairs, 
            hic1,
            hic2,
            pattern,
            mapper_k,
            mapper_w,
            aligner,
            mm2_params,
            mapping_quality,
            chimeric_correct,
            chimeric_corrected,
            hic_aligner,
            hic_mapper_k,
            hic_mapper_w,
            hcr,   
            hcr_lower,
            hcr_upper,
            collapsed_contig_ratio,
            hcr_bs,
            hcr_bed,
            hcr_invert,
            mode, 
            steps,
            skip_steps,
            use_existed_hitig,
            alleles_kmer_size,
            alleles_window_size,
            alleles_minimum_similarity,
            alleles_diff_thres,
            alleles_trim_length,
            kprune_norm_method,
            n,
            use_pairs,
            edge_length,
            split_length,
            resolution1,
            resolution2, 
            init_resolution1,
            init_resolution2,
            first_cluster,
            mono_ref,
            mono_aligner,
            mono_min_mapq,
            mono_min_identity,
            mono_force,
            disable_mono_prepartition,
            disable_mono_guided_scaffolding,
            disable_mono_rename,
            disable_merge_in_first,
            disable_merge_use_allele,
            allelic_positive_factor,
            exclude_group_from_first,
            exclude_group_to_second,
            normalize,
            allelic_factor,
            allelic_similarity,
            min_allelic_overlap,
            min_weight,
            min_cis_weight,
            min_quality1,
            min_quality2,
            min_contacts,
            min_length,
            nx,
            min_scaffold_length,
            cluster_method,
            enable_misassembly_remove,
            disable_recluster_by_linkage,
            refine,
            whitelist,
            blacklist,
            collapsed_rescue,
            collapsed_contigs,
            disable_gfa_collapsed,
            disable_gfa_scaffolding,
            gfa_min_contact_count,
            gfa_min_best_buddy,
            disable_conflict_check,
            cn_offset,
            scaffolding_method, 
            enable_haplotype_cluster,
            binsize,
            cmap,
            whitered,
            balance,
            preset,
            low_memory,
            output_hg,
            outdir,
            threads,
            meth_bed=None, joint_rescue=True, joint_rescue_evidence=None, rescue_reassign=True,
            refine_inversions=True, collapsed_edge_factor=0.5, contact_only_first_round=False,
            defer_collapsed=True):
    """
    A pipeline of diploid or polyploid phasing and scaffolding (a: pipe).\n
    Also support for haploid scaffolding.
    > **Steps:**\n
        0. mapper : mapping sequencing data to reference\n
        1. alleles : identify the allelic contigs by self comparison\n
        2. prepare : prepare some datas for subsequence analysis.\n
        3. hyperpartiton : partition contigs into several groups\n
        4. scaffolding : ordering and orientation contigs \n
        5. plot : plot the heatmap of assembly\n
        6. curation : several command for curation in juicebox

    > **Usages:**\n
    > - Input pore-c data\n
    ```bash
    $ cphasing pipeline -f contigs.fasta -pcd sample.fastq.gz -t 10 -s "all"\n
    ```
    > - Input multiple pore-c datas. It will use the sample1 as the prefix of output\n
    ```bash
    $ cphasing pipeline -f contigs.fasta -pcd sample1.fastq.gz -pcd sample2.fastq.gz -t 10
    ```
    > - Input pore-c table\n
    ```bash
    $ cphasing pipeline -f contigs.fasta -pct sample.porec.gz -t 10\n
    ```
    > - Input hic reads \n
    ```bash
    cphasing pipeline -f contigs.fasta -hic1 sample_R1.fastq.gz -hic2 sample_R2.fastq.gz -t 10\n
    ```
    > - Input pairs\n
    ```bash
    $ cphasing pipeline -f contigs.fasta -prs sample.pairs.gz -t 10\n
    ```
    > - Skip step:\n
    ```bash
    $ cphasing pipeline -f contigs.fasta -pct sample.porec.gz -t 10 -ss 1\n
    ```
    > - Only run a step:\n
    ```bash
    $ cphasing pipeline -f contigs.fasta -pct sample.porec.gz -t 10 -s 1\n
    ```
    > - Haploid mode, will skip 1.alleles and only run a round of partition:\n
    ```bash
    $ cphasing pipeline -f contigs.fasta -pct sample.porec.gz -t 10 --mode haploid\n
    ```

        
    """
    from .pipeline.pipeline import run, _normalize_pipeline_contact_inputs
    from .utilities import is_fastx

    from .mapper import validate_meth_arguments
    try:
        validate_meth_arguments(mm2_params, meth_bed)
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc

    if steps:
        if steps == "all":
            steps = set(["0", "1", "2", "3", "4", "5"])

        else:
            steps = steps.strip().split(",")
    else:
        steps = set(map(str, [0, 1, 2, 3, 4]))

    if skip_steps:
        skip_steps = set(skip_steps.strip().split(","))
    else:
        skip_steps = set()

    if meth_bed:
        from .mapper import validate_meth_pipeline
        try:
            validate_meth_pipeline(porec_data, meth_bed, aligner, steps, skip_steps,
                                   paf, porectable, pairs, hic1, hic2)
        except ValueError as exc:
            raise click.UsageError(str(exc)) from exc

    try:
        porectable, pairs = _normalize_pipeline_contact_inputs(porectable, pairs)
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc

    if mono_ref:
        if (disable_mono_prepartition
                and disable_mono_guided_scaffolding
                and disable_mono_rename):
            raise click.UsageError(
                "--mono-ref would be unused because all monoploid-reference "
                "guidance stages are disabled."
            )
        if first_cluster and not disable_mono_prepartition:
            raise click.UsageError(
                "--mono-ref automatic prepartition conflicts with "
                "--first-cluster. Choose either a supplied cluster table or "
                "automatic reference-guided prepartition; alternatively add "
                "--disable-mono-prepartition."
            )
    elif (mono_force or disable_mono_prepartition
            or disable_mono_guided_scaffolding):
        raise click.UsageError(
            "Monoploid-reference guidance options require --mono-ref."
        )

    try:
        allelic_positive_factor = float(allelic_positive_factor)
    except ValueError:
        allelic_positive_factor = allelic_positive_factor

    if first_cluster:
        if allelic_positive_factor != 1.0:
            logger.info(
                "Setting `-apf` to 1.0 because a first-cluster table was provided."
            )
        allelic_positive_factor = 1.0
    
    has_porec_data = bool(porec_data)
    has_hic_data = bool(hic1) and bool(hic2)
    assert any([has_porec_data, (porectable is not None), 
                (pairs is not None), (paf is not None), has_hic_data]), \
        "PoreC data or PoreC table or Hi-C data or Pairs must specified"
    
    if has_porec_data and has_hic_data:
        logger.warning("Simulataneously process Pore-C and Hi-C is not yet supported, only use Pore-C data for subsequently steps.")
    
    if has_porec_data:
        from .utilities import is_fastx
        is_bam_lambda = lambda f: f.lower().endswith((".bam", ".sam") if meth_bed else (".bam",))
        porec_data = [pd for pd in porec_data if is_bam_lambda(pd) or is_fastx(pd)]
        if not porec_data :
            logger.error("No valid fastq|bam file found in the input")
            sys.exit(1) 
    
    if hic1 and hic2 and hic_aligner == "_chromap":
        if str(allelic_positive_factor) == str(ALLELIC_POSITIVE_FACTOR):
            allelic_positive_factor = 1

    outdir_abs = os.path.abspath(outdir)    

    # if preset == "precision":
    #     min_contacts = 25
    #     min_weight = 3.0
    #     min_cis_weight = 20
    #     logger.info(f"Use the preset of {preset}. Set min_contacts={min_contacts}, "
    #                 f"min_weight={min_weight}, min_cis_weight={min_cis_weight}")

    if preset == "sensitive":
        min_contacts = 5
        min_weight = 1.0
        min_cis_weight = 5 
        logger.info(f"Use the preset of {preset}. Set min_contacts={min_contacts}, "
                    f"min_weight={min_weight}, min_cis_weight={min_cis_weight}")
    
    elif preset == "very-sensitive":
        min_contacts = 5
        min_weight = 0.1
        min_cis_weight = 1.0
        logger.info(f"Use the preset of {preset}. Set min_contacts={min_contacts}, "
                    f"min_weight={min_weight}, min_cis_weight={min_cis_weight}")
    elif preset == "nofilter":
        min_contacts = 5
        min_weight = 0.1
        min_cis_weight = 0 
        edge_length = 0 
        alleles_trim_length = 0
        logger.info(f"Use the preset of {preset}. Set min_contacts={min_contacts}, "
                    f"min_weight={min_weight}, min_cis_weight={min_cis_weight}, "
                    f"edge_length={edge_length}, alleles_trim_length={alleles_trim_length}")

    if edge_length != "None" and edge_length != "none" and edge_length is not None:
        edge_length = edge_length
    else:
        edge_length = None

    
    binsize = binsize.lower()

    today = datetime.now().strftime("%m-%d_%H_%M_%S")
    try:
        run(fasta, 
            gfa,
            ul_data,
            porec_data, paf,
            porectable, pairs, 
            hic1=hic1,
            hic2=hic2,
            pattern=pattern,
            mapper_k=mapper_k, 
            mapper_w=mapper_w,
            aligner=aligner,
            mm2_params=mm2_params,
            meth_bed=meth_bed,
            mapping_quality=mapping_quality,
            hic_aligner=hic_aligner,
            hic_mapper_k=hic_mapper_k,
            hic_mapper_w=hic_mapper_w,
            chimeric_correct=chimeric_correct,
            chimeric_corrected=chimeric_corrected,
            hcr_flag=hcr,
            hcr_lower=hcr_lower,
            hcr_upper=hcr_upper,
            collapsed_contig_ratio=collapsed_contig_ratio,
            hcr_bs=hcr_bs, 
            hcr_bed=hcr_bed,
            hcr_invert=hcr_invert,
            mode=mode, 
            steps=steps,
            skip_steps=skip_steps,
            use_existed_hitig=use_existed_hitig,
            alleles_kmer_size=alleles_kmer_size,
            alleles_window_size=alleles_window_size,
            alleles_minimum_similarity=alleles_minimum_similarity,
            alleles_diff_thres=alleles_diff_thres,
            alleles_trim_length=alleles_trim_length,
            kprune_norm_method=kprune_norm_method,
            scaffolding_method=scaffolding_method,
            refine_inversions=refine_inversions,
            enable_haplotype_cluster=enable_haplotype_cluster,
            n=n,
            use_pairs=use_pairs,
            edge_length=edge_length,
            split_length=split_length,
            resolution1=resolution1,
            resolution2=resolution2,
            init_resolution1=init_resolution1,
            init_resolution2=init_resolution2,
            first_cluster=first_cluster,
            mono_ref=mono_ref,
            mono_aligner=mono_aligner,
            mono_min_mapq=mono_min_mapq,
            mono_min_identity=mono_min_identity,
            mono_force=mono_force,
            disable_mono_prepartition=disable_mono_prepartition,
            disable_mono_guided_scaffolding=disable_mono_guided_scaffolding,
            disable_mono_rename=disable_mono_rename,
            normalize=normalize,
            allelic_factor=allelic_factor,
            disable_merge_in_first=disable_merge_in_first,
            contact_only_first_round=contact_only_first_round,
            disable_merge_use_allele=disable_merge_use_allele,
            allelic_positive_factor=allelic_positive_factor,
            exclude_group_to_second=exclude_group_to_second,
            exclude_group_from_first=exclude_group_from_first,
            whitelist=whitelist,
            blacklist=blacklist,
            collapsed_rescue=collapsed_rescue,
            defer_collapsed=defer_collapsed,
            collapsed_contigs=collapsed_contigs,
            collapsed_edge_factor=collapsed_edge_factor,
            joint_rescue=joint_rescue,
            joint_rescue_evidence=joint_rescue_evidence,
            rescue_reassign=rescue_reassign,
            disable_gfa_collapsed=disable_gfa_collapsed,
            disable_gfa_scaffolding=disable_gfa_scaffolding,
            gfa_min_contact_count=gfa_min_contact_count,
            gfa_min_best_buddy=gfa_min_best_buddy,
            disable_conflict_check=disable_conflict_check,
            cn_offset=cn_offset,
            allelic_similarity=allelic_similarity,
            min_allelic_overlap=min_allelic_overlap,
            min_weight=min_weight,
            min_cis_weight=min_cis_weight,
            min_quality1=min_quality1,
            min_quality2=min_quality2,
            min_contacts=min_contacts,
            min_length=min_length,
            Nx=nx,
            min_scaffold_length=min_scaffold_length,
            cluster_method=cluster_method,
            enable_misassembly_remove=enable_misassembly_remove,
            disable_recluster_by_linkage=disable_recluster_by_linkage,
            refine=refine,
            binsize=binsize,
            colormap=cmap,
            whitered=whitered,
            balance=balance,
            output_hg=output_hg,
            outdir=outdir,
            threads=threads,
            low_memory=low_memory)
    except Exception as e:
        try:
            os.chdir(outdir_abs)
            export_log(f"cphasing_{today}.log.txt")
        except Exception as log_error:
            logger.warning("Could not export pipeline log: %s", log_error)

        logger.exception(e)
        if meth_bed:
            raise click.ClickException(f"Methalign pipeline stage failed: {e}") from e
        if aligner == "c3align":
            raise click.ClickException(f"Native align pipeline stage failed: {e}") from e
        if mono_ref:
            raise click.ClickException(
                f"Monoploid-reference pipeline stage failed: {e}"
            ) from e
        raise click.ClickException(f"Pipeline stage failed: {e}") from e
        

    os.chdir(outdir_abs)
    export_log(f"cphasing_{today}.log.txt")
    

## Subcommand of UL ONT pipeline
from .hitig.cli import hitig 
from .methalign.cli import methalign

@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "reference",
    type=click.Path(exists=True)
)
@click.argument(
    "reads",
    nargs=-1,
    type=click.Path(exists=True),
    required=True
)
@click.option(
    "-e",
    "--enzyme",
    metavar="STR",
    default="",
    help="Restrict site pattern, use comma to separate multiple patterns.",
    show_default=True,
    hidden=True,
)
@click.option(
    "-k",
    "kmer_size",
    help="kmer size for mapping.",
    metavar="INT",
    type=int,
    default=MAPPER_K,
    show_default=True,
    hidden=True,
)
@click.option(
    "-w",
    "window_size",
    help="minimizer window size for mapping.",
    metavar="INT",
    type=int,
    default=MAPPER_W,
    show_default=True,
    hidden=True,
)
@click.option(
    "--mm2-params",
    "--mm2-opts",
    "mm2_params",
    metavar="STR",
    help="additional parameters for minimap2/c3align, such as '-x map-ont', '-x map-ont -k 27 -w 14' or '-x map-hifi'",
    default="-x porec",
    show_default=True
)
@click.option(
    '-q',
    '--mapq',
    help='Minimum quality of mapping [0, 60].',
    metavar='INT',
    type=click.IntRange(0, 60, clamp=True),
    default=0,
    show_default=True
)
@click.option(
    '-p',
    '--min-identity',
    'min_identity',
    help='Minimum percentage identity of alignments [0, 1.0].',
    metavar='FLOAT',
    type=click.FloatRange(0.0, 1.0, clamp=True),
    default=.8,
    show_default=True
)
@click.option(
    '-l',
    '--min-length',
    'min_length',
    help='Minimum length of fragments.',
    metavar='INT',
    default=150,
    show_default=True
)
@click.option(
    '-me',
    '--max-edge',
    'max_edge',
    help='Maximum length of fragment located in the edge of contigs, which will be filtered.',
    metavar='INT',
    default=0,
    show_default=True
)
@click.option(
    '--secondary',
    help="Retain secondary alignments.",
    is_flag=True,
    default=False,
    show_default=True,
    hidden=True,
)
@click.option(
    '--realign',
    help="realign to rescue multiple alignments, only support for contig-level",
    is_flag=True,
    default=False,
    show_default=True,
    hidden=True,
)
@click.option(
    '-f',
    '--force',
    help='Force run all the command, ignore existing results.'
    ' The index file also will be removed.',
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    '-o',
    '--outprefix',
    help='output prefix, if none use the prefix of fastq',
    default=None,
    show_default=True
)
@click.option(
    '-a',
    '--aligner',
    help="The aligner used for mapping; c3align uses cphasing-rs align.",
    type=click.Choice(["minimap2", "c3align"]),    
    default=DEFAULT_ALIGNER,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
@click.option("--meth-bed", type=click.Path(exists=True, dir_okay=False),
              help="Reference methylation bedGraph; requires unaligned BAM/SAM with MM/ML tags.")
def mapper(reference, reads, enzyme, kmer_size, 
            window_size, mm2_params, mapq, 
            min_identity, min_length, max_edge,
            secondary, realign, force, outprefix, 
            aligner, threads, meth_bed=None):
    """
    Mapper for pore-c/CiFi reads.

        REFERENCE: Path of reference

        FASTX/BAM: Path of pore-c/cifi reads, multiple file enabled, the prefix of output default only use sample 1.

    """
    from .mapper import PoreCMapper, C3alignMapper, validate_meth_inputs
    from .mapper import validate_meth_arguments
    try:
        validate_meth_arguments(mm2_params, meth_bed)
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc
    from .utilities import is_fastx
    
    if meth_bed:
        try:
            validate_meth_inputs(reads, meth_bed, aligner)
        except ValueError as exc:
            raise click.UsageError(str(exc)) from exc
        if realign:
            raise click.UsageError("--meth-bed already refines alignments; do not combine with --realign.")

    is_bam = lambda x: str(x).lower().endswith((".bam", ".sam") if meth_bed else (".bam",))
    input_is_bam = any(is_bam(x) for x in reads)
    fastq = list(filter(lambda x: is_fastx(x) or is_bam(x), reads))
    if not fastq:
        logger.error("No valid FASTQ or BAM file found in the input")
        sys.exit(1)

    additional_arguments = mm2_params.strip()


    if aligner == "c3align":
        # additional_arguments = re.sub(r'-x\s+lr:hq\b', '-x porec', additional_arguments)
        # additional_arguments = re.sub(r'-x\s+map-hifi\b', '-x cifi', additional_arguments)
        # additional_arguments = re.sub(r'-x\s+sr\b', '-x hic', additional_arguments)
        pcm = C3alignMapper(
            reference, reads,
            meth_bed=meth_bed,
            secondary=secondary,
            k = kmer_size,
            w = window_size,
            force=force,
            min_quality=mapq,
            min_identity=min_identity,
            min_length=min_length,
            max_edge=max_edge,
            additional_arguments=additional_arguments,
            outprefix=outprefix,
            threads=threads
        )
        pcm.run()
    else:
        if not meth_bed:
            additional_arguments = re.sub(r'-x\s+porec\b', '-x lr:hq', additional_arguments)
            additional_arguments = re.sub(r'-x\s+cifi\b', '-x map-hifi', additional_arguments)
            additional_arguments = re.sub(r'-x\s+hic\b', '-x sr', additional_arguments)

        pcm = PoreCMapper(reference, reads,
                            meth_bed=meth_bed,
                            pattern=enzyme,
                            is_bam = input_is_bam,
                            k = kmer_size,
                            w = window_size,
                            force=force,
                            secondary=secondary,
                            realign=realign,
                            min_quality=mapq,
                            min_identity=min_identity,
                            min_length=min_length,
                            max_edge=max_edge,
                            additional_arguments=additional_arguments,
                            outprefix=outprefix,
                            threads=threads)
        pcm.run()
    


@cli.group(cls=CommandGroup, epilog=__epilog__, no_args_is_help=True, short_help='Process Pore-C alignments.')
@click.pass_context
def alignments(ctx):
    pass

@alignments.command(name="paf2concat", cls=RichCommand, hidden=True, deprecated=True)
@click.argument(
    "paf",
    metavar="PAF",
    type=click.Path(exists=True)
)
@click.argument(
    "chromsize",
    metavar="CHROMSIZE",
    type=click.Path(exists=True)
)
@click.argument(
    "output",
    metavar='OUTPUT_PATH',
)
@click.option(
    '-q',
    '--min-quality',
    'min_quality',
    help='Minimum quality of mapping [0, 255].',
    metavar='INT',
    type=click.IntRange(0, 255, clamp=True),
    default=1,
    show_default=True
)
@click.option(
    '-p',
    '--min-identity',
    'min_identity',
    help='Minimum percentage identity of alignments [0, 1.0].',
    metavar='FLOAT',
    type=click.FloatRange(0.0, 1.0, clamp=True),
    default=.75,
    show_default=True
)
@click.option(
    '-l',
    '--min-length',
    'min_length',
    help='Minimum length of fragments.',
    metavar='INT',
    default=10,
    show_default=True,
    type=int,
)
def paf2pairs(paf, chromsize, output, 
                min_quality, min_identity, min_length):
    """
    Convert Pore-C alignments to 4DN pairs file.

        PAF_PATH : Path of alignment file(paf format).

        CHROMSIZE : Path of chromosome sizes.

        OUTPUT : PATH of output pairs file.
    """
    from .core import PAFTable
    paf = PAFTable(paf, threads=1, no_read=True,
                        min_quality=min_quality,
                        min_identity=min_identity,
                        min_length=min_length)
    paf.to_pairs(chromsize, output)
    paf.clean_tempoary()



@alignments.command(cls=RichCommand, hidden=True, deprecated=True)
@click.argument(
    "paf",
    type=click.Path(exists=True)
)
@click.argument(
    "output"
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping [0, 60].',
    metavar='INT',
    type=click.IntRange(0, 60, clamp=True),
    default=0,
    show_default=True
)
@click.option(
    '-p',
    '--min_identity',
    help='Minimum percentage identity of alignments [0, 1.0].',
    metavar='FLOAT',
    type=click.FloatRange(0.0, 1.0, clamp=True),
    default=.8,
    show_default=True
)
@click.option(
    '-l',
    '--min_length',
    help='Minimum length of fragments.',
    metavar='INT',
    default=150,
    show_default=True,
    type=int,
)
@click.option(
    '-cs',
    '--chunksize',
    help='Chunk size of edges',
    type=float,
    default=1000000,
    metavar='Float',
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
def paf2porec(paf, output, 
                min_quality, min_identity, min_length, 
                chunksize, threads):
    """
    Convert paf to pore_c_table.
    """

    from .core import PAFTable

    chunksize = int(chunksize)
    paf = PAFTable(paf, 
                    output=output,
                    threads=threads, 
                    chunksize=chunksize,
                    min_quality=min_quality, 
                    min_identity=min_identity, 
                    min_length=min_length)
    # paf.filter()
    # pore_c_table = paf.to_pore_c_table()

    # pore_c_table.save(output, paf.tmpdir)
    paf.clean_tempoary()



@alignments.command(cls=RichCommand, hidden=True, deprecated=True)
@click.argument(
    "pore_c_table",
    metavar="Pore-C-Table",
    type=click.Path(exists=True)
)
@click.option(
    "-rn",
    "--read_number",
    metavar="INT",
    help="Number or total reads.",
    default=None,
    show_default=True,
    type=int
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
@click.option(
    '-ud',
    '--use_dask',
    help="Use dask to lower memory usage.",
    is_flag=True,
    default=False,
    show_default=True 
)
def summary(pore_c_table, read_number, threads, use_dask):
    """
    Summary the pore-c table.

    Pore-C-Table : Path to pore-c table.

    """
    from .core import PoreCTable

    prefix = Path(pore_c_table).stem
    pct = PoreCTable(threads=threads, use_dask=use_dask)
    pct.read_table(pore_c_table)
    read_stat, alignment_stat = pct.read_and_alignment_stat_dask(read_number)
    read_stat.to_csv(f"{prefix}.read.summary", sep='\t', 
                            header=True, index=True)
    alignment_stat.to_csv(f"{prefix}.alignment.summary", sep='\t', 
                            header=True, index=True)
    
    contact_df = pct.contact_stat()
    contact_df["perc"] = contact_df["perc"].round(2)
    contact_df.to_csv(f"{prefix}.concatemer.summary", sep='\t', 
                            header=True, index=True)
    
@alignments.command(cls=RichCommand, hidden=True)
@click.argument(
    'pore_c_table',
    type=click.Path(exists=True),
    metavar='Pore_C_table'
)
@click.argument(
    'contig_bed',
    type=click.Path(exists=True),
    metavar='Contig_bed'
)
@click.argument(
    'output',
    type=click.Path(exists=False),
    metavar='Output'
)
@click.option(
    '-t',
    '--threads',
    type=int,
    default=1,
    show_default=True,
    help='Number of threads.'
)
def porec_chrom2contig(
    pore_c_table, 
    contig_bed,
    output,
    threads):
    """
    Convert chromosome-level pore_c_table to contig-level.

    Pore_c_table : Path of pore-c table.

    Contig_bed : Path of contig bed, three columns or four columns with contig id.

    Output : Path of output.
    """
    if Path(pore_c_table).is_dir() or str(output).rstrip("/").endswith(
        (".concat.pqs", ".porec.pqs")
    ):
        Path("logs").mkdir(parents=True, exist_ok=True)
        cmd = [
            "cphasing-rs", "concat-chr2ctg",
            "--input", pore_c_table,
            "--bed", contig_bed,
            "--output", output,
            "--threads", str(threads),
        ]
        flag = run_cmd(cmd, log="logs/porec-chr2ctg.log")
        assert flag == 0, "Failed to execute command, please check log."
        return

    from .core import PoreCTable
    # df = pd.read_parquet(pore_c_table)

    contig_df = pd.read_csv(contig_bed, 
                            sep='\t', 
                            header=None,
                            index_col=None, 
                            )
    names = ['chrom', 'start', 'end', 'id']
    dtypes = ['object', 'int64', 'int64', 'object']
    if len(contig_df.columns) == 3:
        contig_df.columns = names[:3]
        contig_df = contig_df.astype(
            dict(zip(names[:3], dtypes[:3]))
        )
        contig_df['id'] = (contig_df.groupby('chrom', as_index=False)
                            .cumcount() + 1).astype(str) 
        contig_df = contig_df.assign(
            id=lambda x: x['chrom'].astype(str) + '.ctg' + x['id']
        )
    elif len(contig_df.columns) >= 4:
        contig_df = contig_df.iloc[:, 0:4]
        contig_df.columns = names
        contig_df = contig_df.astype(
            dict(zip(names, dtypes))
        )
    else:
        logger.warning(f'`{contig_bed}` must in 3-columns or 4-columns.')
        sys.exit()
    
    
    logger.info('Starting convert chromosome-level to contig-level ...')
    pct = PoreCTable()
    pct.read_table(pore_c_table)
    res_df = pct.chrom2contig(contig_df)

    res_df.to_parquet(output)
    logger.info(f'Done, output new Pore-C record in `{output}`')

@alignments.command(cls=RichCommand, hidden=True)
@click.argument(
    "pairs",
    metavar="Pairs",
    type=click.Path(exists=True)
)
@click.argument(
    "contig_bed",
    metavar="ContigBed",
    type=click.Path(exists=True)
)
@click.argument(
    "output",
    metavar="Output"
)
def pairs_chrom2contig(pairs, contig_bed, output):
    """
    Convert chromosome-level pairs to contig-level.

        Pairs : Path of pairs file.

        ContigBed : Path of contig coordinate to chrom in bed format.

        Output : Path of output contig-level pairs.


    """
    from .core import Pairs
    
    contig_df = pd.read_csv(contig_bed, 
                            sep='\t', 
                            header=None,
                            index_col=None, 
                            )
    names = ['chrom', 'start', 'end', 'id']
    dtypes = ['object', 'int64', 'int64', 'object']
    if len(contig_df.columns) == 3:
        contig_df.columns = names[:3]
        contig_df = contig_df.astype(
            dict(zip(names[:3], dtypes[:3]))
        )
        contig_df['id'] = (contig_df.groupby('chrom', as_index=False)
                            .cumcount() + 1).astype(str) 
        contig_df = contig_df.assign(
            id=lambda x: x['chrom'].astype(str) + '.ctg' + x['id']
        )
    elif len(contig_df.columns) >= 4:
        contig_df = contig_df.iloc[:, 0:4]
        contig_df.columns = names
        contig_df = contig_df.astype(
            dict(zip(names, dtypes))
        )
    else:
        logger.warning(f'`{contig_bed}` must in 3-columns or 4-columns.')
        sys.exit()

    p = Pairs(pairs)
    p.chrom2contig(contig_df, output=output)


@alignments.command(cls=RichCommand)
@click.argument(
    "pairs",
    metavar="Pairs",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
def pairs2mnd(pairs, output, min_mapq):
    """
    convert 4DN pairs to mnd file.

        Pairs : Path of pairs file.

        Output : Path of output mnd file.
    """
    # from .core import Pairs 
    # p = Pairs(pairs)
    # p.to_mnd(output, threads) 
    cmd = ["cphasing-rs", "pairs2mnd", pairs, "-o", output, "-q", str(min_mapq)]
    flag = run_cmd(cmd, log=os.devnull)
    assert flag == 0, "Failed to execute command, please check log."


@alignments.command(cls=RichCommand)
@click.argument(
    'pairs',
    metavar='Pairs',
    type=click.Path(exists=True)
)
@click.argument(
    'bed',
    metavar='bed',
    type=click.Path(exists=True)
)
@click.argument(
    'output',
    metavar='Output'
)
def pairs_intersect(pairs, bed, output):
    """
    According a bed file to intersection a pairs file.

    Pairs : Path of Pairs.

    Bed : Path of Bed.
    
    Output : Path of output.
    """
    # from .core import Pairs
    # p = Pairs(pairs)
    # p.intersection(bed, output)
    log_dir = Path("logs")
    log_dir.mkdir(parents=True, exist_ok=True)
    
    cmd = ["cphasing-rs", "pairs-intersect", pairs, bed, "-o", output]
    flag = run_cmd(cmd, log=f"logs/pairs-intersect.log")
    assert flag == 0, "Failed to execute command, please check log."

@alignments.command(cls=RichCommand)
@click.argument(
    'table',
    metavar='Pore-C-Table',
    type=click.Path(exists=True)
)
@click.argument(
    'bed',
    metavar='Bed',
    type=click.Path(exists=True)
)
@click.argument(
    'output',
    metavar='Output'
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
def porec_intersect(table, bed, output, threads):
    """
    According several regions to select contact 

    Pore-C-Table : Path to pore-c table.

    Bed : Path to bed file.

    Output : Path to output pore-c table.
    """
    # from .core import PoreCTable
    # pct = PoreCTable(threads)
    # pct.read_table(table)
    # pct.intersection(bed, output)
    log_dir = Path("logs")
    log_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        "cphasing-rs", "concat-intersect", table, bed,
        "-o", output, "-t", str(threads),
    ]
    flag = run_cmd(cmd, log=f"logs/porec-intersect.log")
    assert flag == 0, "Failed to execute command, please check log."

@alignments.command(cls=RichCommand)
@click.argument(
    'table',
    metavar='Pore-C-Table',
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="ContigSizes",
    type=click.Path(exists=True),
)
@click.option(
    "--method",
    type=click.Choice(["binnify", "nparts"]),
    default="binnify",
    show_default=True
)
@click.option(
    "-n",
    "--nparts",
    type=int,
    default=5,
    show_default=True,
)
@click.option(
    "-bs",
    "--binsize",
    help="Bin size in bp.",
    type=int,
    default=10000,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def porec2csv(table, contigsizes, method, nparts, binsize, output):
    """
    Convert pore-c table to csv, which can import to paohvis
    """
    from .core import PoreCTable
    from .utilities import read_chrom_sizes

    contigsizes = read_chrom_sizes(contigsizes)

    pct = PoreCTable()
    pct.read_table(table)
    if method == "binnify":
        pct.binnify(contigsizes, binsize,)
    else:
        pct.divide_contig_into_nparts(contigsizes, nparts)
        
    pct.to_pao_csv(output)

@alignments.command(cls=RichCommand)
@click.argument(
    'table',
    metavar='Pore-C-Table',
    type=click.Path(exists=True)
)
@click.argument(
    'number',
    metavar='Number',
    nargs=-1,
    type=int,
)
def porec_downsample(table, number):
    """
    Downsample the pore-c table.
    """
    from .utilities import porec_downsample
    porec_downsample(table, number)

@alignments.command(cls=RichCommand)
@click.argument(
    "pairs",
    metavar="Pairs",
    type=click.Path(exists=True)
)
@click.argument(
    'number',
    metavar='Number',
    nargs=-1,
    type=int,
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=0,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    '-t',
    '--threads',
    help="Number of threads. ",
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
def pairs_downsample(pairs, number, min_mapq, threads):
    """
    Downsample the pairs file.
    """
    from .utilities import pairs_pqs_downsample
    pairs_pqs_downsample(pairs, number, min_mapq, threads)
    

@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.option(
    '-f',
    '--fasta',
    metavar="FASTA",
    help="Path to draft assembly",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    '-prs',
    '--pairs',
    metavar="Pairs",
    help="4DN pairs file, which generated from `cphasing mapper`, or `cphasing hic mapper`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=0,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    '-d',
    '--depth',
    metavar="Depth",
    help="Cis long-range counts.",
    type=click.Path(exists=True),
    default=None,
    show_default=True,
    hidden=True
)
@click.option(
    '-w',
    '--window-size',
    'window_size',
    metavar='INT',
    default=500,
    show_default=True,
)
@click.option(
    '-telo-m',
    '--telo-motif',
    metavar="STR",
    help="5'-end of telomere motif. Filter out telomere fragment, avoid trim the telomere from a contig",
    default="CCCTAA",
    show_default=True 
)
@click.option(
    '-bp',
    '--break-pairs',
    help="Convert raw pairs file into chimeric corrected pairs file.",
    is_flag=True,
    default=True, 

)
@click.option(
    '-od',
    '--output-depth',
    help="Output cis depth file.",
    is_flag=True,
    default=False,
)
@click.option(
    '-o',
    '--outprefix',
    help='output prefix, if none use the prefix of fasta',
    default=None,
    show_default=True
)
@click.option(
    '--low-memory',
    help="Reduce memory usage.",
    is_flag=True,
    default=False,
)
@click.option(
    '-t',
    '--threads',
    help="Number of threads. ",
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
def chimeric(fasta, pairs, min_mapq,
             depth, window_size, 
             break_pairs, output_depth,
             telo_motif, outprefix, 
             low_memory, threads):
    """
    Correct chimeric contigs by contacts.
    """
    from .chimeric import run, correct
    assert any([pairs, depth]), "Pairs or Depth file must be input."

    if outprefix is None:
        outprefix = Path(Path(fasta).absolute().stem).name
    

    if pairs:
        run(fasta, pairs, window_size, 
                break_pairs=break_pairs, outprefix=outprefix,
                output_depth=output_depth, 
                telo_motif=telo_motif,
                min_mapq=min_mapq,
                low_memory=low_memory,
                threads=threads)
        
    elif depth:
        df = pd.read_csv(depth, sep='\t', header=None, index_col=None,
                        names=['contig', 'start', 'end', 'depth'])
        df = df.sort_values(['contig', 'start'])
    
        depth_dict = df.groupby('contig')['depth'].apply(np.array).to_dict()
        break_point_res = correct(depth_dict, window_size=window_size, threads=threads)

        if len(break_point_res) != 0:
            break_point_res = break_point_res.to_csv("output.breakPos.txt", 
                                            sep='\t', index=None, header=None)


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, 
                short_help='Only retain the HCRs from Pore-C data')
@click.option(
    "-f",
    "--fasta",
    metavar="FILE",
    help="polyploid contig-level fasta.",
    type=click.Path(exists=True),
)
@click.option(
    '-paf',
    '--paf',
    metavar="PAF",
    help="PAF file generated from `cphasing mapper`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-pct',
    '--porectable',
    metavar="PoreC-Table",
    help="PoreC Table file, which generated from `cphasing mapper`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-prs',
    '--pairs',
    metavar="Pairs",
    help="4DN pairs file, which generated from `cphasing mapper`, or `cphasing hic mapper`",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    "-cs",
    "--contigsize",
    help="Two columns file of contig name and length.",
    metavar="CONTIG_SIZE",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    '-d',
    '--depth',
    metavar="Depth",
    help="four columns file of contig, start, end, depth, which can genreate from `cphasing pairs2clm` or `cphasing pairs2depth`.",
    type=click.Path(exists=True),
    default=None,
    show_default=True,
    hidden=True
)
@click.option(
    "-n",
    "--ploidy",
    help="ploidy level of genome.",
    metavar="INT",
    type=int,
)
@click.option(
    '-p',
    '--pattern',
    help="Pattern of restriction enzyme. Comma separated for multiple pattern."
        "  If specified, depth will normalization by RE counts, "
        "which will increase the performance of `HindIII` or other distribution biased RE.",
    metavar="STR",
    default=None,
    show_default=True,
)
@click.option(
    "-bs",
    "--binsize",
    help="Bin size in bp.",
    type=int,
    default=10000,
    show_default=True
)
@click.option(
    "-l",
    "--lower",
    help="Lower value of peak value.",
    type=float,
    default=HCR_LOWER,
    show_default=True,
)
@click.option(
    "-u",
    "--upper",
    help="Upper value of peak value.",
    type=float,
    default=HCR_UPPER,
    show_default=True,
)
@click.option(
    "--main-peak",
    "main_peak",
    help="Main peak value of coverage/contacts depth. If specified, skip peak fitting.",
    type=float,
    default=None,
    show_default=True,
)
@click.option(
    "-cr",
    "--collapsed-contigs-ratio",
    "collapsed_contig_ratio",
    metavar="FLOAT",
    help="minimum regions of the collapsed contig, "
    " which mean the region of a contig higher than upper "
    "value will be regarded as collapsed and remove the whole contigs",
    type=click.FloatRange(0.0, 1.0),
    default=0,
    show_default=True,
)
@click.option(
    "-b",
    "--bed",
    help="HCRs bed file",
    default=None,
    show_default=True
)
@click.option(
    "-v",
    "--invert",
    help="Invert regions",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping `[0, 60]`.',
    metavar='INT',
    type=click.IntRange(0, 60, clamp=True),
    default=0,
    show_default=True
)
@click.option(
    '--fofn',
    help="""
    If this flag is set then the SRC_ASSIGN_TABLES is a file of
    filenames corresponding to the contact tables you want to merge.
    This is workaround for when the command line gets too long.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="STR",
    help="Output high confidence contacts, '.gz' supported.",
    default=None,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help="Number of threads. ",
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
def hcr(fasta, paf, porectable, pairs, depth,
        contigsize, ploidy, pattern, binsize, 
        lower, upper, main_peak, collapsed_contig_ratio,
          bed, invert, min_quality, fofn, output, threads):
    """
    Only retain high confidence regions to subsequence analysis.
        High confidence regions are identified from contacts.

    """
    from .hitig.hcr.hcr_by_contacts import hcr_by_contacts
    from .utilities import is_file_changed

    assert paf or porectable or pairs or depth, "The PAF or Pore-C table or 4DN pairs or depth file should be provided at least one."

    configure_polars_threads(threads)

    if pattern in ("None", "None", "none", "NULL", "null", "NA"):
        pattern = None

    log_dir = Path("logs")
    log_dir.mkdir(parents=True, exist_ok=True)
    if depth:
        depth_file = depth
        prefix = Path(Path(depth).stem)
        while prefix.suffix in {'.gz', 'gz', '.depth'}:
            prefix = prefix.with_suffix('')
    else:
        if paf:
            prefix = Path(paf).name.replace(".gz", "").rsplit(".", 1)[0]
            depth_file = f"{prefix}.{binsize}.depth"
            if is_file_changed(paf) or not Path(depth_file).exists():
                logger.info("Calculating depth from PAF ...")
                cmd = ['cphasing-rs', 'paf2depth', '-w', str(binsize), '-s', str(binsize),
                        '-q', str(min_quality), '-t', str(threads), str(paf), str(contigsize), 
                        '-o', depth_file]
                flag = run_cmd(cmd, log=f"logs/{prefix}.paf2depth.log")
                assert flag == 0, "Failed to execute command, please check log."
            else:
                logger.warning(f"Use existing depth file of `{depth_file}`.")
        elif porectable:
            if fofn:
                pore_c_tables = [i.strip() for i in open(porectable) if i.strip()]
            else:
                pore_c_tables = [porectable]

            if not pairs:
                pairs_files = []
                for pore_c_table in pore_c_tables:
                    path = Path(pore_c_table).parent
            
                    prefix = Path(Path(pore_c_table).stem).with_suffix("")
                    
                    while prefix.suffix in {'.gz', 'gz', 'porec', ".porec"}:
                        prefix = prefix.with_suffix('')
                    
                    pairs = f"{path}/{prefix}.pairs.gz"
                    pairs_files.append(pairs)
                    if not Path(pairs).exists() or is_compressed_table_empty(pairs):
                        cmd = ["cphasing-rs", "concat2pairs", porectable, contigsize,
                        "-o", pairs, "-q", "0"]
                    
                        flag = run_cmd(cmd, log=f"logs/porec2pairs.log")
                        assert flag == 0, "Failed to execute command, please check log."
                    else:
                        logger.warning(f"Use exists 4DN pairs file of `{pairs}`.")
            else:
                prefix = Path(pairs).with_suffix("")
                while prefix.suffix in {'.gz', 'gz', '.pairs'}:
                    prefix = prefix.with_suffix('')
            
        else:
            if fofn:
                pairs_files = [i.strip() for i in open(pairs) if i.strip()]
            else:
                pairs_files = [pairs]
            
            for pairs in pairs_files:

                prefix = Path(Path(pairs).name).with_suffix("")
                while prefix.suffix in {'.gz', 'gz', '.pairs'}:
                    prefix = prefix.with_suffix('')
            
            depth_file = f"{prefix}.{binsize}.depth"
            if not Path(depth_file).exists() or is_file_changed(str(pairs)):
                cmd = ["cphasing-rs", "pairs2depth", "-b", str(binsize), "-q", str(min_quality), "-t", str(threads), str(pairs),
                        "-o", depth_file]
                flag = run_cmd(cmd, log=f"logs/{prefix}.pairs2depth.log")
                assert flag == 0, "Failed to execute command, please check log."

        depth_file = f"{prefix}.{binsize}.depth"

    if bed:
        if is_file_changed(str(pairs)) or is_file_changed(bed) or not Path(depth_file).exists():
            is_file_changed(bed)
            logger.info("Calculating the depth of pairs ...")
            cmd = ['cphasing-rs', 'pairs-intersect', 
                   '-q', str(min_quality),
                    str(pairs), str(bed),
                    f"2>logs/pairs2intersect.1.log", "|",
                   'cphasing-rs', 'pairs2depth', "-", "-o", depth_file, 
                    f"2>logs/pairs2depth.log",]

            flag = os.system(" ".join(cmd))
            assert flag == 0, "Failed to execute command, please check log."

        else:
            logger.warning(f"Use exists depth file of `{depth_file}`.")
    
    else:
        if depth_file is None:
            if is_file_changed(str(pairs)) or not Path(depth_file).exists():
                if str(pairs).endswith(".gz"):
                    cmd0 = decompress_cmd(pairs, threads=10)
                    logger.info("Calculating the depth from pairs ...")
                    cmd = ['cphasing-rs', 'pairs2depth',
                            '-q', str(min_quality),
                            '-', "-o", depth_file]
                    flag = os.system(" ".join(cmd0) + f" 2>logs/pairs2depth.decompress.log" + " | " + " ".join(cmd) + f" 2>logs/pairs2depth.log")
                    
                else:
                    cmd = ['cphasing-rs', 'pairs2depth', 
                        '-q', str(min_quality),
                        str(pairs), "-o", depth_file]
                    flag = run_cmd(cmd, log=f"logs/pairs2depth.log")
                assert flag == 0, "Failed to execute command, please check log."

            else:
                logger.warning(f"Use exists depth file of `{depth_file}`.")

    if pattern and fasta:
        logger.info("Normalizing each bin by RE counts ...")
        # cmd1 = ["cphasing-rs", "slidefasta", str(fasta),
        #         "-w", str(binsize), "2>logs/hcr_slidefasta.log"]
        
        # cmd2 = ["cphasing-rs", "count_re", "--pattern", str(pattern), "-", 
        #        "2>logs/hcr_countre.log", "-o", "tmp.depth.countre.txt"]
        # flag = os.system(" ".join(cmd1) + " | " + " ".join(cmd2))
        # assert flag == 0, "Failed to execute command, please check log."

        # df1 = pd.read_csv(depth_file, sep='\t', header=None, index_col=None, 
        #                     names=['chrom', 'start', 'end', 'depth'])
        # df2 = pd.read_csv("tmp.depth.countre.txt", sep='\s+', 
        #                     header=0, index_col=None, 
        #                     usecols=[0, 1],
        #                     names=['item', "count"])

        # if Path("tmp.depth.fasta").exists():
        #     os.remove("tmp.depth.fasta")
        # if Path("tmp.depth.countre.txt").exists():
        #     os.remove("tmp.depth.countre.txt")

        # df1['item'] = df1['chrom'] + ':' + df1['start'].astype(str) + '-' + df1['end'].astype(str)
        # df1.set_index('item', inplace=True)
        # df2.set_index('item', inplace=True)

        # df = pd.concat([df1, df2], axis=1).dropna().reset_index().drop('item', axis=1)

        # df['depth'] = df['depth'] / df['count']
        # df.fillna(0, inplace=True)
        # df.drop('count', axis=1, inplace=True)
        # depth_file = depth_file.replace(".depth", ".norm.depth")
        # df.to_csv(depth_file, header=None, index=None, sep='\t')
        import re
        import numpy as np
        from joblib import Parallel, delayed
        from .utilities import read_fasta_yield
        binsize_val = int(humanized2numeric(str(binsize)))
        patterns = [p.strip().upper() for p in pattern.split(",")]
        patterns = [p.replace("N", "[ACGT]") for p in patterns]
        patterns = list(filter(lambda x: len(x) > 0, patterns))

        fasta_data = read_fasta_yield(fasta)
        logger.info("Scanning restriction sites and binning inline...")
        def _scan_single_chrom(chrom, seq, patterns, binsize_val):
            chrom_clean = chrom.split()[0]
            seq_upper = str(seq).upper()
            n_bins = (len(seq_upper) + binsize_val - 1) // binsize_val
            counts = np.zeros(n_bins, dtype=np.int32)
            
            for pat in patterns:
                pos = [m.start() for m in re.finditer(pat, seq_upper)]
                if pos:
                    bin_idx = np.array(pos, dtype=np.get_array_wrap() if hasattr(np, 'get_array_wrap') else np.int64) // binsize_val
                    counts += np.bincount(bin_idx, minlength=n_bins)[:n_bins].astype(np.int32)
            
            sub_results = []
            for b in range(n_bins):
                start = b * binsize_val
                end = min((b + 1) * binsize_val, len(seq_upper))
                sub_results.append(f"{chrom_clean}:{start}-{end}\t{counts[b]}\n")
            return sub_results

        parallel_results = Parallel(n_jobs=threads, return_as="generator")(
            delayed(_scan_single_chrom)(chrom, seq, patterns, binsize_val)
            for chrom, seq in fasta_data
        )
        results = [line for sub_res in parallel_results for line in sub_res]
        
        df1 = pl.read_csv(
            depth_file, 
            has_header=False, 
            separator='\t',
            new_columns=['chrom', 'start', 'end', 'depth'],
            dtypes={'chrom': pl.Utf8, 'start': pl.Int64, 'end': pl.Int64, 'depth': pl.Float64}
        )

        df2 = pl.read_csv(
            "".join(results).encode('utf-8'),
            has_header=False,
            separator='\t',
            new_columns=['item', 'count'],
            dtypes={'item': pl.Utf8, 'count': pl.Int64}
        )
        
        df2 = df2.with_columns(
            (pl.col("count") + 1)
        )
        df1 = df1.with_columns(
            (pl.col("chrom") + ":" + pl.col("start").cast(pl.Utf8) + "-" + pl.col("end").cast(pl.Utf8)).alias("item")
        )

        df = df1.join(df2, on="item", how="inner")
        if df.height == 0:
            logger.warning("Normalization join resulted in empty dataset. Mismatched coordinates or chromosome names. Skipping normalization to prevent crash...")
        else:
            df = df.with_columns(
                pl.when(pl.col("count") > 0)
                .then(pl.col("depth") / pl.col("count"))
                .otherwise(0.0)
                .fill_nan(0.0)
                .fill_null(0.0)
                .alias("depth")
            ).select(["chrom", "start", "end", "depth"])

            depth_file = depth_file.replace(".depth", ".norm.depth")
            df.write_csv(depth_file, include_header=False, separator='\t')
        
    skip_adjust = True if paf is not None else False
    hcr_by_contacts(depth_file, f"{prefix}.{binsize}.hcr.bed" , 
                        lower, upper, skip_adjust, collapsed_contig_ratio, 
                        ploidy=ploidy, peak_value=main_peak)
    bed =  f"{prefix}.{binsize}.hcr.bed"

    if invert:
        logger.info("Invert regions.")
        import pyranges as pr
        contigsize = pd.read_csv(contigsize, sep='\t', header=None, index_col=None)
        contigsize.columns = ['Chromosome', 'End']
        contigsize['Start'] = 0

        bed_df = pd.read_csv(bed, sep='\t', header=None, index_col=None, 
                                names=['Chromosome', 'Start', 'End'])

        bed_gr = pr.PyRanges(bed_df)
        contig_gr = pr.PyRanges(contigsize)
        bed_gr = contig_gr.subtract(bed_gr)
        bed_df = bed_gr.df

        if bed_df.empty:
            logger.warning("No inverted regions.")
            
        else:
            total_length = (bed_df['End'] - bed_df['Start']).sum()
            total_length_of_contigs = contigsize['End'].sum()
            logger.info(f"Total length of inverted regions is {total_length / total_length_of_contigs:.02%}.")
        bed_df.to_csv(bed, sep='\t', header=None, index=None)
        


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help='Prepare data for subsequence analysis.')
@click.argument(
    "fasta",
    metavar="INPUT_FASTA_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    'pairs',
    metavar='INPUT_PAIRS_PATH',
    type=click.Path(exists=True)
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=0,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    '-mc',
    '--min-contacts',
    'min_contacts',
    help='Minimum contacts between contig pairs',
    metavar='INT',
    default=1,
    show_default=True,
)
@click.option(
    '-p',
    '--pattern',
    help='Pattern of restrict enzyme. Commam separate for multiple pattern.'
    ' Suggest using the default parameter, different restrict enzymes do '
    'not effect any results.',
    metavar="STR",
    default=DEFAULT_PATTERN,
    show_default=True,
)
@click.option(
    "-bs",
    "--binsize",
    metavar="INT",
    help="Bin size for depth calculation",
    default=10000,
    type=int,
    show_default=True,
)
@click.option(
    '-spc',
    '--skip-pairs2contacts',
    'skip_pairs2contacts',
    help='skip convert pairs to contacts',
    default=False,
    is_flag=True,
)
@click.option(
    '--skip-pairs2clm',
    'skip_pairs2clm',
    help='skip convert pairs to clm',
    default=False,
    is_flag=True,
)
@click.option(
    '--low-memory',
    help="Reduce memory usage.",
    is_flag=True,
    default=True,
    hidden=True
)
@click.option(
    '-t',
    '--threads',
    help="Number of threads. ",
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
@click.option(
    '-o',
    '--outprefix',
    help='output prefix, if none use the prefix of pairs',
    default=None,
    show_default=True
)
def prepare(fasta, pairs, min_mapq,
            min_contacts, pattern, binsize,
            skip_pairs2contacts, skip_pairs2clm,
            low_memory, threads, outprefix):
    """

    """
    from .prepare import pipe 

    if pattern == "None" or pattern == "none":
        pattern = None

    pipe(fasta, pairs, 
         pattern=pattern, 
         min_mapq=min_mapq,
         min_contacts=min_contacts, 
         binsize=binsize,
         skip_pairs2clm=skip_pairs2clm,
         skip_pairs2contacts=skip_pairs2contacts,
         low_memory=low_memory,
         threads=threads, outprefix=outprefix)


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.option(
    "-f",
    "--fasta",
    metavar="FILE",
    help="polyploid contig-level fasta.",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    "-o",
    "--output",
    metavar="PATH",
    help="path of output allele table [default: fasta_prefix.allele.table]",
    default=None
)
@click.option(
    "-k",
    "kmer_size",
    help="kmer size for similarity calculation.",
    metavar="INT",
    type=int,
    default=ALLELES_K,
    show_default=True
)
@click.option(
    "-w",
    "window_size",
    help="minimizer window size for similarity calculation.",
    metavar="INT",
    type=int,
    default=ALLELES_W,
    show_default=True
)
@click.option(
    "-c",
    "max_occurance",
    help="max occurance of allelic pairs",
    metavar="INT",
    type=int,
    default=60,
    show_default=True
)
@click.option(
    "-n",
    "min_cnt",
    help="minimum chain end",
    metavar="INT",
    type=int,
    default=5,
    show_default=True
)
@click.option(
    "-m",
    "minimum_similarity",
    help="minimum k-mer similarity for similarity calculation.",
    metavar="FLOAT",
    type=click.FloatRange(0, 1),
    default=.5,
    show_default=True
)
@click.option(
    "-d",
    "diff_thres",
    help="minimum different threshold between contig pairs.",
    type=click.FloatRange(0, 1),
    default=.1,
    show_default=True
)
@click.option(
    "--min-length",
    "min_length",
    help="minimum the sum of valid kmer length",
    type=int,
    default=100,
    show_default=True,
    hidden=True
)
@click.option(
    "-tl",
    "--trim-length",
    help="Trim sequences in the both end of contig, "
    "which aim to remove the effect of the overlapping of unitig in the assembly graph from hifiasm or other assembler. "
    "If set to 0, will not trim.",
    type=int,
    default=ALLELES_TRIM_LENGTH,
    show_default=True
)
@click.option(
    "-wl",
    "--whitelist",
    metavar="PATH",
    help="""
    Path to 1-column list file containing
    contigs to include in hypergraph to partition.  
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True),
    hidden=True
)
@click.option(
    '-fc',
    '--first-cluster',
    'first_cluster',
    metavar="PATH",
    help='Use the first cluster results to execute alleles',
    default=None,
    show_default=True,
    hidden=True
)
@click.option(
    '--split',
    help="The contig in first_cluster is split by hypergraph partition",
    is_flag=True,
    default=False,  
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
def alleles(fasta, output, 
                kmer_size, window_size, 
                max_occurance, min_cnt,
                minimum_similarity, diff_thres,
                min_length,
                trim_length,
                whitelist, first_cluster,
                split, threads):
    """
    Build allele table by kmer similarity.

    """
    
    from .alleles import CPhasingRsAllele, merge_split_allele_table
    from .core import AlleleTable, ClusterTable
    from .utilities import is_file_changed, parse_split_contigs, xopen, read_fasta_yield
    from joblib import Parallel, delayed, parallel_backend
    from Bio import SeqIO
    from multiprocessing import Pool
    
    logger.info("Starting allelic contig pairs detection ...")

    if not output:
        fasta_prefix = Path(Path(fasta).name).with_suffix("")
        while fasta_prefix.suffix in {".fasta", "gz", "fa", '.fa', '.gz'}:
            fasta_prefix = fasta_prefix.with_suffix("")
    
        output = f"{fasta_prefix}.allele.table"
    
    # if whitelist:
    #     whitelist = set([i.strip() for i in open(whitelist) if i.strip()])
    logger.debug(f"first_cluster: {first_cluster}, split: {split}")
    if not first_cluster and not split:
        pa = CPhasingRsAllele(fasta, kmer_size, window_size, max_occurance,
                            min_cnt, minimum_similarity, diff_thres,
                            filter_value=min_length, output=output, threads=threads,
                            trim_length=trim_length)
        pa.run()

    elif split and not first_cluster:
        output_split = output.replace(".allele.table", ".split.allele.table")
        pa = CPhasingRsAllele(fasta, kmer_size, window_size, max_occurance,
                           min_cnt, minimum_similarity, diff_thres,
                            filter_value=min_length, output=output_split, threads=threads)
        pa.run()

        if not merge_split_allele_table(output_split, output):
            return
    else:
        ct = ClusterTable(first_cluster)
        fasta = Path(fasta).absolute()
        current_dir = Path.cwd()
        Path("alleles_workdir/").mkdir(exist_ok=True)
        fastas = ct.to_fasta(fasta, trim_length=trim_length, split=split, outdir=f"{current_dir}/alleles_workdir")
        file_sizes = [Path(f).stat().st_size for f in fastas]

        total_size = sum(file_sizes)
        avg_size = total_size / len(fastas) if len(fastas) > 0 and total_size > 0 else 1
        # fastas = list(map(lambda x: Path(x).name, fastas))
        Path("logs").mkdir(exist_ok=True)

        args = []
        allele_tables = []
        for i, fa in enumerate(fastas):
            raw_threads = (threads / len(fastas)) * (file_sizes[i] / avg_size)
            sub_threads = int(raw_threads)
            sub_threads = max(2, sub_threads)
            sub_threads = min(sub_threads, threads)
            fasta_prefix2 = Path(Path(fa).name).with_suffix("")
            while fasta_prefix2.suffix in {".fasta", "gz", "fa", '.fa', '.gz'}:
                fasta_prefix2 = fasta_prefix2.with_suffix("")
            output2 = f"{current_dir}/alleles_workdir/{fasta_prefix2}.allele.table"
            allele_tables.append(f"{output2}")
            # if Path(output2).exists():
            #     is_file_changed(output2)
            # if not is_file_changed(fa) and Path(output2).exists() and not is_file_changed(output2):
            #     continue
            
            args.append((str(Path(fa).absolute()), kmer_size, window_size, max_occurance, 
                            min_cnt, minimum_similarity, diff_thres,
                            min_length, output2, sub_threads))
            
        def func(fa, kmer_size, window_size, max_occurance, 
                    min_cnt, minimum_similarity, diff_thres,
                    min_length, output, threads):
            pa = CPhasingRsAllele(fa, kmer_size, window_size, max_occurance,
                            min_cnt, minimum_similarity, diff_thres,
                            min_length, output, threads)
            pa.run()
            if Path(f"{Path(fa).stem}.similarity.res").exists():
                os.remove(f"{Path(fa).stem}.similarity.res")

        logger.info("Identifing allelic contig pairs in each homologous group ...")
        if len(args) > 0:
            with parallel_backend('loky', n_jobs=min(threads, len(args))):
                Parallel(n_jobs=min(threads, len(args)))(delayed(func)(*a) for a in args)

        else:
            logger.info("Load existing allele table to generate total allele table.")
        
        for fa in fastas:
            if Path(fa).exists():
                os.remove(fa)
            if Path(f"{fa}.fai").exists():
                os.remove(f"{fa}.fai")

        ## merge allele table 
        logger.setLevel(logging.WARNING)
        res = [AlleleTable(at, sort=False, fmt="allele2").data for at in allele_tables]
  
        res = list(filter(lambda x: len(x) > 0, res))
        if res:
            allele_df = pd.concat(res, axis=0)
            allele_df = allele_df.reset_index(drop=True).reset_index().reset_index()
            allele_df2 = allele_df.copy()
            if split:
                tmp_db = {}
                for at in allele_tables:
                    with open(at) as fp:
                        for line in fp:
                            if line.startswith("#"):
                                line = line[1:]
                                split_contig, split_contig_length, split_minimizer, split_unique_minimizer = line.strip().split(" ")
                                contig, start, end = parse_split_contigs(split_contig)
                                if contig not in tmp_db:
                                    tmp_db[contig] = [0, 0, 0]
                                tmp_db[contig][0] += int(split_contig_length)
                                tmp_db[contig][1] += int(split_minimizer)
                                tmp_db[contig][2] += int(split_unique_minimizer)
                
                with open(output, 'w') as out:
                    for contig in tmp_db:
                        print(f"#{contig} {tmp_db[contig][0]} {tmp_db[contig][1]} {tmp_db[contig][2]}", file=out)

                    allele_df[1] = allele_df[1].str.rsplit("|", n=1, expand=True)[0]
                    allele_df[2] = allele_df[2].str.rsplit("|", n=1, expand=True)[0]
                    # allele_df = allele_df[(allele_df['mz1'] > 1000) & (allele_df['mz2'] > 1000)]
                    max_idx = allele_df.groupby([1, 2, 'strand'], as_index=False).agg({'mz1': 'sum', 'mz2': 'sum', 
                                                                                    'mzShared': 'sum', 'similarity': 'max',
                                                                                    })
                    max_idx = max_idx.loc[max_idx.groupby([1,  2])['mzShared'].idxmax()]
                    max_idx = max_idx.set_index([1, 2])['strand']
                
                    allele_df = allele_df.groupby([1, 2]).agg(
                        {'mz1': 'sum', 'mz2': 'sum', 
                        'mzShared': 'sum', 'similarity': 'max'}
                    )
                    
                    allele_df = pd.concat([allele_df, max_idx], axis=1)

                    allele_df.reset_index().reset_index().reset_index().to_csv(out, sep='\t', header=None, index=None)
                

                output = output.replace(".allele.table", ".split.allele.table")
            
            with open(output, 'w') as out:
                for at in allele_tables:
                    with open(at) as fp:
                        for line in fp:
                            if line.startswith("#"):
                                print(line.strip(), file=out)

                allele_df2.to_csv(out, sep='\t', header=None, index=None)

        else:
            with open(output, 'w') as out:
                for at in allele_tables:
                    with open(at) as fp:
                        for line in fp:
                            if line.startswith("#"):
                                print(line.strip(), file=out)

        logger.setLevel(logging.INFO)
        logger.info(f"Successful output allele table in `{output}`")

@cli.command(cls=RichCommand, short_help="Build allele table by self mapping, lower memory usage, but higher errors.")
@click.option(
    "-f",
    "--fasta",
    metavar="FILE",
    help="polyploid contig-level fasta.",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    "-n",
    "--ploidy",
    help="ploidy level of genome.",
    metavar="INT",
    type=int,
    required=True
)
@click.option(
    "-k",
    "--kmer",
    metavar="INT",
    type=int,
    help="kmer size for wfmash",
    default=19,
    show_default=True
)
@click.option(
    "-w",
    "--sketch-size",
    metavar="INT",
    type=int,
    help="window size for wfmash",
    default=19,
    show_default=True
)
@click.option(
    "-s",
    "--segment-length",
    "segment_length",
    help="segment length for wfmash",
    metavar="STR",
    default="5k",
    show_default=True
)
@click.option(
    "-l",
    "--block-length",
    "block_length",
    help="keep merged mappings supported by homologies of this total length for wfmash",
    metavar="STR",
    default="25k",
    show_default=True,
)
@click.option(
    "-p",
    "--map-pct-id",
    "identity",
    help="Percent identity in the wfmash",
    metavar="INT",
    type=click.IntRange(50, 100),
    default=95,
    show_default=True,
)
@click.option(
    "--kmer-threshold",
    "kmer_threshold",
    help="Ignore the top % most-frequent kmers for wfmash",
    metavar="FLOAT",
    type=click.FloatRange(0.0, 100.0),
    default=0.001,
    show_default=True,
)
@click.option(
    "-r",
    "--output-raw-table",
    "output_raw_table",
    help="Ouput the raw format allele table, which decripted in ALLHiC.",
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="PATH",
    help="path of output allele table [default: fasta_prefix.allele.table]",
    default=None
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
def alleles2(fasta, ploidy, kmer, sketch_size, segment_length, block_length,
                identity, kmer_threshold, output_raw_table, output, threads):
    """
    Identify the allelic contigs by self-mapping, lower memory usage than alleles but more errors.
        
        And, `-mao` of `hyperpartition` should be set to `0.8` and `-as` set to `0.95`.

    """
    from .alleles import AlignmentAlleles
    no_raw_table = False if output_raw_table else True
    aa = AlignmentAlleles(fasta, ploidy, 
                            k=kmer, 
                            w=sketch_size,
                            s=segment_length,
                            l=block_length,
                            H=kmer_threshold,
                            p=identity,
                            no_raw_table=no_raw_table,
                            threads=threads, 
                            output=output)
    aa.run()

@cli.command(cls=RichCommand, hidden=True,
             short_help="Build allele table by self mapping, lower memory usage, but higher errors.")
@click.option(
    "-f",
    "--fasta",
    metavar="FILE",
    help="polyploid contig-level fasta.",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    "-n",
    "--ploidy",
    help="ploidy level of genome.",
    metavar="INT",
    type=int,
    default=10,
)
@click.option(
    "-p",
    "--map-pct-id",
    "identity",
    help="Percent identity in the wfmash",
    metavar="INT",
    type=click.IntRange(50, 100),
    default=95,
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    metavar="PATH",
    help="path of output allele table [default: fasta_prefix.allele.table]",
    default=None
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
def alleles3(fasta, ploidy, 
                identity, output, threads):
    """
    Identify the allelic contigs by self-mapping, lower memory usage than alleles but more errors.
        
        And, `-mao` of `hyperpartition` should be set to `0.8` and `-as` set to `0.95`.

    """
    from .alleles import ANIAlleles

    aa = ANIAlleles(fasta, ploidy, 
                            percent=identity,
                            threads=threads, 
                            output=output)
    
    aa.run()


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help="Generate the allelic contig and cross-allelic contig table.")
@click.argument(
    'alleletable',
    metavar='AlleleTable',
    type=click.Path(exists=True)
)
@click.argument(
    'contacts',
    metavar='INPUT_CONTACTS_PATH',
    type=click.Path(exists=True)
)
# @click.argument(
#     "countRE",
#     metavar="INPUT_COUNT_RE_PATH",
#     type=click.Path(exists=True)
# )
# @click.option(
#     '-c',
#     '--countRE',
#     metavar="CountRE",
#     help="input count RE table to normalize the contacts",
#     type=click.Path(exists=True),
#     default=None,
#     show_default=True
# )
# @click.option(
#     "-wl",
#     "--whitelist",
#     metavar="PATH",
#     help="""
#     Path to 1-column list file containing
#     contigs to include in hypergraph to partition.  
#     """,
#     default=None,
#     show_default=True,
#     type=click.Path(exists=True),
#     hidden=True
# )
# @click.option(
#     '-ns',
#     '--no-sort',
#     'no_sort',
#     help='Do not sort the prune table by similarity.',
#     metavar="BOOL",
#     is_flag=True,
#     default=True,
#     show_default=True,
#     hidden=True
# )
@click.option(
    '-o',
    '--output',
    help='output prune table',
    default='prune.contig.table',
    show_default=True,
)
# @click.option(
#     '-cs',
#     '--chunksize',
#     help='chunksize of contacts data',
#     default=100000,
#     show_default=True,
# )
@click.option(
    '-m',
    '--method',
    help='Method of cross-allelic, fast or greedy.',
    default='precise',
    type=click.Choice(["fast", "precise", "greedy"]),
    show_default=True
)
@click.option(
    '-fc',
    '--first-cluster',
    'first_cluster',
    metavar="PATH",
    help='Use the first cluster results to execute kprune',
    default=None,
    show_default=True
)
@click.option(
    '-cr',
    '--countre',
    '--count-re',
    'count_re',
    metavar="PATH",
    help="input count RE table to normalize the contacts",
    default=None,
    show_default=True,
    type=click.Path(exists=True),
)
@click.option(
    '-n',
    '--norm-method',
    'norm_method',
    metavar="STR",
    help="Normalization method of contacts for kprune: none|cis|cis_unique",
    default="none",
    show_default=True ,
    type=click.Choice(["none", "cis", "cis_unique", "auto"])
)
@click.option(
    '-t',
    '--threads',
    help="Number of threads. ",
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
# @click.option(
#     '--symmetric',
#     help='output the symmetric contig pairs',
#     is_flag=True,
#     default=False,
#     show_default=True
# )
def kprune(alleletable, contacts, 
            output, method, first_cluster, 
            count_re,
            norm_method, threads):
    """
    Generate the allelic contig and cross-allelic contig pairs by sequences similarity.

        Note: it is already intergated in `hyperpartition`.

        AlleleTable : allele table from cphasing allele in allele2 format.

        INPUT_CONTACTS_PATH : path of whole contigs contacts from `prepare`.
    

    """
    from .kprune import KPrunerRust
    
    # if whitelist:
    #     whitelist = [i.strip() for i in open(whitelist) if i.strip()]
    # sort_by_similarity = False if no_sort else True
    
    kp = KPrunerRust(alleletable, contacts, 
                     output, method=method,
                     first_cluster=first_cluster,
                     count_re=count_re, 
                     norm_method=norm_method,
                      threads=threads)
    kp.run()
    # kp.save_prune_list(output, symmetric)

@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    'ref',
    metavar='REF_FASTA',
    type=click.Path(exists=True)
)
@click.argument(
    'query',
    metavar='QUERY_FASTA',
    type=click.Path(exists=True)
)
@click.option(
    '-t',
    '--threads',
    help="Number of threads. ",
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
@click.option(
    '--aligner',
    help="The aligner used for mapping.",
    type=click.Choice(["minimap2", "minigraph", "wfmash", ]),
    default="minigraph",
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="PATH",
    default="prepartition.clusters.txt",
    help="Path of output cluster table.",
    show_default=True,
)
def prepartition(ref, query, threads, aligner, output):
    """
    Prepartition contigs by mapping it to a reference.
    """
    from .prepartition import PrePartition
    pp = PrePartition(ref, query, threads=threads, aligner=aligner, output=output)
    pp.run()


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "contacts",
    metavar="Contacts",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsize",
    metavar="Contig_sizes",
    type=click.Path(exists=True),
)
@click.argument(
    "output",
    metavar="OUTPUT"
)
@click.option(
    "-min",
    "--min-order",
    "min_order",
    help="Minimum contig order of pore-c reads",
    metavar="INT",
    type=int,
    default=2,
    show_default=True,
    hidden=True
)
@click.option(
    "-max",
    "--max-order",
    "max_order",
    help="Maximum contig order of pore-c reads",
    metavar="INT",
    type=int,
    default=MAX_ORDER,
    show_default=True,
    hidden=True
)
@click.option(
    "-ma",
    "--min-alignments",
    "min_alignments",
    help="Minimum length of pore-c alignments",
    metavar="INT",
    type=int,
    default=30,
    show_default=True,
    hidden=True
)
@click.option(
    '-e',
    '--edge-length',
    'edge_length',
    help='Only load contacts that in the both ends of contigs',
    metavar="STR",
    default=0,
    show_default=True
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping [0, 255].',
    metavar='INT',
    type=click.IntRange(0, 255, clamp=True),
    default=1,
    show_default=True
)
@click.option(
    '-prs',
    '--pairs',
    '--hic',
    help="""
    construct common graph from 4DN pairs file. 
    Phasing by Hi-C data, should add this parameter.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--fofn',
    help="""
    If this flag is set then the SRC_ASSIGN_TABLES is a file of
    filenames corresponding to the contact tables you want to merge.
    This is workaround for when the command line gets too long.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-s',
    '--split-length',
    metavar="INT",
    help="""
    Split-length of the contig.
    """,
    type=int,
    default=None,
    show_default=True,
)
@click.option(
    "-wl",
    "--whitelist",
    metavar="PATH",
    help="""
    Path to 1-column list file containing
    contigs to include in hypergraph to partition.  
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-hcr-bed",
    "--hcr-bed",
    "hcr_bed",
    metavar="STR",
    default=None,
    help="Only retain high confidence regions to subsequence analysis by input bed.",
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-hcr-invert",
    "--hcr-invert",
    "hcr_invert",
    is_flag=True,
    default=False,
    help="Invert table by hcr bed.",
    show_default=True,
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads. Only when multiple files are input.',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
def hypergraph(contacts,
            contigsize,
            output,
            min_order, 
            max_order, 
            min_alignments,
            edge_length, 
            min_quality,
            pairs, 
            fofn,
            split_length,
            whitelist,
            hcr_bed,
            hcr_invert,
            threads):
    """
    Construct hypergraph from 4DN pairs or porec table (a: hg).

    The hypergraph or graph of pore-c or hic enabled extract from pore-c table or 4DN pairs. 

        Contacts : Path of Pore-C table or 4DN pairs.\n
        
        Contig_sizes : Path of contig sizes.\n

        OUTPUT : Path of output hypergraph.\n

    """
    from .hypergraph import (
        HyperExtractor, 
        Extractor,
        )
    from .utilities import read_chrom_sizes, binnify


    contigsizes = read_chrom_sizes(contigsize)
    contigs = contigsizes.index.values.tolist()
    # contigs = natsorted(contigsizes.index.values.tolist())
    if edge_length != "None" and edge_length is not None and edge_length != "none":
        edge_length = humanized2numeric(edge_length)
    else:
        edge_length = None

    if whitelist:
        whitelist = set([i.strip() for i in open(whitelist) if i.strip()])
        contigs = list(filter(lambda x: x in whitelist, contigs))

    if split_length:
        split_contigsizes = binnify(chromsizes=contigsizes['length'], binsize=split_length)
        split_contig_boundarys = split_contigsizes.reset_index().groupby('chrom')['index'].apply(lambda x: x.min()) 
        split_contig_boundarys = split_contig_boundarys.to_dict()
        split_contigsizes['chrom'] = split_contigsizes.reset_index().apply(
            lambda x: f"{x['chrom']}|{int(x['start'])}_{int(x['end'])}", axis=1)
        split_contigsizes['length'] = split_contigsizes['end'] - split_contigsizes['start']
        split_contigsizes.drop(['start', 'end'], axis=1, inplace=True)

        split_contigsizes.set_index('chrom', inplace=True)
        contigsizes = split_contigsizes
        contigs = list(split_contigsizes.index.values)
    else:
        split_contig_boundarys = None

    if not hcr_bed and hcr_invert:
        logger.warning("The `--hcr-invert` parameter is only valid when `--hcr-bed` is set.")

    contig_idx = defaultdict(None, dict(zip(contigs, range(len(contigs)))))

    if not pairs:
        if fofn:
            pore_c_tables = [i.strip() for i in open(contacts) if i.strip()]
        else:
            pore_c_tables = contacts

        
        he = HyperExtractor(pore_c_tables, contig_idx, contigsizes.to_dict()['length'], 
                            min_order, max_order, min_alignments, 
                            hcr_bed=hcr_bed, hcr_invert=hcr_invert, 
                            edge_length=edge_length, split_length=split_length,
                            split_contig_boundarys=split_contig_boundarys,
                            min_quality=min_quality, threads=threads)
        he.save(output)
    else:
        if fofn:
            pairs_files = [i.strip() for i in open(contacts) if i.strip()]

        else:
            pairs_files = contacts
        
    
        e = Extractor(pairs_files, contig_idx, contigsizes.to_dict()['length'], 
                        hcr_bed= hcr_bed, hcr_invert=hcr_invert, edge_length=edge_length,
                        split_length=split_length, split_contig_boundarys=split_contig_boundarys,
                        min_quality=min_quality, threads=threads)
        e.save(output)
     


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "hypergraph",
    metavar="HyperGraph",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="ContigSizes",
    type=click.Path(exists=True),
)
@click.argument(
    "output",
    metavar="Output",
)
@click.option(
    '-prs',
    '--pairs',
    '--hic',
    help="""
    construct common graph from 4DN pairs file. 
    Phasing by Hi-C data, should add this parameter.
    """,
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    '-pct',
    '--porec',
    help="""
    construct hypergraph from porec table. 
    Input porec table, should add this parameter.
    """,
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    '-e',
    '--edge-length',
    'edge_length',
    help='Only load contacts that in the both ends of contigs to construct hypergraph',
    metavar="STR",
    default=EDGE_LENGTH,
    show_default=True
)
@click.option(
    '-sl',
    '--split-length',
    default="auto",
    metavar="STR|INT",
    help="""
    Split-length of the contig, which can be set to `auto` or a integer.
    If set to `auto`, the split-length will be set to the average length of contigs.
    If set to a integer, the contigs will be split by the length.
    If set to `None` or `no`, the contigs will not be split.
    """,
    show_default=True,
)
@click.option(
    '-c',
    '--contacts',
    help="""
    contacts file for kprune, generate from prepare, default generate from graph or hypergraph.
    """,
    default=None, 
    show_default=True,
    type=click.Path(exists=True), 
)
@click.option(
    "-ul",
    "--ultra-long",
    "ultra_long",
    metavar="HyperGraph",
    help="""
    Add another linking information which generated from ultra-long reads. 
    Input file must the hypergraph format.
    """,
    type=click.Path(exists=True),
    default=None,
    show_default=True,
    hidden=True,
)
@click.option(
    "-ul-w",
    "--ul-weight",
    metavar="Float",
    help="""
    The weight of ultra-long hypergraph.
    """,
    default=1,
    type=int,
    show_default=True,
    hidden=True,
)
@click.option(
    '--mode',
    help="mode of hyperpartition, conflict of `-inc`. The basal equal to phasing. [default: None]",
    type=click.Choice(["basal", "haploid", "phasing", "basal_withprune", "None"]),
    default=None,
    show_default=True
)
@click.option(
    "-n",
    help="""
    Number of groups. If set to 0 or None, the partition will be run automatically.
    If in phasing mode, you can set to n1:n2, 
    which meaning that generate n1 groups in the first round partition
    and generate n2 groups in the second round partition. 
    Also, you can set `-n 8:0` to set the second round partition to automatical mode.
     The n2 parameter also can be set a file, which containing two columns, 
      the firse column repersent the group index from `first.clusters.txt`, and the 
       second column repersent the n2 groups in each n1 group. [default: 0]
    """,
    default=None,
    show_default=True,
)
@click.option(
    "-f",
    "--fasta",
    metavar="FILE",
    help="polyploid contig-level fasta. if input fasta, allele table will generate in this step when alleletable is None and prune table is None.",
    type=click.Path(exists=True),
)
@click.option(
    '-alleles-k',
    '--alleles-k',
    '--alleles-kmer-size',
    'alleles_kmer_size',
    metavar="INT",
    help="kmer size for `alleles` similarity calculation.",
    default=ALLELES_K,
    show_default=True,
)
@click.option(
    '-alleles-w',
    '--alleles-w',
    '--alleles-window-size',
    'alleles_window_size',
    metavar="INT",
    help="minimizer window size for `alleles` similarity calculation.",
    default=ALLELES_W,
    show_default=True,
)
@click.option(
    '-alleles-m',
    '--alleles-m',
    '--alleles-minimum-similarity',
    'alleles_minimum_similarity',
    metavar="FLOAT",
    help="minimum k-mer similarity for `alleles` similarity calculation.",
    default=0.5,
    show_default=True,
)
@click.option(
    "-alleles-d",
    '--alleles-d',
    '--alleles-diff-thres',
    "alleles_diff_thres",
    help="minimum different threshold between contig pairs.",
    type=click.FloatRange(0, 1),
    default=.1,
    show_default=True
)
@click.option(
    "-alleles-tl",
    "--alleles-trim-length",
    help="Trim sequences in the both end of contig when run `alleles`, "
    "which aim to remove the effect of the overlapping of unitig in the assembly graph from hifiasm or other assembler. "
    "If set to 0, will not trim.",
    type=int,
    default=ALLELES_TRIM_LENGTH,
)
@click.option(
    "-at",
    "--alleletable",
    metavar="PATH",
    help="""
    Path to allele table that is generated from `alleles`. 
        Skip when prunetable parameter added. [default: None]
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True),
)
@click.option(
    "-pt",
    "--prunetable",
    metavar="PATH",
    help="Path to prune table that is generated from `kprune`. [defualt: None]",
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-norm",
    "--normalize",
    help="Normalize expanded edges by contig length",
    is_flag=True,
    show_default=True,
    default=False,
)
@click.option(
    "-af",
    "--allelic-factor",
    "allelic_factor",
    metavar="INT",
    help="Factor of inter-allelic weight.",
    default=ALLELIC_FACTOR,
    type=float,
    show_default=True
)
@click.option(
    "-caf",
    "--cross-allelic-factor",
    "cross_allelic_factor",
    metavar="INT",
    help="Factor of cross-allelic weight.",
    default=CROSS_ALLELIC_FACTOR,
    type=float,
    show_default=True
)
@click.option(
    "-as",
    "--allelic-similarity",
    "allelic_similarity",
    metavar="FLOAT",
    help="The similarity of allelic, which used to merge clusters",
    default=0.85,
    type=click.FloatRange(0.0, 2.0),
    show_default=True
)
@click.option(
    '-mao',
    '--min-allelic-overlap',
    "min_allelic_overlap",
    metavar="FLOAT",
    help="Minimum overlap ratio bewteen two group when merging different groups",
    default=0.3,
    type=click.FloatRange(0.0, 1.0),
    show_default=True
)
@click.option(
    '-inc',
    '--incremental',
    help='Use incremental partition algorithm',
    is_flag=True,
    default=False,
    show_default=True,
    hidden=True
)
@click.option(
    '-knm',
    '--kprune-norm-method',
    'kprune_norm_method',
    metavar="STR",
    help="Normalization method of contacts for kprune",
    default="cis",
    show_default=True ,
    type=click.Choice(["none", "re", "cis", "cis_density"])
)
@click.option(
    '-cr',
    '--countre',
    '--count-re',
    'count_re',
    metavar="PATH",
    help="input count RE table to normalize the contacts",
    default=None,
    show_default=True,
    type=click.Path(exists=True),
)
# @click.option(
#     '-uc',
#     '--ultra-complex',
#     'ultra_complex',
#     metavar='FLOAT',
#     help='ultra-complex polyploid',
#     default=0,
#     type=click.FloatRange(0.0, 10.0),
#     show_default=True,
# )
@click.option(
    "--merge-cluster",
    "merge_cluster",
    metavar="PATH",
    help="Don't run hyperpartition, only merge this cluster into k group. "
    "[default: None]",
    default=None,
    show_default=True,
)
@click.option(
    '-fc',
    '--first-cluster',
    'first_cluster',
    metavar="PATH",
    help='Use existing first-cluster results for the second clustering round; '
         'sets -apf to 1.0 automatically. '
         '[default: None]',
    default=None,
    show_default=True
)
@click.option(
    '--contact-only-first-round', is_flag=True,
    help='Use the previous first-round phasing method. Skips joint contact/allele review; '
         'the existing allelic weighting and merging options still apply.',
)
@click.option(
    '--disable-merge-in-first',
    '--disable-merge-first',
    help="""
    disable merge function in first round cluster results, if set the `n` that
     program select `n` group to second round cluster.
    """,
    default=False, 
    is_flag=True
)
@click.option(
    '--disable-merge-use-allele',
    '--disable-merge-first-use-allele',
    'disable_merge_use_allele',
    is_flag=True,
    default=False,
    help='disable using allele table to merge clusters in first round cluster.',
)
@click.option(
    '-apf',
    '--allelic-positive-factor',
    'allelic_positive_factor',
    help="factor of inter-allelic for reweight edges to merge homolog clusters in first round cluster.",
    type=str, 
    default=ALLELIC_POSITIVE_FACTOR,
    show_default=True,
)
@click.option(
    '--exclude-group-to-second',
    '--exclude-to-second',
    'exclude_group_to_second',
    metavar="STR",
    help='exclude several groups that do not run in second round cluster, comma seperate. 1-base.'
    '[default: None]',
    default=None,
    show_default=True
)
@click.option(
    '--exclude-from-first',
    '--exclude-group-from-first',
    'exclude_group_from_first',
    metavar="STR",
    help='exclude several groups in first rount cluster, do not retain it to any group, comma seperate. 1-base.'
    '[default: None]',
    default=None,
    show_default=True
)
@click.option(
    "-wl",
    "--whitelist",
    metavar="PATH",
    help="""
    Path to 1-column list file containing
    contigs to include in hypergraph to partition.  
    [default: None]
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-bl",
    "--blacklist",
    metavar="PATH",
    help="""
    Path to 1-column list file containing
    contigs to exclude from hypergraph to partition.  
    [default: None]
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "--second-round-blacklist",
    metavar="PATH",
    default=None,
    type=click.Path(exists=True, dir_okay=False),
    help="Exclude contigs named in the first column and their split segments only from "
         "the second partition round.",
)
@click.option(
    "-hcr-bed",
    "--hcr-bed",
    "hcr_bed",
    metavar="STR",
    default=None,
    help="Only retain high confidence regions to subsequence analysis by input bed.",
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-hcr-invert",
    "--hcr-invert",
    "hcr_invert",
    is_flag=True,
    default=False,
    help="Invert table by hcr bed.",
    show_default=True,
)
@click.option(
    "-mc",
    "--min-contacts",
    "min_contacts",
    help="Minimum contacts of contigs",
    metavar="INT",
    type=int,
    default=MIN_CONTACTS,
    show_default=True
)
@click.option(
    "-ml",
    "--min-length",
    "min_length",
    help="Minimum length of contigs",
    metavar="INT",
    type=int,
    default=MIN_LENGTH,
    show_default=True
)
@click.option(
    "-r1",
    "--resolution1",
    metavar="FLOAT",
    help="Resolution of the first partition",
    type=click.FloatRange(-1.0, MAX_RESOLUTION),
    default=-1.0,
    show_default=True
)
@click.option(
    "-r2",
    "--resolution2",
    metavar="FLOAT",
    help="Resolution of the second partition",
    type=click.FloatRange(-1.0, MAX_RESOLUTION),
    default=-1.0,
    show_default=True
)
@click.option(
    "-ir1",
    "--init-resolution1",
    "init_resolution1",
    metavar="FLOAT",
    help="Initial resolution of the automatic search resolution in first partition"
    ", only used when `--resolution1=-1`.",
    type=float,
    default=1.0,
    show_default=True
)
@click.option(
    "-ir2",
    "--init-resolution2",
    "init_resolution2",
    metavar="FLOAT",
    type=float,
    help="Initial resolution of the automatic search resolution in second partition"
    ", only used when `--resolution2=-1`.",
    default=1.0,
    show_default=True
)
@click.option(
    "-mw",
    "--min-weight",
    "min_weight",
    help="Minimum weight of graph",
    type=float,
    default=MIN_WEIGHT,
    show_default=True
)
@click.option(
    "-mcw",
    "--min-cis-weight",
    "min_cis_weight",
    help="Minimum conitg's cis weight of graph",
    type=float,
    default=MIN_CIS_WEIGHT,
    show_default=True
)
@click.option(
    "-q1",
    "--min-quality1",
    "min_quality1",
    help="Minimum quality of hyperedge in first cluster.",
    type=click.IntRange(0, 60),
    default=MAPQ1,
    show_default=True, 
)
@click.option(
    "-q2",
    "--min-quality2",
    "min_quality2",
    help="Minimum quality of hyperedge in second cluster.",
    type=click.IntRange(0, 60),
    default=MAPQ2,
    show_default=True,
)
@click.option(
    "-cm",
    "--cluster-method",
    help="Clustering method, louvain or leiden.",
    type=click.Choice(["louvain", "leiden"]),
    default=CLUSTER_METHOD,
    show_default=True,
)
@click.option(
    "-ms",
    "--min-scaffold-length",
    "min_scaffold_length",
    help="The minimum length of the output scaffolding.",
    type=float,
    default=MIN_SCAFFOLD_LENGTH,
    show_default=True
)
@click.option(
    "--enable-misassembly-remove",
    "enable_misassembly_remove",
    help="Correct allelic contig assignments after second round partition.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    "--is-recluster-contigs",
    "--recluster-contigs",
    is_flag=True,
    default=False,
    show_default=True,
    hidden=True
)
@click.option(
    "--disable-recluster-by-linkage",
    "disable_recluster_by_linkage",
    help="disable recluster contigs by linkage",
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    "--refine",
    help="Refine the allelic contig cluster into one group, only support for second partition of phasing mode",
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    "--collapsed-contigs",
    "collapsed_contigs",
    help="Path of collapsed contigs (three column tsv file, chrom coverage CN)",
    type=click.Path(exists=True),
    default=None,
    show_default=True,
    hidden=True,
)
@click.option(
    "--output-hg",
    "output_hg",
    is_flag=True,
    default=False,
    help="Output the hypergraph file.",
)
@click.option(
    "--threshold",
    metavar="FLOAT",
    help="Threshold of reweight.",
    type=float,
    default=0.01,
    show_default=True,
    hidden=True,
)
@click.option(
    "--max-round",
    "max_round",
    help="Maximize round of IRMM algorithms",
    metavar="INT",
    type=int,
    default=1,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=1,
    metavar='INT',
    show_default=True,
)
# @click.option(
#     '-cs',
#     '--chunksize',
#     help='Chunk size of edges',
#     type=float,
#     default=None,
#     metavar='Float',
#     show_default=True
# )
@click.option('--allelic-split-audit/--no-allelic-split-audit', default=True,
              show_default=True,
              help='Evaluate high-allelic-signal second-round groups and apply eligible splits.')
@click.option('--allelic-split-threshold', type=click.FloatRange(0, 1), default=0.30,
              show_default=True, help='Group minimizer proxy fraction triggering split audit.')
@click.option('--allelic-split-max-contigs', type=click.IntRange(min=2), default=1000,
              show_default=True, help='Maximum original contigs per binary audit candidate.')
@click.option('--collapsed-edge-factor', type=click.FloatRange(min=0, max=1, min_open=True),
              default=0.5, show_default=True,
              help='Second-round edge multiplier for PQS cn.info contigs with CN>1. '
                   'Use 1 to disable. Benefits vary by dataset; rescue evidence is unchanged.')
def hyperpartition(hypergraph, 
                    contigsizes, 
                    output,
                    pairs,
                    porec,
                    edge_length,
                    split_length,
                    contacts,
                    ultra_long,
                    ul_weight,
                    mode,
                    n,
                    fasta,
                    alleles_kmer_size,
                    alleles_window_size,
                    alleles_minimum_similarity,
                    alleles_diff_thres,
                    alleles_trim_length,
                    alleletable,
                    prunetable,
                    normalize,
                    allelic_factor,
                    cross_allelic_factor,
                    allelic_similarity,
                    min_allelic_overlap,
                    incremental,
                    kprune_norm_method,
                    count_re,
                    # ultra_complex,
                    merge_cluster,
                    first_cluster,
                    disable_merge_in_first,
                    disable_merge_use_allele,
                    allelic_positive_factor,
                    exclude_group_to_second,
                    exclude_group_from_first,
                    whitelist,
                    blacklist,
                    hcr_bed,
                    hcr_invert,
                    min_contacts,
                    min_length, 
                    resolution1,
                    resolution2,
                    init_resolution1,
                    init_resolution2,
                    min_weight,
                    min_cis_weight,
                    min_quality1,
                    min_quality2,
                    cluster_method,
                    min_scaffold_length,
                    enable_misassembly_remove,
                    is_recluster_contigs,
                    disable_recluster_by_linkage,
                    refine,
                    collapsed_contigs,
                    output_hg,
                    threshold, 
                    max_round, 
                    threads,
                    # chunksize
                    allelic_split_audit=True,
                    allelic_split_threshold=0.30,
                    allelic_split_max_contigs=1000,
                    collapsed_edge_factor=0.5,
                    contact_only_first_round=False,
                    second_round_blacklist=None,
                    ):
    """
    Separate contigs into groups based on hypergraph (a: hp).

        Hypergraph : Path of the hypergraph.

        Contig_sizes : Path of contig sizes.

        Output : Path of output clusters.

    """
    import msgspec 
    import re
    from .hypergraph import HyperExtractor, Extractor
    from .hyperpartition import HyperPartition
    from .algorithms.hypergraph import HyperEdges, merge_hyperedges, numpy_dec_hook
    from .utilities import (
        read_chrom_sizes,
        needs_cache_rebuild,
        binnify,
        determine_split_length,
    )
    
    assert not all([porec, pairs]), "confilct parameters, only support one type data"
    second_round_blacklist_set = None
    if second_round_blacklist:
        with open(second_round_blacklist) as _sbl:
            second_round_blacklist_set = {
                line.strip().split()[0] for line in _sbl if line.strip()
            }
        if collapsed_edge_factor != 1.0:
            logger.info(
                "Second-round CN edge downweighting is disabled (factor=1.0) because "
                "collapsed contigs are excluded from second-round partitioning."
            )
            collapsed_edge_factor = 1.0
    # Read metadata only: never rewrite PQS or downweight rescue incidence.
    from .pqs import PQS
    copy_numbers = (PQS(path=hypergraph)._load_cn_info()
                    if collapsed_edge_factor != 1 and Path(hypergraph).is_dir() else {})
    logger.info("Second-round collapsed edge factor=%s; %d CN>1 contigs.",
                collapsed_edge_factor, sum(cn > 1 for cn in copy_numbers.values()))


    try:
        allelic_positive_factor = float(allelic_positive_factor)
    except ValueError:
        allelic_positive_factor = allelic_positive_factor

    if first_cluster:
        if allelic_positive_factor != 1.0:
            logger.info(
                "Setting `-apf` to 1.0 because a first-cluster table was provided."
            )
        allelic_positive_factor = 1.0

    if edge_length != "None" and edge_length is not None and edge_length != "none" and edge_length != "0":
        if isinstance(edge_length, str):
            edge_length = humanized2numeric(edge_length)
        else:
            edge_length = edge_length
    else:
        edge_length = 0

    if min_quality1 > min_quality2 and mode == "phasing":
        logger.warning(f"min_quality1 {min_quality1} is greater than min_quality2 {min_quality2}, which may cause some contacts that can be used in second round cluster but not in first round cluster.")
        min_quality1 = min_quality2


    ultra_complex = None
    # mode = "basal" if mode == "haploid" else mode 
    n = re.split(":|x|\|", n) if n else None
   
    mode = None if mode == "None" else mode
    
    if mode == "phasing" and n is not None:
        if len(n) == 1 and incremental is False:
            if alleletable is None and prunetable is None:
                mode = "haploid"
            else:
                mode = "basal_withprune"
                logger.info(f"Mode was set to `phasing` mode, but the group number of second cluster was not be specified, set the mode to {mode}")
            
    if mode == "basal":
        incremental = False
        logger.info("Running hyperpartition with `basal(haploid)` mode.")
        if alleletable or prunetable:
            logger.warning("allelic information will not be used in basal mode")
            alleletable = None
            prunetable = None  
    elif mode == "phasing":
        incremental = True 
        # assert alleletable or prunetable or fasta,\
        #     "phasing mode must add `--fasta` or `-pt` or `-at` param"
        logger.info("Running hyperpartition with `phasing` mode.")
        if alleletable is None and prunetable is None and fasta is None:
            logger.warning("allelic information will not be used in phasing mode, because the `--fasta` or `-pt` or `-at` param not be added")

    elif mode == "basal_withprune":
        incremental = False
        assert alleletable or prunetable or fasta, \
            "basal_withprune modemust add `-pt` or `-at` param"
        logger.info("Running hyperpartition with `basal_withprune` mode.")
    else:
        incremental = incremental 
        if incremental is False: 
            if (alleletable is not None or prunetable is not None):
                if n:
                    if len(n) >= 2:
                        logger.info(f"You have specified two group numbers of `{':'.join(n)}`, "
                                    "the mode was set to `phasing` to run two-layer cluster.")
                        incremental = True
                    else:
                        logger.warning("Mode not be specified, running `basal_withprune` mode, "
                                "if you want to phase the diploid or polyploid, please "
                                "set the mode to `phasing`, or add `-inc` parameter.")
                else:
                    logger.warning("Mode not be specified, running basal_withprune mode, "
                                "if you want to phase the diploid or polyploid, please "
                                "set the mode to `phasing`, or add `-inc` parameter.")
            else:
                logger.warning("Mode not be specified, running `basal(haploid)` mode")
        else:
            logger.info("`-inc` be specified, will run in `phasing` mode")

    if count_re:
        kprune_norm_method = "re"
    if kprune_norm_method == "auto":
        if pairs:
            kprune_norm_method = "cis"
        elif porec:
            kprune_norm_method = "cis"
        else:
            kprune_norm_method = "cis"
    
    if n is not None:
        # n = re.split(":|x|\|", n) 
        if len(n) <= 1 and incremental is True:
            logger.warning("Second round partition will not be run, if you want to run second round partition the `-inc` parameters must be added")
    else:
        n = [None, None]

    if (n[0] is None or n[0] == '0') and resolution1 < 0:
        if init_resolution1 != INIT_RESOLUTION_1:
            resolution1 = init_resolution1
        else:
            logger.info(f"The group number of first cluster was not be specified, set the resolution1 from {resolution1} to 1.0.")
            resolution1 = 1.0 

    if (len(n) == 2):
        if (n[1] is None or n[1] == '0') and resolution2 < 0:
            if init_resolution2 != INIT_RESOLUTION_2:
                resolution2 = init_resolution2
            else:
                logger.info(f"The group number of second cluster was not be specified, set the resolution2 from {resolution2} to 1.0.")
                resolution2 = 1.0
        

    for i, v in enumerate(n):
        if v:
            if i == 1:
                try:
                    n[i] = int(v)
                except ValueError:
                    if Path(n[i]).exists():
                        logger.info(f"Load 2nd group number list f`{n[i]}`")
                        tmp_df = pd.read_csv(n[i], sep='\s+', header=None, index_col=None)

                        n[i] = tmp_df.to_dict()[1]

                    else:
                        assert ValueError, "n2 must be a int or a exists file"
            else:
                n[i] = int(v)
        else:
            n[i] = 0

    contigsizes = read_chrom_sizes(contigsizes)
    if contigsizes.empty:
        logger.error("The contigsizes file is empty. please input correct file")
    prefix = Path(hypergraph).stem

    contigs = contigsizes.index.values.tolist()
    contigs = list(map(str, contigs))

    contig_idx = defaultdict(None, dict(zip(contigs, range(len(contigs)))))
    if edge_length:
        hypergraph_path = f"{prefix}.q{min_quality1}.e{to_humanized2(edge_length)}.hg"
    else:
        hypergraph_path = f"{prefix}.q{min_quality1}.hg"

    if split_length.lower() == "auto":
        split_length = determine_split_length(contigsizes)
    elif split_length.lower() in ["none", "no", "null"]:
        logger.info(f"The `--split-length` parameter was set to None, will not split contigs.")
        split_length = None
    elif isinstance(split_length, str):
        if split_length.isdigit():
            split_length = int(split_length)
            logger.info(f"The `--split-length` parameter was set to {split_length}.")
        else:
            try:
                split_length = humanized2numeric(split_length)
                logger.info(f"The `--split-length` parameter was set to {to_humanized2(split_length)}.")
            except ValueError:
                logger.warning(f"Split length `{split_length}` is not a valid integer, "
                                "will try to determine the split length automatically.")
                split_length = determine_split_length(contigsizes, split_length)
        
    if split_length:
        split_contigsizes = binnify(chromsizes=contigsizes['length'], binsize=split_length, trim_length=alleles_trim_length)
        split_contig_boundarys = split_contigsizes.reset_index().groupby('chrom')['index'].apply(lambda x: x.min()) 
        split_contig_boundarys = split_contig_boundarys.to_dict()
        split_contigsizes['chrom'] = split_contigsizes.reset_index().apply(
            lambda x: f"{x['chrom']}|{int(x['start'])}_{int(x['end'])}", axis=1)
        split_contigsizes['length'] = split_contigsizes['end'] - split_contigsizes['start']

        split_contigsizes.drop(['start', 'end'], axis=1, inplace=True)

        split_contigsizes.set_index('chrom', inplace=True)
        contigsizes = split_contigsizes
        contigs = list(split_contigsizes.index.values)
        contig_idx = defaultdict(None, dict(zip(contigs, range(len(contigs)))))
        alleles_trim_length = 0
        split = True
    else:
        split_contig_boundarys = None
        split = False

    if porec:
        if needs_cache_rebuild(hypergraph_path, hcr_bed, hypergraph):
            logger.info(f"Load raw hypergraph from porec table `{hypergraph}`")
            
            he = HyperExtractor(hypergraph, contig_idx, contigsizes.to_dict()['length'], 
                                min_quality=min_quality1, hcr_bed=hcr_bed, edge_length=edge_length, 
                                split_length=split_length, split_contig_boundarys=split_contig_boundarys,
                                hcr_invert=hcr_invert, threads=threads)
            if output_hg:
                he.save(hypergraph_path)
            hypergraph = he.edges
        else:
            if hcr_bed:
                logger.warning(f"Load raw hypergraph from existed file of `{hypergraph_path}`, if the {hcr_bed} changed, you should remove this existing hg.")
            else:
                logger.warning(f"Load raw hypergraph from existed file of `{hypergraph_path}`.")
            hypergraph = msgspec.msgpack.decode(open(hypergraph_path, 'rb').read(), 
                                                type=HyperEdges, dec_hook=numpy_dec_hook)

    elif pairs:
        if needs_cache_rebuild(hypergraph_path, hcr_bed, hypergraph):
            logger.info(f"Load raw hypergraph from pairs file `{hypergraph}`")
            he = Extractor(hypergraph, contig_idx, contigsizes.to_dict()['length'], 
                           min_quality=min_quality1, hcr_bed=hcr_bed, edge_length=edge_length,
                           split_length=split_length, split_contig_boundarys=split_contig_boundarys,
                           hcr_invert=hcr_invert, threads=threads)
            if output_hg:
                he.save(hypergraph_path)
            hypergraph = he.edges
        else:
            logger.warning(f"Load raw hypergraph from exists file of `{hypergraph_path}`, if the input pairs changed, you should remove this existing hg.")
            hypergraph = msgspec.msgpack.decode(open(hypergraph_path, 'rb').read(), 
                                                type=HyperEdges, dec_hook=numpy_dec_hook)
        
        
    else:
        logger.info(f"Load raw hypergraph from `{hypergraph}")
        try:
            hypergraph = msgspec.msgpack.decode(open(hypergraph, 'rb').read(), 
                                                type=HyperEdges, dec_hook=numpy_dec_hook)
        except msgspec.ValidationError:
            raise msgspec.ValidationError(f"`{hypergraph}` is not the hypergraph. Please input correct hypergraph format")
            
    if ultra_long and ul_weight:
        logger.info("Load raw hypergraph from ultra-long hypergraph: `{ultra_long}`")
        try:
            ultra_long_hypergraph = msgspec.msgpack.decode(open(ultra_long, 'rb').read(), type=HyperEdges)
        except msgspec.ValidationError:
            raise msgspec.ValidationError(f"`{ultra_long}` is not the hypergraph. Please input correct hypergraph format")
        
        HE_list = [hypergraph]
        for i in range(ul_weight):
            HE_list.append(ultra_long_hypergraph)
   
        hypergraph = merge_hyperedges(HE_list)
    
    hypergraph.to_numpy()
    

    if whitelist:
        whitelist_file = whitelist 
        whitelist = [i.strip().split()[0] for i in open(whitelist) if i.strip()]
        logger.info(f"Only `{len(whitelist)}` contigs will be load to cluster, which specified in `{whitelist_file}`.")
    if blacklist:
        blacklist_file = blacklist
        blacklist = [i.strip().split()[0] for i in open(blacklist) if i.strip()]

        logger.info(f"`{len(blacklist)}` contigs will be removed to cluster, which specified in `{blacklist_file}`..")

    if collapsed_contigs:
        collapsed_contigs_file = collapsed_contigs
        collapsed_contigs_df = pd.read_csv(collapsed_contigs_file, sep='\t', header=None)
        
        try:
            max_cn = n[1] - 1
        except IndexError:
            max_cn = 3

        collapsed_contigs_df = collapsed_contigs_df[collapsed_contigs_df[2] < (max_cn + 0.5)]
        collapsed_contigs_df.reset_index(drop=True, inplace=True)
        
        logger.info(f"`{len(collapsed_contigs_df)}` collapsed contigs will be removed to cluster, which specified in `{collapsed_contigs_file}`..")
        if whitelist:
            collapsed_contigs_df = collapsed_contigs_df[collapsed_contigs_df[0].isin(whitelist)]
        if blacklist:
            collapsed_contigs_df = collapsed_contigs_df[~collapsed_contigs_df[0].isin(blacklist)]
    else: 
        collapsed_contigs_df = None


    if merge_cluster:
        assert n[0] != 0, "parameter `k` must add to run merge cluster"
        logger.info("Only run the algorithm of clusters merging.")
        _merge_cluster = ClusterTable(merge_cluster)
        if whitelist:
            whitelist = list(set(whitelist) & set(_merge_cluster.contigs))
        else:
            whitelist = _merge_cluster.contigs


    assert whitelist is None or blacklist is None, \
        "Only support one list of whitelist or blacklist"
    
    if exclude_group_to_second:
        exclude_group_to_second = exclude_group_to_second.split(",")
        try:
            exclude_group_to_second = list(map(int, exclude_group_to_second))
        except ValueError:
            logger.warning("The exclude groups must be several numbers with comma seperated")

    if exclude_group_from_first:
        exclude_group_from_first = exclude_group_from_first.split(",")
        try:
            exclude_group_from_first = list(map(int, exclude_group_from_first))
        except ValueError:
            logger.warning("The exclude groups must be several numbers with comma seperated")

    if alleletable:
        if prunetable:
            logger.warning("The allele table will not be used, becauese prunetable parameter added.")

    if incremental is False and first_cluster is not None:
        logger.warning("First cluster only support for incremental method, will be not used.")
    
    if not prunetable and not alleletable and not fasta:
        logger.info("Not implement the allelic and cross-allelic reweight algorithm, because no allelic information or fasta provided.")
    
    is_remove_misassembly = enable_misassembly_remove
    mapq_filter_1_to_2 = True if first_cluster else False
    hp = HyperPartition(hypergraph, 
                            contigsizes,
                            None,
                            ul_weight,
                            n,
                            fasta,
                            alleles_kmer_size,
                            alleles_window_size,
                            alleles_minimum_similarity,
                            alleles_diff_thres,
                            alleles_trim_length,
                            alleletable,
                            prunetable,
                            normalize,
                            split,
                            contacts,
                            kprune_norm_method,
                            count_re,
                            allelic_factor,
                            cross_allelic_factor,
                            allelic_similarity,
                            min_allelic_overlap,
                            ultra_complex,
                            disable_merge_in_first,
                            False if disable_merge_use_allele else True,
                            allelic_positive_factor,
                            exclude_group_to_second,
                            exclude_group_from_first,
                            whitelist,
                            blacklist,
                            min_contacts,
                            min_length,
                            resolution1, 
                            resolution2,
                            init_resolution1,
                            init_resolution2,
                            min_weight,
                            min_cis_weight,
                            cluster_method,
                            min_quality1,
                            min_quality2,
                            mapq_filter_1_to_2,
                            min_scaffold_length,
                            is_remove_misassembly,
                            is_recluster_contigs,
                            disable_recluster_by_linkage,
                            refine,
                            collapsed_contigs_df,
                            threshold, 
                            max_round, 
                            threads,
                            pairwise_filter_projection=(
                                porec and POREC_PAIRWISE_FILTER_PROJECTION
                            ),
                            allelic_split_audit=allelic_split_audit,
                            allelic_split_threshold=allelic_split_threshold,
                            allelic_split_max_contigs=allelic_split_max_contigs,
                            collapsed_edge_factor=collapsed_edge_factor,
                            copy_numbers=copy_numbers,
                            contact_only_first_round=contact_only_first_round,
                            second_round_blacklist=second_round_blacklist_set,
                            )
    
  
    if incremental:
        if first_cluster and op.exists(first_cluster):
            first_cluster = ClusterTable(first_cluster)
            if n[0] != len(first_cluster.groups) and n[0]:
                logger.warning("The group number of first cluster is conflicted with the specified group number specified in `-n`.")
            
            if split:
                from collections import OrderedDict
                
                orig_to_grp = {}
                for grp, c_list in first_cluster.data.items():
                    for c in c_list:
                        orig_to_grp[c] = grp
                
                new_data = OrderedDict()
                for split_contig in contigs:
                    orig_contig = split_contig.rsplit("|", 1)[0]
                    if orig_contig in orig_to_grp:
                        grp = orig_to_grp[orig_contig]
                        if grp not in new_data:
                            new_data[grp] = []
                        new_data[grp].append(split_contig)
                
                first_cluster.data = new_data
        else:
            first_cluster = None 
        
        if merge_cluster:
            logger.error("Imcomplete function of merge cluster in phasing mode.")
            sys.exit(-1)
            hp.phased_merge_cluster(_merge_cluster)
        else:
            hp.incremental_partition(n, first_cluster)
            hp.to_cluster(output)
    else:
        if merge_cluster:
            groups = list(_merge_cluster.data.values())
            hp.merge_cluster(groups)
            if split_length:
                hp.to_cluster(output, merge=False)
            else:
                hp.to_cluster(output)
        else:
            if mode == "basal_withprune":
                is_kprune = True
            else:
                is_kprune = False
            hp.single_partition(int(n[0]), is_kprune=is_kprune)
            hp.to_cluster(output)
    

@cli.command(cls=RichCommand, hidden=True, epilog=__epilog__, no_args_is_help=True)
@click.option(
    "-f",
    '-gfa',
    "--gfa",
    metavar="GFA",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    "--main-peak",
    "main_peak",
    help="Main peak value of coverage/contacts depth. If specified, skip peak fitting.",
    type=float,
    default=None,
    show_default=True,
)
@click.option(
    "-n",
    "--ploidy",
    help="Optional ploidy cap for flow-promoted / bubble-exempted bridges.",
    type=click.IntRange(min=1),
    default=None,
    show_default=True,
)
@click.option(
    "--calibrate-cn/--no-calibrate-cn",
    default=True,
    show_default=True,
    help="Apply GFA bubble/flow copy-number calibration.",
)
def gfa2depth(gfa, main_peak, ploidy, calibrate_cn):
    from .collapse import CollapseFromGfa
    cfg = CollapseFromGfa(
        gfa, peak_value=main_peak, ploidy=ploidy, calibrate_cn=calibrate_cn
    )
    cfg.run()


@cli.group(cls=CommandGroup, epilog=__epilog__, no_args_is_help=True, short_help="Collapsed contigs rescue. (nightly)")
@click.pass_context
def collapse(ctx):
    pass 

@collapse.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help="Identify collapsed contigs from GFA file")
@click.argument(
    "gfa",
    metavar="GFA",
    type=click.Path(exists=True)
)
@click.option(
    "--chimeric-bed",
    help="The bed file of chimeric contigs.",
    type=click.Path(exists=True),
    show_default=True,
    default=None,
)
@click.option(
    "--main-peak",
    "main_peak",
    help="Main peak value of coverage/contacts depth. If specified, skip peak fitting.",
    type=float,
    default=None,
    show_default=True,
)
@click.option(
    "-n",
    "--ploidy",
    help="Optional ploidy cap for flow-promoted / bubble-exempted bridges.",
    type=click.IntRange(min=1),
    default=None,
    show_default=True,
)
@click.option(
    "--calibrate-cn/--no-calibrate-cn",
    default=True,
    show_default=True,
    help="Apply GFA bubble/flow copy-number calibration.",
)
@single_threaded_numeric_libraries()
def from_gfa(gfa, chimeric_bed, main_peak, ploidy, calibrate_cn):
    from .collapse import CollapseFromGfa
    from .gfa import Gfa 
    if chimeric_bed:
        g = Gfa(gfa)
        g.apply_chimeric_bed(chimeric_bed)
        with open("tmp.break.gfa", "w") as f:
            g.write(f)
        gfa = "tmp.break.gfa"
    cfg = CollapseFromGfa(
        gfa, peak_value=main_peak, ploidy=ploidy, calibrate_cn=calibrate_cn
    )
    cfg.run()

    if chimeric_bed:
        if Path("tmp.break.gfa").exists():
            Path("tmp.break.gfa").unlink()
            

@collapse.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help="Identify collapsed contigs from depth file")
@click.argument(
    "depth",
    metavar="Depth",
    type=click.Path(exists=True)
)
@click.option(
    '-cb',
    '--cn-offset',
    help="Copy number offset of collapsed contigs, default to 0.25, which means the contigs with copy number more than 1.75 will be considered as collapsed contigs in diploid genome.",
    metavar="FLOAT",
    type=float,
    default=0.0,
    show_default=True
)
@click.option(
    "--main-peak",
    "main_peak",
    help="Main peak value of coverage/contacts depth. If specified, skip peak fitting.",
    type=float,
    default=None,
    show_default=True,
)
def from_depth(depth, cn_offset, main_peak):
    """
    Depth file should be four columns bedgraph file, chrom start end depth.

    Usage:  
        ```shell
        cphasing-rs paf2depth  -w 5000 -s 1000  input.paf.gz draft.asm.contigsizes -o output.depth
        cphasing collapse from-depth output.depth
        ```

    """
    from .collapse import CollapseFromDepth
    cfd = CollapseFromDepth(depth, cn_offset=cn_offset, peak_value=main_peak)
    cfd.run()


@collapse.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help="Rescue collapsed contigs to a clusterfile, which before scaffolding")
@click.argument(
    "hypergraph",
    metavar="HyperGraph",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="ContigSizes",
    type=click.Path(exists=True),
)
@click.argument(
    "clustertable",
    metavar="ClusterTable",
    type=click.Path(exists=True),
)
@click.argument(
    "collapsed_contigs",
    metavar="Collapsed_Contigs_Table",
    type=click.Path(exists=True),
)
@click.option(
    '-prs',
    '--pairs',
    '--hic',
    help="""
    construct common graph from 4DN pairs file. 
    Phasing by Hi-C data, should add this parameter.
    """,
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    '-pct',
    '--porec',
    help="""
    construct hypergraph from porec table. 
    Input porec table, should add this parameter.
    """,
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    "-n",
    "--ploidy",
    help="ploidy level of genome.",
    metavar="INT",
    default=2,
    type=int
)
@click.option(
    "-q",
    "--min-quality",
    "min_quality",
    help="Minimum quality of hyperedge.",
    type=click.IntRange(0, 60),
    default=MAPQ2,
    show_default=True, 
)
@click.option(
    "-at",
    "--alleletable",
    metavar="PATH",
    help="""
    Path to allele table that is generated from `alleles`. 
    [default: None]
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True),
)
@click.option(
    "-as",
    "--allelic-similarity",
    "allelic_similarity",
    metavar="FLOAT",
    help="The similarity of allelic, which used to merge clusters",
    default=0.85,
    type=click.FloatRange(0.0, 1.0),
    show_default=True
)
@click.option(
    "-mc",
    "--min-contacts",
    "min_contacts",
    help="Minimum contacts of contigs",
    metavar="INT",
    type=int,
    default=5,
    show_default=True
)
@click.option(
    "-mw",
    "--min-weight",
    "min_weight",
    help="Minimum weight of graph",
    type=float,
    default=MIN_WEIGHT,
    show_default=True
)
@click.option(
    "-mcw",
    "--min-cis-weight",
    "min_cis_weight",
    help="Minimum conitg's cis weight of graph",
    type=float,
    default=MIN_CIS_WEIGHT,
    show_default=True
)
@click.option(
    '--only-rescue-unplaced',
    help="Only rescue the collapsed contigs that are unplaced in cluster table.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    "--joint-rescue/--no-joint-rescue",
    default=True,
    show_default=True,
    help="Jointly group candidate blocks and resolve copy competition before writing "
         "clusters. Supports native concat PQS or Hi-C pairs PQS; --no-joint-rescue keeps legacy assignments.",
)
@click.option(
    "--joint-rescue-evidence",
    type=click.Path(exists=True, file_okay=False, resolve_path=True),
    default=None,
    help="Reuse a verified joint-rescue contact cache instead of rebuilding it.",
)
@click.option(
    "--rescue-reassign/--no-rescue-reassign",
    default=True,
    show_default=True,
    help="Correct existing cross-chromosome assignments using fixed anchors and source "
         "contact windows. With ambiguous haplotype support, place one best-supported copy. "
         "Inactive with --no-joint-rescue or --only-rescue-unplaced.",
)
@click.option(
    "--joint-rescue-max-groups",
    type=click.IntRange(min=0),
    default=0,
    show_default=True,
    help="Maximum groups per chromosome family after joint rescue; 0 leaves the group count "
         "automatic. Independent of the --ploidy CN filter. At the cap, retain candidate "
         "copies in their proposal groups.",
)
@click.option(
    '--disable-conflict-check',
    help="Disable the conflict check of rescued contigs, which may cause more contigs be rescued but also may cause more mis-rescue.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    "--use-cn",
    is_flag=True,
    default=False,
    help="Use optional PQS/cn.info copy numbers for collapsed rescue without "
         "rescaling hypergraph signal.",
)
@click.option(
    '-cb',
    '--cn-offset',
    help="Copy number offset of collapsed contigs, default to 0.25, which means the contigs with copy number more than 1.75 will be considered as collapsed contigs in diploid genome.",
    metavar="FLOAT",
    type=float,
    default=0,
    show_default=True
)
@click.option(
    "--first-clusters",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Optional first-round cluster table providing chromosome-family priors for "
         "unplaced collapsed contigs during pre-rescue.",
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=click.IntRange(min=1),
    default=1,
    metavar='INT',
    show_default=True,
)
def rescue(hypergraph, contigsizes, clustertable, 
                    collapsed_contigs, pairs, porec, ploidy,
                    min_quality, alleletable, allelic_similarity,
                    min_contacts, min_weight, min_cis_weight, 
                    only_rescue_unplaced, disable_conflict_check,
                    use_cn, cn_offset, threads, joint_rescue=True, joint_rescue_evidence=None,
                    joint_rescue_max_groups=0, rescue_reassign=True, first_clusters=None):
    """

    """
    import msgspec
    from .collapse import (
        CollapsedRescue, prepare_evidence, prepare_evidence_and_hypergraph,
        reassign_placements, validate_group_limit, validate_groups,
    )
    from .core import AlleleTable, ClusterTable 
    from .algorithms.hypergraph import HyperEdges, HyperGraph, numpy_dec_hook
    from .hypergraph import HyperExtractor, Extractor
    from .pqs import PQS
    from .utilities import read_chrom_sizes, needs_cache_rebuild
    source_contacts = hypergraph
    if joint_rescue_evidence and not joint_rescue:
        raise click.UsageError("--joint-rescue-evidence cannot be used with --no-joint-rescue")
    if joint_rescue_max_groups and not joint_rescue:
        raise click.UsageError("--joint-rescue-max-groups cannot be used with --no-joint-rescue")
    if joint_rescue and bool(porec) == bool(pairs):
        raise click.UsageError(
            "Joint rescue requires native concat PQS with --porec or Hi-C pairs PQS with --pairs. "
            "Choose one input flag; use --no-joint-rescue for .hg input."
        )
    contigsizes = read_chrom_sizes(contigsizes)
    if contigsizes.empty:
        logger.error("The contigsizes file is empty. please input correct file")
    
    contigs = contigsizes.index.values.tolist()
    contigs = list(map(str, contigs))

    contig_idx = defaultdict(None, dict(zip(contigs, range(len(contigs)))))

    hypergraph_path = f"{Path(hypergraph).stem}.q{min_quality}.hg"
    rebuild_hypergraph = needs_cache_rebuild(hypergraph_path, hypergraph) if porec or pairs else False
    rescue_edges = None
    joint_evidence = None
    if joint_rescue:
        joint_clusters = ClusterTable(clustertable)
        try:
            validate_groups(joint_clusters.data, contigsizes["length"].to_dict())
            validate_group_limit(joint_clusters.data, joint_rescue_max_groups)
            if rebuild_hypergraph:
                joint_evidence, rescue_edges = prepare_evidence_and_hypergraph(
                    hypergraph, contigsizes["length"].to_dict(), alleletable,
                    "collapsed.rescue.joint", contig_idx, min_quality=min_quality,
                    threads=threads, cache=joint_rescue_evidence, persist=False,
                )
            else:
                joint_evidence = prepare_evidence(
                    hypergraph, contigsizes["length"].to_dict(), alleletable,
                    "collapsed.rescue.joint", cache=joint_rescue_evidence, persist=False,
                )
        except (ValueError, OSError, KeyError) as exc:
            raise click.ClickException(str(exc)) from exc

    cn_info = Path(hypergraph) / "cn.info"
    copy_numbers = PQS(path=hypergraph)._load_cn_info() if use_cn else {}
    if porec:
        if rescue_edges is not None:
            hypergraph = rescue_edges
        elif rebuild_hypergraph:
            logger.info(f"Load raw hypergraph from porec table `{hypergraph}`")
            
            he = HyperExtractor(hypergraph, contig_idx, contigsizes.to_dict()['length'], 
                                min_quality=min_quality, threads=threads)
            hypergraph = he.edges
        else:
            hypergraph = msgspec.msgpack.decode(open(hypergraph_path, 'rb').read(), 
                                                type=HyperEdges, dec_hook=numpy_dec_hook)

    elif pairs:
        if rescue_edges is not None:
            hypergraph = rescue_edges
        elif rebuild_hypergraph:
            logger.info(f"Load raw hypergraph from pairs file `{hypergraph}`")
            he = Extractor(hypergraph, contig_idx, contigsizes.to_dict()['length'], 
                           min_quality=min_quality, threads=threads)
            hypergraph = he.edges
        else:
            logger.warning(f"Load raw hypergraph from exists file of `{hypergraph_path}`, if the input pairs changed, you should remove this existing hg.")
            hypergraph = msgspec.msgpack.decode(open(hypergraph_path, 'rb').read(), 
                                                type=HyperEdges, dec_hook=numpy_dec_hook)
        
        
    else:
        logger.info(f"Load raw hypergraph from `{hypergraph}")
        try:
            hypergraph = msgspec.msgpack.decode(open(hypergraph, 'rb').read(), 
                                                type=HyperEdges, dec_hook=numpy_dec_hook)
        except msgspec.ValidationError:
            raise msgspec.ValidationError(f"`{hypergraph}` is not the hypergraph. Please input correct hypergraph format")
    
    hypergraph.to_numpy()
    hypergraph = HyperGraph(hypergraph, min_quality=min_quality)
    if alleletable is None:
        at = None 
    else:
        at = AlleleTable(alleletable, sort=False, fmt="allele2")
    ct = ClusterTable(clustertable)
    

    collapsed_contigs = pd.read_csv(collapsed_contigs, sep='\t', index_col=0, header=None,
                                        names=["contig", "depth", "CN"])
    collapsed_contigs['CN'] = pd.to_numeric(collapsed_contigs['CN'], errors='coerce')
    if copy_numbers:
        collapsed_contigs['CN'] = [
            copy_numbers.get(contig, cn)
            for contig, cn in collapsed_contigs['CN'].items()
        ]
        logger.info(
            "Loaded copy numbers for %d collapsed contig(s) from %s.",
            sum(contig in copy_numbers for contig in collapsed_contigs.index),
            cn_info,
        )
    
    collapsed_contigs['CN'] = round(collapsed_contigs['CN'] - cn_offset, 0)
    
    collapsed_contigs = collapsed_contigs[collapsed_contigs["CN"] <= ploidy]

    reassignment = None
    if joint_rescue and rescue_reassign and not only_rescue_unplaced:
        try:
            reassignment = reassign_placements(
                ct.data, joint_evidence, collapsed_contigs["CN"].to_dict(),
                source_contacts, "collapsed.rescue.reassignment", threads=threads,
            )
            ct.data = reassignment.groups
        except (ValueError, RuntimeError, OSError, KeyError) as exc:
            raise click.ClickException(str(exc)) from exc

    cr = CollapsedRescue(
        HG=hypergraph,
        clustertable=ct,    
        alleletable=at,
        contigsizes=contigsizes,
        collapsed_contigs=collapsed_contigs,
        allelic_similarity=allelic_similarity,
        min_contacts=min_contacts,
        min_weight=min_weight,
        min_cis_weight=min_cis_weight,
        only_unplaced_rescue=only_rescue_unplaced,
        disable_conflict_check=disable_conflict_check,
        threads=threads,
        joint_evidence=joint_evidence,
        joint_max_groups=joint_rescue_max_groups,
        fixed_assignments=reassignment.fixed_assignments if reassignment else None,
        first_clusters=first_clusters,
    )
    cr.filter_hypergraph()
    try:
        cr.rescue()
        if reassignment:
            reassignment.verify_final(ct.data)
    except (ValueError, RuntimeError) as exc:
        if not joint_rescue:
            raise
        raise click.ClickException(str(exc)) from exc

@collapse.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help="Process the pairs.gz or pairs.pqs file for collapsed contigs")
@click.argument(
    "pairs",
    metavar="Pairs",
    type=click.Path(exists=True)
)
@click.argument(
    "collapsed_contigs",
    metavar="Collapsed_Contigs_Table",
    type=click.Path(exists=True),
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    help="Output path of the collapsed contigs.",
    default="-",
)
def pairs_dup(pairs, collapsed_contigs, output):
    Path("logs").mkdir(exist_ok=True)
    cmd = ["cphasing-rs", "pairs-dup", str(pairs), str(collapsed_contigs), "-o", str(output)]

    flag = run_cmd(cmd, log=f"logs/pairs_dup.log")
    assert flag == 0, "Failed to run `cphasing-rs pairs-dup`"


@cli.command(cls=RichCommand, hidden=True, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "hypergraph",
    metavar="HyperGraph",
    type=click.Path(exists=True)
)
@click.argument(
    "fasta",
    metavar="Fasta",
    type=click.Path(exists=True),
)
@click.argument(
    "agp_file",
    metavar="AGP",
    type=click.Path(exists=True),
)
@click.argument(
    "collapsed_contigs",
    metavar="Collapsed_Contigs_Table",
    type=click.Path(exists=True),
)
@click.option(
    "-n",
    "--ploidy",
    help="ploidy level of genome.",
    metavar="INT",
    default=2,
    type=int
)
@click.option(
    "-at",
    "--alleletable",
    metavar="PATH",
    help="""
    Path to allele table that is generated from `alleles`. 
        Skip when prunetable parameter added. [default: None]
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True),
)
@click.option(
    "-c",
    "-s",
    "-sc",
    "--split-contacts",
    "split_contacts",
    metavar="SPLIT_CONTACTS",
    help="Split contacts from `cphasing-rs pairs2clm`, used for contact-based scaffold ordering.",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    "-as",
    "--allelic-similarity",
    "allelic_similarity",
    metavar="FLOAT",
    help="The similarity of allelic, which used to merge clusters",
    default=0.85,
    type=click.FloatRange(0.0, 1.0),
    show_default=True
)
def collapsed_rescue2(hypergraph, fasta, agp_file, 
                    collapsed_contigs, ploidy,
                    alleletable, split_contacts, allelic_similarity):
    import msgspec
    from .agp import import_agp
    from .collapse import CollapsedRescue2
    from .core import AlleleTable, ClusterTable 
    from .algorithms.hypergraph import HyperEdges, HyperGraph
    from .utilities import read_chrom_sizes
    hyperedge = msgspec.msgpack.decode(open(hypergraph, 'rb').read(), type=HyperEdges)
    hyperedge.to_numpy()
    hypergraph = HyperGraph(hyperedge, min_quality=2)
    
    at = AlleleTable(alleletable, sort=False, fmt="allele2")
    
    
    collapsed_contigs = pd.read_csv(collapsed_contigs, sep='\t', index_col=0, header=None,
                                        names=["contig", "depth", "CN"])

    collapsed_contigs = collapsed_contigs[collapsed_contigs["CN"] <= (ploidy)]

    cr = CollapsedRescue2(
        HG=hypergraph,
        agp=agp_file,    
        fasta=fasta,
        alleletable=at,
        split_contacts=split_contacts,
        collapsed_contigs=collapsed_contigs,
        allelic_similarity=allelic_similarity,
    )

    cr.run()

@collapse.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "fasta",
    metavar="Fasta",
    type=click.Path(exists=True),
)
@click.argument(
    "collapsed_list",
    metavar="Collapsed_List",
    type=click.Path(exists=True),
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    help="Output path of the duplicated fasta.",
    default=sys.stdout,
    type=click.File('w', encoding='utf-8'),
    show_default=True
)
def fasta_dup(fasta, collapsed_list, output):
    """
    Duplicate the collapsed contigs in fasta file.

        Fasta: Path of the collapsed contigs fasta file.

        Collapsed_List: Path of the collapsed contigs list file.
    """
    from .collapse import fasta_dup
    fasta_dup(fasta, collapsed_list, output)
    

@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "clustertable",
    metavar="ClusterTable",
    type=click.Path(exists=True),
)
@click.argument(
    "count_re", 
    metavar="Count_RE",
    type=click.Path(exists=True),
)
@click.option(
    "-c",
    "-clm",
    "--clm",
    "clm",
    metavar="CLM",
    help="Input clm file from `cphasing-rs pairs2clm`.",
    default=None,
    show_default=True,
    type=click.Path(exists=True),
)
@click.option(
    "-s",
    "-sc",
    "--split-contacts",
    "split_contacts",
    metavar="SPLIT_CONTACTS",
    help="Split contacts from `cphasing-rs pairs2clm`; required by precision, fast, haphic, and haphic_fast.",
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    "--gfa",
    "gfa_file",
    metavar="GFA",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Contract unambiguous GFA blocks before contact-based scaffolding.",
)
@click.option(
    "--gfa-min-contact-count",
    type=click.IntRange(min=0),
    default=5,
    show_default=True,
    help="Minimum split-contact count required to contract a GFA link.",
)
@click.option(
    "--gfa-chimeric-bed",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Corrected-contig BED used to update GFA segment names before contraction.",
)
@click.option(
    "--gfa-min-best-buddy",
    type=click.FloatRange(min=0.0),
    default=1.2,
    show_default=True,
    help="Minimum contact best-buddy ratio required to contract a GFA link.",
)
@click.option(
    "--gfa-redundant-percent",
    type=click.FloatRange(min=0.0, max=100.0),
    default=100.0,
    show_default=True,
    help="Remove unitigs whose GFA overlap coverage reaches this percentage.",
)
@click.option(
    "-a",
    "-at",
    "--allele-table",
    "allele_table",
    metavar="AlleleTable",
    help="Input allele table from `cphasing alleles` to adjust the haplotype to parallel",
    default=None,
    type=click.Path(exists=True)
)
@click.option(
    "-f",
    "--fasta",
    metavar="Fasta",
    help="Input contig-level fasta to build the assembly result."
    "If None, tour files will be generated.",
    default=None,
    type=click.Path(exists=True)
)
@click.option(
    '--corrected',
    is_flag=True,
    default=False,
    help="Contigs were corrected, used for building agp and fasta."
)
@click.option(
    "--refine-inversions",
    is_flag=True,
    default=False,
    help="Audit and refine scaffold inversions before HaplotypeAlign (experimental).",
)
@click.option(
    "-m",
    "--method",
    "-scaf-method",
    "--scaf-method",
    "--scaffolding-method",
    "method",
    metavar="STR",
    help="Scaffolding method: precision uses cphasing-rs end-hierarchical + GA; "
    "fast uses the same initializer without GA; haphic uses HapHiC fastsort + "
    "ALLHiC optimize; haphic_fast uses HapHiC fastsort only; cphasing retains "
    "native cphasing-rs optimization. "
    "It is worth noting that `allhic` in `C-Phasing` is parameterized to "
    "achieve better results than the previous version",
    default="precision",
    type=click.Choice(["precision", "fast", "haphic", "haphic_fast", "cphasing", "allhic"]),
    show_default=True
)
@click.option(
    "--allhic-path",
    "allhic_path",
    default="allhic",
    help="Path of the ALLHiC executable, used by allhic and haphic methods.",
    show_default=True,
)
@click.option(
    "--precision-optimizer",
    type=click.Choice(["allhic", "cphasing"]),
    default="cphasing",
    show_default=True,
    help="Deprecated compatibility option; haphic now always uses ALLHiC.",
    hidden=True,
)
@click.option(
    "--ref-guided-paf",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Assembly-to-reference PAF used to initialize scaffold tours.",
)
@click.option(
    "--ref-guided-min-mapq",
    type=click.IntRange(min=0),
    default=1,
    show_default=True,
    help="Minimum mapping quality for reference-guided tour anchors.",
)
@click.option(
    "--ref-guided-min-identity",
    type=click.FloatRange(min=0.0, max=1.0),
    default=0.90,
    show_default=True,
    help="Minimum alignment identity for reference-guided tour anchors.",
)
@click.option(
    "-ehc",
    "--enable-haplotype-cluster",
    "enable_haplotype_cluster",
    help="Enable the HaplotypeCluster in `scaffolding`, directly output followed the input ",
    default=False,
    is_flag=True,
    show_default=True 
)
@click.option(
    "--keep-temp",
    "keep_temp",
    help="Dont not delete the tempdir.",
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    "-o",
    "-oa",
    "--output",
    metavar="STR",
    help="Output agp file, only valid when fasta file exists.",
    default="groups.agp",
    show_default=True
)
@click.option(
    "--disable-output-fasta",
    "disable_output_fasta",
    help="Disable the output of fasta file, which default to output when fasta input exists.",
    default=False,
    is_flag=True,
    show_default=True,
)
@click.option(
    '--seed',
    help="Random seed for the ordering GA.",
    type=int,
    default=42,
    show_default=True
)
@click.option(
    '--npop',
    help="Population size for the ordering GA.",
    type=int,
    default=100,
    show_default=True
)
@click.option(
    '--ngen',
    help="Number of generations for the ordering GA.",
    type=int,
    default=5000,
    show_default=True
)
@click.option(
    '--mutpb',
    help="Mutation probability for the ordering GA.",
    type=float,
    default=0.2,
    show_default=True
)
@click.option(
    '--logDist',
    'logdist',
    help="Use log of distance in the ordering objective.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--backbone/--no-backbone',
    default=True,
    show_default=True,
    help="Enable high-confidence path-block initialization for cphasing-rs optimization.",
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
# @click.argument(
#     'coolfile',
#     metavar="INPUT_COOL_PATH",
#     type=click.Path(exists=True)
# )
# @click.argument(
#     'output',
#     metavar="OUTPUT_SCORE_PATH",
# )
@click.option(
    "--inversion-contacts",
    type=click.Path(exists=True),
    default=None,
    metavar="PAIRS_OR_PQS",
    help="Raw pairs/PQS with molecule IDs for --refine-inversions; CLM counts are insufficient.",
)
@click.option(
    "--inversion-min-mapq",
    type=click.IntRange(min=0),
    default=1,
    show_default=True,
    help="Minimum contact mapping quality for inversion refinement.",
)
def scaffolding(clustertable, count_re, clm, 
                split_contacts,
                gfa_file,
                gfa_min_contact_count,
                gfa_chimeric_bed,
                gfa_min_best_buddy,
                gfa_redundant_percent,
                allele_table,
                fasta,
                corrected,
                method,
                allhic_path,
                precision_optimizer,
                ref_guided_paf,
                ref_guided_min_mapq,
                ref_guided_min_identity,
                enable_haplotype_cluster,
                keep_temp,
                output, 
                disable_output_fasta,
                seed,
                npop,
                ngen,
                mutpb,
                logdist,
                backbone,
                threads,
                refine_inversions=False,
                inversion_contacts=None,
                inversion_min_mapq=1):
    """
    Ordering and orientation the contigs (a: sf).

        ClusterTable: Path of cluster table from hyperpartition.

        Count_RE: Path of counts RE file.


    """

    from .algorithms.scaffolding import AllhicOptimize, HapHiCSort, CPhasingOptimize
    
    if refine_inversions and inversion_contacts is None:
        raise click.UsageError("--refine-inversions requires --inversion-contacts with molecule IDs")
    if inversion_contacts is not None and not refine_inversions:
        raise click.UsageError("--inversion-contacts requires --refine-inversions")
    if refine_inversions and threads < 1:
        raise click.UsageError("--refine-inversions requires --threads >= 1")

    if clm is None and split_contacts is None:
        logger.error("The clm (-c) and split_contacts (-sc) not be specified, please specify one of them.")
        sys.exit(-1)
    
    if clm is None and method in ("precision", "fast", "haphic", "allhic", "cphasing"):
        raise click.UsageError(f"--clm is required when --method {method}")
    

    if split_contacts is None and method in ("precision", "fast", "haphic", "haphic_fast"):
        raise click.UsageError(
            f"--split-contacts is required when --method {method}"
        )

    precision_optimizer_source = click.get_current_context().get_parameter_source(
        "precision_optimizer"
    )
    if precision_optimizer_source is ParameterSource.COMMANDLINE:
        logger.warning(
            "--precision-optimizer is deprecated and ignored; "
            "--method haphic always uses ALLHiC"
        )

    if fasta is None:
        logger.warning("Will not generate the agp file, because the fasta not be specified")                               

    gfa_processor = None
    original_fasta = fasta
    if gfa_file:
        if method not in ("fast", "haphic", "haphic_fast", "precision", "allhic", "cphasing"):
            raise click.UsageError(
                "--gfa block contraction is supported by precision, fast, haphic, "
                "haphic_fast, allhic, and cphasing methods"
            )
        if split_contacts is None:
            raise click.UsageError("--gfa requires --split-contacts")
        from .gfa_scaffolding import GfaScaffoldingPreprocessor

        gfa_processor = GfaScaffoldingPreprocessor(
            gfa_file,
            clustertable,
            count_re,
            split_contacts,
            clm=clm if method in ("precision", "fast", "haphic", "allhic", "cphasing") else None,
            chimeric_bed=gfa_chimeric_bed,
            output_dir=Path("logs") / "gfa_scaffolding",
            min_contact_count=gfa_min_contact_count,
            min_best_buddy=gfa_min_best_buddy,
            redundant_percent=gfa_redundant_percent,
            threads=threads,
        )
        prepared = gfa_processor.prepare(group_contacts=method in ("precision", "fast"))
        clustertable = prepared.cluster_table
        count_re = prepared.count_re
        split_contacts = prepared.split_contacts
        if method in ("precision", "fast", "haphic", "allhic", "cphasing"):
            clm = prepared.clm
        if ref_guided_paf and method == "allhic":
            logger.warning(
                "Ignoring --ref-guided-paf for GFA+ALLHiC; remapped contacts "
                "initialize the tour."
            )
            ref_guided_paf = None
        elif ref_guided_paf:
            ref_guided_paf = gfa_processor.remap_reference_paf(
                ref_guided_paf
            )
        # Proxy block identifiers do not exist in the original FASTA.  Tours
        # are expanded to original unitig AGP records after optimization.
        fasta = None

    inversion_refiner = None
    if refine_inversions:
        from .algorithms.inversion import ScaffoldInversionRefiner
        inversion_refiner = ScaffoldInversionRefiner(
            inversion_contacts, min_mapq=inversion_min_mapq, seed=seed,
            block_map=prepared.block_map if gfa_processor is not None else None,
        )

    if method == "allhic" and gfa_processor is not None:
        # For contracted GFA blocks, initialize the tour with the remapped
        # contacts, then let ALLHiC resume from that ordering.  This uses the
        # same mature contact sorter as precision mode while preserving the
        # user's explicit ALLHiC optimization request.
        hs = HapHiCSort(clustertable, count_re, clm, split_contacts,
                                inversion_refiner=inversion_refiner,
                                ref_guided_paf=ref_guided_paf,
                                ref_guided_min_mapq=ref_guided_min_mapq,
                                ref_guided_min_identity=ref_guided_min_identity,
                                corrected=corrected,
                                allele_table=allele_table, keep_temp=keep_temp,
                                allhic_path=allhic_path,
                                enable_haplotype_cluster=enable_haplotype_cluster,
                                fasta=fasta, output=output,
                                disable_output_fasta=disable_output_fasta, threads=threads,
                                seed=seed, npop=npop, ngen=ngen, mutpb=mutpb, logDist=logdist)
        hs.run()
    elif method == "allhic":
        ao = AllhicOptimize(clustertable, count_re, clm,
                                inversion_refiner=inversion_refiner,
                                ref_guided_paf=ref_guided_paf,
                                ref_guided_min_mapq=ref_guided_min_mapq,
                                ref_guided_min_identity=ref_guided_min_identity,
                                allele_table=allele_table, corrected=corrected,
                                allhic_path=allhic_path, enable_haplotype_cluster=enable_haplotype_cluster,
                                fasta=fasta, keep_temp=keep_temp, output=output, 
                                disable_output_fasta=disable_output_fasta, threads=threads,
                                seed=seed, npop=npop, ngen=ngen, mutpb=mutpb, logDist=logdist)
        ao.run()
    elif method == "precision":
        assert split_contacts is not None, "split_contacts file must specified by `-sc` parameters"
        co = CPhasingOptimize(clustertable, count_re, clm,
                                inversion_refiner=inversion_refiner,
                                ref_guided_paf=ref_guided_paf,
                                ref_guided_min_mapq=ref_guided_min_mapq,
                                ref_guided_min_identity=ref_guided_min_identity,
                                allele_table=allele_table, keep_temp=keep_temp,
                                corrected=corrected,
                                enable_haplotype_cluster=enable_haplotype_cluster,
                                fasta=fasta, output=output, 
                                disable_output_fasta=disable_output_fasta, threads=threads,
                                seed=seed, npop=npop, ngen=ngen, mutpb=mutpb,
                                logDist=logdist, backbone=backbone,
                                split_contacts=split_contacts,
                                initializer="end-hierarchical", skip_ga=False)
        co.run()
    elif method == "fast":
        co = CPhasingOptimize(clustertable, count_re, clm,
                                inversion_refiner=inversion_refiner,
                                ref_guided_paf=ref_guided_paf,
                                ref_guided_min_mapq=ref_guided_min_mapq,
                                ref_guided_min_identity=ref_guided_min_identity,
                                allele_table=allele_table, corrected=corrected,
                                enable_haplotype_cluster=enable_haplotype_cluster,
                                fasta=fasta, keep_temp=keep_temp, output=output,
                                disable_output_fasta=disable_output_fasta, threads=threads,
                                seed=seed, npop=npop, ngen=ngen, mutpb=mutpb,
                                logDist=logdist, backbone=backbone,
                                split_contacts=split_contacts,
                                initializer="end-hierarchical", skip_ga=True)
        co.run()
    elif method == "cphasing":
        co = CPhasingOptimize(clustertable, count_re, clm,
                                inversion_refiner=inversion_refiner,
                                ref_guided_paf=ref_guided_paf,
                                ref_guided_min_mapq=ref_guided_min_mapq,
                                ref_guided_min_identity=ref_guided_min_identity,
                                allele_table=allele_table, corrected=corrected,
                                enable_haplotype_cluster=enable_haplotype_cluster,
                                fasta=fasta, keep_temp=keep_temp, output=output, 
                                disable_output_fasta=disable_output_fasta, threads=threads,
                                seed=seed, npop=npop, ngen=ngen, mutpb=mutpb,
                                logDist=logdist, backbone=backbone)
        co.run()
    elif method == "haphic":
        hs = HapHiCSort(clustertable, count_re, clm, split_contacts,
                        inversion_refiner=inversion_refiner,
                        ref_guided_paf=ref_guided_paf,
                        ref_guided_min_mapq=ref_guided_min_mapq,
                        ref_guided_min_identity=ref_guided_min_identity,
                        enable_haplotype_cluster=enable_haplotype_cluster,
                        keep_temp=keep_temp, skip_allhic=False, corrected=corrected,
                        allele_table=allele_table, fasta=fasta, output=output,
                        allhic_path=allhic_path, precision_optimizer="allhic",
                        disable_output_fasta=disable_output_fasta, threads=threads,
                        seed=seed, npop=npop, ngen=ngen, mutpb=mutpb, logDist=logdist)
        hs.run()
    elif method == "haphic_fast":
        assert split_contacts is not None, "split_contacts file must specified by `-sc` parameters"
        hs = HapHiCSort(clustertable, count_re, clm, split_contacts,
                        inversion_refiner=inversion_refiner,
                        ref_guided_paf=ref_guided_paf,
                        ref_guided_min_mapq=ref_guided_min_mapq,
                        ref_guided_min_identity=ref_guided_min_identity,
                        enable_haplotype_cluster=enable_haplotype_cluster,
                        keep_temp=keep_temp, skip_allhic=True, corrected=corrected,
                        allele_table=allele_table, fasta=fasta, output=output, 
                        disable_output_fasta=disable_output_fasta, threads=threads)
        hs.run()

    if gfa_processor is not None and original_fasta is not None:
        expected_tours = [
            Path(f"{group}.tour") for group in gfa_processor.prepared_clusters
        ]
        missing_tours = [str(path) for path in expected_tours if not path.exists()]
        if missing_tours:
            raise RuntimeError(
                "Missing GFA-block scaffold tours: " + ", ".join(missing_tours[:5])
            )
        output_path = Path(output)
        gfa_output_agp = str(
            output_path.with_name(f"{output_path.stem}.corrected.agp")
            if corrected else output_path
        )
        gfa_processor.write_expanded_agp(expected_tours, gfa_output_agp)
        if not disable_output_fasta:
            from .agp import agp2fasta

            agp2fasta(
                gfa_output_agp,
                original_fasta,
                f"{output.replace('.agp', '')}.asm.fasta",
                threads=threads,
            )
        if not keep_temp:
            for tour_path in expected_tours:
                tour_path.unlink()
            gfa_processor.cleanup_intermediates()

    if corrected:
        output_path = Path(output)
        output_agp = str(
            output_path.with_name(f"{output_path.stem}.corrected.agp")
        )
    else:
        output_agp = output
    if inversion_refiner is not None and original_fasta is not None:
        inversion_refiner.write_protection(output_agp, f"{output_agp}.inversion.json")
    if Path(output_agp).exists():
        try:
            statagp.main(args=[
                        output_agp,
                        "-o",
                        f"{output_agp}.stat"],
                        prog_name='statagp')
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e
        
        if Path(f"{output_agp}.stat").exists():
            df = pd.read_csv(f"{output_agp}.stat", sep='\t', index_col=0)
            anchor_rate = df.loc["Anchor rate (%):"].iloc[0]
            ctg_length = df.loc["Total length of contigs (bp):"].iloc[0]
            anchored_ctg_length = df.loc["Total length of anchored contigs (bp):"].iloc[0]

            logger.info(f"Anchor rate: {anchor_rate}%, "
                        f"Total length of anchored contigs: {to_humanized3(anchored_ctg_length)}, "
                        f"Total length of contigs: {to_humanized3(ctg_length)}"
                        )
            logger.info(f"Stat the agp file to `{output}.stat`")

@cli.command(cls=RichCommand, hidden=True)
@click.argument(
    "hypergraph",
    metavar="HyperGraph",
    type=click.Path(exists=True)
)
def hyperoptimize(hypergraph):
    import msgspec
    from cphasing.algorithms.hypergraph import HyperEdges, HyperGraph
    from cphasing.algorithms.scaffolding import HyperOptimize
    he = msgspec.msgpack.decode(open(hypergraph,  'rb').read(), type=HyperEdges)
    HG = HyperGraph(he)
    ho = HyperOptimize(HG, 2)
    order = np.arange(len(HG.nodes))
    order2 = ho.shuffle()
    print(ho.fitness(order))
    
    ho.evaluate()


@cli.command(cls=RichCommand)
@click.argument(
    "fasta",
    metavar="Fasta",
    type=click.Path(exists=True)
)
@click.option(
    '-g',
    '--gap-size',
    metavar="INT",
    help="Gap size between contigs in a group.",
    type=int,
    default=100,
    show_default=True
)
@click.option(
    '--corrected',
    is_flag=True,
    help="Is corrected contigs in tours, which used when fasta and tour inconsistent",
    default=False, 
)
@click.option(
    "-o",
    "--output",
    metavar="STR",
    help="Output genome fasta, '.gz' supported.",
    default="groups.asm.fasta",
    show_default=True
)
@click.option(
    "-oa",
    "--output-agp",
    "output_agp",
    metavar="STR",
    help="Output agp file",
    default="groups.agp",
    show_default=True
)
@click.option(
    "--only-agp",
    "only_agp",
    help="Only output the agp file.",
    is_flag=True,
    default=False,
    show_default=True
)
def build(fasta, gap_size, corrected, output, output_agp, only_agp):
    """
    Build genome release from tour files.

    Fasta : contig-level fasta file
    """
    from .build import Build
    Build(fasta, gap_size=gap_size, output=output,  corrected=corrected,
            output_agp=output_agp, only_agp=only_agp)


@cli.command(cls=RichCommand, short_help="Rename and orient the groups according to a reference.")
@click.option(
    '-r',
    '--ref',
    metavar="REFERENCE FASTA",
    help="Genome of monoploid or closely related species.",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    '-f',
    '--fasta',
    metavar="DRAFT FASTA",
    help="Path to draft assembly",
    type=click.Path(exists=True),
    required=True
)
@click.option(
    '-a',
    '--agp',
    help="agp file.",
    metavar='AGP',
    # type=click.Path(exists=True),
    # required=True
)
@click.option(
    '-hp',
    '--hap-pattern',
    metavar="STR",
    help="Regex pattern of haplotype, e.g., Chr01g1-Chr01g4, use pattern '(Chr\d+)g(\d+)', "
    " or Chr01A-Chr01D, use pattern 'Chr(\d+)(\w+)'",
    default=r'(Chr\d+)g(\d+)',
    show_default=True
)
@click.option(
    '-cp',
    '--contig-prefix',
    metavar="STR",
    help="The prefix of contig name in agp file, which will be removed when matching with fasta file. Default to `utg|ctg|unitig|contig`, which can match the contig names in hifiasm assembly.",
    default=r"utg|ctg|unitig|contig|ptg|p_ctg|p_utg|h\d+tg",
    show_default=True
)
@click.option(
    '-unphased',
    '--unphased',
    help="Haplotypes are not parallel aligned. Rename all of the chromosomes.",
    is_flag=True,
    default=False,
)
@click.option(
    '-s',
    '--suffix-style',
    metavar="STR",
    help="""
    The suffix style of renamed chromosome among different haplotypes.   
    &emsp; **number**: g1, g2, g3, ... (default)  
    &emsp; upperletter: A, B, C, ...  
    &emsp; lowerletter: a, b, c, ...  
    """,
    type=click.Choice(["number", "upperletter", "lowerletter"]),
    default="number",
    show_default=True
)
@click.option(
    '--aligner',
    help="The aligner used for mapping.",
    type=click.Choice(["minimap2", "minigraph", "wfmash", ]),    
    default="minigraph",
    show_default=True
)
@click.option(
    '-o',
    '--output',
    metavar="OUTPUT_AGP",
    default="groups.renamed.agp",
    help="Output path of renamed agp file"
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
@click.option(
    '--force',
    is_flag=True,
    help="Force rerun mapping step.",
    default=False,
    show_default=True
)
def rename(ref, fasta, agp, suffix_style,
            hap_pattern, contig_prefix, unphased, 
            aligner,
            output, threads, force):
    """
    Rename and orientation the groups according to a refernce.

        To speed up this function, we only align the first haplotype to reference, 
            because the orientation among different haplotypes has been paralleled in `scaffolding`. 
        If you want to orient all of the haplotypes you can specify the `--unphased` parameters.
    """
    
    from .algorithms.scaffolding import Rename 

    r = Rename(ref=ref,
                    fasta=fasta,
                    agp=agp,
                    hap_pattern=hap_pattern,
                    contig_prefix=contig_prefix,
                    hap_aligned=False if unphased else True,
                    suffix_style=suffix_style,
                    output=output,
                    threads=threads,
                    force=force,
                    aligner=aligner)
    r.run()

@cli.command(cls=RichCommand, hidden=HIDDEN, short_help="Calculate the size of all contigs. (hidden)")
@click.argument(
    "fasta",
    metavar="INPUT_FASTA_PATH",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    help="output file path.",
    default="-",
    show_default=True
)
def chromsizes(fasta, output):
    cmd = ["cphasing-rs", "chromsizes", f"{fasta}", "-o", f"{output}"]
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."
    

@cli.command(cls=RichCommand, short_help="Convert porec alignment paf to pairs. ")
@click.argument(
    "paf",
    metavar="INPUT_PAF_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="CONTIGSIZES",
    type=click.Path(exists=True)
)
@click.option(
    "-b",
    "--bed",
    default=None,
    metavar="STR",
    help="bed file, which only retain the fragment start and end located in it.",
    type=click.Path(exists=True),
    show_default=True,
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    "-p",
    "--min-identity",
    "min_identity",
    default=0.75,
    metavar="FLOAT",
    help="Minimum identity of alignments",
    type=click.FloatRange(0, 1.0),
    show_default=True,
)
@click.option(
    "-l",
    "--min-length",
    "min_length",
    default=30,
    metavar="FLOAT",
    help="Minimum length of alignments",
    type=int,
    show_default=True,
)
@click.option(
    '-e',
    '--max-edge',
    'max_edge',
    help='Maximum length of fragment located in the edge of contigs.',
    metavar='INT',
    default=0,
    show_default=True
)
@click.option(
    "--min-order",
    "min_order",
    metavar="INT",
    help="Minimum order of porec reads.",
    default=2,
    type=int,
    show_default=True
)
@click.option(
    "--max-order",
    "max_order",
    metavar="INT",
    help="Maximum order of porec reads.",
    default=MAX_ORDER,
    type=int,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def paf2pairs(paf, contigsizes, 
              bed, min_mapq, 
              min_identity, min_length, 
              max_edge,
              min_order, max_order, output):
    if not bed:
        cmd = ["cphasing-rs", "paf2pairs", paf, 
             "-q", str(min_mapq), "-p", str(min_identity), 
            "-l", str(min_length), "-m", str(min_order), 
            "-e", str(max_edge),
            "-M", str(max_order), contigsizes, "-o", output]
    else:
        cmd = ["cphasing-rs", "paf2pairs", paf, 
            "-b", bed, "-q", str(min_mapq), "-p", str(min_identity), 
            "-e", str(max_edge),
            "-l", str(min_length), "-m", str(min_order), 
            "-M", str(max_order), contigsizes, "-o", output]


    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."

@cli.command(cls=RichCommand, short_help="Calculate the depth from paf file.")
@click.argument(
    "paf",
    metavar="INPUT_PAF_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="CONTIGSIZES",
    type=click.Path(exists=True)
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    '-w',
    '--window',
    help='window size',
    default=5000,
    show_default=True,
    type=int
)
@click.option(
    '-s',
    '--step',
    help='step size',
    default=0,
    show_default=True,
    type=int
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    help="output path",
    default="-",
    show_default=True
)
def paf2depth(paf, contigsizes, min_mapq, window, step, output):
    """
    !!! Note: The paf file must filtered out the secondary alignments.
    """
    cmd = ["cphasing-rs", "paf2depth", paf,  contigsizes,
           "-w", str(window), "-s", str(step), "-o", output]
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."

@cli.command(name="paf2concat", cls=RichCommand, short_help="Convert PAF to a concatemer table.")
@click.argument(
    "paf",
    metavar="INPUT_PAF_PATH",
    type=click.Path(exists=True)
)
@click.option(
    "-b",
    "--bed",
    default=None,
    metavar="STR",
    help="bed file, which only retain the fragment start and end located in it.",
    type=click.Path(exists=True),
    show_default=True,
)
@click.option(
    '-q',
    '--min-quality',
    help='Minimum quality of mapping [0, 60].',
    metavar='INT',
    type=click.IntRange(0, 60, clamp=True),
    default=0,
    show_default=True
)
@click.option(
    "-p",
    "--min-identity",
    "min_identity",
    default=0.8,
    metavar="FLOAT",
    help="Minimum identity of alignments",
    type=click.FloatRange(0, 1.0),
    show_default=True,
)
@click.option(
    "-l",
    "--min-length",
    "min_length",
    default=150,
    metavar="FLOAT",
    help="Minimum length of alignments",
    type=int,
    show_default=True,
)
@click.option(
    '-e',
    '--max-edge',
    'max_edge',
    help='Maximum length of fragment located in the edge of contigs.',
    metavar='INT',
    default=0,
    show_default=True
)
@click.option(
    "--max-order",
    "max_order",
    metavar="INT",
    help="Maximum order of porec reads.",
    default=MAX_ORDER,
    type=int,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    help="output path",
    default="-",
    show_default=True
)
def paf2porec(paf, bed, min_quality, 
              min_identity, min_length, 
              max_edge,
              max_order, output):
    if not bed:
        cmd = ["cphasing-rs", "paf2concat",  "-p", str(min_identity), "-M", str(max_order),
                "-q", str(min_quality), "-l", str(min_length),  paf, 
                "-e", str(max_edge), "-o", output]
    else:
        cmd = ["cphasing-rs", "paf2concat",  "-p", str(min_identity), "-b",  bed, 
               "-M", str(max_order), "-q", str(min_quality), "-l", str(min_length), 
               "-e", str(max_edge), "-o", output]

    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."


@cli.command(name="concat-merge", cls=RichCommand, short_help="Merge multiple concatemer tables.")
@click.argument(
    "porec",
    metavar="INPUT_POREC_PATH",
    required=True,
    nargs=-1,
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    help="output path",
    default="-",
    show_default=True
)
def porec_merge(porec, output):
    """
    Merge multiple porec tables.

        INPUT_POREC_PATH: The concatemer table generated from `cphasing-rs paf2concat`.

    """
    import shutil
    if len(porec) == 1:
        logger.warning("Only one porec table, skip merge.")
        shutil.copy(porec[0], output)
    cmd = ["cphasing-rs", "concat-merge", *porec, "-o", output]

    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."



@cli.command(name="concat2pairs", cls=RichCommand, short_help="Convert concatemer table to pairs. ")
@click.argument(
    "porec",
    metavar="INPUT_POREC_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="CONTIGSIZES",
    type=click.Path(exists=True)
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    "--min-order",
    "min_order",
    metavar="INT",
    help="Minimum order of porec reads.",
    default=2,
    type=int,
    show_default=True
)
@click.option(
    "--max-order",
    "max_order",
    metavar="INT",
    help="Maximum order of porec reads.",
    default=MAX_ORDER,
    type=int,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def porec2pairs(porec, min_mapq, 
                min_order, max_order,
                contigsizes, output):
    cmd = ["cphasing-rs", "concat2pairs", porec, contigsizes, "-q", str(min_mapq),
           "--min-order", str(min_order), "--max-order", str(max_order), "-o", output]

    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."

@cli.command(cls=RichCommand, short_help="Convert porec alignment bam to pseudo paf file.")
@click.argument(
    "bam",
    metavar="INPUT_BAM_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '-s',
    '--secondary',
    is_flag=True,
    default=False,
    help='Output secondary alignments.'
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def bam2paf(bam, secondary, output):
    cmd = ["cphasing-rs", "bam2paf", f"{bam}",  
           
            "-o", f"{output}"]
    if secondary:
        cmd.append("-s")
    
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."

@cli.command(cls=RichCommand, short_help="Convert bwa bam (or another paired bam) to pairs file.")
@click.argument(
    "bam",
    metavar="INPUT_BAM_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping [0, 255].',
    metavar='INT',
    type=click.IntRange(0, 255, clamp=True),
    default=1,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def bam2pairs(bam, min_quality, output):
    """
    Convert bam to pairs file.
        Don't sort the bam file by coordinate; paired read should be lined up.
    """
    cmd = ["cphasing-rs", "bam2pairs", f"{bam}",  
           
            "-q", f"{min_quality}", "-o", f"{output}"]
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."

@cli.command(cls=RichCommand, short_help="Filter pairs by mapping quality.")
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping [0, 60].',
    metavar='INT',
    type=click.IntRange(0, 60, clamp=True),
    default=1,
    show_default=True
)
@click.option(
    "-wl",
    "--whitelist",
    metavar="PATH",
    help="""
    Path to 1-column list file containing
    contigs to include in pairs file.  
    """,
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads. (unused)',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def pairs_filter(pairs, min_quality, whitelist, threads, output):
    """
        Filter pairs by mapping quality, do not support to pairs.pqs file.

            INPUT_PAIRS_PATH: 4DN pairs files (pairs or pairs.gz).
    """
    cmd = ["cphasing-rs", "pairs-filter", f"{pairs}", "-t", f"{threads}",
            "-q", f"{min_quality}", "-o", f"{output}"]
    
    if whitelist:
        cmd.extend(["-w", f"{whitelist}"])
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."


@cli.command(cls=RichCommand, short_help="Convert pairs to pqs.")
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '-o',
    '--output',
    help="Output path, if not specified, print to input_prefix.pairs.pqs.",
    metavar='OUTPUT',
    default=None,
    show_default=True
)
@click.option(
    '-c',
    '-cs',
    '--chunksize',
    help='Chunk size of loading pairs.',
    type=float,
    default=1000000,
    metavar='Float',
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
def pairs2pqs(pairs, output, chunksize, threads):
    from .pqs import PQS
    
    prefix = Path(pairs).stem

    log_dir = Path(f"logs")
    log_dir.mkdir(exist_ok=True)

    if output is None:
        output = f"{prefix}.pqs"
    
    if pairs.endswith(".gz"):
        cmd0 = decompress_cmd(pairs, threads=threads)
        cmd0 += [f" 2> {log_dir}/pairs2pqs.decompress.log"]
        cmd = ["cphasing-rs", "pairs2pqs", "-", "-c", str(int(chunksize)), "-o", output]
        cmd += [f" 2> {log_dir}/pairs2pqs.log"]
        # print(" ".join(cmd0) + " | " + " ".join(cmd))
        flag = os.system(" ".join(cmd0) + " | " + " ".join(cmd))
    else:
        cmd = ["cphasing-rs", "pairs2pqs", pairs, "-c", str(int(chunksize)), "-o", output]
        flag = run_cmd(cmd)
    
    assert flag == 0, "Failed to execute command, please check log."

    # p = PQS(threads=threads)
    # p.from_pairs(pairs=pairs, path=output, chunksize=chunksize)



@cli.command(cls=RichCommand, hidden=HIDDEN, short_help="Calculate the depth from pqs file.")
@click.argument(
    "pqs",
    metavar="INPUT_PQS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '-bs',
    '--binsize',
    'binsize',
    help='Binsize of the depth calculation',
    default=10000,
    show_default=True,
    type=int,
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    help="Output path, if not specified, print to input_prefix.binsize.depth.",
    metavar="OUTPUT",
    default=None,
    show_default=True
)
def pqs2depth(pqs, binsize, threads, output):
    from .pqs import PQS
    p = PQS(threads=threads)
    p.init_read(pqs)

    if not p.is_pairs():
        logger.error("The input file is not a pairs.pqs file.")
        sys.exit(1)

    if output is None:
        pairs_prefix = Path(Path(pqs).name )
        while pairs_prefix.suffix in {".gz", ".pqs", ".pairs"}:
            pairs_prefix = pairs_prefix.with_suffix("")

        output = f"{pairs_prefix}.{to_humanized2(binsize)}.depth"

    chunks = p.read(return_as='files')

    p.to_depth(chunks, binsize=binsize, output=output)


@cli.command(cls=RichCommand, hidden=HIDDEN, short_help="Calculate the depth from pqs file.")
@click.argument(
    "pqs",
    metavar="INPUT_PQS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=0,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default=None,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
def pqs2clm(pqs, min_mapq, output, threads):
    from .pqs import PQS
    p = PQS(threads=threads)
    p.init_read(pqs)
    if not p.is_pairs():
        logger.error("The input file is not a pairs.pqs file.")
        sys.exit(1)

    if output is None:
        pairs_prefix = Path(Path(pqs).name )
        while pairs_prefix.suffix in {".gz", ".pqs", ".pairs"}:
            pairs_prefix = pairs_prefix.with_suffix("")

        output = f"{pairs_prefix}.q{min_mapq}.clmb"

    chunks = p.read(min_mapq=min_mapq, return_as='files')

    p.to_clm(chunks, min_mapq=min_mapq, output=output)


@cli.command(cls=RichCommand, hidden=HIDDEN, short_help="Calculate the depth from pqs file.")
@click.argument(
    "pqs",
    metavar="INPUT_PQS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '-bs',
    '--binsize',
    'binsize',
    help='Binsize of the depth calculation',
    default="10k",
    show_default=True,
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default=None,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
@click.option(
    '--low-memory',
    help="Reduce memory usage.",
    is_flag=True,
    default=False,
)
def pqs2cool(pqs, binsize, min_mapq, output, 
             threads, low_memory):
    from .pqs import PQS
    from .utilities import humanized2numeric

    logger.info(f"Matrix's bin size: {binsize}")
    binsize = humanized2numeric(binsize)

    if output is None:
        pairs_prefix = Path(Path(pqs).name )
        while pairs_prefix.suffix in {".gz", ".pqs", ".pairs"}:
            pairs_prefix = pairs_prefix.with_suffix("")

        output = f"{pairs_prefix}.q{min_mapq}.{to_humanized2(binsize)}.cool"

    p = PQS(threads=threads)

    p.init_read(pqs)
    if not p.is_pairs():
        logger.error("The input file is not a pairs.pqs file.")
        sys.exit(1) 

    
    if low_memory:
        chunks = p.read(min_mapq=min_mapq, 
                        column_names=['chrom1', 'pos1', 
                                    'chrom2', 'pos2', 
                                    'mapq'])

        p.to_cool(chunks, binsize=binsize, min_mapq=min_mapq,
                output=output, low_memory=low_memory)
    else:
        chunks = p.read(min_mapq=min_mapq, return_as='files')

        p.to_cool(chunks, binsize=binsize, min_mapq=min_mapq,
                output=output, low_memory=low_memory)

@cli.command(cls=RichCommand, hidden=HIDDEN, short_help="Convert pairs to clm. (hidden)")
@click.argument(
    "pqs",
    metavar="INPUT_PQS_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "bed",
    metavar="BED",
    type=click.Path(exists=True)
)
@click.option(
    '-q',
    '--min-mapq',
    'min_mapq',
    help='Minimum mapping quality of alignments',
    metavar='INT',
    type=click.IntRange(0, 60, clamp=True),
    default=1,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default=None,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
def pqs_intersect(pqs, bed, min_mapq, output, threads):
    from .pqs import PQS 

    if output is None:
        pairs_prefix = Path(Path(pqs).name )
        while pairs_prefix.suffix in {".gz", ".pqs", ".pairs"}:
            pairs_prefix = pairs_prefix.with_suffix("")

        output = f"{pairs_prefix}.intersect.pqs"

    p = PQS(threads=threads)
    p.init_read(pqs)
    if not p.is_pairs():
        logger.error("The input file is not a pairs.pqs file.")
        sys.exit(1)

    chunks = p.read(min_mapq=min_mapq, return_as='files')
   
    p.intersect(chunks, bed, min_mapq=min_mapq, output=output)



@cli.command(cls=RichCommand, hidden=HIDDEN, short_help="Convert pairs to clm. (hidden)")
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '--min-contacts',
    'min_contacts',
    help='Minimum contacts for contig pair',
    default=1,
    show_default=True,
    type=int,
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping [0, 255].',
    metavar='INT',
    type=click.IntRange(0, 255, clamp=True),
    default=0,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads. (unused)',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def pairs2clm(pairs, min_contacts, min_quality, threads, output):
    if pairs.endswith(".gz"):
        cmd0 = decompress_cmd(pairs, threads=threads)
        cmd = ["cphasing-rs", "pairs2clm", "-", "-c", f"{min_contacts}", 
                "-q", f"{min_quality}", "-t", f"{threads}", "-o", f"{output}"]
        flag = os.system(" ".join(cmd0) + " | " + " ".join(cmd))
    else:
        cmd = ["cphasing-rs", "pairs2clm", f"{pairs}", "-c", f"{min_contacts}", 
                "-q", f"{min_quality}", "-t", f"{threads}", "-o", f"{output}"]
        flag = run_cmd(cmd)

    assert flag == 0, "Failed to execute command, please check log."

@cli.command(cls=RichCommand, hidden=HIDDEN, short_help="Convert pairs to clm. (hidden)")
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '-b',
    '--binsize',
    'binsize',
    help='Binsize of the depth calculation',
    default=10000,
    show_default=True,
    type=int,
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping [0, 255].',
    metavar='INT',
    type=click.IntRange(0, 255, clamp=True),
    default=0,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
def pairs2depth(pairs, binsize, min_quality, output, threads):
    if pairs.endswith(".gz"):
        cmd0 = decompress_cmd(pairs, threads=threads)
        cmd = ["cphasing-rs", "pairs2depth", "-", "-b", f"{binsize}",
                "-t", str(threads), "-q", f"{min_quality}", "-o", f"{output}"]
        flag = os.system(" ".join(cmd0) + " | " + " ".join(cmd))

    else:
        cmd = ["cphasing-rs", "pairs2depth", f"{pairs}", "-b", f"{binsize}", 
               "-t", str(threads), "-q", f"{min_quality}", "-o", f"{output}"]
        flag = run_cmd(cmd)

    assert flag == 0, "Failed to execute command, please check log."

@cli.command(hidden=True, short_help="Convert pairs to contacts. (hidden)")
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    '--min-contacts',
    'min_contacts',
    help='Minimum contacts for contig pair',
    metavar="INT",
    default=1,
    show_default=True,
    type=int,
)
@click.option(
    '-n',
    '-s',
    '--split-num',
    'split_num',
    metavar="INT",
    help="Split contigs into several bins",
    type=int,
    default=1,
    show_default=True,
)
@click.option(
    '-q',
    '--min_quality',
    help='Minimum quality of mapping [0, 255].',
    metavar='INT',
    type=click.IntRange(0, 255, clamp=True),
    default=1,
    show_default=True
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def pairs2contacts(pairs, min_contacts, split_num, 
                   min_quality, output):
    cmd = ["cphasing-rs", "pairs2contacts", f"{pairs}", 
           "-c", f"{min_contacts}", "-q", f"{min_quality}",
            "-n", f"{split_num}", "-o", f"{output}"]
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."


@cli.command(cls=RichCommand, short_help="Convert pairs to mnd file for generating .hic file.")
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
def pairs2mnd(pairs, output, min_mapq):

    cmd = ["cphasing-rs", "pairs2mnd", pairs, "-o", output, "-q", str(min_mapq)]
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."


@cli.command(cls=RichCommand, short_help="Merge multiple pairs file into one.")
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    nargs=-1,
    required=True,
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT",
    default="-",
    show_default=True
)
def pairs_merge(pairs, output):
    """
    Merge multiple pairs file into one.

        INPUT_PAIRS_PATH : Path of pairs file, can be compressed.


    """
    if len(pairs) == 0:
        logger.error("At least one pairs file must be specified.")
        return 1
    
    cmd = ["cphasing-rs", "pairs-merge", *pairs, "-o", output]
    flag = run_cmd(cmd)
    assert flag == 0, "Failed to execute command, please check log."




@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "chromsize",
    metavar="CHROM_SIZE",
    type=click.Path(exists=True)
)
@click.argument(
    "outcool",
    metavar="OUT_COOL_PATH"
)
@click.option(
    "-bs",
    "--binsize",
    help="Bin size in bp. Enabled with suffix of [k, m]",
    type=str,
    default="10000",
    show_default=True
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    '--fofn',
    help="""
    If this flag is set then the pairs is a file of
    filenames corresponding to the 4DN pairs you want to merge.
    This is workaround for when the command line gets too long.
    """,
    is_flag=True,
    default=False,
    show_default=True,
    hidden=True
)
@click.option(
    '--low-memory/--no-low-memory',
    help=(
        "Force the Python low-memory or fast converter. By default, use "
        "cphasing-rs pairs2cool when available."
    ),
    default=None,
)
@click.option(
    '--use-cn',
    is_flag=True,
    default=False,
    help="Use optional PAIRS/cn.info copy numbers for pairs.pqs input.",
)
@click.option(
    '-cs',
    '--chunksize',
    help='Chunk size of loading pairs.',
    type=float,
    default=100000000,
    metavar='Float',
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
def pairs2cool(pairs, chromsize, outcool,
               binsize, min_mapq, fofn, 
               low_memory, use_cn, chunksize, threads):
    """
    Convert pairs file into a specified resolution cool file.

        INPUT_PAIRS_PATH : Path of pairs file, can be compressed.

        CHROM_SIZE : Two columns of chromosomes or contigs size.

        OUT_COOL_PATH : Output path of cool file.
    """
    Path("logs").mkdir(exist_ok=True)

    binsize = humanized2numeric(binsize)
    logger.info(f"Load pairs: `{pairs}`.")
    logger.info(f"Matrix's bin size: {to_humanized2(binsize)}")

    if low_memory is None and not fofn and "::" not in str(outcool):
        from .pairs2cool import convert_with_rust

        ctx = click.get_current_context(silent=True)
        chunk_size = None
        if ctx and ctx.get_parameter_source("chunksize") == ParameterSource.COMMANDLINE:
            chunk_size = int(chunksize)
        if convert_with_rust(pairs, chromsize, outcool, binsize, min_mapq,
                             use_cn, threads, chunk_size):
            return

    from subprocess import PIPE, Popen
    from cooler.cli.cload import pairs as cload_pairs
    import cooler
    from .core import Pairs2
    from .utilities import adaptive_cooler_storage
    from .pqs import PQS

    low_memory = select_pairs2cool_low_memory(
        pairs,
        chromsize,
        binsize,
        min_mapq,
        requested=low_memory,
        fofn=fofn,
    )
    
    if Path(pairs).is_dir():
        p = PQS(pairs, threads=threads)
        p.init_read()
        if low_memory and not use_cn:
            chunks = p.read(min_mapq=min_mapq,)   
            p.to_cool(chunks, outcool, binsize=binsize, 
                    min_mapq=min_mapq, low_memory=low_memory, use_cn=use_cn)
        
        else:
            chunks = p.read(min_mapq=min_mapq, return_as='files')   
            p.to_cool(chunks, outcool, binsize=binsize, 
                    min_mapq=min_mapq, use_cn=use_cn)
        return

    if use_cn:
        raise click.UsageError("--use-cn is only supported for pairs.pqs input")
    
    if not low_memory:
        p = Pairs2(pairs, min_mapq=min_mapq, threads=threads, chunksize=chunksize)
        p.to_cool(outcool, binsize=binsize)
        return 

    if fofn:
        pairs_files = [i.strip() for i in open(pairs) if i.strip()]
        pid = os.getpid()
        if pairs_files[0].endswith(".gz"):
            os.system(f'zgrep "^#" {pairs_files[0]} > temp.{pid}.header')
            pairs_files = ' '.join(pairs_files)
            os.system(f'zcat {pairs_files} | grep -v "^#" > temp1.{pid}.pairs')
            os.system(f'cat temp.{pid}.header  temp1.{pid}.pairs > temp.{pid}.pairs')
            os.remove(f'temp1.{pid}.pairs')
        else:
            os.system(f'grep "^#" {pairs_files[0]} > temp.{pid}.header')
            pairs_files = ' '.join(pairs_files)
            os.system(f'cat {pairs_files} | grep -v "^#" > temp1.{pid}.pairs')
            os.system(f'cat temp.{pid}.header  temp1.{pid}.pairs > temp.{pid}.pairs')
            os.remove(f'temp1.{pid}.pairs')
        pairs = f'temp.{pid}.pairs'

    chromsizes = cooler.read_chromsizes(chromsize, all_names=True)
    bins = cooler.binnify(chromsizes, binsize)

    def run_cload(pairs_path):
        with adaptive_cooler_storage(bins) as storage_dtypes:
            logger.info(
                "Cooler storage dtypes: bin IDs=%s, coordinates=%s",
                storage_dtypes["bin_id"].name,
                storage_dtypes["coordinate"].name,
            )
            cload_pairs.main(
                args=[
                    f"{chromsize}:{binsize}",
                    pairs_path,
                    outcool,
                    "-c1", "2",
                    "-p1", "3",
                    "-c2", "4",
                    "-p2", "5",
                ],
                prog_name="cload",
                standalone_mode=False,
            )

    if min_mapq == 0:
        run_cload(pairs)
    else:
        logger.info(f"Only load pair that minimum quality >= {min_mapq}.")
        cmd = ["cphasing-rs", "pairs-filter", pairs, "-q", str(min_mapq)]
        with open("logs/pairs-filter.log", "w") as filter_log:
            process = Popen(
                cmd,
                stdout=PIPE,
                stderr=filter_log,
                text=True,
            )
            original_stdin = sys.stdin
            sys.stdin = process.stdout
            try:
                run_cload("-")
            finally:
                sys.stdin = original_stdin
                if process.stdout is not None:
                    process.stdout.close()
                exit_code = process.wait()

            if exit_code != 0:
                raise click.ClickException(
                    "cphasing-rs pairs-filter failed; see logs/pairs-filter.log"
                )

        
    logger.info(f'Output binning contact matrix into `{outcool}`')
    if fofn:
        if op.exists(f'temp.{pid}.pairs'):
            os.remove(f'temp.{pid}.pairs')
        if op.exists(f'temp.{pid}.header'):
            os.remove(f'temp.{pid}.header')


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, hidden=True)
@click.argument(
    "pairs",
    metavar="INPUT_PAIRS_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "outcool",
    metavar="OUT_COOL_PATH"
)
@click.option(
    "-bs",
    "--binsize",
    help="Bin size in bp. Enabled with suffix of [k, m]",
    type=str,
    default="10000",
    show_default=True
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    '-cs',
    '--chunksize',
    help='Chunk size of loading pairs.',
    type=float,
    default=100000000,
    metavar='Float',
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
def pairs2cool2(pairs, outcool,
               binsize, min_mapq,
               chunksize, threads):
    """
    Convert pairs file into a specified resolution cool file.

        INPUT_PAIRS_PATH : Path of pairs file, can be compressed.

        OUT_COOL_PATH : Output path of cool file.
    """
    from .core import Pairs2 

    logger.info(f"Load pairs: `{pairs}`.")
    logger.info(f"Output cool's bin size: {binsize}")
    binsize = humanized2numeric(binsize)
    p = Pairs2(pairs, min_mapq=min_mapq, 
               chunksize=chunksize, threads=threads)
    p.to_cool(outcool, binsize=binsize)


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "paf",
    metavar="PAF",
    type=click.Path(exists=True, dir_okay=False),
)
@click.argument(
    "agp",
    metavar="AGP",
    type=click.Path(exists=True, dir_okay=False),
)
@click.option(
    "-o",
    "--output",
    multiple=True,
    default=("mono-reference.dotplot.png",),
    show_default=True,
    help="Output image path; repeat to write multiple formats.",
)
@click.option(
    "--min-mapq",
    type=click.IntRange(min=0),
    default=1,
    show_default=True,
)
@click.option(
    "--min-identity",
    type=click.FloatRange(min=0.0, max=1.0),
    default=0.90,
    show_default=True,
)
@click.option(
    "--max-alignments",
    type=click.IntRange(min=0),
    default=0,
    show_default=True,
    help="Explicitly retain this many strongest PAF records; 0 plots all records.",
)
@click.option("--dpi", type=click.IntRange(min=1), default=600, show_default=True)
@click.option(
    "--hap-pattern",
    default=r"^(Chr\d+)(?:g\d+)?$",
    show_default=True,
    help="Regex whose first capture group is the homologous chromosome label.",
)
def dotplot(
    paf,
    agp,
    output,
    min_mapq,
    min_identity,
    max_alignments,
    dpi,
    hap_pattern,
):
    """Plot contig-to-reference PAF alignments in final AGP coordinates."""
    from .plot import plot_reference_dotplot

    plot_reference_dotplot(
        paf,
        agp,
        output,
        min_mapq=min_mapq,
        min_identity=min_identity,
        max_alignments=max_alignments,
        dpi=dpi,
        hap_pattern=hap_pattern,
    )


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.option(
    '-m',
    '--matrix',
    metavar='COOL',
    help="Contacts matrix stored by Cool format.",
    required=True,
    type=click.Path(exists=True)
)
@click.option(
    '-a',
    '--agp',
    metavar='AGP',
    type=click.Path(exists=True)
)
@click.option(
    '--auto-copy/--no-auto-copy',
    default=True,
    show_default=True,
    help='Detect repeated AGP components and distribute their contact signal '
         'evenly across copies.',
)
# @click.option(
#     '--factor',
#     '-k',
#     help='Factor of plot matrix. '
#             'If you input 10k matrix and want to plot heatmap at 500k, '
#             'factor should be set with 50.',
#     type=int,
#     default=50,
#     show_default=True
# )
@click.option(
    '-bs',
    '--binsize',
    metavar='STR',
    help='Bin size of the heatmap you want to plot. '
            ' Enabled suffix with k or m. [defalt: input matrix binsize]',
    default=None,
)
@click.option(
    '--no-adjust',
    'no_adjust',
    help='Matrix is chromosome-level, no need adjust.',
    default=False,
    is_flag=True,
    show_default=True,
    hidden=True,
)
@click.option(
    '--only-adjust',
    'only_adjust',
    help='Only adjust the matrix by agp, do not need plot the heatmap.',
    default=False,
    is_flag=True,
    show_default=True,
)
# @click.option(
#     '--coarsen',
#     'coarsen',
#     help='Need coarsen matrix to base bin size * k resolution, when only plot mode (agp not specified).',
#     default=False,
#     is_flag=True,
#     show_default=True
# )
# @click.option(
#     '--no-coarsen',
#     'no_coarsen',
#     help='The resolution of matrix is already for plotting, no need coarsen, when after adjust mode (agp specified).',
#     default=False,
#     is_flag=True,
#     show_default=True
# )
@click.option(
    '--only-coarsen',
    'only_coarsen',
    help='Only coarsen the input matrix, do not need plot the heatmap.',
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    '--only-plot',
    'only_plot',
    help='Only plot the matrix.',
    default=False,
    is_flag=True,
    show_default=True,
    hidden=True,
)
@click.option(
    '-o',
    '--output',
    help='Output path of file, can be specified multiple times to output multiple files (e.g., -o plot.pdf -o plot.png), default is `plot.heatmap.png`.',
    default=["plot.heatmap.png"],
    show_default=True,
    multiple=True,
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads. Used in matrix balance.',
    type=int,
    default=8,
    metavar='INT',
    show_default=True,
)
@click.option(
    "-s",
    "--scale",
    metavar="STR",
    help="Method of contact normalization",
    default="none",
    type=click.Choice(["log1p", "log", "none"]),
    show_default=True,
)
@click.option(
    "--triangle",
    is_flag=True,
    help="Plot the heatmap in triangle",
    default=False,
)
@click.option(
    "--lower-left",
    is_flag=True,
    help="Plot the heatmap in lower left of square, default is upper right.",
    default=False,
)
@click.option(
    "-vmin",
    "--vmin",
    metavar="FLOAT",
    default=None,
    type=float,
    show_default=True,
)
@click.option(
    "-vmax",
    "--vmax",
    metavar="FLOAT",
    default=None,
    type=float,
    show_default=True,
)
@click.option(
    '-c',
    '--chromosomes',
    help='Chromosomes and order in which the chromosomes should be plotted. '
            'Comma seperated. or a one column file',
    default=''
)
@click.option(
    '-r',
    '--regex',
    is_flag=True,
    help='Regular expression of chromosomes, only used for `--chromosomes`, e.g. `Chr01g.*`. '
    'Support multiple regex with "," seperated, e.g. `Chr01g.*,Chr02g.*`.',
    default=False
)
@click.option(
    "-dns",
    "--disable-natural-sort",
    is_flag=True,
    help="Disable natural sort of chromosomes, only used for `--chromosomes` or `--only-chr`",
    default=False,
)
@click.option(
    '-pc',
    '--per-chromosomes',
    '--per-chromosome',
    'per_chromosomes',
    help='Instead of plotting the whole matrix, '
            'each chromosome is plotted next to the other.',
    is_flag=True,
    default=False
)
@click.option(
    '-oc',
    '--only-chr',
    help='Only plot the chromosomes that ignore unanchored contigs. '
         'When `--chromosomes` specifed, this parameter will be ignored. '
         'The default use prefix of `Chr` to find the chromosomes. '
        '`--chr-prefix` can be used to change this.',
    is_flag=True,
    default=False
)
@click.option(
    '-cp',
    '--chr-prefix',
    metavar="STR",
    help="Prefix of the chromosomes, only used for `--only-chr`",
    default=r'Chr|chr|group',
    show_default=True
)
@click.option(
    '-hp',
    '--hap-pattern',
    metavar="STR",
    help="Regex pattern of haplotype",
    default=r'(Chr\d+)g(\d+)',
    show_default=True
)
@click.option(
    '--group-by-homolog',
    help="""
    Group chromosomes by homologous pairs according to `--hap-pattern`.
    Only effective when `--per-chromosomes` is set.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-cpr',
    '--chrom-per-row',
    'chrom_per_row',
    help='Number of chromosome plot in each row',
    type=int,
    default=4,
    show_default=True
)
@click.option(
    '-W',
    '--width',
    metavar='FLOAT',
    help='Width of figure, default automaticly set',
    type=float,
    default=None,
    show_default=True,
)
@click.option(
    '-H',
    '--height',
    metavar='FLOAT',
    help='Height of figure, default automaticly set',
    type=float,
    default=None,
    show_default=True,
)
@click.option(
    '--fontsize',
    metavar="INT",
    help="Fontsize of the ticks, default is auto",
    type=int,
    default=None,
    show_default=True
)
@click.option(
    '-dpi',
    '--dpi',
    help='Resolution for the image.',
    default=600,
    show_default=True
)
@click.option(
    '-cmap',
    "-cm",
    '--cmap',
    "--colormap",
    help="""
    Colormap of heatmap. 
    Available values can be seen : 
    https://pratiman-91.github.io/colormaps/ 
    and http://matplotlib.org/examples/color/colormaps_reference.html and `whitered` .
    """,
    default=COLORMAP,
    show_default=True
)
@click.option(
    '--cbar-bottom',
    help="""
    Set the colorbar bottom.
    """,
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    '-wr',
    '--whitered',
    help="""
    Preset of `--scale none --colormap whitered`
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--balance',
    help="""
    balance the matrix.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--balanced',
    help="""
    Plot balanced values, which need cool have weights columns in bins.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--plot-cis-only',
    help="""
    Only show the cis contacts.
    """,
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    '--plot-hap-only',
    help="""
    Only show the inner-haplotype contacts.
    """,
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    '--add-hap-border',
    help="""
    Add border between haplotypes, effective when `--hap-pattern` is set consistent with the chromosome name. 
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--hap-border-color',
    help="""
    Color of border between haplotypes, effective when `--add-hap-border` is set.
    """,
    default='black',
    show_default=True
)
@click.option(
    '--hap-border-width',
    help="""
    Width of border between haplotypes, effective when `--add-hap-border` is set.
    """,
    default=0.5,
    type=float,
    show_default=True
)
@click.option(
    '--add-hap-shadow',
    help="""
    Add shadow between haplotypes, effective when `--hap-pattern` is set consistent with the chromosome name.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--hap-shadow-color',
    help="""
    Color of shadow between haplotypes, effective when `--add-hap-shadow` is set.
    """,
    default='grey',
    show_default=True
)
@click.option(
    '--hap-shadow-alpha',
    help="""
    Alpha of shadow between haplotypes, effective when `--add-hap-shadow` is set.
    """,
    default=0.1,
    type=float,
    show_default=True
)
@click.option(
    '--yticks-as-hap',
    help="""
    Set y ticks as haplotype, only effective when `--hap-pattern` is set consistent with the chromosome name.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--add-chrom-border',
    help="""
    Add border of chromosome. 
    """,
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-nl',
    '--no-lines',
    'no_lines',
    help="""
    Don't add dash line in chromosome boundaries.
    """,
    default=False,
    show_default=True,
    is_flag=True,
)
@click.option(
    '--line-color',
    help="""
    Color of line in chromosome boundaries.
    """,
    default='black',
    show_default=True
)
@click.option(
    '--line-width',
    help="""
    Width of line in chromosome boundaries.
    """,
    default=0.5,
    type=float,
    show_default=True
)
@click.option(
    '--line-style',
    help="""
    Style of line in chromosome boundaries.
    """,
    default='--',
    show_default=True
)
@click.option(
    '-nxt',
    '--no-x-ticks',
    'no_x_ticks',
    help="""
    Don't add ticks in x axis, overridden by `--no-ticks`.
    """,
    default=False,
    show_default=True,
    is_flag=True,
)
@click.option(
    '-nyt',
    '--no-y-ticks',
    'no_y_ticks',
    help="""
    Don't add ticks in y axis, overridden by `--no-ticks`.
    """,
    default=False,
    show_default=True,
    is_flag=True,
)
@click.option(
    '-nt',
    '--no-ticks',
    'no_ticks',
    help="""
    Don't add ticks both in x axis and y axis.
    """,
    default=False,
    show_default=True,
    is_flag=True,
)
@click.option(
    '-rx',
    '--rotate-xticks',
    'rotate_xticks',
    help="Rotate the x ticks",
    is_flag=True,
    default=True, 
    show_default=True
)
@click.option(
    '-ry',
    '--rotate-yticks',
    'rotate_yticks',
    help="Rotate the x ticks",
    is_flag=True,
    default=False, 
    show_default=True
)
@click.option(
    '--avoid-overlap-yticks',
    help="Avoid overlap yticks",
    is_flag=True,
    default=False, 
    show_default=True
)
@click.option(
    '--ytick-min-dist',
    help="Minimum distance between showing yticks, only using for `--avoid-overlap-yticks",
    default=20,
    type=float,
    show_default=True
)
def plot(matrix, 
            agp, 
            auto_copy,
            binsize,
            no_adjust, 
            only_adjust, 
            # coarsen,
            # no_coarsen,
            only_coarsen,
            only_plot, 
            output,
            threads, 
            scale,
            triangle,
            lower_left,
            vmin,
            vmax,
            chromosomes, 
            regex,
            disable_natural_sort,
            per_chromosomes,
            only_chr,
            chr_prefix,
            hap_pattern,
            group_by_homolog,
            chrom_per_row, 
            width,
            height,
            fontsize,
            dpi, 
            cmap,
            cbar_bottom,
            whitered,
            balance,
            balanced,
            plot_cis_only,
            plot_hap_only,
            add_hap_border,
            hap_border_color,
            hap_border_width,
            add_hap_shadow,
            hap_shadow_color,
            hap_shadow_alpha,
            yticks_as_hap,
            add_chrom_border,
            no_lines,
            line_color,
            line_width,
            line_style,
            no_x_ticks,
            no_y_ticks,
            no_ticks,
            rotate_xticks,
            rotate_yticks,
            avoid_overlap_yticks,
            ytick_min_dist):
    """
    Adjust or Plot the contacts matrix after assembling.

    > **Usage:**
    > - adjust the matrix by agp and plot a heatmap 
    ```bash
    cphasing plot -a groups.agp -m sample.10000.cool -o groups.500k.wg.png
    ```
    > - adjust the matrix by agp and plot a 100k resolution heatmap
    ```bash
    cphasing plot -a groups.agp \\
        -m sample.10000.cool \\
        -o groups.100k.wg.png \\
        -bs 100k
    ```
    > - only plot a heatmap
    ```bash
    cphasing plot -m sample.100k.cool -o sample.100k.png
    ```
    > - Plot some chromosomes 
    ```bash
    cphasing plot -m sample.100k.cool -c Chr01,Chr02 -o Chr01_Chr02.100k.png
    ```
    """
    import cooler
    from .plot import (
        adjust_matrix,
        coarsen_matrix, 
        balance_matrix,
        plot_heatmap
        
    )
    coarsen = False
    no_coarsen = False
    if agp is None:
        only_plot = True 
        if not only_coarsen:
            logger.info( "Only plot the matrix. "
                    "If you want to adjust matrix to chromosome-level, please provide agp file. ")
        else:
            logger.info("Only coarsen the input matrix.")

    if not cooler.fileops.is_cooler(matrix):
        logger.error(f"Input file `{matrix}` is not a cool file.")
        sys.exit(-1)

    cool = cooler.Cooler(matrix)
    cool_binsize = cool.info['bin-size']
    
    if cool_binsize is None:
        bins = cool.bins()[:]
        cool_binsize = np.argmax(np.bincount(bins['end'] - bins['start']))
   
        
    if binsize is None and agp is not None:
        binsize = "500k"

    if binsize is not None:
        binsize = humanized2numeric(binsize)
        if binsize < cool_binsize:
            logger.warning(f"The matrix's binsize is larger than the specified binsize, "
                        f"set the heatmap's `{binsize}` to `{to_humanized2(cool_binsize)}`.")
            binsize = cool_binsize
            factor = 1
        elif binsize > cool_binsize:
            factor = binsize // cool_binsize
            
            
            if cool_binsize * factor < binsize:
                logger.warning(f"The input matrix's binsize is smaller than the heatmap's {to_humanized2(binsize)}, "
                                f"the specified binsize ({to_humanized2(binsize)}) should be equal to `integer * {to_humanized2(cool_binsize)}`, "
                               f" automaticly set the binsize to {to_humanized2(cool_binsize * factor)}.")
            else:
                logger.info(f"The input matrix's binsize is smaller than the heatmap's {to_humanized2(binsize)}, "
                        f"coarsen the matrix's binsize to {to_humanized2(cool_binsize * factor)}.")
            coarsen = True
        else:
            factor = 1
            coarsen = False
    else:
        factor = 1
        binsize = cool_binsize


    if not only_plot:
        if not no_adjust:
            if not no_coarsen:
                matrix = adjust_matrix(
                    matrix, agp, threads=threads, coarsen_factor=factor,
                    auto_copy=auto_copy)
            else:
                matrix = adjust_matrix(
                    matrix, agp, threads=threads, auto_copy=auto_copy)

        if only_adjust:
            sys.exit()
        
        # if not no_coarsen and factor > 1:
        #     matrix = coarsen_matrix(matrix, cool_binsize, factor, None, threads)   
    
    else:
        if only_coarsen or coarsen:
            matrix = coarsen_matrix(matrix, cool_binsize, factor, None, threads)   


    if chromosomes:
        chromnames = cooler.Cooler(matrix).chromnames
        
        if op.exists(chromosomes):
            logger.info(f"Load chromosomes list from the file `{chromosomes}`.")
            query_list = [i.strip().split("\t")[0] for i in open(chromosomes) if i.strip()]
        else:
            query_list = chromosomes.strip().strip(",").split(',')
            
        if regex:
            chromosomes = []
            seen = set()
            for p in query_list:
                _regex = re.compile(p)
                for chrom in chromnames:
                    if chrom not in seen and _regex.search(chrom):
                        chromosomes.append(chrom)
                        seen.add(chrom)
            if not disable_natural_sort:
                logger.info("Sort the chromosomes by natural sort, set the `--disable-natural-sort` to disable.")
                chromosomes = natsorted(chromosomes)   
                 
            logger.info(f"Find chromosomes: {' '.join(chromosomes)}")
        else:
            chromosomes = list(filter(lambda x: x in chromnames, query_list))
            if not chromosomes:
                logger.warning(f"Specified chromosomes not found in the matrix, please check the input, "
                                f"or add `--regex` to use regular expression to find the chromosomes. "
                                f"Plotting all chromosomes.")
            else:
                not_found_chromosomes = list(filter(lambda x: x not in chromnames, query_list))
                if not_found_chromosomes:
                    logger.warning(f"These chromosomes not found in the matrix: {', '.join(not_found_chromosomes)}")
                 
    # if op.exists(chromosomes):
    #     logger.info(f"Load chromosomes list from the file `{chromosomes}`.")
    #     chromosomes = [i.strip().split("\t")[0] for i in open(chromosomes) if i.strip()]
        
    # else:
    #     if chromosomes:
    #         chromnames = cooler.Cooler(matrix).chromnames
    #         if regex:

    #             patterns = chromosomes.strip().strip(",").split(',')
    #             combined_pattern = "|".join(f"(?:{p})" for p in patterns)
    #             _regex = re.compile(combined_pattern)
    #             chromosomes = list(filter(lambda x: _regex.search(x), chromnames))
    #             logger.info(f"Find chromosomes: {' '.join(chromosomes)}")

    #         else:
    #             chromosomes = chromosomes.strip().strip(",").split(',')
    #             if len(chromosomes) == 1:
    #                 pass
    #             else:
    #                 chromosomes = list(filter(lambda x: x in chromnames, chromosomes))

    #                 if not chromosomes:
    #                     logger.warning(f"Specified chromosomes not found in the matrix, please check the input, "
    #                                     f"or add `--regex` to use regular expression to find the chromosomes. "
    #                                     f"Plotting all chromosomes.")
                        
    #                 else:
    #                     not_found_chromosomes = list(filter(lambda x: x not in chromnames, chromosomes))
    #                     if not_found_chromosomes:
    #                         logger.warning(f"These chromosomes not found in the matrix: {', '.join(not_found_chromosomes)}")
                 
        
    if not chromosomes and only_chr:
        logger.info(f"Only plot the chromosomes (--chr-prefix='{chr_prefix}.*') that ignore unanchored contigs.")
        regex = re.compile(f"^{chr_prefix}")
        chroms = cooler.Cooler(matrix).chromnames
        chromosomes = list(filter(lambda x: regex.findall(x), chroms))
        if len(chromosomes) == 0:
            logger.warning(f"Chromosomes with prefix `{chr_prefix}` not found in the matrix, plotting all chromosomes.")

    if chromosomes and only_chr:
        if not disable_natural_sort:
            logger.info("Sort the chromosomes by natural sort, set the `--disable-natural-sort` to disable.")
            chromosomes = natsorted(chromosomes)
   
    if balance:
        cool = cooler.Cooler(matrix)
        
        if_balance = False
        try:
            cool.bins()[:]['weight']
            if balanced:
                logger.warning("Weight existed in matrix, "
                            "the `--balanced --balance` parameter added, force execute balance.")
                if_balance = True  
            else:
                balanced = True
                logger.warning("Weight existed in matrix, skip the balance step, "
                        "or add `--balanced --balance` to force rerun balance.")
        except KeyError:

            if_balance = True

        if if_balance:
            if chromosomes:
                chroms = cool.chromnames
                length = cool.chromsizes[:]
                black_chroms = list(set(chroms) - set(chromosomes))
                logger.info(f"Only balance the {len(chromosomes)} specified chromosomes.")
                length = length.loc[black_chroms]
                black_bed_df = length.reset_index()
                black_bed_df['start'] = 0
                black_bed_df.columns = ['chrom', 'end', 'start']
                black_bed_df = black_bed_df[['chrom', 'start', 'end']]
                if black_bed_df.shape[0] == 0:
                    black_bed = None
                else:
                    black_bed = "tmp.balance.blacklist.bed"
                    black_bed_df.to_csv(black_bed, sep="\t", index=False, header=False)
            else:
                black_bed = None
   
            balance_matrix(matrix, black_bed=black_bed, threads=threads)
            balanced = True

    
    if no_ticks:
        xticks = False 
        yticks = False
    else:
        if no_x_ticks:
            xticks = False
        else: 
            xticks = True 
        if no_y_ticks:
            yticks = False
        else:
            yticks = True

    if balanced:
        cool = cooler.Cooler(matrix)
        try:
            cool.bins()[:]['weight']
            logger.info("Plot the balanced matrix.")
        except KeyError:
            logger.warning("There is not column of `bins/weight` in cool file, set `balanced=False`, if you wan plot balanced matrix, please add `--balance` parameter.")
            balanced = False
    
    if whitered:
        logger.info("You have specified `--whitered`, set `--scale none --cmap whitered`.")
        scale = "none"
        cmap = "whitered"

    if not only_coarsen:
        plot_heatmap(matrix,
                output,
                chromosomes=chromosomes,
                hap_pattern=hap_pattern,
                per_chromosomes=per_chromosomes,
                group_by_homologs=group_by_homolog,
                chrom_per_row=chrom_per_row,
                figwidth=width,
                figheight=height,
                fontsize=fontsize,
                dpi=dpi,
                cmap=cmap, 
                cbar_bottom=cbar_bottom,
                scale=scale,
                triangle=triangle,
                lower_left=lower_left,
                plot_cis_only=plot_cis_only,
                plot_hap_only=plot_hap_only,
                vmin=vmin,
                vmax=vmax,
                balanced=balanced,
                xticks=xticks, 
                yticks=yticks,
                rotate_xticks=rotate_xticks,
                rotate_yticks=rotate_yticks,
                avoid_overlap_yticks=avoid_overlap_yticks,
                ytick_min_dist=ytick_min_dist,
                add_hap_border=add_hap_border,
                hap_border_color=hap_border_color,
                hap_border_width=hap_border_width,
                add_hap_shadow=add_hap_shadow,
                hap_shadow_color=hap_shadow_color,
                hap_shadow_alpha=hap_shadow_alpha,
                yticks_as_hap=yticks_as_hap,
                add_chrom_border=add_chrom_border,
                add_lines=False if no_lines else True,
                line_color=line_color,
                line_width=line_width,
                line_style=line_style,
                threads=threads)



@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, hidden=True)
@click.option(
    '-a',
    '--agp',
    help="agp file.",
    metavar='AGP',
    default=None,
    type=click.Path(exists=True),
)
@click.option(
    '-m',
    '--matrix',
    metavar='COOL',
    help="Contacts matrix stored by Cool format.",
    required=True,
    type=click.Path(exists=True)
)
@click.option(
    '-o',
    '--output',
    help='Output path of file.',
    type=click.File('w'),
    default=sys.stdout
)
@click.option(
    '--rename',
    help="Rename chromosomes based on sorted order.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-hp',
    '--hap-pattern',
    metavar="STR",
    help="Regex pattern of haplotype, e.g., 'Chr01g1', use pattern '(Chr\d+)g(\d+)'",
    default=r'(Chr\d+)g(\d+)',
    show_default=True
)
def sort_chromosomes(
                    agp,
                    matrix,
                    output,
                    rename,
                    hap_pattern
                    ):
    """
    Sort chromosomes by their interaction patterns.
    """
    from .plot import sort_chromosomes_grouped
    _, c = sort_chromosomes_grouped(matrix)

    rename_map = {}
    if rename:
        regex = re.compile(hap_pattern)
        if len(c) > 0 and any(regex.search(i) for i in c):
            seen_groups = {}
            group_cnt = 1
            
            group_hap_counts = {}
            for chrom in c:
                m = regex.search(chrom)
                if m:
                    orig_group = m.group(1)
                    
                    if orig_group not in seen_groups:
                        seen_groups[orig_group] = group_cnt
                        group_cnt += 1
                    
                    new_idx = seen_groups[orig_group]

                    if new_idx not in group_hap_counts:
                        group_hap_counts[new_idx] = 1
                    else:
                        group_hap_counts[new_idx] += 1
                        
                    new_suffix = group_hap_counts[new_idx]
                    new_name = f"Chr{new_idx}g{new_suffix}"
                    rename_map[chrom] = new_name
                else:
                    rename_map[chrom] = chrom
        else:
            chr_idx = 1
            for old in c:
                if old.startswith('group') or old.startswith('Chr'):
                    rename_map[old] = f"Chr{chr_idx}"
                    chr_idx += 1
                else:
                    rename_map[old] = old

    if agp:
        agp_df = pd.read_csv(agp, sep="\t", header=None)
        
        sort_map = {name: i for i, name in enumerate(c)}
        agp_df['chrom_order'] = agp_df[0].map(sort_map)
        
        agp_df = agp_df.sort_values(['chrom_order', 1])
        
        if rename:
            agp_df[0] = agp_df[0].map(rename_map).fillna(agp_df[0])
            
        agp_df = agp_df.drop(columns=['chrom_order'])
        
        agp_df.to_csv(output, sep="\t", index=False, header=False)

    else:
        if rename:
            for chrom in c:
                print(f"{chrom}\t{rename_map.get(chrom, chrom)}", file=output)
        else:
            print("\n".join(c), file=output)

## hic subcommand
from .hic.cli import hic


@cli.group(cls=CommandGroup, hidden=True, 
           short_help='Evaluation tools.', epilog=__epilog__, no_args_is_help=True)
@click.pass_context
def evaluator(ctx):
    """
    **Lack of validation**, please dont use these function.
    """
    pass


@evaluator.command(short_help="Evalutate the synteny correlation index")
@click.option(
    "-a",
    "--anchor",
    metavar="STR",
    help="Lift over anchor file of `query.ref.anchor`",
    required=True,
)
@click.option(
    "-b1",
    "--bed1",
    help="bedfile of query genome",
)
@click.option(
    "-b2",
    "--bed2",
    help="bedfile of reference genome",
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def sci(anchor, bed1, bed2, output):
    from .evaluate import synteny_correlation_index
    synteny_correlation_index(anchor, bed1, bed2, output)


@evaluator.command(short_help="Evalutate the allele completeness index")
@click.option(
    "-m",
    "--mono-bed",
    metavar="STR",
    help="Monoploid bed file",
    required=True,
)
@click.option(
    "-c",
    "--contig-bed",
    metavar="STR",
    help="Contig gff file",
    required=True,
)
@click.option(
    "-p",
    "--poly-bed",
    metavar="STR",
    help="Polyploid gff file",
    required=True,
)
@click.option(
    "-n",
    "--ploidy",
    metavar="INT",
    help="Ploid level",
    required=True,
    type=int,
)
def aci(mono_bed, contig_bed, poly_bed, ploidy):
    from .evaluate import allelic_completeness_index
    allelic_completeness_index(mono_bed, contig_bed, poly_bed, ploidy)


@evaluator.command(short_help="Estimate the highly homologous ratio")
@click.option(
    "-f",
    "--fasta",
    metavar="STR",
    help="Fasta file",
    required=True,
)
@click.option(
    '-ms',
    '--min-similarity',
    metavar='FLOAT',
    default=0.999,
    type=click.FloatRange(0, 1.0),
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
@click.option(
    '--aligner',
    metavar="STR",
    help="alinger",
    type=click.Choice(['wfmash', 'minigraph']),
    default='minigraph',
    show_default=True,
)
def homo(fasta, min_similarity, threads, aligner):
    from .evaluator.seqeval import HomoAnalysis
    ha = HomoAnalysis(fasta=fasta,
                      min_similarity=min_similarity,
                      threads=threads,
                      aligner=aligner)
    ha.run()

@evaluator.command(short_help='Calculate the allelic error rate', hidden=True)
@click.argument(
    "cluster",
    metavar='Cluster',
    type=click.Path(exists=True)
)
@click.argument(
    'alleletable',
    metavar='AlleleTable',
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="contigsizes",
    type=click.Path(exists=True),
)
def allelic_error(cluster, alleletable, contigsizes):
    from .evaluate import allelic_error
    allelic_error(cluster, alleletable, contigsizes)


@evaluator.command(short_help="Evaluate the switch errors by ultra-long reads")
@click.option(
    "-f",
    "--fasta",
    metavar="STR",
    help="Fasta file",
    required=True,
)
@click.option(
    "-i",
    "--reads",
    metavar="STR",
    help="Reads file path, multiple file use comma separated",
    required=True,
)
@click.option(
    '-w',
    '--window',
    help='window size',
    default=5000,
    show_default=True,
    type=int
)
@click.option(
    '-m',
    '--min-windows',
    'min_windows',
    help='minimum windows of read',
    default=3,
    show_default=True,
    type=int,
)
@click.option(
    '-g',
    '--max-gap',
    'max_gap',
    help='maximum gap of two adjency alignments',
    default=1000000,
    show_default=True,
    type=int,
)
@click.option(
    '--hifi',
    help="Input hifi data.",
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
@click.option(
    '-o',
    '--output',
    help='output file prefix',
    default='output',
    show_default=True
)
def sw(fasta, reads, window, min_windows, 
       max_gap, hifi, threads, output):
    from .evaluator.onteval import SwitchError
    se = SwitchError(fasta, reads,
                    window=window,
                    min_windows=min_windows,
                    maximum_gap=max_gap,
                    is_hifi=hifi,
                    threads=threads,
                    outprefix=output)
    se.run()


@evaluator.command(short_help='Analysis sequences compoent by hifi or ont reads ')
@click.option(
    "-f",
    "--fasta",
    metavar="STR",
    help="Fasta file",
    required=True,
)
@click.option(
    "-i",
    "--reads",
    metavar="STR",
    help="Reads file path, multiple file use comma separated",
    required=True,
)
@click.option(
    '-w',
    '--window',
    help='window size',
    default=5000,
    show_default=True,
    type=int
)
@click.option(
    '-s',
    '--step',
    help='step size',
    default=1000,
    show_default=True,
    type=int
)
@click.option(
    '-m',
    '--min-windows',
    'min_windows',
    help='minimum windows of read',
    default=2,
    show_default=True,
    type=int,
)
@click.option(
    '--is-ont',
    help="Input ont data.",
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=10,
    metavar='INT',
    show_default=True,
)
@click.option(
    '-o',
    '--output',
    help='output file prefix',
    default='output',
    show_default=True
)
def ca(fasta, reads, window,
        step, min_windows,
       is_ont, threads, output):
    from .evaluator.onteval import ComponentAnalysis
    ca = ComponentAnalysis(fasta, reads, 
                           window=window, step=step,
                           min_windows=min_windows,
                           is_ont=is_ont,
                           threads=threads,
                           output=output)
    ca.run()

@evaluator.command(short_help="Evaluate the scaffolding quality on simulation data")
@click.argument(
    "truth_agp",
    type=click.Path(exists=True),
)
@click.argument(
    "test_agp",
    type=click.Path(exists=True),
)
def scaf_eval(truth_agp, test_agp):
    """
    Evaluate the scaffolding quality on simulation data.

        TRUTH_AGP : Path of ground truth agp file.

        TEST_AGP : Path of test agp file.
        
    """
    
    from .evaluator.scaffoldeval import scaf_eval

    scaf_eval(truth_agp, test_agp)


@cli.group(cls=CommandGroup, short_help='Misc tools.', epilog=__epilog__, no_args_is_help=True)
@click.pass_context
def utils(ctx):
    pass


@utils.command(
    "standardize-agp",
    cls=RichCommand,
    short_help="Assign canonical chromosome and haplotype names to an AGP.",
    epilog=__epilog__,
    no_args_is_help=True,
)
@click.argument(
    "input_agp",
    metavar="AGP",
    type=click.Path(exists=True, dir_okay=False),
)
@click.option(
    "-n",
    "--groups",
    "group_spec",
    metavar="CHROMOSOMES:PLOIDY",
    required=True,
    help="Chromosome and ploidy specification used for canonical names.",
)
@click.option(
    "-o",
    "--output",
    metavar="OUTPUT_AGP",
    default="groups.standardized.agp",
    show_default=True,
)
@click.option(
    "--use-input-order",
    is_flag=True,
    help="Assign canonical names in the existing AGP object order.",
)
def standardize_agp(input_agp, group_spec, output, use_input_order):
    """Standardize scaffold names without reference alignment."""
    from .pipeline.pipeline import _run_standard_agp_rename

    output_path = Path(output).absolute()
    _run_standard_agp_rename(
        input_agp=input_agp,
        workdir=output_path.parent,
        n=group_spec,
        use_input_order=use_input_order,
        output=output_path,
    )


@utils.command(
    "orient-agp",
    cls=RichCommand,
    short_help="Orient and order AGP groups using a monoploid reference.",
    epilog=__epilog__,
    no_args_is_help=True,
)
@click.argument(
    "input_agp",
    metavar="AGP",
    type=click.Path(exists=True, dir_okay=False),
)
@click.option(
    "-r", "--ref", required=True,
    type=click.Path(exists=True, dir_okay=False),
    metavar="REFERENCE_FASTA",
)
@click.option(
    "-f", "--fasta", required=True,
    type=click.Path(exists=True, dir_okay=False),
    metavar="DRAFT_FASTA",
)
@click.option(
    "--aligner",
    type=click.Choice(["minimap2", "minigraph", "wfmash"]),
    default="minigraph",
    show_default=True,
)
@click.option(
    "--shared-paf",
    type=click.Path(exists=True, dir_okay=False),
    help="Reuse an existing contig-to-reference alignment.",
)
@click.option("--min-mapq", type=click.IntRange(min=0), default=1, show_default=True)
@click.option(
    "--min-identity",
    type=click.FloatRange(min=0.0, max=1.0),
    default=0.90,
    show_default=True,
)
@click.option("-t", "--threads", type=int, default=4, show_default=True)
@click.option("--force", is_flag=True, help="Regenerate the reference alignment.")
@click.option(
    "-o", "--output",
    default="groups.reference.oriented.agp",
    show_default=True,
    metavar="OUTPUT_AGP",
)
def orient_agp(
    input_agp,
    ref,
    fasta,
    aligner,
    shared_paf,
    min_mapq,
    min_identity,
    threads,
    force,
    output,
):
    """Orient/order groups without adopting reference chromosome names."""
    from .pipeline.pipeline import _run_mono_agp_orientation

    output_path = Path(output).absolute()
    _run_mono_agp_orientation(
        ref=ref,
        fasta=fasta,
        input_agp=input_agp,
        workdir=output_path.parent,
        aligner=aligner,
        force=force,
        threads=threads,
        shared_paf=shared_paf,
        min_mapq=min_mapq,
        min_identity=min_identity,
        output=output_path,
    )


@utils.command(
    "organize-scaffolding",
    cls=RichCommand,
    short_help="Move step-4 intermediate files into the intermediate directory.",
)
@click.argument(
    "workdir",
    metavar="SCAFFOLDING_DIR",
    type=click.Path(exists=True, file_okay=False),
    default=".",
)
def organize_scaffolding(workdir):
    """Keep only public results and reproducibility files at step-4 top level."""
    from .pipeline.pipeline import _organize_scaffolding_outputs

    _organize_scaffolding_outputs(workdir)

@utils.command(cls=RichCommand, short_help='Convert agp to assembly file.', epilog=__epilog__, no_args_is_help=True, )
@click.argument(
    "agpfile",
    metavar="AGP",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
@click.option(
    "--add_gap",
    metavar="Bool",
    is_flag=True,
    default=False,
    show_default=True,
    help="add gap into assembly."
)
def agp2assembly(agpfile, output, add_gap):
    """
    Convert agp to cluster file.

    AGP : Path to agp file.
    """
    from .agp import agp2assembly
    agp2assembly(agpfile, output, add_gap)


@utils.command(cls=RichCommand, short_help='Convert agp to cluster file.', epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "agpfile",
    metavar="AGP",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def agp2cluster(agpfile, output):
    """
    Convert agp to cluster file.

    AGP : Path to agp file.
    """
    from .agp import agp2cluster
    agp2cluster(agpfile, output)


@utils.command(cls=RichCommand, short_help='Convert agp to fasta file.', epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "agpfile",
    metavar="AGP",
    type=click.Path(exists=True)
    )
@click.argument(
    "fasta",
    metavar="Fasta",
    type=click.Path(exists=True)

)
@click.option(
    "-o",
    "--output",
    help="Output of results",
    type=click.File('w'),
    default=sys.stdout
)
@click.option(
    "-c",
    "--contig",
    "--contigs",
    "contig",
    help="Outptu raw contig-level fasta",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    "-nc",
    "--new-contig",
    "--new-contigs",
    "new_contig",
    help="output new contigs with joining multiple contigs into new contigs",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '--skip-gap',
    help="Skip gap sequences in agp file.",
    is_flag=True,
    default=False,
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
    hidden=True

)
def agp2fasta(agpfile, fasta, output, contig, new_contig,
              skip_gap, threads):
    """
    Convert agp to fasta

        AGP: Path of AGP file

        FASTA: Path of draft assembly
    """
    from .agp import agp2fasta
    from .utilities import read_fasta
    fasta = read_fasta(fasta)
    
    if contig:
        if new_contig:
            logger.info("Output contig-level fasta, which means joining multiple contigs into new contigs according to agp file, "
                        "if you want to output raw contigs without joining, please set `--contigs` parameter.")
            contig = 'block'
        else:
            
            logger.warning("The `--contig` and `--new-contig` parameters are both set, "
                            "the `--new-contig` parameter will be ignored, and output contig-level fasta.")

            contig = "raw"
    else:
        if new_contig:
            logger.info("Output new contigs with joining multiple contigs into new contigs, "
                        "if you want to output raw contig-level fasta, please set `--contig` parameter.")
            contig = "block"
        else:
            logger.info("Output chromosome-level fasta, which means joining multiple contigs into new contigs according to agp file, "
                        "if you want to output raw contigs without joining, please set `--contigs` parameter.")
            


    agp2fasta(agpfile, fasta, output, contig,
              skip_gap=skip_gap, threads=threads)


@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "agp",
    metavar="AGP",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--outdir",
    metavar='STR',
    help="Output directory of tour.",
    default="tour",
    show_default=True
)
@click.option(
    "-f",
    "--force",
    default=False,
    is_flag=True,
    show_default=True,
    help="Force output."
)
def agp2tour(agp, outdir, force):
    """
    Convert agp to several tour file.

    AGP : Path to agp file
    """
    from .agp import agp2tour

    agp2tour(agp, outdir, force)

@utils.command(cls=RichCommand, short_help='Rename dupliacted contig in agp file', epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "agp",
    metavar="AGP",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results, default is stdout",
    type=click.File('w'),
    default=sys.stdout
)
def agp_dup(agp, output):
    """
    Rename duplicated contig to another name.
    Note: this function conflict with break contig with raw name, which mean breaked contig name should be renamed.
    """

    from .agp import agp_dup
    agp_dup(agp=agp, output=output)

@utils.command(cls=RichCommand, short_help='Split agp file by chromosome or homolog groups')
@click.argument(
    "agp",
    metavar="AGP",
    type=click.Path(exists=True)
)
@click.option(
    '--hap-pattern',
    metavar="STR",
    help="The pattern of haplotype in chromosome name, e.g., '(Chr\d+)g(\d+)' for 'Chr01g1', 'Chr02g2'.",
    default=r"(Chr\d+)(?:g\d+)?",
    show_default=True
)
@click.option(
    "-o",
    "--outdir",
    metavar='STR',
    help="Output directory of tour.",
    default="agp_split",
    show_default=True
)
def split_agp(agp, hap_pattern, outdir):
    """
    Split agp file by chromosome or homolog groups.
    AGP : Path to agp file
    """

    from .agp import split_agp
    split_agp(agp, hap_pattern, outdir)


@utils.command(cls=RichCommand, short_help="Convert assembly to agp file and contigs file", epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "assembly",
    metavar="Assembly",
    type=click.Path(exists=True)
)
# @click.argument(
#     "fasta",
#     metavar="Fasta",
#     type=click.Path(exists=True)

# )
@click.option(
    "-n",
    help="""
    Number of groups. If set to 0 or None, the partition will be run automatically.
    If in phasing mode, you can set to n1:n2, 
    which meaning that generate n1 groups in the first round partition
    and generate n2 groups in the second round partition. 
    Also, you can set `-n 8:0` to set the second round partition to automatical mode.
     The n2 parameter also can be set a file, which containing two columns, 
      the firse column repersent the group index from `first.clusters.txt`, and the 
       second column repersent the n2 groups in each n1 group. [default: 0]
    """,
    default=None,
    show_default=True,
)
# @click.option(
#     "-m",
#     "--max-chrom",
#     metavar="INT",
#     help="maximum number of chromosome or scaffold, and remain scaffolds will output into contig-level",
#     type=int,
#     default=None,
#     show_default=True
# )
@click.option(
    "-cp",
    "--chr-prefix",
    help="The prefix of chromosome",
    metavar="STR",
    default="Chr",
    show_default=True
)
@click.option(
    "-p",
    "--phased",
    help="Output phased chromosome name, {prefix}g{num}.",
    is_flag=True,
    default=False,
)
@click.option(
    "-s",
    "--sort",
    "sort_by_length",
    help="Sort scaffolds by scaffold-length",
    default=False,
    is_flag=True
)
@click.option(
    '-orig',
    '--original-agp',
    'original_agp',
    help='Path to the original AGP file to retain raw coordinates and no-gap characteristics.',
    type=click.Path(exists=True),
    default=None,
    show_default=True
)
@click.option(
    '-o',
    '--outprefix',
    help='output prefix, if none use the prefix of assembly',
    default=None,
    show_default=True
)
def assembly2agp(assembly, n, 
                chr_prefix, phased, sort_by_length, 
                original_agp, outprefix):
    from .agp import assembly2agp 

    n = re.split(":|x|\|", n) if n else None
    if n is not None:
        if len(n) == 1:
            n = [int(n[0])]
        elif len(n) >= 2:
            n = list(map(int, n))
    
    assembly2agp(assembly, n, 
                    chrom_prefix=chr_prefix, phased=phased,
                    sort_by_length=sort_by_length, 
                    original_agp=original_agp,
                    outprefix=outprefix)


@utils.command(cls=RichCommand, short_help='Statistics of contigsizes', epilog=__epilog__, no_args_is_help=True)
@click.argument(
    'contigsizes',
    metavar="ContigSizes",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results",
    type=click.File('w'),
    default=sys.stdout
)
def stat_contigsizes(contigsizes, output):
    from .utilities import stat_contigsizes, read_chrom_sizes

    contigsizes = read_chrom_sizes(contigsizes)
    df = stat_contigsizes(contigsizes)
    df.to_csv(output, sep='\t', index=True, header=None)


@utils.command(short_help='Statistics of AGP.')
@click.argument(
    "agp",
    metavar='AGP',
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results",
    type=click.File('w'),
    default=sys.stdout
)
def statagp(agp, output):
    """
    Statistics of AGP.

    AGP : Path to agp file.

    """
    from .agp import statagp
    
    statagp(agp, output)


@utils.command(cls=RichCommand, short_help='Statistics of ClusterTable.', epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "cluster",
    metavar='Cluster',
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="contigsizes",
    type=click.Path(exists=True),
)
@click.option(
    "-o",
    "--output",
    help="Output of results",
    type=click.File('w'),
    default=sys.stdout
)
def statcluster(cluster, contigsizes, output):
    from .core import ClusterTable
    from .utilities import read_chrom_sizes
    
    ct = ClusterTable(cluster)
    df = read_chrom_sizes(contigsizes)

    for group in ct.groups:
        _contigs = ct.data[group]
        print(group, df.loc[_contigs]['length'].sum(), file=output)

@utils.command(cls=RichCommand)
@click.argument(
    "cluster",
    metavar='Cluster',
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="Contigsizes",
    type=click.Path(exists=True),
)
@click.option(
    "--init-agp",
    metavar="STR",
    help="input a init agp to set the contig orientation, default set all to +",
    default=None,
    show_default=True,
)
@click.option(
    "-g",
    "--gap-size",
    metavar="INT",
    help="Gap size between contigs, default 100bp",
    default=100,
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    help="Output of results",
    type=click.File('w'),
    default=sys.stdout
)
def cluster2agp(cluster, contigsizes, init_agp, gap_size, output):
    """
    Convert cluster table to a pseudo agp file

        which the order and orientation of contig are pseudo

        Cluster: Path of the cluster table

        Contigsizes: Path of contig sizes 

    """
    from .core import ClusterTable
    from .agp import import_agp 
    orientation_db = {}
    ct = ClusterTable(cluster)
    if init_agp:
        agp_df, _ = import_agp(init_agp)
        tmp_df = agp_df[['id', 'orientation']]
        tmp_df.set_index('id', inplace=True)
        orientation_db = tmp_df.to_dict()['orientation']
    
    ct.to_agp(contigsizes=contigsizes, output=output, 
              orientation_db=orientation_db, gap=gap_size)


@utils.command(cls=RichCommand, short_help='Convert cluster to several count RE files.', epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "cluster",
    metavar='Cluster',
    type=click.Path(exists=True)
)
@click.argument(
    'count_re',
    metavar='CountRE',
    type=click.Path(exists=True)
)
def cluster2count(cluster, count_re):
    """
    Convert cluster to several count RE files.

    ClusterTable : Path to cluster table.

    CountRE : Path to countRE file.
    
    """
    from .core import ClusterTable
    ct = ClusterTable(cluster)
 
    ct.to_countRE(count_re)


@utils.command(cls=RichCommand, short_help='Extract fasta by cluster table')
@click.argument(
    "cluster",
    metavar='Cluster',
    type=click.Path(exists=True)
)
@click.argument(
    'fasta',
    metavar='Fasta',
    type=click.Path(exists=True)
)
def cluster2fasta(cluster, fasta):
    """
    Extract fasta by cluster table
    """
    from .core import ClusterTable
    ct = ClusterTable(cluster)
    ct.to_fasta(fasta=fasta)

@utils.command(cls=RichCommand, short_help='Convert cluster to pseudo assembly file.', epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "cluster",
    metavar='Cluster',
    type=click.Path(exists=True)
)
@click.argument(
    'fasta',
    metavar='Fasta',
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def cluster2assembly(cluster, fasta, output):
    """
    Convert cluster to a pseudo assembly file.

    ClusterTable : Path to cluster table.

    Fasta : Path to fasta file.
    
    """
    from .core import ClusterTable
    ct = ClusterTable(cluster)
 
    ct.to_assembly(fasta, output)

@utils.command(short_help='Convert cluster to pseudo tour files.')
@click.argument(
    "cluster",
    metavar='Cluster',
    type=click.Path(exists=True)
)
def cluster2tour(cluster):
    """
    Convert cluster to several pseudo tour files.

    ClusterTable : Path to cluster table.
    
    """
    from .core import ClusterTable
    ct = ClusterTable(cluster)
 
    ct.to_tour()

@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "count_re",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
@click.option(
    '--fofn',
    help="""
    If this flag is set then the countREs is a file of
    filenames corresponding to the contact tables you want to merge.
    This is workaround for when the command line gets too long.
    """,
    is_flag=True,
    default=False,
    show_default=True
)
def countRE2cluster(count_re, output, fofn):
    """
    Convert serveral count RE table to cluster file.
    """
    if fofn:
        countREs = [i.strip() for i in open(count_re) if i.strip()]
    else:
        countREs = [count_re]
    countREs = list(map(CountRE, countREs))

    group_name = list(map(lambda x: x.filename.rsplit(".", 1)[0], countREs))
    for group_name, cr in zip(group_name, countREs):
        print(f"{group_name}\t{cr.ncontigs}\t{' '.join(cr.contigs)}", 
                file=output) 

@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "fasta",
    type=click.Path(exists=True)
)
@click.option(
    '-p',
    '--pattern',
    metavar='STR',
    help="The pattern of contig name, e.g., 'h1tg000001l', use pattern '(h\d+)tg\d+'",
    default=r'(h\d+)tg\d+',
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def fa2cluster(fasta, pattern, output):
    """
    Convert fasta file to cluster file by regex pattern.
    For example, if the contig name is 'h1tg000001l', you can use pattern '(h\d+)tg\d+' to cluster contigs into two groups, which are 'h1' and 'h2'.

    FASTA: Path of fasta file.
    """
    from .utilities import cluster_from_hifiasm_haps
    from .core import ClusterTable
    cluster_dict = cluster_from_hifiasm_haps(fasta, pattern)
    ct = ClusterTable.from_dict(cluster_dict)
    ct.save(output)


@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "coolfile",
    metavar="INPUT_COOL_PATH",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def cool2depth(coolfile, output):
    """
    Calculate the depth from the cool file.
    """
    from .utilities import cool2depth
    cool2depth(coolfile, output)     


@utils.command(cls=RichCommand, short_help="Convert Pore-C table or pairs to incidence matrix.")
@click.argument(
    "contacts",
    metavar="CONTACTS",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsize",
    metavar="CONTIG_SIZES",
    type=click.Path(exists=True),
)
@click.argument(
    "output",
    metavar="OUTPUT"
)
@click.option(
    "-prs",
    "--pairs",
    "pairs",
    help="Construct from pairs file instead of pore-c table.",
    is_flag=True,
    default=False,
    show_default=True,
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    "-fmt",
    "--format",
    "out_format",
    type=click.Choice(["tsv", "npz", "mtx"]),
    default="tsv",
    help="Output format. 'tsv' for human-readable flat tab-delimited file, 'npz' for compressed scipy numpy csr matrix, 'mtx' for Matrix Market format.",
    show_default=True,
)
@click.option(
    '-t',
    '--threads',
    help='Number of threads.',
    type=int,
    default=4,
    metavar='INT',
    show_default=True,
)
def porec2incidence(contacts, contigsize, output, pairs, min_mapq, out_format, threads):
    """
    Convert Pore-C table or pairs file to incidence matrix.

    CONTACTS: Path to the Pore-C table or 4DN pairs file.

    CONTIG_SIZES: Two columns file containing contig and length.

    OUTPUT: Output matrix path.
    """
    from .hypergraph import HyperExtractor, Extractor
    from .utilities import read_chrom_sizes
    import scipy.sparse as sp
    import numpy as np

    contigsizes = read_chrom_sizes(contigsize)
    contigs = list(map(str, contigsizes.index.values.tolist()))
    contig_idx = defaultdict(None, dict(zip(contigs, range(len(contigs)))))

    logger.info("Extracting hyperedges from contacts ...")
    if not pairs:
        he = HyperExtractor(contacts, contig_idx, contigsizes.to_dict()['length'],
                            min_quality=min_mapq, threads=threads)
        hyperedges = he.edges
    else:
        e = Extractor(contacts, contig_idx, contigsizes.to_dict()['length'],
                      min_quality=min_mapq, threads=threads)
        hyperedges = e.edges

    hyperedges.to_numpy()




    if out_format == "tsv":
        logger.info(f"Writing incidence table to {output} (tsv)...")
        contig_names = [contigs[r] for r in hyperedges.row]
        df = pd.DataFrame({
            "contig": contig_names,
            "read_idx": hyperedges.col
        })
        df.to_csv(output, sep="\t", index=False)
    else:
        logger.info("Constructing sparse incidence matrix...")
      
        num_nodes = len(contigs)
        num_edges = hyperedges.col.max() + 1 if len(hyperedges.col) > 0 else 0
        H = sp.coo_matrix((np.ones(len(hyperedges.row), dtype=np.uint8), (hyperedges.row, hyperedges.col)),
                          shape=(num_nodes, num_edges))
        
        H = H.tocsc()[:, H.sum(axis=0).A1 >= 2]

        if out_format == "npz":
            logger.info(f"Saving sparse matrix to {output} (npz)...")
            sp.save_npz(output, H)
        elif out_format == "mtx":
            logger.info(f"Saving Matrix Market file to {output} (mtx)...")
            from scipy.io import mmwrite
            mmwrite(output, H)

    logger.info("Successful output incidence matrix!")

@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "hypergraph",
    metavar="INPUT_HYPERGRAPH_PATH",
   
)
@click.option(
    "-q",
    "--min-mapq",
    "min_mapq",
    default=1,
    metavar="INT",
    help="Minimum mapping quality of alignments",
    type=click.IntRange(0, 60),
    show_default=True,
)
@click.option(
    "-mc",
    "--min-contacts",
    "min_contacts",
    help="Minimum contacts of contigs",
    metavar="INT",
    type=int,
    default=5,
    show_default=True
)
@click.option(
    "-pt",
    "--prunetable",
    metavar="PATH",
    help="Path to prune table that is generated from `kprune`. [defualt: None]",
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "-cs",
    "--contigsizes",
    metavar="PATH",
    help="Path to contig sizes file, which is used to normalize contacts",
    default=None,
    show_default=True,
    type=click.Path(exists=True)
)
@click.option(
    "--use-high-order",
    metavar="PATH",
    help="Use high order to clique expansion",
    default=False,
    is_flag=True,
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    metavar="PATH",
    help="Output of expansion contacts",
    default="file_pefix.expansion.contacts",
    show_default=True
)
def hg2contacts(hypergraph, min_mapq, 
                min_contacts, prunetable, 
                contigsizes, use_high_order,
                output):
    """
    Convert hypergraph to contacts.
    """
    import msgspec
    from .algorithms.hypergraph import HyperEdges, HyperGraph, numpy_dec_hook
    from .core import PruneTable
    from .utilities import read_chrom_sizes

   
    he = msgspec.msgpack.decode(open(hypergraph, 'rb').read(), type=HyperEdges, dec_hook=numpy_dec_hook)
    he.to_numpy()
    hg = HyperGraph(he, min_quality=min_mapq)
    H = hg.incidence_matrix(min_contacts=min_contacts)
    logger.info(f"Number of edges: {H.shape[1]}")
    counts = (H.sum(axis=0)).tolist()[0]
    counts = sum(list(map(lambda x: (x * (x -1)) // 2, counts)))
    logger.info(f"Number of counts: {counts}")
    nodes = hg.nodes

    if prunetable:
        vertices_idx = {v: i for i, v in enumerate(nodes)}
        prunetable = PruneTable(prunetable)
        pair_df = prunetable.data
        pair_df['contig1'] = pair_df['contig1'].map(lambda x: vertices_idx.get(x, np.nan))
        pair_df['contig2'] = pair_df['contig2'].map(lambda x: vertices_idx.get(x, np.nan))
        pair_df = pair_df.dropna(axis=0).astype({'contig1': 'int', 'contig2': 'int', 'type': 'int'})

        prunetable.data = pair_df
        prunetable.symmetric_table()
        pair_df = prunetable.data
        pair_df = pair_df.drop_duplicates(subset=['contig1', 'contig2'])
        pair_df = pair_df.reset_index(drop=True)
        P_allelic_idx = [pair_df.loc[pair_df['type'] == 0, 'contig1'], pair_df.loc[pair_df['type'] == 0, 'contig2']]
        P_weak_idx = [pair_df.loc[pair_df['type'] == 1, 'contig1'], pair_df.loc[pair_df['type'] == 1, 'contig2']]
    else:
        P_allelic_idx = None
        P_weak_idx = None
    min_weight = 0.1
    A = hg.clique_expansion_init(H, 
                                 min_weight=min_weight,
                                 allelic_factor=0,
                                 P_allelic_idx=P_allelic_idx, 
                                 P_weak_idx=P_weak_idx,
                                 use_high_order=use_high_order)
    
    if contigsizes is not None:
        contigsizes = read_chrom_sizes(contigsizes)
    hg.to_contacts(A, nodes, output=output, min_weight=min_weight, contigsizes=contigsizes)



@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "coolfile",
    metavar="INPUT_COOL_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "outcool",
    metavar="OUTPUT_COOL_PATH"
)
@click.option(
    '-b',
    '--balanced',
    help='Load the balanced matrix. If not provided, load unbalanced counts',
    default=False,
    is_flag=True,
    show_default=True,
)
@click.option(
    '--cis',
    help='output cis contig contacts',
    default=False,
    is_flag=True,
    show_default=True
)
@click.option(
    '--min-contacts',
    'min_contacts',
    help='Minimum contacts for contig pair',
    default=1,
    show_default=True,
    type=int,
)
@click.option(
    '--no-mask-nan',
    'no_mask_nan',
    help='Do not mask nan bins.',
    default=False,
    show_default=True
)
@click.option(
    '--symmetric-upper',
    'symmetric_upper',
    default=True,
    show_default=True,
)
def merge_cool(coolfile, 
            outcool, 
            balanced,
            cis,
            min_contacts, 
            no_mask_nan,
            symmetric_upper):
    """
    merge slidewindows matrix into whole contig matrix.
    
    INPUT_COOL_PATH : Path to COOL file.

    OUTPUT_COOL_PATH : Path to output COOL file.

    """
    from .utilities import merge_matrix
    no_dia = False if cis else True
    merge_matrix(coolfile, outcool, 
                    balance=balanced,
                    min_contacts=min_contacts, 
                    no_mask_nan=no_mask_nan, 
                    no_dia=no_dia,
                    symmetric_upper=symmetric_upper)

@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "coolfile",
    metavar="INPUT_COOL_PATH",
    type=click.Path(exists=True)
)
@click.argument(
    "renametable",
    metavar="RENAME_TABLE",
)
@click.option(
    '-o',
    '--output',
    help='Output of results [default: preifx.renamed.cool]',
    default=None,
    show_default=True,
)
def rename_cool(coolfile, renametable, output):
    """
    rename chroms in cool file by a rename table.
    INPUT_COOL_PATH: Path of cool file.
    RENAME_TABLE: Path of rename table, which should contain two columns, the first column is old name and the second column is new name.
    OUTPUT_COOL_PATH: Path of output cool file, default is prefix.renamed.cool.
    """
    from .utilities import rename_cool

    if output is None:
        output = coolfile.rsplit('.', 1)[0] + '.renamed.cool'
    
    df = pd.read_csv(renametable, sep='\t', header=None)
    chrom_rename_table = {}
    for _, row in df.iterrows():
        old_name = str(row.iloc[0]).strip()
        new_name = str(row.iloc[1]).strip()
        if len(row) > 2 and pd.notna(row.iloc[2]):
            orientation = str(row.iloc[2]).strip()
        else:
            orientation = '+'
        chrom_rename_table[old_name] = (new_name, orientation)

    
    rename_cool(coolfile, chrom_rename_table, output)

    
@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "coolfile",
    metavar="INPUT_COOL_PATH"
)
@click.argument(
    "chromlist",
    metavar="CHROM_LIST_PATH"
)
@click.argument(
    "outcool",
    metavar="OUTPUT_COOL_PATH"
)
def extract_matrix(coolfile, chromlist, outcool):
    """
    extract matrix from a cool by chrom/contig list

        INPUT_COOL_PATH: Path of cool file.

        CHROM_LIAT_PATH: Path of chrom/contig list, one column.

        OUTPUT_COOL_PATH: Path of output cool file.

    """
    from .utilities import extract_matrix
    chromlist = [i.strip() for i in open(chromlist) if i.strip()]
    extract_matrix(coolfile, chromlist, outcool)

@utils.command(hidden=True, cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "coolfile",
    metavar="INPUT_COOL_PATH"
)
@click.argument(
    "prunetable",
    metavar="PRUNE_TABLE_PATH"
)
@click.argument(
    "outcool",
    metavar="OUTPUT_COOL_PATH"
)
def prune_matrix(coolfile, prunetable, outcool):
    """
    prune matrix by a prunetable

        INPUT_COOL_PATH: Path of cool file.

        PRUNE_TABLE_PATH: Path of prune table.

        OUTPUT_COOL_PATH: Path of output cool file.

    """
    from .utilities import prune_matrix
    from .core import PruneTable
    pt = PruneTable(prunetable)
    prunepairs = pt.data[['contig1', 'contig2']].values.tolist()
    prunepairs = list(map(tuple, prunepairs))

    prune_matrix(coolfile, prunepairs, outcool)

# @utils.command(hidden=True, cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
# @click.argument(
#     "coolfile",
#     metavar="INPUT_COOL_PATH"
# )
# @click.argument(
#     "renametable",
#     metavar="RENAME_TABLE"
# )
# @click.argument(
#     "outcool",
#     metavar="OUTPUT_COOL_PATH"
# )
# def rename_cool(coolfile, renametable, outcool):
#     """
#     rename matrix by a rename table
#         INPUT_COOL_PATH: Path of cool file.
#         RENAME_TABLE: Path of rename table, which should contain two columns, the first column is old name and the second column is new name.
#         OUTPUT_COOL_PATH: Path of output cool file.
#     """
#     from .utilities import rename_cool_chroms
#     rename_table = {}
#     for line in open(renametable):
#         if line.strip():
#             old, new = line.strip().split()[:2]
#             rename_table[old] = new
#     rename_cool_chroms(coolfile, rename_table, outcool)



@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    "real_list",
    metavar="Real_List",
    type=click.Path(exists=True)
)
@click.argument(
    "contigsizes",
    metavar="ContigSizes",
    type=click.Path(exists=True)
)
@click.option(
    "-g",
    "--gap-size",
    metavar="INT",
    help="Gap size between contigs, default 100bp",
    default=100,
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def pseudo_agp(real_list, contigsizes, gap_size, output):
    """
    create a pseudo agp from simulation data

        Real_list: Path of two columns file, which first is chrom and second is contig

        ContigSizes: Path of contig sizes file.
    """
    from .agp import pseudo_agp
    pseudo_agp(real_list, contigsizes, gap_size, output)


@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help="Convert clm to distance matrix")
@click.argument(
    "clm",
    metavar="CLM",
    type=click.Path(exists=True)
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout,
)
def clm2distance(clm, output):
    """
    convert clm to distance matrix
    """
    from .core import Clm
    clm = Clm(clm)
    clm.dk_df.to_csv(output, sep='\t', index=True, header=True)


@utils.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True)
@click.argument(
    'alleletable',
    metavar='AlleleTable',
    type=click.Path(exists=True)
)
@click.argument(
    'contacts',
    metavar='INPUT_CONTACTS_PATH',
    type=click.Path(exists=True)
)
@click.option(
    "-m",
    "--min-values",
    "min_values",
    metavar="FLOAT",
    default=1.0,
    type=float,
    show_default=True 
)
@click.option(
    "-o",
    "--output",
    help="Output of results [default: stdout]",
    type=click.File('w'),
    default=sys.stdout
)
def filter_high_similarity_contigs(alleletable, 
                                   contacts,
                                   min_values,
                                   output):
    
    """
    filter high similarity by h-trans contacts 
    """
    from .alleles import filter_high_similarity_contigs

    filter_high_similarity_contigs(alleletable,
                                   contacts,
                                   min_values,
                                   output)

from .gfa_cli import gfa

cli.add_command(statagp)
cli.add_command(agp2fasta)

collapse.add_command(agp_dup)

ALIASES = {
    "allele": alleles,
    "pipe": pipeline,
    "align": alignments,
    "alignment": alignments,
    "hg": hypergraph,
    "hp": hyperpartition,
    "partition": hyperpartition,
    "ho": hyperoptimize,
    "optimize": scaffolding,
    "sf": scaffolding,
    "scaf": scaffolding, 
    "scaffold": scaffolding,
    "scaffolds": scaffolding,
    "contigsizes": chromsizes,
    "pairs2contact": pairs2contacts,
    "pair2cool": pairs2cool,
    "p2c": pairs2cool,
    "agp2fa": agp2fasta,
    "eval": evaluator,
    "sort-chromosome": sort_chromosomes,
    "sort-chrom": sort_chromosomes,
    "sort-chroms": sort_chromosomes,
    "evaluate": evaluator,
    "collapsed": collapse,
    "paf2porec": paf2porec,
    "porec-merge": porec_merge,
    "porec2pairs": porec2pairs,
}
