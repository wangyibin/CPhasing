#!/usr/bin/env python

"""
cli for methylation align pipelines
"""
import shutil
import logging
import os
import os.path as op
import sys

import click
import logging
import sys
from rich_click import RichCommand
from pathlib import Path
from click_didyoumean import DYMGroup

from .. import __epilog__
# from ..cli import CommandGroup
from ..cli import cli, LOG_LEVEL
from ..utilities import run_cmd

logger = logging.getLogger(__name__)


# class CommandGroup(DYMGroup, RichCommand):
#     """
#     List subcommand in the order there were added.
#     """
#     def list_commands(self, ctx):
#         return list(self.commands)

#     def get_command(self, ctx, cmd_name):
#         """
#         Alias command, https://stackoverflow.com/questions/46641928/python-click-multiple-command-names
#         """
#         try:
#             cmd_name = ALIASES[cmd_name].name 
#         except KeyError:
#             pass 
#         return super().get_command(ctx, cmd_name)


# @cli.group(cls=CommandGroup,
#            context_settings={"help_option_names": ["-h", "--help", "-help"]},
#            epilog=__epilog__,
#            short_help='Using methylation information to refine the alignments. (nightly)')
# @click.pass_context
# def methalign(ctx):
#     pass


@cli.command(cls=RichCommand, epilog=__epilog__, no_args_is_help=True, short_help='Refine the alignments by methylation signal.')
@click.help_option('-h', '--help', '-help')
@click.argument(
    'fasta',
    type=click.Path(exists=True, dir_okay=False),
)
@click.argument(
    'bedgraph',
    type=click.Path(exists=True, dir_okay=False),
)
@click.argument(
    'bam',
    nargs=-1,
    required=True,
    type=click.Path(exists=True, dir_okay=False),
)
@click.option(
    '-p',
    '--penalty',
    metavar="INT",
    default=2,
    type=click.IntRange(0, 20),
    help='Penalty for inconsistent 5mC ',
    show_default=True
)
@click.option(
    '-rc',
    '--ref-prob-cutoff',
    type=click.IntRange(0, 100),
    default=50,
    metavar="INT",
    help="probability cutoff of methylation of reference in bedgraph",
    show_default=True
)
@click.option(
    '-c',
    '--prob-cutoff',
    type=click.IntRange(0, 255),
    default=128,
    metavar="INT",
    help="probability cutoff of ML in porec bam",
    show_default=True
)
@click.option(
    '-dq',
    '--designate-mapq',
    type=click.IntRange(1, 60),
    default=2,
    metavar="INT",
    help="Refine groups below this MAPQ and assign it to a unique best alignment.",
    show_default=True
)
@click.option(
    '-r',
    '--recalculate-all',
    is_flag=True,
    help="recalculate scores for all alignments although there may not be any secondary alignments",
    default=False,
    show_default=True,
    hidden=True,
)
@click.option(
    '-o',
    '--output',
    type=str,
    help='Output PAF path (must end in .paf.gz)',
    default='methalign.refined.paf.gz',
    show_default=True
)
@click.option(
    '-t',
    '--threads',
    type=click.IntRange(min=1),
    default=8,
    help='Number of threads for single bam processing',
    show_default=True
)
@click.option(
    "--process",
    type=click.IntRange(min=1),
    default=10,
    help="Number of processes to process bam",
    show_default=True
)
@click.option("--cpg", is_flag=True, help="Use CpG methylation sites only.")
def methalign(fasta, bedgraph, bam, penalty, ref_prob_cutoff,
            prob_cutoff, designate_mapq, recalculate_all,
            output, threads, process, cpg=False):
    """
    Refine the alignments by methylation information.


        FASTA: reference genome in fasta format

        BEDGRAPH: bedgraph file containing the methylation information, four columns are required: chromosome, start, end, and methylation level(0-100)

        BAM: bam file containing the alignments and MM/ML tags on the primary alignments
    """
    from joblib import Parallel, delayed
    from .filter_bam_methyl import (
        parse_bam, 
        parse_bedgraph
        )
    from .refine import refine
    from ..utilities import read_fasta
    
    if not output.endswith('.paf.gz'):
        raise click.BadParameter("must end in .paf.gz", param_hint="--output")
    if recalculate_all:
        raise click.UsageError("--recalculate-all is unsupported by the native backend.")
    if len({Path(b).stem for b in bam}) != len(bam):
        raise click.UsageError("Input BAM files must have distinct filename stems.")
    if any(Path(b).suffix.lower() != ".bam" for b in bam):
        raise click.UsageError("methalign requires aligned BAM inputs; use mapper --meth-bed for original unaligned BAM/SAM.")
    inputs = [Path(b).resolve() for b in bam]
    if len(set(inputs)) != len(inputs):
        raise click.UsageError("Input BAM files must be distinct, including symlink aliases.")
    protected = set(inputs) | {Path(fasta).resolve(), Path(bedgraph).resolve()}
    products = [Path(output), Path(output[:-len(".paf.gz")] + ".concat.pqs")]
    for b in bam:
        products.extend([Path(Path(b).stem + ".refined.bam"),
                         Path(Path(b).stem + ".refined.paf.gz")])
    if any(product.resolve() in protected for product in products):
        raise click.UsageError("Output or intermediate paths would overwrite an input; use distinct input stems or a separate working directory.")
    if len(bam) > 1 and Path(output).resolve() in {
            Path(Path(b).stem + ".refined.paf.gz").resolve() for b in bam}:
        raise click.UsageError("Merged output must differ from intermediate PAF paths.")
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    method = "fast"
    

    if len(bam) == 0:
        logging.error("No bam files are provided.")
        sys.exit(1)

    logger.info("Input files:")
    logger.info(f"Reference fasta: {fasta}")
    logger.info(f"Reference bedgraph: {bedgraph}")
    logger.info(f"Bam files: {', '.join(bam)}")

    if method == "v1":
        fa_dict = read_fasta(fasta)

        hifi_methylation_dict = parse_bedgraph(bedgraph, ref_prob_cutoff, threads=threads)
        if len(bam) > 1:
            def generate_args(bam):
                for bam in bam:
                    yield (
                        bam,
                        fa_dict,
                        hifi_methylation_dict,
                        penalty,
                        prob_cutoff,
                        designate_mapq,
                        recalculate_all,
                        threads
                    )
            
            out_bams = Parallel(n_jobs=process)(
                delayed(parse_bam)(*arg) for arg in generate_args(bam)
            )

        else:
            out_bam = parse_bam(
                bam[0],
                fa_dict,
                hifi_methylation_dict,
                penalty,
                prob_cutoff,
                designate_mapq,
                recalculate_all,
                threads
            )

            out_bams = [out_bam]
    
    else:
        if len(bam) > 1:
            args = []
            for b in bam:
                _output = Path(b).stem + '.refined.bam'
                args.append((
                    b,
                    fasta,
                    bedgraph,
                    penalty,
                    ref_prob_cutoff,
                    prob_cutoff,
                    designate_mapq,
                    _output,
                    threads,
                    cpg
                ))
            out_bams = Parallel(n_jobs=process)(
                delayed(refine)(*arg) for arg in args
            )

        else:
            out_bam = refine(
                bam[0],
                fasta,
                bedgraph,
                penalty,
                ref_prob_cutoff,
                prob_cutoff,
                designate_mapq,
                output=Path(bam[0]).stem + '.refined.bam',
                threads=threads,
                cpg=cpg
            )

            out_bams = [out_bam]
    
    def bam2paf(bam):
        cmd = ['cphasing-rs', 'bam2paf', bam, '-o', bam.replace('.bam', '.paf.gz')]
        log_dir = Path("logs").mkdir(exist_ok=True)
        log = op.join("logs", f"{Path(bam).stem}.bam2paf.log")
        flag = run_cmd(cmd, log=log)
        assert flag == 0, f"Failed to convert {bam} to paf format."

        return bam.replace('.bam', '.paf.gz')
    
    output_prefix = Path(output).name[:-len(".paf.gz")]


    if len(out_bams) == 1:
        pafs = [bam2paf(out_bams[0])]
    else:
        pafs = Parallel(n_jobs=process)(
                delayed(bam2paf)(bam) for bam in out_bams
            )

    if len(pafs) > 1:
        if Path(output).resolve() in {Path(paf).resolve() for paf in pafs}:
            raise click.UsageError("Merged output must differ from intermediate PAF paths.")
        with open(output, 'wb') as destination:
            for paf in pafs:
                with open(paf, 'rb') as source:
                    shutil.copyfileobj(source, destination)
        for paf in pafs:
            os.remove(paf)
    elif Path(pafs[0]).resolve() != Path(output).resolve():
        os.replace(pafs[0], output)
    logger.info(f"Output paf file is saved to {output}")

    output_concat = output[:-len('.paf.gz')] + '.concat.pqs'
    paf2concat_cmd = ['cphasing-rs', 'paf2concat', output, '-q', '0',
                     '-o', output_concat]
    logs = op.join("logs", f"{output_prefix}.paf2concat.log")
    flag = run_cmd(paf2concat_cmd, log=logs)
    if flag != 0:
        raise click.ClickException(f"Failed to convert PAF to concat PQS; see {logs}")
    logger.info(f"Output concat PQS directory is saved to {output_concat}")

    logger.info("All done.")
    

ALIASES = {
   
}
