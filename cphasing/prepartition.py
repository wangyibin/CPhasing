#!/usr/bin/env python
# -*- coding:utf-8 -*-


import argparse
import logging
import os
import os.path as op
import sys
import subprocess


import pandas as pd
import polars as pl 
import numpy as np
from pytools import natsorted

from collections import defaultdict
from pathlib import Path
from subprocess import PIPE, Popen

from .paf import read_paf_identities
from .utilities import cmd_exists, run_cmd

logger = logging.getLogger(__name__)


class PrePartition:
    PAF_HADER = ["contig1", "length1", "start1", "end1", "strand",
                 "contig2", "length2", "start2", "end2", "mismatch",
                 "matches", "mapq", "identity"]
    PAF_HEADER2 = ["contig1", "length1", "start1", "end1", "strand",
                   "contig2", "length2", "start2", "end2", "aln_len",
                   "matches", "mapq"]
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
        "mismatch": int,
        "matches": int,
        "mapq": int,
    }
    META2 = {
        "contig1": "object",
        "length1": int,
        "start1": int,
        "end1": int,
        "strand": "category",
        "contig2": "object",
        "length2": int,
        "start2": int,
        "end2": int,
        "aln_len": int,
        "matches": int,
        "mapq": int,
    }
    PAF_ID_DTYPES = {"contig1": str, "contig2": str}
    def __init__(self, ref, query, aligner='minigraph',
                 min_mapq=1, min_identity=0.90,
                 force=False, 
                 output="prepartition.clusters.txt",
                 threads=10,
                 log_dir="logs"):
        self.ref = Path(ref)
        self.query = Path(query)
        for label, path in (("reference FASTA", self.ref),
                            ("query FASTA", self.query)):
            if not path.is_file():
                raise FileNotFoundError(f"{label} does not exist or is not a file: {path}")
            if not os.access(path, os.R_OK):
                raise PermissionError(f"{label} is not readable: {path}")

        self.prefix_ref = Path(ref).stem
        self.prefix_query = Path(query).stem 

        self.min_mapq = min_mapq 
        self.min_identity = min_identity

        self.aligner = self._pick_aligner(aligner)
        self.threads = threads
        self.force = force
        self.output = str(Path(output))
        output_parent = Path(self.output).parent
        if not output_parent.is_dir():
            raise FileNotFoundError(
                f"Prepartition output directory does not exist: {output_parent}"
            )
        if not os.access(output_parent, os.W_OK):
            raise PermissionError(
                f"Prepartition output directory is not writable: {output_parent}"
            )
        self.paf = f"{self.prefix_ref}.{self.prefix_query}.paf"

        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        
    @staticmethod
    def _pick_aligner(requested: str, fallback_order=None) -> str:
        if fallback_order is None:
            fallback_order = ["wfmash", "minigraph", "minimap2"]

        requested = (requested or "").lower().strip()
        if requested and requested not in fallback_order:
            raise ValueError(f"Unsupported aligner: {requested}")

        def _exists(a: str) -> bool:
            return cmd_exists(a)

        if requested and _exists(requested):
            return requested

        for a in fallback_order:
            if _exists(a):
                if requested and a != requested:
                    logger.warning(
                        f"Aligner `{requested}` not found in PATH, fallback to `{a}`."
                    )
                return a

        raise RuntimeError(
            "No available aligner found in PATH. Please install one of: "
            + ", ".join(fallback_order)
        )

    @staticmethod
    def _merge_intervals_1d(intervals):
        if not intervals:
            return 0
        intervals = sorted(intervals, key=lambda x: (x[0], x[1]))
        merged = []
        cs, ce = intervals[0]
        for s, e in intervals[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                merged.append((cs, ce))
                cs, ce = s, e
        merged.append((cs, ce))
        return sum(e - s for s, e in merged)

    def _merge_paf_segments(self, df: pd.DataFrame) -> pd.DataFrame:
        if df.empty:
            return df

        work = df.copy()
        for c in ["start1", "end1", "start2", "end2", "matches", "aln_len", "mapq"]:
            if c in work.columns:
                work[c] = pd.to_numeric(work[c], errors="coerce").fillna(0).astype(int)

        groups = []
        for (t, q, strand), g in work.groupby(
            ["contig1", "contig2", "strand"], sort=False
        ):
            q_cov = self._merge_intervals_1d(
                list(zip(g["start2"].tolist(), g["end2"].tolist()))
            )
            t_cov = self._merge_intervals_1d(
                list(zip(g["start1"].tolist(), g["end1"].tolist()))
            )
            identity_data = g.loc[
                g["identity"].notna() & (g["aln_len"] > 0),
                ["identity", "aln_len"],
            ]
            if identity_data.empty:
                identity = np.nan
            else:
                identity = np.average(
                    identity_data["identity"], weights=identity_data["aln_len"]
                )
            groups.append(
                {
                    "contig1": t,
                    "length1": g["length1"].iloc[0] if "length1" in g.columns else 0,
                    "contig2": q,
                    "length2": g["length2"].iloc[0] if "length2" in g.columns else 0,
                    "strand": strand,
                    "matches": int(g["matches"].sum()),
                    "aln_len": int(g["aln_len"].sum()),
                    "mapq": int(g["mapq"].max()),
                    "q_cov": int(q_cov),
                    "t_cov": int(t_cov),
                    "identity": identity,
                }
            )
        out = pd.DataFrame(groups)
        return out


    def mapping(self):

        if self.force is False:
            logger.debug("Force is False.")
            if Path(self.paf).exists() and Path(self.paf).stat().st_size > 0:
                logger.warning(f"Using existing mapping results: `{self.paf}`")
                return self.paf 
        
        logger.info("Mapping ...")

        if self.aligner == 'wfmash':
            cmd = ["wfmash", str(self.ref), str(self.query), 
                        "-N", 
                        "-n", '1',
                        "-m",
                        "-t", str(self.threads)]
        elif self.aligner == 'minigraph':
            cmd = ["minigraph", "-x", "asm", "-t", str(self.threads), str(self.ref), str(self.query)]
        elif self.aligner == 'minimap2':
            cmd = ["minimap2", "-x", "asm5", "-t", str(self.threads), str(self.ref), str(self.query)]
        else:
            logger.error(f"Unsupported aligner: `{self.aligner}`")
            sys.exit()

        pipelines = []
        try:
            pipelines.append(
                Popen(cmd, stdout=open(self.paf, "w"),
                      stderr=open(f"{self.log_dir}/ref.align.log", "w"),
                      bufsize=-1)
            )
            pipelines[-1].wait()
        except:
            raise Exception('Failed to execute command:' 
                                f'\t{cmd}')
        finally:
            for p in pipelines:
                if p.poll() is None:
                    p.terminate()
                else:
                    assert pipelines != [], \
                        "Failed to execute command, please check log."
                if p.returncode != 0:
                    raise Exception('Failed to execute command:' 
                                        f'\t{" ".join(cmd)}')

        return self.paf
    

    def read_paf(self):
        logger.info(f"Load alignments results `{self.paf}`")
        if not Path(self.paf).is_file() or Path(self.paf).stat().st_size == 0:
            raise ValueError(
                f"Prepartition alignment output is missing or empty: {self.paf}"
            )
        
        if self.aligner == "wfmash":
            try:
                df = pd.read_csv(self.paf, sep=r'\s+', header=None, usecols=list(range(13)),
                                 index_col=None, names=self.PAF_HADER[:13],
                                 dtype=self.PAF_ID_DTYPES)

                df['identity'] = df['identity'].map(lambda x: x.replace("id:f:", "") if isinstance(x, str) and x.startswith("id:f:") else x)
                df['identity'] = pd.to_numeric(df['identity'], errors='coerce')

                meta = {k: v for k, v in self.META.items() if k in df.columns}
                df = df.dropna().astype(meta)

            except pd.errors.ParserError:
                df = pd.read_csv(self.paf, sep=r'\s+', header=None, usecols=list(range(13)),
                                 index_col=None, names=self.PAF_HADER[:13],
                                 dtype=self.PAF_ID_DTYPES)

                df['identity'] = pd.to_numeric(df['identity'], errors='coerce')
                meta = {k: v for k, v in self.META.items() if k in df.columns}
                df = df.dropna().astype(meta)
        else:
            df = pd.read_csv(self.paf, sep=r'\s+', header=None, usecols=list(range(12)),
                             index_col=None, names=self.PAF_HEADER2[:12],
                             dtype=self.PAF_ID_DTYPES)
            identities = read_paf_identities(self.paf)
            if len(identities) != len(df):
                raise ValueError(
                    "PAF identity records do not match parsed PAF rows: "
                    f"{self.paf}"
                )
            for c in ("matches", "aln_len", "mapq", "start1", "end1", "start2", "end2"):
                if c in df.columns:
                    df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0).astype(int)

            df["identity"] = pd.to_numeric(identities, errors="coerce")

            if self.aligner in ("minigraph", "minimap2"):
                df = self._merge_paf_segments(df)
            
            meta2 = {k: v for k, v in self.META2.items() if k in df.columns}
            df = df.dropna().astype(meta2)

        df = df[df['identity'] > self.min_identity]
        df = df[df['mapq'] >= self.min_mapq]

        self.paf_df = df

        return df

    def cluster(self):
        logger.info("Resolving multimapping and clustering contigs...")
        
        if self.paf_df.empty:
            logger.warning("No alignments passed the filtering criteria.")
            return None

        best_idx = self.paf_df.groupby('contig1')['matches'].idxmax()
        best_df = self.paf_df.loc[best_idx]
        
        cluster_dict = {}
        for idx, group in enumerate(natsorted(best_df["contig2"].unique()), 1):
            df_group = best_df[best_df["contig2"] == group]
            cluster_dict[idx] = df_group['contig1'].tolist()
        from .core import ClusterTable
        clustertable = ClusterTable.from_dict(cluster_dict, self.output)

        return clustertable
    
    def run(self):
        self.mapping()
        self.read_paf()
        clustertable = self.cluster()
        if clustertable is None:
            raise ValueError(
                "Prepartition produced no clusters. Check the reference, query, "
                "minimum mapping-quality, and minimum-identity settings."
            )
        clustertable.save(self.output)
        output = Path(self.output)
        if not output.is_file() or output.stat().st_size == 0:
            raise ValueError(f"Prepartition cluster output is empty: {output}")

        from .core import ClusterTable
        try:
            validated = ClusterTable(str(output))
            if not validated.groups or not validated.contigs:
                raise ValueError("cluster table contains no groups or contigs")
        except Exception as exc:
            raise ValueError(
                f"Malformed prepartition cluster output `{output}`: {exc}"
            ) from exc

        return str(output.absolute())
