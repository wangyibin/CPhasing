#!/usr/bin/env python
# -*- coding:utf-8 -*-


import logging
import gc
import os
import os.path as op
import shutil
import sys
import warnings
import io
import ast
import csv
import hashlib
import json
import math

import cooler 
import numpy as np
import pandas as pd
import polars as pl

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.ticker import MaxNLocator
from joblib import Parallel, delayed
from ._threads import PolarsLimitedLokyBackend
from .utilities import _vectorized_bins
from rich.console import Console
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from sklearn.mixture import GaussianMixture
from collections import Counter, defaultdict, deque, OrderedDict
from contextlib import contextmanager, nullcontext
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, replace
from itertools import combinations, product
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix, csr_matrix, load_npz, save_npz, triu
from scipy.sparse.csgraph import connected_components
from pandarallel import pandarallel 
from pathlib import Path
from threading import Lock, get_ident
from time import perf_counter

try:
    from sparse_dot_mkl import mkl_set_num_threads_local
except ImportError:
    mkl_set_num_threads_local = None

try:
    from ._config import HYPERGRAPH_ORDER_DTYPE
    from .algorithms.hypergraph import extract_incidence_matrix2, HyperGraph
    from .core import Tour, ClusterTable
    from .pqs_validation import validate_pqs
    from .utilities import (run_cmd, list_flatten, read_fasta,
                            get_contig_size_from_fasta, 
                            read_chrom_sizes, xopen)
    from .agp import agp2cluster, import_agp, agp2tour
    from .cli import build
    from .cli import utils
    agp2fasta = utils.get_command(utils, cmd_name='agp2fasta')
    agp_dup = utils.get_command(utils, cmd_name='agp-dup')
except ImportError:
    from cphasing.utilities import run_cmd, list_flatten


logger = logging.getLogger(__name__)


def _rescue_clique_diagonal(H, min_weight):
    """Compute the default rescue clique diagonal without materializing A.

    Preserve float32 scaling and row accumulation order: a different reduction
    can change which contigs pass the strict cis-weight threshold. Duplicate
    indices need cross terms, and sparse dtype conversion can reorder indices,
    so those inputs retain the original clique implementation.
    """
    def fallback():
        return HyperGraph.clique_expansion_init(H, min_weight=min_weight).diagonal()

    if (not isinstance(H, csr_matrix) or H.dtype != np.float32
            or not np.isfinite(H.data).all()):
        return fallback()
    degree = H.getnnz(axis=0).astype(HYPERGRAPH_ORDER_DTYPE) - 1
    scale = np.sqrt((1.0 / np.maximum(degree, 1)).astype(np.float32))
    values = H.data.astype(np.float32, copy=True)
    values *= scale[H.indices]
    values *= values
    del degree, scale
    if not np.isfinite(values).all():
        return fallback()
    diagonal = np.zeros(H.shape[0], dtype=np.float32)
    check_duplicates = not H.has_canonical_format
    for row in np.flatnonzero(np.diff(H.indptr)):
        begin, end = H.indptr[row:row+2]
        if check_duplicates and end-begin > 1:
            indices = H.indices[begin:end]
            if len(np.unique(indices)) != end-begin:
                return fallback()
        diagonal[row] = np.cumsum(values[begin:end], dtype=np.float32)[-1]
    if min_weight > 0:
        diagonal[diagonal < min_weight] = 0
    return diagonal


def _clique_product(left, right):
    """Multiply incidence rows against target rows with the clique kernel's backend."""
    from .algorithms import hypergraph

    if hypergraph.HAS_MKL:
        try:
            return hypergraph.dot_product_mkl(left, right.T)
        except Exception:
            pass
    return left.dot(right.T)


def _candidate_clique(H, first_candidate, min_weight):
    """Project the candidate suffix against all targets, using full hyperedge degrees."""
    H = H.tocsr()
    n = H.shape[0]
    candidate_edges = H.indices[H.indptr[first_candidate]:]
    if not candidate_edges.size:
        return csr_matrix((n - first_candidate, n), dtype=np.float32)

    # Keep all vertices of each touched hyperedge so its degree and float32
    # weight match the full projection. Column order is also preserved.
    touched = np.zeros(H.shape[1], dtype=bool)
    touched[candidate_edges] = True
    retained = H[:, touched]
    degree = retained.getnnz(axis=0).astype(HYPERGRAPH_ORDER_DTYPE) - 1
    scales = np.sqrt((1.0 / np.maximum(degree, 1)).astype(np.float32))
    scaled = retained.astype(np.float32, copy=False)
    scaled.data *= scales[scaled.indices]
    contacts = _clique_product(scaled[first_candidate:], scaled)
    if min_weight > 0:
        contacts.data[contacts.data < min_weight] = 0
        contacts.eliminate_zeros()
    return contacts


def _candidate_mask(edges, first_candidate):
    """Restrict directed pruning edges to candidate rows in the rectangular matrix."""
    if edges is None:
        return None
    rows, cols = edges
    keep = rows >= first_candidate
    if not keep.any():
        return None
    return [rows[keep] - first_candidate, cols[keep]]


def find_haploid_peak(raw_counts,
                      left_trim_quantile=0.005,
                      right_trim_quantile=0.995,
                      max_multiplier=1.8,
                      smooth_sigma=1.2,
                      min_prom_frac=0.05,
                      min_width=2,
                      debug=False):

    data = pd.Series(raw_counts).dropna()

    data = data[data > 0]

    hi = data.quantile(right_trim_quantile)
    data = data[data <= hi]

    lo = data.quantile(left_trim_quantile)
    data = data[data >= lo]

    if len(data) == 0:
        raise ValueError("No data left after trimming")


    q75, q25 = np.percentile(data, [75, 25])
    iqr = q75 - q25 if (q75 - q25) > 0 else data.std()
    bin_width = 2 * iqr / (len(data) ** (1/3))
    if not np.isfinite(bin_width) or bin_width <= 0:
        bin_width = max(1, data.mean() / 50)
    bins = int((data.max() - data.min()) / bin_width) + 30
    bins = max(60, min(bins, 600))

    hist_counts, bin_edges = np.histogram(data, bins=bins)
    centers = (bin_edges[:-1] + bin_edges[1:]) / 2.0

    smooth = gaussian_filter1d(hist_counts.astype(float), smooth_sigma)


    min_prominence = smooth.max() * min_prom_frac
    peaks, props = find_peaks(smooth,
                              prominence=min_prominence,
                              width=min_width)
    if len(peaks) == 0:

        mode_idx = np.argmax(smooth)
        peak_cov = centers[mode_idx]
    else:

        prom = props['prominences']
        widths = props['widths']
        score = prom * widths

        order = np.argsort(score)[::-1]
        candidate_indices = peaks[order]

        sorted_by_pos = np.sort(peaks)
        peak_cov = centers[candidate_indices[0]]
        if len(sorted_by_pos) >= 2:
            left_cov = centers[sorted_by_pos[0]]
            second_cov = centers[sorted_by_pos[1]]
            if left_cov < second_cov * 0.7:
                left_prom = prom[np.where(peaks == sorted_by_pos[0])[0][0]]
                if left_prom >= 0.5 * prom.max():
                    peak_cov = left_cov

        mean_cov = data.mean()
        if peak_cov > mean_cov * 1.2 and len(peaks) > 1:
            smaller = centers[peaks][centers[peaks] < peak_cov]
            if len(smaller):
                best_small = smaller[np.argmax([prom[np.where(peaks == p)[0][0]] for p in peaks if centers[p] in smaller])]
                peak_cov = best_small

    peak_cov = float(peak_cov)

    lower = peak_cov * 0.10
    upper = peak_cov * max_multiplier

    if debug:
        print(f"[DEBUG] peak={peak_cov:.2f} lower={lower:.2f} upper={upper:.2f} bins={bins}")

    return peak_cov, lower, upper

class CollapseFromDepth:
    """
    get collapsed contigs from read depth
    """
    def __init__(self, depth, cn_offset=0, peak_value=None):
        self.depth = depth
        self.depth_df = self.read_depth()
        self.cn_offset = cn_offset
        self.contigsizes = self.depth_df.groupby('chrom').agg({'end': 'max'})
        self.contigsizes.columns = ['length']
        self.contigsizes_db = self.contigsizes.to_dict()['length']
        self.peak_value = peak_value

    def read_depth(self):
        df = pd.read_csv(self.depth, sep='\t', header=None)
        df.columns = ['chrom', 'start', 'end', 'count']
        df['length'] = df['end'] - df['start']
        return df

    def plot_distribution(self, output="plot", lower_value=0.1, upper_value=1.75 ):
        data = self.depth_df['count']
        fig, ax = plt.subplots(figsize=(5.7, 5))
        plt.rcParams['font.family'] = 'Arial'

        data = data[data <= np.percentile(data, 98) * 1.5]
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))


        kdelines = sns.kdeplot(data, ax=ax, color='#209093', linewidth=2)
        plt.ticklabel_format(style='sci', axis='y', scilimits=(0,0))
        formatter = plt.gca().get_yaxis().get_major_formatter()
        plt.gca().yaxis.set_major_formatter(formatter)
        plt.gca().yaxis.get_offset_text().set_fontsize(14)
        # plt.ticklabel_format(style='sci', axis='x', scilimits=(0,0))
        formatter = plt.gca().get_xaxis().get_major_formatter()
        plt.gca().xaxis.set_major_formatter(formatter)
        plt.gca().xaxis.get_offset_text().set_fontsize(14)
        plt.xticks(fontsize=18)
        plt.yticks(fontsize=18)
        plt.xlabel("Coverage", fontsize=20)
        plt.ylabel("Density", fontsize=20)

        x = kdelines.lines[0].get_xdata()
        y = kdelines.lines[0].get_ydata()

        if self.peak_value is not None:
            peak_val = float(self.peak_value)
        else:
            peak_ind = find_peaks(y, distance=10)[0]
            median_value = np.quantile(data, .3)
            peak_ind = list(filter(lambda j: x[j] > median_value, peak_ind))
            if len(peak_ind) == 0:
                max_idx = np.argsort(x)[len(x)//2]
            else:
                max_idx = peak_ind[np.argmax(y[peak_ind])]
            peak_val = float(x[max_idx])


        # ax.fill_between((x[max_idx] * lower_value, x[max_idx] * upper_value), 
        #             0, ax.get_ylim()[1], alpha=0.5 , color='#bcbcbc')
       
        ax.axvline(peak_val, linestyle='--', color='#b02418')
        ax.text(int(peak_val), ax.get_ylim()[1] * 0.98, str(int(peak_val)), fontsize=14, color='#cb6e7f')    
        ax.axvline(x=peak_val * 2, linewidth=1, color='#253761', linestyle='--')
        ax.text(peak_val * 2, ax.get_ylim()[1] * 0.98, f"{peak_val * 2:.1f}", fontsize=14, color='#253761')

        sns.despine()
        plt.legend([], frameon=False)
        ax.spines['bottom'].set_linewidth(1.5)
        ax.spines['left'].set_linewidth(1.5)
        plt.tick_params(which='both', width=1.5, length=5)

        plt.savefig(f'{output}.kde.plot.png', dpi=600, bbox_inches='tight')
        plt.savefig(f'{output}.kde.plot.pdf', dpi=600, bbox_inches='tight')

        return peak_val, peak_val * lower_value, peak_val * upper_value
        
    def run(self):
        peak_depth, lower_depth, upper_depth = self.plot_distribution()

        rd_df = self.depth_df
        rd_df['CN'] = rd_df['count'] / peak_depth

        high_depth_threshold = peak_depth * 1.5 
        rd_df['is_high'] = rd_df['count'] > high_depth_threshold
        contig_stats = rd_df.groupby('chrom').agg({
            'count': 'median',
            'is_high': 'mean',
            'end': 'max'
        }).rename(columns={'is_high': 'high_coverage_ratio', 'end': 'length'})
        contig_stats['CN'] = contig_stats['count'] / peak_depth
        _contig_stats = contig_stats.copy()
        _contig_stats['CN'] = _contig_stats['CN'] - self.cn_offset
        collapsed_mask = (_contig_stats['CN'] > 1.5) & (_contig_stats['high_coverage_ratio'] > 0.5)
        collapsed_df = _contig_stats[collapsed_mask]
        # collapsed_df['CN'] = round(collapsed_df['CN'])


        contig_depth = rd_df.groupby('chrom')['count'].median().to_frame()
        contig_depth['CN'] = contig_depth['count'] / peak_depth


        # collapsed_df = contig_depth[contig_depth['CN'] > 1.5]
        
        collapsed_df['length'] = collapsed_df.index.map(self.contigsizes_db.get)

        
        collapsed_df = collapsed_df.reset_index()
        logger.info(f"Identified {collapsed_df['length'].sum():,} bp contigs with read depth >= {upper_depth:.2f}")
        collapsed_df.drop(columns=["length", "high_coverage_ratio"], inplace=True)

        collapsed_df.to_csv("contigs.collapsed.contig.list", sep='\t', header=False, index=False)
        collapsed_df['CN'] = round(collapsed_df['CN'])
        with open("contigs.collapsed.dup.contig.list", 'w') as out:
            for idx, row in collapsed_df.iterrows():
                contig, cn = row['chrom'], row['CN']
                for i in range(2, int(cn) + 1):
                    print(contig, f"{contig}_d{i}", sep='\t', file=out)

        low_df = contig_depth[contig_depth['CN'] < 0.1]
        low_df['length'] = low_df.index.map(self.contigsizes_db.get)
        low_df = low_df.reset_index()
        logger.info(f"Identified {low_df['length'].sum():,} bp contigs with read depth < {lower_depth:.2f}")
        low_df.drop(columns=["length"], inplace=True)
        low_df.to_csv("contigs.low.contig.list", sep='\t', header=False, index=False)
    

    def run_gmm(self):
        peak_depth, lower_depth, upper_depth = self.plot_distribution()
        
        rd_df = self.depth_df
        
        contig_depth = rd_df.groupby('chrom')['count'].mean().to_frame()
        
  
        contig_depth['length'] = contig_depth.index.map(self.contigsizes_db.get)
        valid_contigs = contig_depth[contig_depth['length'] >= 10000].copy() # 仅使用 >10kb 的 contig 进行训练

        X = valid_contigs['count'].values.reshape(-1, 1)
        
  
        gmm = GaussianMixture(n_components=2, covariance_type='full', random_state=42)
        gmm.fit(X)
        
        means = gmm.means_.flatten()
        labels = gmm.predict(X)
        
        collapsed_label = np.argmax(means)
        haploid_label = np.argmin(means)

        probs = gmm.predict_proba(X)
        
        valid_contigs['cluster'] = labels
        valid_contigs['prob_collapsed'] = probs[:, collapsed_label]
        

        valid_contigs['CN'] = valid_contigs['count'] / peak_depth
        

        is_collapsed = (valid_contigs['cluster'] == collapsed_label) & \
                        (valid_contigs['prob_collapsed'] > 0.8) & \
                        (valid_contigs['CN'] > 1.35) 

        collapsed_df = valid_contigs[is_collapsed].copy()
        
        collapsed_df = collapsed_df.reset_index()
        logger.info(f"Identified {collapsed_df['length'].sum():,} bp contigs as collapsed (GMM method)")

        output_df = collapsed_df[['chrom', 'count']].copy()
        output_df.to_csv("contigs.collapsed.contig.list", sep='\t', header=False, index=False)

        low_df = contig_depth[contig_depth['count'] / peak_depth < 0.1].copy()
        low_df = low_df.reset_index()
        logger.info(f"Identified {low_df['length'].sum():,} bp contigs with read depth < {lower_depth:.2f}")
        low_df[['chrom', 'count']].to_csv("contigs.low.contig.list", sep='\t', header=False, index=False)
  

class CollapseFromGfa:
    """
    get collapsed contigs from gfa 
    """
    def __init__(self, gfa, peak_value=None, ploidy=None, calibrate_cn=True):
        self.gfa = gfa
        self.depth_file = Path(Path(self.gfa).name).with_suffix(".depth")
        self.peak_value = peak_value
        self.ploidy = ploidy
        self.calibrate_cn = calibrate_cn
        self.length_db = {}
        self.rd_db = {}
        self.overlap_db = []
        self.phys_links = ()
        self.core_intervals = {}
        self.redundant_segments = set()
        self.calibration = None
        self.calibrated_rd_db = {}
        self.effective_rd_db = {}
        self.effective_cn_ratio_db = {}
        self.cn_db = {}
        self.bubble_demoted = {}
        self.linear_demoted = set()
        self.flow_promoted = set()
        self.bubble_exempted = set()

    def parse_gfa(self):
        from .gfa import (
            Gfa,
            PhysicalLink,
            SegmentEnd,
            compute_core_intervals,
        )

        length_db = {}
        rd_db = {}
        overlap_db = []
        raw_links = defaultdict(list)
        with xopen(self.gfa) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\r\n").split("\t")
                rec = parts[0]
                if rec == "L" and len(parts) >= 6:
                    contig1, strand1, contig2, strand2, cigar = parts[1:6]
                    ov1, ov2 = Gfa._parse_overlap_lengths(cigar)
                    overlap_db.append((contig1, strand1, contig2, strand2, min(ov1, ov2)))
                    end1 = SegmentEnd(contig1, "R" if strand1 == "+" else "L")
                    end2 = SegmentEnd(contig2, "L" if strand2 == "+" else "R")
                    if end1 <= end2:
                        raw_links[(end1, end2)].append((ov1, ov2))
                    else:
                        raw_links[(end2, end1)].append((ov2, ov1))
                elif rec == "S" and len(parts) >= 3:
                    contig, seq = parts[1], parts[2]
                    length = None
                    rd = None
                    for tag in parts[3:]:
                        if tag.startswith("LN:i:"):
                            length = int(tag.split(":")[-1])
                        elif tag.startswith("rd:i:"):
                            rd = int(tag.split(":")[-1])
                        elif tag.startswith("rd:f:") or tag.startswith("dp:f:"):
                            rd = float(tag.split(":")[-1])
                    if length is None:
                        length = 0 if seq == "*" else len(seq)
                    length_db[contig] = length
                    if rd is not None:
                        rd_db[contig] = rd

        self.length_db = length_db
        self.rd_db = rd_db
        self.overlap_db = overlap_db
        phys_links = []
        for (e1, e2), ovs in sorted(raw_links.items()):
            if e1.segment not in length_db or e2.segment not in length_db:
                continue
            ov1_vals = sorted(x[0] for x in ovs)
            ov2_vals = sorted(x[1] for x in ovs)
            phys_links.append(
                PhysicalLink(
                    end1=e1,
                    end2=e2,
                    overlap1=ov1_vals[0],
                    overlap2=ov2_vals[0],
                    overlap1_range=(ov1_vals[0], ov1_vals[-1]),
                    overlap2_range=(ov2_vals[0], ov2_vals[-1]),
                    record_indices=(),
                    overlap_disagreement=len(set(ovs)) > 1,
                )
            )
        self.phys_links = tuple(phys_links)
        self.core_intervals, self.redundant_segments = compute_core_intervals(
            self.length_db, self.phys_links
        )

    def split_depth_by_bin(self, binsize=10000):
        lengths = pd.Series(self.length_db, name="length")
        self.bins = _vectorized_bins(lengths, binsize, sort_contigs=False)
        if self.bins is None:
            self.bins = cooler.util.binnify(lengths, binsize)

    def _build_depth_df(self, rd_source=None):
        if rd_source is None:
            src = self.effective_rd_db if self.effective_rd_db else self.rd_db
        else:
            src = rd_source
        df = self.bins.copy()
        df['count'] = pd.to_numeric(df['chrom'].map(src.get), errors='coerce').fillna(0)
        return df

    def get_depth_from_rd(self):
        self.depth_df = self._build_depth_df()
        gfa_str = str(self.gfa)
        out_depth = gfa_str.replace(".gfa", ".depth") if ".gfa" in gfa_str else f"{gfa_str}.depth"
        self.depth_df.to_csv(out_depth, sep='\t', header=False, index=False)

    def calibrate_copy_numbers(self, peak_depth):
        from .gfa import calibrate_gfa_copy_numbers

        cal = calibrate_gfa_copy_numbers(
            segments=self.length_db,
            read_depths=self.rd_db,
            links=self.phys_links,
            haploid_depth=peak_depth,
            ploidy=self.ploidy,
        )
        self.calibration = cal
        self.core_intervals = cal.core_intervals
        self.redundant_segments = cal.redundant_segments
        self.calibrated_rd_db = cal.calibrated_read_depths
        self.effective_rd_db = cal.effective_read_depths
        self.effective_cn_ratio_db = cal.effective_cn_ratios
        self.cn_db = cal.copy_numbers
        self.bubble_demoted = cal.bubble_demoted
        self.linear_demoted = cal.linear_demoted
        self.flow_promoted = cal.flow_promoted
        self.bubble_exempted = cal.bubble_exempted
        return cal

    def plot_distribution(self, output="plot", lower_value=0.1, upper_value=None):
        if upper_value is None:
            upper_value = 1.45 if self.calibrate_cn else 1.5

        df = self.depth_df
        if self.peak_value is not None:
            peak_cov = float(self.peak_value)
            lower_thr = peak_cov * lower_value
            upper_thr = peak_cov * upper_value
        else:
            non_red = (
                ~df['chrom'].astype(str).isin(self.redundant_segments)
                if self.redundant_segments
                else pd.Series(True, index=df.index)
            )
            seg_len = df['chrom'].astype(str).map(self.length_db).fillna(0)
            pos = df['count'] > 0
            peak_data = df.loc[non_red & (seg_len >= 10_000) & pos, 'count']
            if peak_data.empty:
                peak_data = df.loc[non_red & pos, 'count']
            if peak_data.empty:
                peak_data = df.loc[pos, 'count']
            if peak_data.empty:
                logger.warning("No positive read depth entries in GFA; defaulting haploid peak to 1.0.")
                return 1.0, float(lower_value), float(upper_value)
            peak_cov, lower_thr, upper_thr = find_haploid_peak(
                peak_data,
                max_multiplier=upper_value,
            )

        fig, ax = plt.subplots(figsize=(5.7, 5))
        plt.rcParams['font.family'] = 'Arial'

        plot_data = df.loc[df['count'] > 0, 'count']
        if plot_data.empty:
            plot_data = df['count']
        if not plot_data.empty:
            q98 = np.percentile(plot_data, 98)
            filtered = plot_data[plot_data <= q98 * 1.5]
            if not filtered.empty:
                plot_data = filtered
        ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))

        if len(plot_data) >= 2 and plot_data.nunique() >= 2:
            sns.kdeplot(plot_data, ax=ax, color='#209093', linewidth=2)
        elif len(plot_data) >= 1:
            ax.hist(plot_data, bins=10, color='#209093', alpha=0.6)
        plt.ticklabel_format(style='sci', axis='y', scilimits=(0, 0))
        formatter = plt.gca().get_yaxis().get_major_formatter()
        plt.gca().yaxis.set_major_formatter(formatter)
        plt.gca().yaxis.get_offset_text().set_fontsize(14)
        formatter = plt.gca().get_xaxis().get_major_formatter()
        plt.gca().xaxis.set_major_formatter(formatter)
        plt.gca().xaxis.get_offset_text().set_fontsize(14)
        plt.xticks(fontsize=18)
        plt.yticks(fontsize=18)
        plt.xlabel("Coverage", fontsize=20)
        plt.ylabel("Density", fontsize=20)

        ax.axvline(peak_cov, ls='--', color='#b02418')
        ax.text(peak_cov, ax.get_ylim()[1] * 0.95, f"{peak_cov:.1f}",
                color='#b02418', ha='center')
        ax.axvline(upper_thr, ls='--', color='#253761')
        ax.text(upper_thr, ax.get_ylim()[1] * 0.95, f"{upper_thr:.1f}",
                color='#253761', ha='center')

        sns.despine()
        plt.legend([], frameon=False)
        ax.spines['bottom'].set_linewidth(1.5)
        ax.spines['left'].set_linewidth(1.5)
        plt.tick_params(which='both', width=1.5, length=5)

        plt.savefig(f'{output}.kde.plot.png', dpi=600, bbox_inches='tight')
        plt.savefig(f'{output}.kde.plot.pdf', dpi=600, bbox_inches='tight')
        plt.close(fig)

        return peak_cov, lower_thr, upper_thr

    def run(self):
        self.parse_gfa()
        self.split_depth_by_bin()
        self.depth_df = self._build_depth_df(rd_source=self.rd_db)
        peak_depth, lower_depth, upper_depth = self.plot_distribution()

        if self.calibrate_cn:
            cal = self.calibrate_copy_numbers(peak_depth)
            logger.info(
                "GFA CN calibration (hap=%.2f): bubble_demoted=%d, linear_demoted=%d, "
                "flow_promoted=%d, bubble_exempted=%d, redundant=%d",
                peak_depth,
                len(cal.bubble_demoted),
                len(cal.linear_demoted),
                len(cal.flow_promoted),
                len(cal.bubble_exempted),
                len(cal.redundant_segments),
            )
            self.get_depth_from_rd()

            collapsed_rows = []
            for contig in self.length_db:
                cn = self.cn_db.get(contig, 0)
                if cn >= 2:
                    collapsed_rows.append(
                        (
                            contig,
                            self.effective_rd_db[contig],
                            self.effective_cn_ratio_db[contig],
                            self.length_db[contig],
                            cn,
                        )
                    )
            collapsed_df = pd.DataFrame(
                collapsed_rows,
                columns=['contig', 'count', 'CN', 'length', 'int_cn'],
            )
            logger.info(
                f"Identified {collapsed_df['length'].sum():,} bp contigs with calibrated CN >= 2 "
                f"(hap={peak_depth:.2f}, thr={upper_depth:.2f})"
            )
            collapsed_df[['contig', 'count', 'CN']].to_csv(
                "contigs.collapsed.contig.list", sep='\t', header=False, index=False
            )
            with open("contigs.collapsed.dup.contig.list", 'w') as out:
                for _, row in collapsed_df.iterrows():
                    contig, cn = row['contig'], int(row['int_cn'])
                    for i in range(2, cn + 1):
                        print(contig, f"{contig}_d{i}", sep='\t', file=out)

            low_rows = []
            for contig, raw_rd in self.rd_db.items():
                eff_rd = self.effective_rd_db.get(contig, raw_rd)
                if eff_rd < lower_depth:
                    cn_ratio = self.effective_cn_ratio_db.get(
                        contig, eff_rd / peak_depth if peak_depth > 0 else 0.0
                    )
                    low_rows.append(
                        (contig, eff_rd, cn_ratio, self.length_db.get(contig, 0))
                    )
            low_df = pd.DataFrame(
                low_rows, columns=['contig', 'count', 'CN', 'length']
            )
            logger.info(
                f"Identified {low_df['length'].sum():,} bp contigs with read depth < {lower_depth:.2f}"
            )
            low_df[['contig', 'count', 'CN']].to_csv(
                "contigs.low.contig.list", sep='\t', header=False, index=False
            )
            return

        self.get_depth_from_rd()
        rd_df = pd.DataFrame(self.rd_db.items(), columns=['contig', 'count'])
        if rd_df.empty:
            empty_df = pd.DataFrame(columns=['contig', 'count', 'CN'])
            empty_df.to_csv("contigs.collapsed.contig.list", sep='\t', header=False, index=False)
            Path("contigs.collapsed.dup.contig.list").write_text("")
            empty_df.to_csv("contigs.low.contig.list", sep='\t', header=False, index=False)
            return

        rd_df['length'] = rd_df['contig'].map(self.length_db.get)
        rd_df['CN'] = rd_df['count'] / peak_depth

        collapsed_df = rd_df[rd_df['count'] >= upper_depth].copy()
        logger.info(f"Identified {collapsed_df['length'].sum():,} bp contigs with read depth >= {upper_depth:.2f}")
        collapsed_df.drop(columns=["length"]).to_csv(
            "contigs.collapsed.contig.list", sep='\t', header=False, index=False
        )
        collapsed_df['CN'] = round(collapsed_df['CN'])
        with open("contigs.collapsed.dup.contig.list", 'w') as out:
            for _, row in collapsed_df.iterrows():
                contig, cn = row['contig'], row['CN']
                for i in range(2, int(cn) + 1):
                    print(contig, f"{contig}_d{i}", sep='\t', file=out)
        low_df = rd_df[rd_df['count'] < lower_depth].copy()
        logger.info(f"Identified {low_df['length'].sum():,} bp contigs with read depth < {lower_depth:.2f}")
        low_df.drop(columns=["length"]).to_csv(
            "contigs.low.contig.list", sep='\t', header=False, index=False
        )


class CollapseContigs:
    def __init__(self, cool_path):
        self.cool_path = cool_path 
        self.cool = cooler.Cooler(self.cool_path)
        
        pass 

# Joint collapsed-copy grouping before scaffolding.
#
# Scores and default thresholds reproduce the POJ joint-rescue experiment.
# Original placements and each source's copy inventory are fixed. Contact splits
# are both used for selection; these provisional groups are not a phase posterior.

def family(group):
    stem, separator, number = group.rpartition("g")
    if not separator or not stem or not number.isdigit():
        raise ValueError(
            f"Joint rescue needs phased group names such as Chr01g1; got {group!r}. "
            "Use phased clusters or disable joint grouping with --no-joint-rescue."
        )
    return stem


@dataclass(frozen=True)
class Parameters:
    neighbors: int = 5
    relative_edge: float = 0.1
    min_fit_contact: float = 3.0
    min_block_bp: int = 2_000_000
    min_group_bp: int = 10_000_000
    min_contigs: int = 3
    min_internal_contact: float = 5.0
    max_cross_density: float = 0.1
    max_bridge_ratio: float = 0.5
    min_merge_ratio: float = 0.2
    connectivity: str = "strict"


@dataclass
class Block:
    key: str
    donor: str
    nodes: tuple
    bp: int
    metrics: dict
    status: str


def constrained_components(nodes, edges, conflicts):
    """Greedy maximum-affinity forest with component-wide cannot-link checks."""
    nodes = sorted(nodes)
    bundles = {n: {n} for n in nodes}
    owner = {n: n for n in nodes}
    accepted = []
    for score, a, b in sorted(edges, key=lambda e: (-e[0], e[1], e[2])):
        left, right = owner[a], owner[b]
        if left == right:
            continue
        x, y = bundles[left], bundles[right]
        if any(conflicts.get(n, set()) & y for n in x):
            continue
        keep, drop = sorted((left, right))
        bundles[keep] |= bundles.pop(drop)
        for n in bundles[keep]:
            owner[n] = keep
        accepted.append((score, a, b))
    return [tuple(sorted(ns)) for _, ns in sorted(bundles.items())], accepted


def reciprocal_edges(nodes, contact, weight, params):
    """Unique-source edges, independent of input order; exclude self contacts."""
    n = len(nodes)
    eligible = np.asarray(weight, float).copy()
    eligible[np.asarray(contact) < params.min_fit_contact] = 0.0
    np.fill_diagonal(eligible, 0.0)
    neighbor_sets = []
    for i in range(n):
        order = sorted(range(n), key=lambda j: (-eligible[i, j], nodes[j]))
        best = max(eligible[i], default=0.0)
        neighbor_sets.append({j for j in order[:params.neighbors]
                              if eligible[i, j] > 0 and eligible[i, j] >= params.relative_edge * best})
    return [(float(eligible[i, j]), nodes[i], nodes[j]) for i in range(n)
            for j in sorted(neighbor_sets[i]) if i < j and i in neighbor_sets[j]]


class ContactEvidence:
    def __init__(self, names, sizes, matrices, exposure, conflicts):
        self.names = list(names)
        if len(set(self.names)) != len(self.names) or not self.names:
            raise ValueError("Joint-rescue evidence needs distinct, nonempty source names")
        if any(n not in sizes or sizes[n] <= 0 for n in self.names):
            raise ValueError("Joint-rescue evidence has missing or nonpositive contig lengths")
        self.index = {n: i for i, n in enumerate(names)}
        self.sizes = sizes
        self.matrices = matrices
        length = np.array([sizes[n] for n in names], float)
        self.exposure = {}
        self.raw_exposure = {}
        for split in ("fit", "heldout"):
            values = np.asarray(exposure[split], float)
            matrix = matrices[split]
            if (matrix.shape != (len(names), len(names))
                    or values.shape != (len(names),)
                    or not np.all(np.isfinite(values)) or np.any(values < 0)
                    or not np.all(np.isfinite(matrix.data)) or np.any(matrix.data < 0)):
                raise ValueError(f"Invalid joint-rescue {split} contacts or exposure")
            self.raw_exposure[split] = values.copy()
            self.exposure[split] = values + 0.1 * values.sum() / length.sum() * length
        self.conflicts = conflicts

    def ids(self, nodes):
        return np.array([self.index[n] for n in nodes], dtype=int)

    def contact(self, left, right, split):
        return self.matrices[split][self.ids(left)][:, self.ids(right)].toarray()

    def normalized(self, left, right, split):
        counts = self.contact(left, right, split)
        expo = self.exposure[split]
        denominator = np.sqrt(expo[self.ids(left), None] * expo[None, self.ids(right)])
        return np.divide(counts, denominator, out=np.zeros_like(counts, dtype=float), where=denominator > 0)

    def components(self, nodes, params):
        nodes = sorted(nodes)
        if not nodes:
            return [], []
        counts = self.contact(nodes, nodes, "fit")
        weights = self.normalized(nodes, nodes, "fit")
        # A masked allele edge must not consume a nearest-neighbor slot.
        local = {n: i for i, n in enumerate(nodes)}
        for a in nodes:
            for b in self.conflicts.get(a, set()):
                if b in local:
                    weights[local[a], local[b]] = 0.0
        edges = reciprocal_edges(nodes, counts, weights, params)
        components, _ = constrained_components(nodes, edges, self.conflicts)
        owner = {n: i for i, component in enumerate(components) for n in component}
        # Preserve all discovery edges inside a compatible component. A spanning
        # forest is an arbitrary subset: losing one tree edge in heldout reads
        # does not imply disconnection when another discovery edge still joins it.
        supported = [(s, a, b) for s, a, b in edges if owner[a] == owner[b]]
        if params.connectivity == "core":
            # Partition a fit component into repeatedly observed contact cores.
            # Unsupported leaves remain singleton proposals, not deleted copies.
            heldout = self.contact(nodes, nodes, "heldout")
            supported = [(s, a, b) for s, a, b in supported
                         if heldout[local[a], local[b]] > 0]
            components, _ = constrained_components(nodes, supported, self.conflicts)
        return components, supported

    def assess(self, nodes, anchors, edges, params):
        metrics = {}
        reasons = []
        if len(nodes) < params.min_contigs:
            reasons.append("too_few_contigs")
        if sum(self.sizes[n] for n in nodes) < params.min_block_bp:
            reasons.append("short_block")
        if not anchors:
            reasons.append("no_existing_backbone")
        ids, aid = self.ids(nodes), self.ids(anchors)
        for split in ("fit", "heldout"):
            within = self.contact(nodes, nodes, split)
            np.fill_diagonal(within, 0.0)
            cross = self.contact(nodes, anchors, split)
            exp = self.exposure[split]
            exposure_internal = float(exp[ids].sum() ** 2 - np.square(exp[ids]).sum())
            internal = float(within.sum() / 2)
            density = float(within.sum() / exposure_internal) if exposure_internal > 0 else 0.0
            exposure_cross = float(exp[ids].sum() * exp[aid].sum())
            cross_density = float(cross.sum() / exposure_cross) if exposure_cross > 0 else 0.0
            cross_ratio = cross_density / density if density > 0 else float("inf")
            normalized = self.normalized(nodes, nodes, split)
            np.fill_diagonal(normalized, 0.0)
            within_max = float(normalized.max()) if normalized.size else 0.0
            cross_norm = self.normalized(nodes, anchors, split)
            cross_max = float(cross_norm.max()) if cross_norm.size else 0.0
            bridge = cross_max / within_max if within_max > 0 else float("inf")
            metrics.update({f"{split}_internal_contact": internal,
                            f"{split}_cross_density_ratio": cross_ratio,
                            f"{split}_bridge_ratio": bridge})
            if internal < params.min_internal_contact:
                reasons.append(split + "_low_contact")
            if cross_ratio > params.max_cross_density:
                reasons.append(split + "_backbone_density")
            if bridge > params.max_bridge_ratio:
                reasons.append(split + "_backbone_bridge")
        # Retain the fixed discovery graph; heldout edges cannot propose a new topology.
        local = {n: i for i, n in enumerate(nodes)}
        heldout_graph = np.zeros((len(nodes), len(nodes)), dtype=bool)
        heldout = self.contact(nodes, nodes, "heldout")
        for _, a, b in edges:
            if a in local and b in local and heldout[local[a], local[b]] > 0:
                heldout_graph[local[a], local[b]] = True
                heldout_graph[local[b], local[a]] = True
        components = connected_components(heldout_graph, directed=False, return_labels=False) if nodes else 0
        metrics["heldout_components"] = int(components)
        if components != 1:
            reasons.append("heldout_disconnected")
        return metrics, sorted(set(reasons))

    def discover(self, original, proposals, params):
        result = []
        for group in sorted(proposals):
            anchors = sorted(original.get(group, []))
            extra = sorted(set(proposals[group]) - set(anchors))
            components, edges = self.components(extra, params)
            for i, nodes in enumerate(components, 1):
                metrics, reasons = self.assess(nodes, anchors, edges, params)
                result.append(Block(f"{group}.b{i}", group, nodes,
                                    sum(self.sizes[n] for n in nodes), metrics,
                                    ";".join(reasons) if reasons else "candidate"))
        return result


def validate_group_limit(groups, max_groups):
    """The cap counts groups within each family, independently of contig CN."""
    if max_groups < 0:
        raise ValueError("Joint-rescue max groups must be nonnegative; use 0 for automatic grouping")
    if max_groups:
        counts = Counter(family(group) for group in groups)
        for fam, count in sorted(counts.items()):
            if count > max_groups:
                raise ValueError(
                    f"Joint-rescue input already has {count} groups in {fam}, exceeding "
                    f"--joint-rescue-max-groups {max_groups}. Repartition the input or use "
                    "--joint-rescue-max-groups 0; original groups cannot be dropped or merged automatically."
                )


def allocate(original, proposals, bundles, sizes, params, max_groups=0):
    validate_group_limit(proposals, max_groups)
    result = {g: list(ns) for g, ns in proposals.items()}
    inventory = Counter(n for ns in proposals.values() for n in ns)
    if not all(set(ns) <= set(proposals.get(g, [])) for g, ns in original.items()):
        raise ValueError("Rescue proposal inventory removed an original member")
    assignment = {(n, g): g for g, ns in proposals.items() for n in ns}
    decisions = []
    counters = defaultdict(int)
    group_counts = Counter(family(group) for group in result)
    for group in result:
        counters[family(group)] = max(counters[family(group)], int(group.rsplit("g", 1)[1]))
    for bundle in sorted(bundles, key=lambda bs: min(b.key for b in bs)):
        members = [(n, b.donor) for b in bundle for n in b.nodes]
        total_bp = sum(sizes[n] for n, _ in members)
        accepted = total_bp >= params.min_group_bp and len(members) >= params.min_contigs
        fam = family(bundle[0].donor)
        limited = accepted and max_groups > 0 and group_counts[fam] >= max_groups
        status = "retained_small_bundle"
        group = ""
        if accepted:
            if any(family(b.donor) != fam for b in bundle):
                raise ValueError("Cross-family bundle")
            if len({n for n, _ in members}) != len(members):
                raise ValueError("A bundle collapses two distinct source copies")
            if any(n in original.get(donor, []) for n, donor in members):
                raise ValueError("Attempt to move an original member")
        if limited:
            status = "retained_group_limit"
        elif accepted:
            counters[fam] += 1
            group = f"{fam}g{counters[fam]}"
            group_counts[fam] += 1
            result[group] = sorted(n for n, _ in members)
            for n, donor in members:
                if n in original.get(donor, []):
                    raise ValueError("Attempt to move an original member")
                result[donor].remove(n)
                assignment[n, donor] = group
            status = "new_candidate_group"
        decisions.append({"new_group": group, "blocks": ";".join(b.key for b in bundle),
                          "contigs": len(members), "length_bp": total_bp,
                          "status": status})
    if Counter(n for ns in result.values() for n in ns) != inventory:
        raise AssertionError("Copy inventory changed")
    if not all(set(ns) <= set(result[g]) for g, ns in original.items()):
        raise AssertionError("Original membership changed")
    validate_group_limit(result, max_groups)
    return result, assignment, decisions



@dataclass(frozen=True)
class JointParameters:
    background_quantile: float = 0.75
    within_fold: float = 4.0
    min_fit_cross: float = 5.0
    min_heldout_cross: float = 2.0
    ambiguity_fraction: float = 0.05
    solver_seconds: float = 30.0


def background_rates(evidence, groups, multiplicity, quantile):
    """Aggregate each original source once per background group, before fitting."""
    labels = sorted(groups)
    rows, cols, data = [], [], []
    for j, group in enumerate(labels):
        for node in groups[group]:
            rows.append(evidence.index[node])
            cols.append(j)
            data.append(1.0 / multiplicity.get(node, 1))
    mapping = coo_matrix((data, (rows, cols)), shape=(len(evidence.names), len(labels))).tocsr()
    samples = defaultdict(lambda: defaultdict(list))
    details = []
    for split in ("fit", "heldout"):
        contact = (mapping.T @ evidence.matrices[split] @ mapping).toarray()
        exposure = np.asarray(mapping.T @ evidence.exposure[split]).ravel()
        for i, left in enumerate(labels):
            for j in range(i+1, len(labels)):
                right = labels[j]
                if family(left) != family(right):
                    continue
                denominator = exposure[i] * exposure[j]
                if denominator <= 0:
                    continue
                density = float(contact[i, j] / denominator)
                samples[family(left)][split].append(density)
                details.append(dict(family=family(left), left=left, right=right, split=split,
                                    weighted_contacts=float(contact[i, j]), density=density))
    background = {fam: {split: float(np.quantile(values[split], quantile))
                       for split in ("fit", "heldout")} for fam, values in samples.items()}
    return background, details


def pair_evidence(evidence, blocks, reference_groups, parameters):
    """Batch scores; candidate placement decisions never feed back into scoring."""
    multiplicity = Counter(n for b in blocks for n in b.nodes)
    background, bg_rows = background_rates(evidence, reference_groups, multiplicity,
                                          parameters.background_quantile)
    scores, forbidden, audit = {}, set(), []
    for left, right in combinations(sorted(blocks, key=lambda b: b.key), 2):
        if family(left.donor) != family(right.donor):
            continue
        pair = (left.key, right.key)
        x, y = set(left.nodes), set(right.nodes)
        repeated = x & y
        alleles = {tuple(sorted((u, v))) for u in x for v in evidence.conflicts.get(u, set()) & y}
        reason = []
        if repeated:
            reason.append("same_source_copy_competition")
        if alleles:
            reason.append("strong_allele_conflict")
        row = dict(left=left.key, right=right.key, family=family(left.donor),
                   shared_source_contigs=len(repeated), strong_allele_pairs=len(alleles),
                   hard_constraint=";".join(reason))
        if reason:
            forbidden.add(pair)
            scores[pair] = 0.0
            row["gain"] = 0.0
            audit.append(row)
            continue
        gains = []
        counts = {}
        for split, fraction in (("fit", .8), ("heldout", .2)):
            weights_x = np.array([1.0/multiplicity[n] for n in left.nodes])
            weights_y = np.array([1.0/multiplicity[n] for n in right.nodes])
            contact = evidence.contact(left.nodes, right.nodes, split)
            observed = float(weights_x @ contact @ weights_y)
            counts[split] = observed
            exp = evidence.exposure[split]
            exposure = float(weights_x @ exp[evidence.ids(left.nodes)]) * float(
                weights_y @ exp[evidence.ids(right.nodes)])
            bg = background.get(family(left.donor), {}).get(split, 0.0)
            expected = bg * exposure
            gain = (observed * math.log(parameters.within_fold)
                    - (parameters.within_fold-1) * expected) / fraction
            # No estimable background means no evidence-based merge proposal.
            if bg <= 0:
                gain = 0.0
            gains.append(gain)
            row.update({split+"_cross_contact": observed, split+"_background_expected": expected,
                        split+"_enrichment": observed/expected if expected > 0 else None,
                        split+"_gain": gain})
        value = min(gains)
        if counts["fit"] < parameters.min_fit_cross or counts["heldout"] < parameters.min_heldout_cross:
            value = min(value, 0.0)
        scores[pair] = value
        row["gain"] = value
        audit.append(row)
    return scores, forbidden, audit, background, bg_rows, multiplicity


class PartitionProblem:
    """Correlation clustering: binary co-membership with triangle constraints."""

    def __init__(self, names, scores, forbidden, seconds=30):
        self.names = sorted(names)
        if len(self.names) > 60:
            raise ValueError(
                "Joint rescue found more than 60 candidate blocks in one family; "
                "the exact solver limit was exceeded. Proposals are retained; "
                "omit --joint-rescue to use the original assignment."
            )
        self.pairs = list(combinations(self.names, 2))
        self.index = {p: i for i, p in enumerate(self.pairs)}
        self.weights = np.array([scores.get(p, 0.0) for p in self.pairs], float)
        self.forbidden = {tuple(sorted(p)) for p in forbidden}
        self.seconds = seconds
        rows, cols, values = [], [], []
        count = 0
        for a, b, c in combinations(self.names, 3):
            triangle = [self.index[a, b], self.index[a, c], self.index[b, c]]
            for negative in range(3):
                for j, column in enumerate(triangle):
                    rows.append(count)
                    cols.append(column)
                    values.append(-1.0 if j == negative else 1.0)
                count += 1
        matrix = coo_matrix((values, (rows, cols)), shape=(count, len(self.pairs))).tocsc()
        self.constraints = LinearConstraint(matrix, np.full(count, -np.inf), np.ones(count))

    def solve(self, force=None):
        if not self.pairs:
            return [[n] for n in self.names], {}, 0.0
        if force is None and not np.any(self.weights > 0):
            return [[n] for n in self.names], dict.fromkeys(self.pairs, 0), 0.0
        lower, upper = np.zeros(len(self.pairs)), np.ones(len(self.pairs))
        for pair in self.forbidden:
            if pair in self.index:
                upper[self.index[pair]] = 0.0
        if force is not None:
            pair, value = force
            index = self.index[tuple(sorted(pair))]
            if value > upper[index]:
                return None
            lower[index] = upper[index] = value
        scale = max(1.0, float(np.abs(self.weights).max()))
        solution = milp(-self.weights/scale, integrality=np.ones(len(self.pairs)),
                        bounds=Bounds(lower, upper), constraints=self.constraints,
                        options={"time_limit": self.seconds, "mip_rel_gap": 1e-9})
        if solution.status == 2:
            return None
        if solution.status != 0 or solution.x is None:
            raise RuntimeError(f"Joint partition did not reach optimum: {solution.message}")
        values = np.rint(solution.x).astype(int)
        if not np.allclose(values, solution.x, atol=1e-6):
            raise RuntimeError("Nonintegral joint partition returned by solver")
        chosen = dict(zip(self.pairs, values.tolist()))
        owner = {n: n for n in self.names}
        for (a, b), joined in chosen.items():
            if joined:
                keep, drop = sorted((owner[a], owner[b]))
                owner = {n: keep if root == drop else root for n, root in owner.items()}
        bundles = defaultdict(list)
        for n in self.names:
            bundles[owner[n]].append(n)
        result = [v for _, v in sorted(bundles.items())]
        # Independently check the equivalence relation and all cannot-links.
        assert all(joined == int(owner[a] == owner[b]) for (a, b), joined in chosen.items())
        assert not any(owner[a] == owner[b] for a, b in self.forbidden if a in owner and b in owner)
        return result, chosen, float(self.weights @ values)


def joint_partition(blocks, scores, forbidden, parameters, alternatives=True):
    grouped = defaultdict(list)
    by_key = {b.key: b for b in blocks}
    for block in blocks:
        grouped[family(block.donor)].append(block.key)
    bundles, objective_rows, competition = [], [], []
    for fam, names in sorted(grouped.items()):
        problem = PartitionProblem(names, scores, forbidden, parameters.solver_seconds)
        solved = problem.solve()
        if solved is None:
            raise RuntimeError("All-singleton partition should always be feasible")
        parts, selected, objective = solved
        bundles.extend([[by_key[k] for k in part] for part in parts])
        objective_rows.append(dict(family=fam, blocks=len(names), provisional_components=len(parts),
                                   objective=objective, optimal=True))
        if not alternatives:
            continue
        for pair, value in selected.items():
            if pair in problem.forbidden:
                continue
            counterfactual = problem.solve((pair, 1-value))
            if counterfactual is None:
                continue
            alt_parts, _, alt_objective = counterfactual
            gap = max(0.0, objective-alt_objective)
            magnitude = sum(abs(w) for p, w in zip(problem.pairs, problem.weights)
                            if set(p) & set(pair))
            relative = float(gap/max(magnitude, 1e-12))
            competition.append(dict(family=fam, left=pair[0], right=pair[1], selected_together=bool(value),
                                    optimum=objective, alternative=alt_objective, gap=gap,
                                    relative_gap=relative, ambiguous=bool(relative < parameters.ambiguity_fraction),
                                    alternative_components="|".join(";".join(p) for p in alt_parts)))
    return bundles, objective_rows, competition


def propose_joint(evidence, original, proposals, reference_groups, parameters, alternatives=False,
                  max_groups=0):
    validate_groups(original, evidence.sizes)
    validate_groups(proposals, evidence.sizes)
    validate_group_limit(proposals, max_groups)
    if set(original) != set(proposals):
        raise ValueError("Joint rescue must receive the same original and proposed group names")
    discovery = replace(Parameters(), connectivity="core")
    blocks = evidence.discover(original, proposals, discovery)
    eligible = [b for b in blocks if b.status == "candidate"]
    scores, forbidden, pairs, background, bg_rows, multiplicity = pair_evidence(
        evidence, eligible, reference_groups, parameters)
    bundles, objectives, competition = joint_partition(eligible, scores, forbidden, parameters, alternatives)
    result, assignment, decisions = allocate(original, proposals, bundles, evidence.sizes, discovery,
                                             max_groups=max_groups)
    return dict(groups=result, assignment=assignment, decisions=decisions, blocks=blocks,
                eligible=eligible, pairs=pairs, background=background, background_pairs=bg_rows,
                objectives=objectives, competition=competition, multiplicity=multiplicity)


def validate_groups(groups, sizes):
    if not groups:
        raise ValueError("Joint rescue needs at least one phased cluster")
    for group, nodes in groups.items():
        family(group)
        if len(nodes) != len(set(nodes)):
            raise ValueError(f"Repeated source contig within joint-rescue group {group}")
        missing = [n for n in nodes if n not in sizes]
        if missing:
            raise ValueError(f"Unknown contig in joint-rescue group {group}: {missing[0]}")


def write_clusters(path, groups):
    with Path(path).open("w") as stream:
        for group, nodes in groups.items():
            print(group, len(nodes), " ".join(nodes), sep="\t", file=stream)


def write_table(path, rows, empty_fields):
    fields = list(dict.fromkeys(k for row in rows for k in row)) or empty_fields
    with Path(path).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def apply_joint_rescue(original, proposals, evidence, copy_numbers, output_dir, max_groups=0):
    """Finalize rescue proposals without dropping copies or moving anchors."""
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    # Preserve the proposal inventory even if exact optimization cannot finish.
    write_clusters(destination / "proposals.clusters.txt", proposals)
    write_clusters(destination / "original.clusters.txt", original)
    inventory = Counter(n for ns in proposals.values() for n in ns)
    original_inventory = Counter(n for ns in original.values() for n in ns)
    for n, count in inventory.items():
        budget = max(original_inventory[n], copy_numbers.get(n, 1))
        if not np.isfinite(budget) or count > budget:
            raise ValueError(f"Rescue proposal for {n} has {count} copies, exceeding CN {budget}")
    parameters = JointParameters()
    result = propose_joint(evidence, original, proposals, original, parameters, alternatives=True,
                            max_groups=max_groups)
    final, assignment = result["groups"], result["assignment"]
    blocks = {(n, b.donor): b for b in result["blocks"] for n in b.nodes}
    decisions = {k: r["status"] for r in result["decisions"] for k in r["blocks"].split(";")}
    ledger = []
    for group, nodes in proposals.items():
        for n in nodes:
            new = assignment[n, group]
            block = blocks.get((n, group))
            status = ("original" if n in original[group] else
                      "moved_to_candidate_group" if new != group else "retained_rescue_proposal")
            ledger.append(dict(copy_id=f"{n}@{group}", contig=n, old_group=group, new_group=new,
                               length_bp=evidence.sizes[n], status=status,
                               block=block.key if block else "",
                               reason=decisions.get(block.key, block.status) if block else "original"))
    write_clusters(destination / "final.clusters.txt", final)
    write_table(destination / "copy_ledger.tsv", ledger, ["copy_id", "contig", "old_group", "new_group"])
    for name, rows, empty in [
        ("group_decisions", result["decisions"], ["new_group", "blocks", "status"]),
        ("pair_scores", result["pairs"], ["left", "right", "gain"]),
        ("copy_competition", result["competition"], ["left", "right", "ambiguous"]),
        ("solver_objectives", result["objectives"], ["family", "objective", "optimal"]),
        ("background_pairs", result["background_pairs"], ["family", "left", "right", "split", "density"]),
    ]:
        write_table(destination / f"{name}.tsv", rows, empty)
    write_table(destination / "block_decisions.tsv", [
        dict(block=b.key, donor=b.donor, contigs=len(b.nodes), length_bp=b.bp, status=b.status, **b.metrics)
        for b in result["blocks"]
    ], ["block", "donor", "contigs", "length_bp", "status"])
    moved = [r for r in ledger if r["old_group"] != r["new_group"]]
    summary = dict(algorithm="joint-rescue-v1", parameters=asdict(parameters),
                   discovery_parameters=asdict(replace(Parameters(), connectivity="core")),
                   original_groups=len(original), trial_groups=len(final),
                   new_candidate_groups=len(final)-len(original), candidate_blocks=len(result["eligible"]),
                   trial_copy_count=sum(inventory.values()), unique_contigs=len(inventory),
                   extra_copy_count=sum(v-1 for v in inventory.values()),
                   moved_copy_count=len(moved), moved_copy_bp=sum(r["length_bp"] for r in moved),
                   ambiguous_pair_decisions=sum(r["ambiguous"] for r in result["competition"]),
                   all_copies_preserved=True, original_members_preserved=True, cn_bounds_satisfied=True,
                   max_groups_per_family=max_groups,
                   group_counts=dict(sorted(Counter(family(group) for group in final).items())),
                   group_limit_retained_bundles=sum(r["status"] == "retained_group_limit" for r in result["decisions"]),
                   all_partitions_optimal=all(r["optimal"] for r in result["objectives"]),
                   background=result["background"],
                   limitations=["Provisional groups, not confirmed chromosome or haplotype identities",
                                "Both molecule splits enter discovery and optimization",
                                "Original groups and the proposal copy inventory remain fixed"])
    (destination / "summary.json").write_text(json.dumps(summary, indent=2)+"\n")
    logger.info("Joint rescue: %d candidate blocks -> %d new groups; preserved all %d copies (%d ambiguous decisions)",
                summary["candidate_blocks"], summary["new_candidate_groups"], summary["trial_copy_count"],
                summary["ambiguous_pair_decisions"])
    if summary["group_limit_retained_bundles"]:
        logger.info("Joint-rescue group cap %d: retained %d candidate bundles at their proposal placements",
                    max_groups, summary["group_limit_retained_bundles"])
    return final


# Whole-molecule evidence for joint rescue, independent of rescued copies.

RECIPE = "joint-rescue-q1-whole-molecule-v1"
PAIRS_RECIPE = "joint-rescue-pairs-q1-row-ordinal-v1"
OUTPUTS = ("metadata.json", "fit_upper.npz", "heldout_upper.npz")
COLUMNS = ["read_idx", "chrom", "start", "end", "read_start", "read_end",
           "mapping_quality", "filter_reason"]


class RescueTimings:
    """Optional wall-clock spans; concurrent worker spans are not CPU seconds."""

    def __init__(self):
        self.origin = perf_counter()
        self.main_thread = get_ident()
        self.events = []
        self.lock = Lock()

    def start(self):
        return perf_counter()

    def record(self, stage, started):
        ended = perf_counter()
        event = (stage, get_ident(), started-self.origin, ended-self.origin)
        with self.lock:
            self.events.append(event)

    @contextmanager
    def step(self, stage):
        started = self.start()
        try:
            yield
        finally:
            self.record(stage, started)

    def write(self, path, **sections):
        grouped = defaultdict(list)
        for stage, thread, start, end in self.events:
            grouped[stage].append((start, end, thread))
        stages = {}
        for stage, spans in grouped.items():
            durations = [end-start for start, end, _ in spans]
            active, previous_end = 0.0, float("-inf")
            for start, end, _ in sorted(spans):
                active += max(0.0, end-max(start, previous_end))
                previous_end = max(previous_end, end)
            stages[stage] = dict(calls=len(spans), elapsed_sum_seconds=sum(durations),
                elapsed_max_seconds=max(durations), active_wall_seconds=active,
                worker_elapsed_seconds=sum(end-start for start, end, thread in spans
                                           if thread != self.main_thread))
        report = dict(clock="perf_counter", main_thread=self.main_thread,
            note="Elapsed spans include waiting. Worker times overlap and are not CPU time. "
                 "active_wall_seconds is the interval union for each stage; stages also overlap.",
            sections=sections, stages=stages,
            event_columns=["stage", "thread", "start_seconds", "end_seconds"], events=self.events)
        Path(path).write_text(json.dumps(report, indent=2)+"\n")
        logger.info("Rescue timing report: %s", path)
        for stage, row in sorted(stages.items(), key=lambda item: -item[1]["elapsed_sum_seconds"]):
            logger.info("Rescue timing %s: summed elapsed %.3fs, active wall %.3fs (%d calls)",
                        stage, row["elapsed_sum_seconds"], row["active_wall_seconds"], row["calls"])


def timing_step(timings, stage):
    return timings.step(stage) if timings is not None else nullcontext()


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_metadata(source):
    """Read format flags without evaluating Polars types in legacy metadata."""
    tree = ast.parse((Path(source) / "_metadata").read_text(), mode="eval").body
    fields = {ast.literal_eval(k): v for k, v in zip(tree.keys, tree.values)}
    defaults = dict(format=None, is_with_mapq=True, complete_groups=False, read_idx_scope="global")
    return {key: ast.literal_eval(fields.get(key, ast.Constant(default)))
            for key, default in defaults.items()}


def _source_contig_sizes(source):
    return {n: int(length) for n, length in
            (line.split() for line in (Path(source) / "_contigsizes").read_text().splitlines()
             if line.strip())}


def _retired_source_contigs(source_sizes, sizes):
    """Recognize concat-break parents completely replaced by named fragments.

    Native concat PQS keeps parent names for alignments crossing a break. Only
    complete, nonoverlapping 1-based tilings with exact lengths justify omitting
    those parents from the corrected assembly's contact evidence.
    """
    extra = source_sizes.keys() - sizes.keys()
    regions = defaultdict(list)
    for name, length in sizes.items():
        parent, _, interval = name.rpartition(":")
        if parent not in extra:
            continue
        start, separator, end = interval.partition("-")
        if separator and start.isdecimal() and end.isdecimal():
            regions[parent].append((int(start), int(end), length))
    retired = set()
    for parent, fragments in regions.items():
        position = 1
        for start, end, length in sorted(fragments):
            if start != position or end < start or length != end - start + 1:
                break
            position = end + 1
        else:
            if len(fragments) > 1 and position == source_sizes[parent] + 1:
                retired.add(parent)
    return retired


def validate_source(source, sizes=None):
    """Require source contacts, with complete molecule coordinates for Pore-C."""
    source = Path(source)
    valid = validate_pqs(source)
    if not valid.valid or valid.contact_format not in {"concat", "porec", "pairs"}:
        raise ValueError(
            "Joint rescue requires native concat/porec PQS or Hi-C pairs PQS input. "
            "Convert text contacts to PQS, or use --no-joint-rescue for text or .hg input. "
            f"Input: {source}; {valid.error or valid.contact_format}"
        )
    metadata = source_metadata(source)
    is_pairs = valid.contact_format == "pairs"
    if not is_pairs and (metadata["complete_groups"] is not True or metadata["read_idx_scope"] != "global"):
        raise ValueError(
            "Joint rescue requires complete_groups=True and read_idx_scope='global' "
            "in PQS metadata. Rebuild the native PQS with complete molecules, "
            "or use --no-joint-rescue."
        )
    if sizes is not None:
        source_sizes = _source_contig_sizes(source)
        retired = set() if is_pairs else _retired_source_contigs(source_sizes, sizes)
        missing = sizes.keys() - source_sizes.keys()
        extra = source_sizes.keys() - sizes.keys() - retired
        mismatches = sorted(n for n in sizes.keys() & source_sizes.keys() if sizes[n] != source_sizes[n])
        # PAF-derived PQS lists only targets observed in the alignments. Assembly
        # contigs absent from that list may remain as zero-contact evidence nodes.
        if extra or mismatches:
            examples = []
            if missing:
                examples.append(f"Absent from PQS: {', '.join(sorted(missing)[:3])}")
            if extra:
                examples.append(f"PQS-only: {', '.join(sorted(extra)[:3])}")
            examples.extend(f"{n}: input={sizes[n]}, PQS={source_sizes[n]}" for n in mismatches[:3])
            details = "; ".join(examples)
            hint = "Use matching source contigs."
            if mismatches and all(sizes[n] + 1 == source_sizes[n] for n in mismatches):
                hint += (" Corrected fragments may be missing their first base; regenerate corrected FASTA "
                         "and contig sizes from the original FASTA using 1-based inclusive break regions.")
            raise ValueError(
                f"Joint-rescue contig sizes differ from the input PQS ({source}): "
                f"{len(missing)} input-only contigs, {len(extra)} unmatched PQS-only contigs, "
                f"{len(mismatches)} length mismatches. {details}. {hint}"
            )
        if missing:
            logger.warning(
                "Joint-rescue input has %d contigs absent from PQS (%s); retaining them "
                "without source contact evidence. Examples: %s",
                len(missing), source, ", ".join(sorted(missing)[:3]),
            )
    def order(path):
        return (0, int(path.stem)) if path.stem.isdigit() else (1, path.name)
    partition = "q0" if is_pairs and not metadata["is_with_mapq"] else "q1"
    shards = sorted((source / partition).glob("*.parquet"), key=order)
    if is_pairs:
        return shards  # validate_pqs has already checked both pair endpoints.
    for shard in shards:
        missing = set(COLUMNS) - set(pl.read_parquet_schema(shard))
        if missing:
            raise ValueError(
                f"Joint-rescue PQS shard {shard} lacks molecule columns {sorted(missing)}. "
                "Rebuild the native PQS with read coordinates and filter annotations, "
                "or use --no-joint-rescue."
            )
    return shards


def split_ids(ids):
    """Stable 80/20 split by original numeric read ID, before copy expansion."""
    with np.errstate(over="ignore"):
        x = np.asarray(ids, dtype=np.uint64) + np.uint64(0x9E3779B97F4A7C15)
        x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        x ^= x >> np.uint64(31)
    return x % np.uint64(5) == 0


def mark_ids(seen, ids):
    """Reject split molecules; a bounded bitmap avoids retaining all read IDs."""
    ids = np.unique(np.asarray(ids, dtype=np.uint64))
    if not len(ids):
        return seen
    if ids[-1] > 1_000_000_000:
        raise ValueError("Joint-rescue read IDs exceed the bitmap limit; renumber native PQS IDs or use --no-joint-rescue")
    size = int(ids[-1] // np.uint64(8)) + 1
    if size > len(seen):
        seen = np.pad(seen, (0, size-len(seen)))
    offsets = (ids >> np.uint64(3)).astype(np.int64)
    masks = (np.uint64(1) << (ids & np.uint64(7))).astype(np.uint8)
    if np.any(seen[offsets] & masks):
        raise ValueError("A read occurs in multiple PQS shards; joint rescue needs complete, globally unique molecules")
    np.bitwise_or.at(seen, offsets, masks)
    return seen


def _previous_read_end(frame):
    """Shift each read's prefix maximum; read groups must be contiguous."""
    ends, ids = frame["read_end"], frame["read_idx"]
    if (not frame.is_empty() and ends.dtype.is_integer() and ids.dtype.is_integer()
            and not ends.null_count() and not ids.null_count() and ends.min() >= 0):
        read_ids = ids.to_numpy()
        first = np.empty(frame.height, dtype=bool)
        first[0] = True
        first[1:] = read_ids[1:] != read_ids[:-1]
        codes = np.cumsum(first, dtype=np.uint64)
        codes -= np.uint64(1)
        bits = int(ends.max()).bit_length()
        if bits <= 64 and int(codes[-1]) <= (2**64 - 1) >> bits:
            # A later read's high bits exceed every earlier read's code.
            # One global prefix maximum therefore resets at each boundary,
            # while the low bits retain the exact within-read maximum.
            codes <<= np.uint64(bits)
            codes |= ends.to_numpy().astype(np.uint64, copy=False)
            np.maximum.accumulate(codes, out=codes)
            codes &= np.uint64((1 << bits) - 1)
            previous = pl.Series("previous_end", codes).cast(ends.dtype).shift(1)
            return previous.set(pl.Series(first), None)
    # Preserve the original null, signed-coordinate and oversized-input behavior.
    return frame.select(
        pl.col("read_end").cum_max().shift(1).over("read_idx").alias("previous_end")).to_series()


def clean(frame, timings=None):
    with timing_step(timings, "quality_filter"):
        frame = frame.filter((pl.col("mapping_quality") >= 1) & (pl.col("mapping_quality") < 255)
                             & (pl.col("filter_reason") == "pass"))
    with timing_step(timings, "alignment_deduplicate"):
        frame = frame.unique(subset=["read_idx", "chrom", "start", "end", "read_start", "read_end"])
    with timing_step(timings, "molecule_order_filter"):
        counts = frame.group_by("read_idx").len().filter((pl.col("len") >= 2) & (pl.col("len") <= 50))
        frame = frame.join(counts.select("read_idx"), on="read_idx", how="semi")
    with timing_step(timings, "read_coordinate_sort"):
        frame = frame.sort(["read_idx", "read_start", "read_end"])
    with timing_step(timings, "overlap_window"):
        frame = frame.with_columns(_previous_read_end(frame))
    with timing_step(timings, "overlap_find_bad"):
        bad = frame.filter(pl.col("previous_end")-pl.col("read_start").cast(pl.Int64) > 10).select("read_idx").unique()
    with timing_step(timings, "overlap_exclude"):
        return frame.join(bad, on="read_idx", how="anti").with_columns(pl.col("chrom").cast(pl.String)), bad.height


def molecule_incidence(frame, contig_idx, sizes, mapping_df, timings=None):
    """Build binary molecule membership while retaining the original read IDs."""
    with timing_step(timings, "joint_contig_aggregation"):
        if not set(frame["chrom"].unique()) <= contig_idx.keys():
            raise ValueError("Unknown source contig in joint-rescue PQS evidence")
        if mapping_df is None:
            mapping_df = pl.DataFrame(
                {"chrom": list(contig_idx), "chrom_idx": list(contig_idx.values())},
                schema_overrides={"chrom": frame.schema["chrom"]},
            )
        lookup = mapping_df.lazy() if isinstance(mapping_df, pl.DataFrame) else mapping_df
        nodes = (frame.lazy().select("read_idx", "chrom").join(lookup, on="chrom", how="inner")
                 .select("read_idx", pl.col("chrom_idx").cast(pl.UInt32)).collect())
    with timing_step(timings, "incidence_build"):
        read_ids, columns = np.unique(nodes["read_idx"].to_numpy(), return_inverse=True)
        H = csr_matrix((np.ones(nodes.height, dtype=np.float32),
                        (nodes["chrom_idx"].to_numpy(), columns)),
                       shape=(len(contig_idx), len(read_ids)))
        # CSR combines repeated alignments to one contig. Each molecule contributes once.
        H.data.fill(1)
        # Cleaned reads already have at most 50 alignments. Preserve the order
        # filter for callers that supply other frames, counting distinct contigs.
        keep = H.getnnz(axis=0) <= 50
        if not keep.all():
            H = H[:, keep]
            read_ids = read_ids[keep]
    return H, read_ids


def _strict_upper_csr(counts):
    """Extract col > row directly from CSR, preserving triu's canonical output."""
    if not isinstance(counts, csr_matrix):
        return triu(counts, k=1, format="csr")
    if counts.nnz == 0:
        return csr_matrix(counts.shape, dtype=counts.dtype)
    row_counts = np.diff(counts.indptr)
    rows = np.repeat(np.arange(counts.shape[0], dtype=counts.indices.dtype), row_counts)
    keep = counts.indices > rows
    nonempty = np.flatnonzero(row_counts)
    indptr = np.zeros(counts.shape[0] + 1, dtype=counts.indptr.dtype)
    # Skip empty rows: reduceat would otherwise count the next row's first item.
    indptr[nonempty + 1] = np.add.reduceat(keep, counts.indptr[nonempty], dtype=indptr.dtype)
    np.cumsum(indptr, out=indptr)
    upper = csr_matrix((counts.data[keep], counts.indices[keep], indptr), shape=counts.shape)
    # Match triu(..., format="csr") for unsorted indices and duplicate entries.
    # Keep explicit zeros; weighting and batch accumulation happen afterwards.
    upper.sum_duplicates()
    return upper


_MAX_DIRECT_PAIRS = 1_000_000  # Bound temporary endpoint arrays per shard worker.


def _binary_upper_pairs(H, columns, degree):
    """Enumerate pairs from equal-degree canonical CSC columns in contig order."""
    offsets = np.arange(degree, dtype=H.indptr.dtype)
    members = H.indices[H.indptr[columns, None] + offsets]
    if degree == 2:
        return members[:, 0], members[:, 1]
    left, right = np.triu_indices(degree, k=1)
    return members[:, left].ravel(), members[:, right].ravel()


def project_molecules(H, timings=None):
    """Count strict-upper contacts by degree before applying float64 joint weights."""
    with timing_step(timings, "projection_prepare"):
        H = H.tocsc()
        binary = H.has_canonical_format and np.all(H.data == 1)
        degrees = np.diff(H.indptr)
        matrix = csr_matrix((H.shape[0], H.shape[0]), dtype=np.float64)
        active_degrees = np.unique(degrees[degrees >= 2])
    for degree in active_degrees:
        with timing_step(timings, "projection_prepare"):
            degree = int(degree)
            columns = np.flatnonzero(degrees == degree)
        # Up to 2**24, unit counts are exact in both float32 and float64.
        # Preserve the original batch boundaries and degree accumulation order.
        for start in range(0, len(columns), 2**24):
            with timing_step(timings, "clique_expansion"):
                batch = columns[start:start + 2**24]
                direct = binary and len(batch) * degree * (degree - 1) // 2 <= _MAX_DIRECT_PAIRS
                if direct:
                    rows, cols = _binary_upper_pairs(H, batch, degree)
                else:
                    block = H[:, batch].astype(np.float32, copy=False).tocsr()
                    counts = _clique_product(block, block)
            with timing_step(timings, "projection_upper_triangle"):
                if direct:
                    # COO -> CSR sums repeated pairs before weighting.
                    upper = csr_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)),
                                       shape=matrix.shape)
                else:
                    upper = _strict_upper_csr(counts)
            with timing_step(timings, "projection_cast_float64"):
                upper = upper.astype(np.float64, copy=False)
            with timing_step(timings, "projection_weight"):
                upper.data /= degree - 1
            with timing_step(timings, "projection_accumulate"):
                matrix += upper
    return matrix


def load_conflicts(alleletable, similarity=.85):
    conflicts = defaultdict(set)
    if alleletable is None:
        logger.warning("Joint rescue has no allele table; only identical-source copy conflicts are available")
        return conflicts
    with Path(alleletable).open() as stream:
        for number, line in enumerate(stream, 1):
            f = line.split()
            if not f or f[0].startswith("#"):
                continue
            try:
                a, b = f[2:4]
                n1, n2, shared = map(int, f[4:7])
                strong = float(f[7]) >= similarity and min(n1, n2) > 0 and shared/min(n1, n2) >= .5
            except (ValueError, IndexError) as exc:
                raise ValueError(f"Malformed allele2 record in {alleletable}, line {number}") from exc
            if a != b and strong:
                conflicts[a].add(b)
                conflicts[b].add(a)
    return conflicts


def reassignment_windows(source, sizes, candidates, anchors, families, window_bp=10000,
                         *, threads=1):
    """Count candidate-window contacts to fixed source anchors, before duplication.

    Pore-C counts each (molecule, candidate window, anchor source) once. Filtering
    and overlap checks use the complete molecule, including non-anchor alignments.
    Hi-C counts each original pair once, with either endpoint as the candidate.
    Native alignment midpoints are zero-based; pairs positions are one-based.
    """
    if window_bp < 1:
        raise ValueError("Rescue reassignment window size must be positive")
    if threads < 1:
        raise ValueError("Rescue reassignment thread count must be positive")
    candidates = sorted(set(candidates))
    counts = {n: np.zeros(((sizes[n] + window_bp - 1) // window_bp, len(families)), dtype=float)
              for n in candidates}
    if not candidates or not anchors:
        return counts
    shards = validate_source(source, sizes)
    metadata = source_metadata(source)
    anchor_names = sorted(anchors)
    family_index = {name: i for i, name in enumerate(families)}
    lengths = pl.DataFrame({"node": candidates, "length": [sizes[n] for n in candidates]})
    anchor_families = pl.DataFrame({
        "anchor": anchor_names,
        "family_index": [family_index[anchors[n]] for n in anchor_names],
    })

    def aggregate(contacts):
        return contacts.join(anchor_families, on="anchor").group_by(
            "node", "window", "family_index").len()

    def valid_windows(rows):
        return rows.join(lengths, on="node").filter(
            (pl.col("position") >= 0) & (pl.col("position") < pl.col("length"))).with_columns(
                (pl.col("position") // window_bp).alias("window"))

    def shard_counts(shard):
        lazy = pl.scan_parquet(shard)
        if metadata["format"] == "pairs":
            lazy = lazy.with_columns(pl.col("chrom1", "chrom2").cast(pl.String))
            if metadata["is_with_mapq"]:
                lazy = lazy.filter((pl.col("mapq") >= 1) & (pl.col("mapq") < 255))
            rows = lazy.filter(
                (pl.col("chrom1").is_in(candidates) & pl.col("chrom2").is_in(anchor_names))
                | (pl.col("chrom2").is_in(candidates) & pl.col("chrom1").is_in(anchor_names))
            ).filter(pl.col("chrom1") != pl.col("chrom2")).select(
                "chrom1", "pos1", "chrom2", "pos2").collect()
            batches = []
            for a, b in ((1, 2), (2, 1)):
                endpoints = rows.filter(pl.col(f"chrom{a}").is_in(candidates)
                                        & pl.col(f"chrom{b}").is_in(anchor_names)).select(
                    pl.col(f"chrom{a}").alias("node"),
                    (pl.col(f"pos{a}").cast(pl.Int64) - 1).alias("position"),
                    pl.col(f"chrom{b}").alias("anchor"))
                batches.append(aggregate(valid_windows(endpoints)))
            return batches
        # Decode each shard once, then retain complete candidate molecules.
        raw = lazy.select(COLUMNS).collect()
        ids = raw.filter(pl.col("chrom").cast(pl.String).is_in(candidates))["read_idx"].unique()
        if ids.is_empty():
            return []
        selected = raw.filter(pl.col("read_idx").is_in(ids.to_list()))
        del raw
        # Keep all alignments from candidate molecules until clean() has applied
        # quality, deduplication, order and overlap checks, including non-anchors.
        frame, _ = clean(selected)
        candidate_rows = frame.filter(pl.col("chrom").is_in(candidates)).select(
            "read_idx", pl.col("chrom").alias("node"),
            ((pl.col("start").cast(pl.Int64) + pl.col("end").cast(pl.Int64)) // 2).alias("position"))
        # Validate coordinates before deduplication in a terminal partial window.
        candidate_rows = valid_windows(candidate_rows).select("read_idx", "node", "window").unique()
        anchor_rows = frame.filter(pl.col("chrom").is_in(anchor_names)).select(
            "read_idx", pl.col("chrom").alias("anchor")).unique()
        contacts = candidate_rows.join(anchor_rows, on="read_idx").filter(pl.col("node") != pl.col("anchor"))
        return [aggregate(contacts)]

    def accumulate(batches):
        for frame in batches:
            for node, window, family_idx, amount in frame.iter_rows():
                counts[node][int(window), family_idx] += amount

    # Bound simultaneous decoded shards even when rescue uses many threads.
    workers = min(threads, 8, max(1, len(shards)))
    if workers == 1:
        for shard in shards:
            accumulate(shard_counts(shard))
    else:
        # Workers return only aggregated counts. Reduction stays in shard order.
        with ThreadPoolExecutor(max_workers=workers) as executor:
            for batches in executor.map(shard_counts, shards):
                accumulate(batches)
    return counts


def load_cache(cache, source, sizes, shards):
    cache, source = Path(cache), Path(source)
    manifest = json.loads((cache / "manifest.json").read_text())
    recipe = PAIRS_RECIPE if source_metadata(source)["format"] == "pairs" else RECIPE
    if manifest.get("contact_recipe") != recipe:
        # Read the already-audited v0 experiment cache without importing lab code.
        scripts = {Path(p).name: value for p, value in manifest.get("scripts", {}).items()}
        if (recipe != RECIPE
                or scripts.get("contacts.py") != "6904944d49acfc63f9dbdc4308123824496a88916ca485ea1f12c29830b6a5c7"
                or scripts.get("extract_contacts.py") != "0d59bff73e199752aa22a4b1f658b0a569c68aa667f90211596d0961b180376b"):
            raise ValueError("Unrecognized joint-rescue contact recipe; rebuild the evidence cache")
    if sha(source / "_metadata") != manifest["source_metadata_sha256"]:
        raise ValueError("Joint-rescue cache was built from different PQS metadata")
    records = manifest["pqs_shards"]
    if len(records) != len(shards) or len({r.get("name", Path(r["path"]).name) for r in records}) != len(shards):
        raise ValueError("Joint-rescue cache has a different set of PQS shards")
    expected = {r.get("name", Path(r["path"]).name): r for r in records}
    for path in shards:
        old = expected.get(path.name)
        if old is None or not Path(old["path"]).exists() or not path.samefile(old["path"]):
            raise ValueError(f"Joint-rescue cache has a different source shard: {path}")
        stat = path.stat()
        if (stat.st_size, stat.st_mtime_ns) != (old["size"], old["mtime_ns"]):
            raise ValueError(f"Joint-rescue source shard changed: {path}")
    for name in OUTPUTS:
        if sha(cache / name) != manifest["outputs"][name]:
            raise ValueError(f"Joint-rescue evidence checksum mismatch: {cache / name}")
    metadata = json.loads((cache / "metadata.json").read_text())
    if set(metadata["nodes"]) != set(sizes):
        raise ValueError("Joint-rescue cache and contig sizes have different source names")
    if "contig_sizes" in metadata and metadata["contig_sizes"] != sizes:
        raise ValueError("Joint-rescue cache has different source lengths")
    matrices = {}
    for split in ("fit", "heldout"):
        upper = load_npz(cache / f"{split}_upper.npz")
        if (upper.diagonal() != 0).any() or (upper - triu(upper)).nnz:
            raise ValueError("Joint-rescue cache must store each contact once in the strict upper triangle")
        matrices[split] = (upper + upper.T).tocsr()
    return metadata, matrices, manifest


class ContactCacheBuilder:
    """Consume raw shards shared with HyperExtractor, before either set of filters.

    Workers calculate independent shard contributions. Reduction stays in source
    order so scheduling cannot change floating-point addition or read-ID checks.
    Only reduced contributions, never whole input shards, wait for earlier jobs.
    """

    recipe = RECIPE

    def __init__(self, destination, source, sizes, shards, *, persist=True):
        self.destination, self.source = Path(destination), Path(source)
        self.persist = persist
        if persist:
            self.destination.mkdir(parents=True, exist_ok=True)
        self.sizes, self.shards = sizes, shards
        self.names = sorted(sizes)
        self.contig_idx = {name: i for i, name in enumerate(self.names)}
        self.mapping_df = pl.DataFrame({"chrom": self.names, "chrom_idx": range(len(self.names))})
        self.matrices = {s: csr_matrix((len(self.names), len(self.names)), dtype=float)
                         for s in ("fit", "heldout")}
        self.exposure = {s: np.zeros(len(self.names), dtype=np.int64) for s in self.matrices}
        self.stamps = [dict(path=str(p.resolve()), name=p.name, size=p.stat().st_size,
                           mtime_ns=p.stat().st_mtime_ns) for p in shards]
        self.positions = {p.absolute(): i for i, p in enumerate(shards)}
        self.metadata_hash = sha(self.source / "_metadata")
        self.retired_contigs = (_retired_source_contigs(_source_contig_sizes(source), sizes)
                                if self.recipe == RECIPE else set())
        self.seen, self.stats = np.zeros(0, dtype=np.uint8), Counter()
        self.pending, self.processed = {}, set()
        self.next_index = 0
        self.lock = Lock()
        self.timings = RescueTimings() if os.environ.get("CPHASING_RESCUE_TIMING") == "1" else None

    def shard_reader(self, threads):
        if threads <= 1 or len(self.shards) <= 1 or mkl_set_num_threads_local is None:
            return self.read_shard

        def read(path, *, columns):
            # Each joblib worker gets its own MKL limit for the shard projection.
            previous = mkl_set_num_threads_local(1)
            try:
                return self.read_shard(path, columns=columns)
            finally:
                mkl_set_num_threads_local(previous)

        return read

    def read_shard(self, path, *, columns=COLUMNS):
        index = self.positions.get(Path(path).absolute())
        if index is None:
            # e.g. rescue -q 0 uses q0; joint evidence must still use q1.
            with timing_step(self.timings, "parquet_read"):
                return pl.read_parquet(path, columns=columns)
        with timing_step(self.timings, "parquet_read"):
            frame = pl.read_parquet(path, columns=list(dict.fromkeys([*COLUMNS, *columns])))
        with timing_step(self.timings, "molecule_ids_and_exposure"):
            ids = frame["read_idx"].unique().to_numpy()
        cleaned, rejected = clean(frame, self.timings)
        if self.retired_contigs:
            # Keep parent alignments through whole-molecule overlap/order checks.
            cleaned = cleaned.filter(~pl.col("chrom").is_in(sorted(self.retired_contigs)))
        H, read_ids = molecule_incidence(cleaned, self.contig_idx, self.sizes, self.mapping_df, self.timings)
        with timing_step(self.timings, "molecule_ids_and_exposure"):
            heldout = split_ids(read_ids)
            degrees = H.getnnz(axis=0).astype(np.int64)
            observations = int((degrees * (degrees - 1) // 2).sum())
        contributions = {}
        for split, held in (("fit", False), ("heldout", True)):
            with timing_step(self.timings, "molecule_ids_and_exposure"):
                split_H = H[:, heldout == held]
                counts = split_H.getnnz(axis=1)
                indices = np.flatnonzero(counts)
            matrix = project_molecules(split_H, self.timings)
            contributions[split] = (indices, counts[indices], matrix)
        self.reduce_shard(path, index, ids, dict(source_molecules=len(ids), overlap_rejections=rejected,
                                               undirected_observations=observations), contributions)
        return frame.select(columns)

    def reduce_shard(self, path, index, ids, statistics, contributions):
        """Publish a shard in source order; only Pore-C needs cross-shard ID checks."""
        stat, stamp = Path(path).stat(), self.stamps[index]
        if (stat.st_size, stat.st_mtime_ns) != (stamp["size"], stamp["mtime_ns"]):
            raise ValueError(f"PQS changed while building joint-rescue evidence: {path}")
        wait_started = self.timings.start() if self.timings is not None else None
        with self.lock:
            if self.timings is not None:
                self.timings.record("reduction_lock_wait", wait_started)
                reduce_started = self.timings.start()
            if index in self.processed:
                raise ValueError(f"Joint-rescue source shard was read twice: {path}")
            self.processed.add(index)
            self.pending[index] = (ids, statistics, contributions)
            while self.next_index in self.pending:
                raw_ids, statistics, contributions = self.pending.pop(self.next_index)
                if raw_ids is not None:
                    self.seen = mark_ids(self.seen, raw_ids)
                self.stats.update(statistics)
                for split, (indices, counts, matrix) in contributions.items():
                    self.exposure[split][indices] += counts
                    self.matrices[split] += matrix
                self.next_index += 1
                if self.next_index % 25 == 0 or self.next_index == len(self.shards):
                    logger.debug("Joint-rescue contacts: %d/%d shards", self.next_index, len(self.shards))
            if self.timings is not None:
                self.timings.record("shard_reduce", reduce_started)

    def finish(self):
        for index, path in enumerate(self.shards):
            if index not in self.processed:
                self.read_shard(path)
        if sha(self.source / "_metadata") != self.metadata_hash:
            raise ValueError("PQS metadata changed while building joint-rescue evidence")
        if not self.persist:
            return
        for split, matrix in self.matrices.items():
            save_npz(self.destination / f"{split}_upper.npz", matrix)
        metadata = dict(nodes=self.names, contig_sizes=self.sizes,
                        exposure={s: v.tolist() for s, v in self.exposure.items()})
        (self.destination / "metadata.json").write_text(json.dumps(metadata)+"\n")
        manifest = dict(contact_recipe=self.recipe, source_metadata_sha256=self.metadata_hash,
                        pqs_shards=self.stamps, statistics=dict(self.stats),
                        outputs={name: sha(self.destination / name) for name in OUTPUTS})
        (self.destination / "manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")


class PairContactCacheBuilder(ContactCacheBuilder):
    """Each Hi-C row is one contact, independent of optional/legacy read IDs.

    The split hashes its ordinal in numerically ordered source shards, before
    filtering. Cache validation binds those ordinals to the original shards.
    """

    recipe = PAIRS_RECIPE

    def __init__(self, destination, source, sizes, shards, *, persist=True):
        import pyarrow.parquet as pq

        super().__init__(destination, source, sizes, shards, persist=persist)
        self.with_mapq = source_metadata(source)["is_with_mapq"]
        self.columns = ["chrom1", "chrom2"] + (["mapq"] if self.with_mapq else [])
        rows = [pq.read_metadata(path).num_rows for path in shards]
        self.offsets = np.cumsum([0, *rows], dtype=np.uint64)

    def read_shard(self, path, *, columns=None):
        columns = self.columns if columns is None else columns
        index = self.positions.get(Path(path).absolute())
        if index is None:
            with timing_step(self.timings, "parquet_read"):
                return pl.read_parquet(path, columns=columns)
        with timing_step(self.timings, "parquet_read"):
            frame = pl.read_parquet(path, columns=list(dict.fromkeys([*self.columns, *columns])))
        with timing_step(self.timings, "pair_filter_and_incidence"):
            cleaned = frame.with_row_index("_pair_row")
            if self.with_mapq:
                cleaned = cleaned.filter((pl.col("mapq") >= 1) & (pl.col("mapq") < 255))
            endpoints = []
            for name in ("chrom1", "chrom2"):
                values = cleaned[name].cast(pl.String).replace_strict(self.contig_idx, default=None)
                if values.null_count():
                    raise ValueError("Unknown source contig in joint-rescue Hi-C evidence")
                endpoints.append(values.to_numpy().astype(np.int64, copy=False))
            a, b = endpoints
            cols = np.arange(len(cleaned))
            distinct = a != b
            rows = np.concatenate((a, b[distinct]))
            cols = np.concatenate((cols, cols[distinct]))
            H = csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)),
                           shape=(len(self.names), len(cleaned)))
            ids = cleaned["_pair_row"].to_numpy().astype(np.uint64) + self.offsets[index]
            heldout = split_ids(ids)
        contributions = {}
        for split, held in (("fit", False), ("heldout", True)):
            with timing_step(self.timings, "molecule_ids_and_exposure"):
                split_H = H[:, heldout == held]
                counts = split_H.getnnz(axis=1)
                indices = np.flatnonzero(counts)
            contributions[split] = (indices, counts[indices], project_molecules(split_H, self.timings))
        self.reduce_shard(path, index, None,
                          dict(source_pairs=len(frame), retained_pairs=len(cleaned),
                               undirected_observations=int(distinct.sum())), contributions)
        return frame.select(columns)


def contact_builder(source):
    return PairContactCacheBuilder if source_metadata(source)["format"] == "pairs" else ContactCacheBuilder


def build_cache(destination, source, sizes, shards):
    builder = contact_builder(source)(destination, source, sizes, shards)
    started = perf_counter()
    builder.finish()
    if builder.timings is not None:
        builder.timings.write(Path(destination).parent / "rescue_timing.json",
                              mode="evidence_only", evidence_build_wall_seconds=perf_counter()-started,
                              pqs_shards=len(shards))


def prepare_evidence_and_hypergraph(source, sizes, alleletable, output_dir,
                                   contig_idx, min_quality=1, threads=1, cache=None, *, persist=True):
    """Build graph and evidence with shared reads; persist=False keeps evidence in memory.

    An explicitly supplied cache is always validated and reused. Otherwise the
    in-memory path ignores implicit caches left by earlier runs.
    """
    from .hypergraph import Extractor, HyperExtractor

    destination = Path(output_dir)
    evidence_path = Path(cache) if cache else destination / "evidence"
    builder = None
    if cache or (persist and (evidence_path / "manifest.json").exists()):
        # Validate a supplied cache before doing any expensive graph work.
        evidence = prepare_evidence(source, sizes, alleletable, output_dir, cache=cache)
    else:
        shards = validate_source(source, sizes)
        builder = contact_builder(source)(evidence_path, source, sizes, shards, persist=persist)
        logger.info("Building rescue hypergraph and joint contacts from shared PQS reads (%d workers)", threads)
    started = perf_counter()
    read_shard = builder.shard_reader(threads) if builder is not None else None
    if source_metadata(source)["format"] == "pairs":
        extractor = Extractor(source, contig_idx, sizes, min_quality=min_quality, threads=threads,
                              pairs_shard_reader=read_shard)
    else:
        extractor = HyperExtractor(source, contig_idx, sizes, min_quality=min_quality, threads=threads,
                                   concat_shard_reader=read_shard,
                                   concat_shard_timings=builder.timings if builder else None)
    graph_wall = perf_counter()-started
    if builder is not None:
        with timing_step(builder.timings, "evidence_finish"):
            builder.finish()
        with timing_step(builder.timings, "evidence_load"):
            if persist:
                evidence = prepare_evidence(source, sizes, alleletable, output_dir)
            else:
                evidence = _evidence_from_builder(builder, alleletable, output_dir)
        if builder.timings is not None:
            builder.timings.write(destination / "rescue_timing.json", mode="shared_build", threads=threads,
                                  pqs_shards=len(builder.shards), hypergraph_wall_seconds=graph_wall,
                                  shared_build_wall_seconds=perf_counter()-started)
    return evidence, extractor.edges


def _evidence_from_builder(builder, alleletable, output_dir):
    """Use completed in-memory contacts, retaining source and matrix validation."""
    shards = validate_source(builder.source, builder.sizes)
    if sha(builder.source / "_metadata") != builder.metadata_hash:
        raise ValueError("PQS metadata changed while building joint-rescue evidence")
    if len(shards) != len(builder.stamps):
        raise ValueError("Joint-rescue source shard set changed")
    for path, stamp in zip(shards, builder.stamps):
        stat = path.stat()
        if (str(path.resolve()) != stamp["path"]
                or (stat.st_size, stat.st_mtime_ns) != (stamp["size"], stamp["mtime_ns"])):
            raise ValueError(f"Joint-rescue source shard changed: {path}")
    if builder.next_index != len(shards) or builder.pending:
        raise ValueError("Joint-rescue evidence has incomplete source shards")
    matrices = {}
    for split, upper in builder.matrices.items():
        if (upper.diagonal() != 0).any() or (upper - triu(upper)).nnz:
            raise ValueError("Joint-rescue contacts must contain only the strict upper triangle")
        matrices[split] = (upper + upper.T).tocsr()
    evidence = ContactEvidence(builder.names, builder.sizes, matrices, builder.exposure,
                               load_conflicts(alleletable))
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "evidence_source.json").write_text(json.dumps(dict(
        source=str(builder.source.resolve()), storage="memory", cache=None,
        contact_recipe=builder.recipe, source_metadata_sha256=builder.metadata_hash,
        pqs_shards=builder.stamps, statistics=dict(builder.stats),
        allele_table_sha256=sha(alleletable) if alleletable else None), indent=2)+"\n")
    return evidence


def prepare_evidence(source, sizes, alleletable, output_dir, cache=None, *, persist=True):
    """Prepare contacts; persist=False skips cache I/O unless cache is explicit."""
    shards = validate_source(source, sizes)
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    evidence_path = Path(cache) if cache else destination / "evidence"
    if not persist and not cache:
        builder = contact_builder(source)(evidence_path, source, sizes, shards, persist=False)
        started = perf_counter()
        builder.finish()
        evidence = _evidence_from_builder(builder, alleletable, destination)
        if builder.timings is not None:
            builder.timings.write(destination / "rescue_timing.json", mode="evidence_only",
                                  evidence_build_wall_seconds=perf_counter()-started,
                                  pqs_shards=len(shards))
        return evidence
    if not (evidence_path / "manifest.json").exists():
        if cache:
            raise ValueError(f"Missing joint-rescue evidence manifest in {cache}")
        build_cache(evidence_path, source, sizes, shards)
    try:
        metadata, matrices, manifest = load_cache(evidence_path, source, sizes, shards)
    except (ValueError, KeyError, OSError) as exc:
        raise ValueError(f"Invalid joint-rescue evidence cache {evidence_path}: {exc}. Use a fresh output/cache directory.") from exc
    evidence = ContactEvidence(metadata["nodes"], sizes, matrices, metadata["exposure"], load_conflicts(alleletable))
    (destination / "evidence_source.json").write_text(json.dumps(dict(
        source=str(Path(source).resolve()), cache=str(evidence_path.resolve()),
        manifest_sha256=sha(evidence_path / "manifest.json"), outputs=manifest["outputs"],
        allele_table_sha256=sha(alleletable) if alleletable else None), indent=2)+"\n")
    return evidence


# Correct existing chromosome-family assignments before collapsed-copy rescue.
#
# All scores use original source molecules and fixed, well-supported anchors.
# The fit and heldout splits both participate in selection, not a truth-set test.

POLICY = "anchors-windows-best-single-v1"
SPLITS = ("fit", "heldout")


@dataclass(frozen=True)
class ReassignmentParameters:
    anchor_ratio: float = 3.0
    anchor_support: float = 50.0
    candidate_ratio: float = 3.0
    fit_support: float = 25.0
    heldout_ratio: float = 3.0
    heldout_support: float = 5.0
    fit_neighbors: float = 5.0
    heldout_neighbors: float = 3.0
    max_neighbor_fraction: float = 0.5
    window_bp: int = 10000
    window_contacts: float = 20.0
    window_ratio: float = 2.0
    window_agreement: float = 0.8
    min_windows: int = 3
    phase_ratio: float = 3.0
    phase_fit_support: float = 10.0
    phase_heldout_support: float = 2.0


def _memberships(groups):
    result = defaultdict(list)
    for group, nodes in groups.items():
        for node in nodes:
            result[node].append(group)
    return result


def _ratio(best, runner):
    return float(best / max(float(runner), 1e-12))


def _best(scores):
    order = np.argsort(-scores, kind="stable")
    best = int(order[0])
    return best, _ratio(scores[best], scores[order[1]]) if len(order) > 1 else 0.0


def _scores(evidence, membership):
    raw, normalized, opportunity = {}, {}, {}
    for split in SPLITS:
        matrix = evidence.matrices[split]
        # Even synthetic/legacy caches with a diagonal cannot self-anchor a source.
        counts = (matrix @ membership).toarray()
        counts -= matrix.diagonal()[:, None] * membership.toarray()
        counts = np.maximum(counts, 0)
        exposure = np.asarray(membership.T @ evidence.raw_exposure[split]).ravel()
        positive = exposure[exposure > 0]
        scale = exposure / np.median(positive) if positive.size else exposure
        raw[split] = counts
        normalized[split] = np.divide(counts, scale, out=np.zeros_like(counts), where=scale > 0)
        opportunity[split] = exposure
    return raw, normalized, opportunity


def _matrix(evidence, columns, assignments):
    index = {name: i for i, name in enumerate(columns)}
    rows, cols, weights = [], [], []
    for node, targets in assignments.items():
        for target in targets:
            rows.append(evidence.index[node])
            cols.append(index[target])
            weights.append(1.0 / len(targets))
    return csr_matrix((weights, (rows, cols)), shape=(len(evidence.names), len(columns)))


def _neighbors(evidence, node, anchors, split):
    values = evidence.contact([node], [n for n in anchors if n != node], split).ravel()
    total = float(values.sum())
    effective = total * total / float(values @ values) if total else 0.0
    maximum = float(values.max()) / total if total else 1.0
    return effective, maximum


def window_support(counts, opportunity, target, params):
    """Reject insufficient coverage, mixed windows and adjacent alternative runs."""
    counts = np.asarray(counts, float)
    positive = opportunity[opportunity > 0]
    scale = opportunity / np.median(positive) if positive.size else opportunity
    normalized = np.divide(counts, scale, out=np.zeros_like(counts), where=scale > 0)
    rows, informative, supported, previous, alternative_run = [], 0, 0, None, False
    for i, (raw, scores) in enumerate(zip(counts, normalized)):
        best, ratio = _best(scores)
        enough = raw.sum() >= params.window_contacts
        confident = enough and ratio >= params.window_ratio
        informative += int(enough)
        supported += int(confident and best == target)
        alternative = best if confident and best != target else None
        alternative_run |= alternative is not None and alternative == previous
        previous = alternative  # Empty/uninformative windows interrupt a run.
        rows.append(dict(window=i, contacts=float(raw.sum()), best_family_index=best,
                         ratio=ratio, informative=enough, confident=confident))
    agreement = supported / informative if informative else 0.0
    reason = ("too_few_windows" if informative < params.min_windows else
              "alternative_window_run" if alternative_run else
              "inconsistent_windows" if agreement < params.window_agreement else "")
    return reason, dict(informative_windows=informative, supported_windows=supported,
                        window_agreement=agreement), rows


def choose_targets(options, existing_copies, copy_budget, params):
    """Prefer a supported copy set; otherwise keep one best-supported placement."""
    allowed = [row for row in options if not row["allelic_conflict"] and row["has_exposure"]]
    rankings = {s: sorted(allowed, key=lambda r: (-r[f"{s}_normalized"], r["group"]))
                for s in SPLITS}
    def eligible(row):
        return (row["fit_raw"] >= params.phase_fit_support
                and row["heldout_raw"] >= params.phase_heldout_support
                and all(np.isfinite(row[f"{s}_normalized"])
                        and row[f"{s}_normalized"] > 0 for s in SPLITS))

    for count in range(existing_copies, min(copy_budget, len(allowed)) + 1):
        selected = {row["group"] for row in rankings["fit"][:count]}
        if selected != {row["group"] for row in rankings["heldout"][:count]}:
            continue
        chosen = [row for row in allowed if row["group"] in selected]
        if not all(eligible(row) for row in chosen):
            continue
        # Forbidden groups still compete: an allele veto is not supporting evidence.
        if all(_ratio(min(row[f"{s}_normalized"] for row in chosen),
                      max((row[f"{s}_normalized"] for row in options
                           if row["group"] not in selected), default=0)) >= params.phase_ratio
               for s in SPLITS):
            return sorted(selected), "supported_copy_set"
    if existing_copies == 1 and copy_budget >= 1:
        candidates = [row for row in allowed if eligible(row)]
        if candidates:
            winner = min(candidates, key=lambda row: (
                -sum(row[f"{s}_normalized"] for s in SPLITS), row["group"]))
            return [winner["group"]], "provisional_best_single"
    return [], "unresolved_haplotype"


@dataclass
class ReassignmentResult:
    groups: dict
    fixed_assignments: dict
    original_inventory: Counter
    output_dir: Path
    summary: dict

    def verify_final(self, groups):
        memberships = _memberships(groups)
        lost = [n for n, count in self.original_inventory.items() if len(memberships[n]) < count]
        changed = [n for n, targets in self.fixed_assignments.items()
                   if set(memberships[n]) != set(targets)]
        if lost or changed:
            raise RuntimeError("Collapsed rescue changed protected assignments or lost input copies: "
                               + ", ".join((lost + changed)[:10]))
        self.summary["final_assignments_verified"] = True
        write_table(self.output_dir / "final_placements.tsv", [
            dict(contig=n, groups=",".join(memberships[n])) for n in sorted(self.fixed_assignments)
        ], ["contig", "groups"])
        (self.output_dir / "summary.json").write_text(json.dumps(self.summary, indent=2) + "\n")


def reassign_placements(groups, evidence, copy_numbers, source, output_dir,
                        params=None, window_loader=None, *, threads=1):
    """Move only whole, consistently supported sources; never split or delete them."""
    params = params or ReassignmentParameters()
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    result_groups = {g: list(nodes) for g, nodes in groups.items()}
    memberships = _memberships(groups)
    families = sorted({family(g) for g in groups})
    family_index = {f: i for i, f in enumerate(families)}
    summary = dict(policy=POLICY, parameters=asdict(params), source=str(Path(source).resolve()),
                   anchors=0, candidates=0, corrected_sources=0, provisional_sources=0,
                   evidence_use="fit_and_heldout_both_used_for_selection",
                   preservation_reference="corrected.clusters.txt", final_assignments_verified=False)
    result = ReassignmentResult(result_groups, {}, Counter({n: len(gs) for n, gs in memberships.items()}),
                                output_dir, summary)
    decisions, anchor_rows, phase_rows, window_rows = [], [], [], []

    def save():
        write_clusters(output_dir / "input.clusters.txt", groups)
        write_clusters(output_dir / "corrected.clusters.txt", result.groups)
        for name, rows, fields in (("decisions", decisions, ["contig", "status", "reason"]),
                                   ("anchors", anchor_rows, ["contig", "family"]),
                                   ("haplotype_options", phase_rows, ["contig", "group"]),
                                   ("window_contacts", window_rows, ["contig", "window"])):
            write_table(output_dir / f"{name}.tsv", rows, fields)
        summary["corrected_sources"] = len(result.fixed_assignments)
        summary["provisional_sources"] = sum(r.get("confidence") == "provisional_best_single" for r in decisions)
        (output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        logger.info("Rescue reassignment: %d anchors, %d candidates, %d corrected (%d provisional).",
                    summary["anchors"], summary["candidates"], summary["corrected_sources"],
                    summary["provisional_sources"])
        return result

    if len(families) < 2:
        summary["skipped_reason"] = "single_chromosome_family"
        return save()
    validate_groups(groups, evidence.sizes)
    missing = set(memberships) - evidence.index.keys()
    if missing:
        raise ValueError(f"Rescue reassignment lacks source evidence for {min(missing)}")
    owners = {}
    for n, targets in memberships.items():
        source_families = {family(g) for g in targets}
        if len(source_families) == 1:
            owners[n] = next(iter(source_families))
    for n in sorted(set(memberships) - owners.keys()):
        decisions.append(dict(contig=n, status="kept", reason="existing_cross_family_copies"))
    initial = _matrix(evidence, families, {n: [f] for n, f in owners.items()})
    raw, scores, _ = _scores(evidence, initial)
    anchors = {}
    for n, owner in owners.items():
        i = evidence.index[n]
        best, ratio = _best(scores["fit"][i])
        if families[best] == owner and ratio >= params.anchor_ratio and raw["fit"][i, best] >= params.anchor_support:
            anchors[n] = owner
            anchor_rows.append(dict(contig=n, family=owner, fit_ratio=ratio,
                                    fit_support=float(raw["fit"][i, best])))
    summary["anchors"] = len(anchors)
    anchor_matrix = _matrix(evidence, families, {n: [f] for n, f in anchors.items()})
    raw, scores, opportunity = _scores(evidence, anchor_matrix)
    if any(np.any(opportunity[s] <= 0) for s in SPLITS):
        summary["skipped_reason"] = "insufficient_family_anchors"
        return save()
    by_family = {f: [n for n, owner in anchors.items() if owner == f] for f in families}
    candidates = []
    for n in sorted(owners.keys() - anchors.keys()):
        i = evidence.index[n]
        target, ratio = _best(scores["fit"][i])
        if families[target] == owners[n] or ratio < params.candidate_ratio or raw["fit"][i, target] < params.fit_support:
            continue
        row = dict(contig=n, old_groups=",".join(memberships[n]), target_family=families[target],
                   fit_ratio=ratio, fit_support=float(raw["fit"][i, target]), status="kept", reason="")
        held_target, held_ratio = _best(scores["heldout"][i])
        row.update(heldout_ratio=held_ratio, heldout_support=float(raw["heldout"][i, target]))
        if held_target != target or held_ratio < params.heldout_ratio or raw["heldout"][i, target] < params.heldout_support:
            row["reason"] = "inconsistent_contact_splits"
        for split, threshold in (("fit", params.fit_neighbors), ("heldout", params.heldout_neighbors)):
            effective, maximum = _neighbors(evidence, n, by_family[families[target]], split)
            row[f"{split}_effective_neighbors"] = effective
            row[f"{split}_max_neighbor_fraction"] = maximum
            if not row["reason"] and (effective < threshold or maximum > params.max_neighbor_fraction):
                row["reason"] = "concentrated_neighbor_support"
        decisions.append(row)
        if not row["reason"]:
            candidates.append(row)
    summary["candidates"] = sum("target_family" in r for r in decisions)
    if not candidates:
        return save()
    window_options = {"window_bp": params.window_bp}
    if window_loader is None:
        window_loader = reassignment_windows
        window_options["threads"] = threads
    windows = window_loader(source, evidence.sizes, [r["contig"] for r in candidates],
                            anchors, families, **window_options)
    group_names = sorted(groups)
    phase_membership = _matrix(evidence, group_names, {n: memberships[n] for n in anchors})
    phase_raw, phase_scores, phase_opportunity = _scores(evidence, phase_membership)
    group_index = {g: i for i, g in enumerate(group_names)}
    # Freeze all anchor scores, but update conflict membership after each move.
    for row in sorted(candidates, key=lambda r: (-r["fit_ratio"], -r["fit_support"], r["contig"])):
        n, target = row["contig"], family_index[row["target_family"]]
        reason, metrics, detail = window_support(windows[n], opportunity["fit"] + opportunity["heldout"], target, params)
        row.update(metrics)
        for detail_row in detail:
            best = detail_row.pop("best_family_index")
            window_rows.append(dict(contig=n, best_family=families[best], **detail_row))
        if reason:
            row["reason"] = reason
            continue
        options = []
        for g in group_names:
            if family(g) != row["target_family"]:
                continue
            j, i = group_index[g], evidence.index[n]
            option = dict(contig=n, group=g,
                          allelic_conflict=bool(set(result.groups[g]) & evidence.conflicts.get(n, set())),
                          has_exposure=all(phase_opportunity[s][j] > 0 for s in SPLITS))
            for split in SPLITS:
                option[f"{split}_raw"] = float(phase_raw[split][i, j])
                option[f"{split}_normalized"] = float(phase_scores[split][i, j])
            options.append(option)
        phase_rows.extend(options)
        cn = copy_numbers.get(n, 1)
        if not np.isfinite(cn) or cn < 1:
            cn = 1
        budget = max(len(memberships[n]), int(round(cn)))
        targets, confidence = choose_targets(options, len(memberships[n]), budget, params)
        row.update(copy_budget=budget, confidence=confidence)
        if not targets:
            row["reason"] = confidence
            continue
        for g in memberships[n]:
            result.groups[g].remove(n)
        for g in targets:
            result.groups[g].append(n)
        result.fixed_assignments[n] = targets
        row.update(status="corrected", reason="", new_groups=",".join(targets))
    return save()


class CollapsedRescue:
    """
    Rescue the collapsed contigs into a group
    """
    def __init__(self, HG, clustertable, alleletable, contigsizes,
                    collapsed_contigs, allelic_similarity: float=.85,
                    min_contacts=5, min_cis_weight=20, min_weight=2,
                    only_unplaced_rescue=False, threads=10,
                    disable_conflict_check=True, joint_evidence=None, joint_max_groups=0,
                    fixed_assignments=None, first_clusters=None):
        
        self.HG = HG 
        self.clustertable = clustertable

        self.alleletable = alleletable 
        if self.alleletable is not None:
            self.alleletable.data = self.alleletable.data[
                self.alleletable.data['similarity'] >= allelic_similarity]

        self.contigsizes = contigsizes
        self.collapsed_contigs = collapsed_contigs
        self.allelic_similarity = allelic_similarity
        self.min_contacts = min_contacts
        self.min_cis_weight = min_cis_weight
        self.min_weight = min_weight
        self.only_unplaced_rescue = only_unplaced_rescue
        if threads < 1:
            raise ValueError("threads must be greater than or equal to 1")
        self.threads = threads
        self.disable_conflict_check = disable_conflict_check
        self.joint_evidence = joint_evidence
        self.joint_max_groups = joint_max_groups
        self.fixed_assignments = fixed_assignments or {}
        self.fixed_members = defaultdict(set)
        for contig, targets in self.fixed_assignments.items():
            for group in targets:
                self.fixed_members[group].add(contig)

        self.log_dir = "logs"
        Path(self.log_dir).mkdir(exist_ok=True)

        self.hap_groups = OrderedDict()
        self.hap_group_names = OrderedDict()
        for group_name, contigs in self.clustertable.data.items():
            if "g" in group_name and group_name.rsplit("g", 1)[-1].isdigit():
                hap = group_name.rsplit("g", 1)[0]
            else:
                hap = group_name
            if hap not in self.hap_groups:
                self.hap_groups[hap] = []
                self.hap_group_names[hap] = []
            self.hap_groups[hap].append(contigs)
            self.hap_group_names[hap].append(group_name)

        self.first_family_prior = self._build_first_family_prior(first_clusters)

        self.H = HG.incidence_matrix(min_contacts=self.min_contacts)
        
        self.vertices = self.HG.nodes 

    @property
    def vertices_idx(self):
        return dict(zip(self.vertices, 
                        range(len(self.vertices))))
    
    @property
    def idx_to_vertices(self):
        idx_to_vertices = dict(zip(range(len(self.vertices)), self.vertices))
        
        return idx_to_vertices

    def _build_first_family_prior(self, first_clusters):
        """Map base contigs to their Round-1 chromosome family using backbone overlap."""
        if first_clusters is None:
            return {}
        if isinstance(first_clusters, (str, Path)):
            if not Path(first_clusters).is_file():
                return {}
            first_ct = ClusterTable(str(first_clusters))
        else:
            first_ct = first_clusters

        family_placed = {
            hap: set(list_flatten(groups))
            for hap, groups in self.hap_groups.items()
        }
        prior = {}
        for _, members in first_ct.data.items():
            base_members = list(dict.fromkeys(m.split('|', 1)[0] for m in members))
            base_set = set(base_members)
            best_fam = None
            best_overlap = 0
            for hap, placed in family_placed.items():
                overlap = len(base_set & placed)
                if overlap > best_overlap:
                    best_overlap = overlap
                    best_fam = hap
            if best_fam is not None:
                for base_name in base_members:
                    prior[base_name] = best_fam
        return prior

    @staticmethod
    def _merge_allele_entry(db, u, v, sim, cov_u=None, cov_v=None):
        """Merge bidirectional allelic conflict entry, preferring real minimizer coverages."""
        def _clean(val):
            if val is None:
                return None
            f = float(val)
            return None if np.isnan(f) else f

        cu = _clean(cov_u)
        cv = _clean(cov_v)
        sim_f = float(sim)

        for a, b, ca, cb in ((u, v, cu, cv), (v, u, cv, cu)):
            prev = db[a].get(b)
            if prev is None:
                db[a][b] = (sim_f, ca, cb)
            else:
                old_sim, old_ca, old_cb = prev
                new_sim = max(old_sim, sim_f)
                if old_ca is None or old_cb is None:
                    db[a][b] = (new_sim, ca, cb) if (ca is not None and cb is not None) else (new_sim, old_ca, old_cb)
                elif ca is not None and cb is not None:
                    db[a][b] = (new_sim, max(old_ca, ca), max(old_cb, cb))
                else:
                    db[a][b] = (new_sim, old_ca, old_cb)

    @staticmethod
    def _check_allelic_conflict(j_len, candidate_members, j_alleles, get_len, min_sim):
        """Check whether placing contig j into candidate_members triggers >50% allelic conflict."""
        conflict_members = set(candidate_members).intersection(j_alleles.keys())
        if not conflict_members:
            return False, 0.0

        total_cov_for_j = 0.0
        has_conflict = False
        for member in conflict_members:
            entry = j_alleles[member]
            if isinstance(entry, tuple):
                sim, cov_j, cov_m = entry
                sim = float(sim)
            else:
                sim = float(entry)
                cov_j = None
                cov_m = None
            if sim < min_sim:
                continue
            if cov_j is None or cov_m is None:
                m_len = get_len(member)
                overlap_bp = min(j_len, m_len) * sim
                cov_j = (overlap_bp / j_len) if j_len > 0 else 0.0
                cov_m = (overlap_bp / m_len) if m_len > 0 else 0.0
            if cov_m > 0.50 or cov_j > 0.50:
                has_conflict = True
                total_cov_for_j += cov_j
                break
            if cov_j >= 0.05:
                total_cov_for_j += cov_j

        if not has_conflict and total_cov_for_j > 0.50:
            has_conflict = True
        return has_conflict, total_cov_for_j

    @staticmethod
    def _score_local_neighbors(norm_values, raw_values, min_weight, top_k=10):
        """Score candidate contact using top-k strong local neighbors when raw support passes min_weight."""
        if norm_values.size == 0:
            return 0.0
        if min_weight > 0 and float(raw_values.sum()) < float(min_weight):
            return 0.0
        pos_vals = norm_values[norm_values > 0]
        if pos_vals.size == 0:
            return 0.0
        if norm_values.size <= top_k:
            return float(norm_values.mean())
        k = min(top_k, pos_vals.size)
        top_vals = np.partition(pos_vals, pos_vals.size - k)[-k:]
        return float(max(float(norm_values.mean()), float(top_vals.mean())))

    def _conflicts_with_fixed(self, contig, group):
        if not self.fixed_members or self.joint_evidence is None:
            return False
        return bool(self.fixed_members.get(group, set())
                    & self.joint_evidence.conflicts.get(contig, set()))

    @staticmethod
    def _rescue(A, ):
        pass

    def filter_hypergraph(self):
        diagonal = _rescue_clique_diagonal(self.H, min_weight=self.min_weight)
        retain_idx = np.flatnonzero(diagonal > self.min_cis_weight)
        raw_contig_counts = self.H.shape[0]
        if len(retain_idx) < raw_contig_counts:
            self.H, _, _ = extract_incidence_matrix2(self.H, retain_idx)
            self.vertices = self.vertices[retain_idx]
            logger.info(f"Filtered {raw_contig_counts - len(retain_idx)} contigs with less than {self.min_cis_weight} cis weight")

    def rescue1(self):
        vertices_idx = self.vertices_idx
        idx_to_vertices = self.idx_to_vertices
        new_cluster_data = {}
        for k, hap_group in enumerate(self.hap_groups):
            groups = self.hap_groups[hap_group]
            if len(groups) < 2:
                continue 
            contigs = list_flatten(groups)
            contigs_idx = list(filter(lambda x: x is not None, map(vertices_idx.get, contigs)))
            
            sub_old2new_idx = dict(zip(contigs_idx, range(len(contigs_idx))))
            if self.alleletable is None:
                sub_alleletable = None 
                P_allelic_idx = None
                P_allelic_sim = None
            else:
                sub_alleletable = self.alleletable.data[
                    self.alleletable.data[1].isin(contigs) & self.alleletable.data[2].isin(contigs)]
                sub_alleletable[1] = sub_alleletable[1].map(vertices_idx.get).map(sub_old2new_idx.get)
                sub_alleletable[2] = sub_alleletable[2].map(vertices_idx.get).map(sub_old2new_idx.get)
                sub_alleletable.dropna(axis=0, inplace=True)
                sub_alleletable[1] = sub_alleletable[1].astype(int)
                sub_alleletable[2] = sub_alleletable[2].astype(int)
                P_allelic_idx = [sub_alleletable[1], sub_alleletable[2]]
                sub_alleletable.set_index([1], inplace=True)

            sub_H, _, _ = extract_incidence_matrix2(self.H, contigs_idx)
            sub_A = self.HG.clique_expansion_init(sub_H, P_allelic_idx=P_allelic_idx, allelic_factor=0)
           
            # sub_allelic = set(map(tuple, sub_alleletable[[1, 2]].values.tolist()))

            groups_idx = list(map(lambda x: list(filter(lambda x: x is not None, map(vertices_idx.get, x))), groups))

            groups_new_idx = list(map(lambda x: list(map(sub_old2new_idx.get, x)), groups_idx))
            groups_new_idx_db = {}
            for i in range(len(groups_new_idx)):
                groups_new_idx_db.update(dict(zip(groups_new_idx[i], [i] * len(groups_new_idx[i]))))
            
            sub_collapsed_contigs = self.collapsed_contigs.reindex(contigs).dropna(axis=0)
            sub_collapsed_contigs.index = sub_collapsed_contigs.index.map(vertices_idx.get)
            sub_collapsed_contigs_new = sub_collapsed_contigs.copy()
            sub_collapsed_contigs_new.index = sub_collapsed_contigs_new.index.map(sub_old2new_idx.get)
            sub_collapsed_contigs_idx = sub_collapsed_contigs.index.tolist()
            sub_collapsed_contigs_idx_new = sub_collapsed_contigs_new.index.tolist()
            sub_collapsed_contigs_idx_new = [int(idx) for idx in sub_collapsed_contigs_idx_new if pd.notnull(idx)]
            sub_collapsed_contigs_cn_dict = sub_collapsed_contigs_new['CN'].to_dict()
            
            res = []
           
            # for j in sub_collapsed_contigs_idx_new:
            #     if j is None:
            #         continue
            #     if sub_alleletable is None:
            #         tmp_allelic_table = []
            #     else:
            #         try:
            #             tmp_allelic_table = sub_alleletable.loc[j]
            #             try:
            #                 tmp_allelic_table.set_index([2], inplace=True)
            #             except:
            #                 tmp_allelic_table.to_frame().set_index([2], inplace=True)

            #         except KeyError or AttributeError:
            #             tmp_allelic_table = []
            #     shared_similarity = np.zeros(len(groups))
            #     tmp_res = []
            #     for i in range(len(groups)):
            #         if i == groups_new_idx_db[j]:
            #             tmp_res.append(0)
            #         else:
            #             if len(tmp_allelic_table) > 1:
            #                 tmp = tmp_allelic_table.reindex(groups_new_idx[i]).dropna()
            #                 if len(tmp) > 1:
            #                     shared_similarity[i] = tmp['mzShared'].sum()

            #             tmp_res.append(sub_A[j, groups_new_idx[i]].mean())
                
            #     cn = int(sub_collapsed_contigs_cn_dict[j])
                
            #     # tmp_res_db = dict(zip(range(len(tmp_res)), tmp_res))
                
            #     # tmp_res_idx = sorted(tmp_res_db, key=lambda x: tmp_res_db[x], reverse=True)
            #     # for max_idx in tmp_res_idx[:(cn-1)]:
            #     #     if tmp_res_db[max_idx] > self.min_weight:
            #     #         groups_new_idx[max_idx].append(j)
            #     #         logger.debug(f"Rescued contig {idx_to_vertices[max_idx]} into group {max_idx}")

            #     # res.append(tmp_res)
            #     tmp_res_db = dict(zip(range(len(tmp_res)), tmp_res))
                
            #     tmp_res_idx = sorted(tmp_res_db, key=lambda x: tmp_res_db[x], reverse=True)
                
            #     added_count = 0
            #     original_group_idx = groups_new_idx_db.get(j) # Get original group index

            #     for max_idx in tmp_res_idx:
            #         if added_count >= (cn - 1):
            #             break
                    
            #         if tmp_res_db[max_idx] <= self.min_weight:
            #             continue
                        
            #         if max_idx == original_group_idx:
            #             continue
    
            #         groups_new_idx[max_idx].append(j)
            #         logger.debug(f"Rescued contig {idx_to_vertices[max_idx]} into group {max_idx}")
            #         added_count += 1

            #     res.append(tmp_res)
            for j in sub_collapsed_contigs_idx_new:
                if j is None: 
                    continue
                
                if sub_alleletable is None:
                    tmp_allelic_table = []
                else:
                    try:
                        tmp_allelic_table = sub_alleletable.loc[j]
                        try:
                            tmp_allelic_table.set_index([2], inplace=True)
                        except:
                            tmp_allelic_table.to_frame().set_index([2], inplace=True)

                    except KeyError or AttributeError:
                        tmp_allelic_table = []
                shared_similarity = np.zeros(len(groups))
                tmp_res = []
                for i in range(len(groups)):
                    if i == groups_new_idx_db[j]:
                        tmp_res.append(0)
                    else:
                        if len(tmp_allelic_table) > 1:
                            tmp = tmp_allelic_table.reindex(groups_new_idx[i]).dropna()
                            if len(tmp) > 1:
                                shared_similarity[i] = tmp['mzShared'].sum()

                        tmp_res.append(sub_A[j, groups_new_idx[i]].mean())
                
                cn = int(sub_collapsed_contigs_cn_dict[j])

                group_scores = np.array(tmp_res)
                
                original_g_idx = groups_new_idx_db.get(j)

                valid_indices = [idx for idx, s in enumerate(group_scores) 
                                 if idx != original_g_idx and s > self.min_weight]
                
                if not valid_indices:
                    continue

                valid_indices.sort(key=lambda idx: group_scores[idx], reverse=True)
                
                targets = []
                primary_score = group_scores[valid_indices[0]]
                
                for candidate_idx in valid_indices:
                    if len(targets) >= (cn - 1):
                        break
                    
                    score = group_scores[candidate_idx]
                    
                    if score < primary_score * 0.25: 
                        continue
                    
                    targets.append(candidate_idx)
                
                for t_idx in targets:
                    groups_new_idx[t_idx].append(j)
                    logger.debug(f"Rescued contig {idx_to_vertices[t_idx]} into group {t_idx} (Score: {group_scores[t_idx]} vs Best: {primary_score})")

                res.append(tmp_res)            

            new_groups = []
            for group_idx in groups_new_idx:
                tmp = list(map(lambda x: contigs_idx[x], group_idx))
                tmp = list(map(idx_to_vertices.get, tmp))
                new_groups.append(tmp)

            for k, group in enumerate(new_groups):
                new_cluster_data[f'{hap_group}g{k+1}'] = group 
        
        self.clustertable.data = new_cluster_data
       
        new_contigs = self.clustertable.contigs
        count = Counter(new_contigs)
        rescued_contigs = [k for k, v in count.items() if v > 1]
        
        with open(f"collapsed.rescue.contigs.list", 'w') as out:
            for contig in rescued_contigs:
                for i in range(2, count[contig] + 1):
                    print(f"{contig}\t{contig}_d{i}", file=out)
        rescued_length = self.contigsizes.reindex(rescued_contigs).sum().values[0]

        logger.info(f"Rescued {len(rescued_contigs)} contigs, total length: {rescued_length:,} bp")
        self.clustertable.save("collapsed.rescue.clusters.txt")

    @staticmethod
    def _run_single_kprune_static(hap_group, groups, vertices_idx, idx_to_vertices, min_weight, 
                                  alleletable_data, threads, sub_H, all_collapsed, kprune_workdir_str, log_dir):
        group_contigs = list(dict.fromkeys(list_flatten(groups)))
        involved_contigs = [c for c in group_contigs if c in vertices_idx]
        if len(involved_contigs) < 2:
            return None

        involved_idx = [vertices_idx[c] for c in involved_contigs]
        sub_old2new = dict(zip(involved_idx, range(len(involved_idx))))
        sub_new2old = {v: k for k, v in sub_old2new.items()}

       
        sub_raw_A = HyperGraph.clique_expansion_init(sub_H, min_weight=min_weight)

        sub_alleletable = alleletable_data[
            alleletable_data[1].isin(involved_contigs)
            & alleletable_data[2].isin(involved_contigs)
        ].copy()

        if sub_alleletable.empty:
            return None

        k_workdir = Path(kprune_workdir_str)
        tmp_allele_path = k_workdir / f"allele.{hap_group}.table"
        sub_alleletable.reset_index().reset_index().to_csv(tmp_allele_path, sep='\t', header=False, index=False)

        sub_involved_vertices = np.array([idx_to_vertices[sub_new2old[i]] for i in range(len(involved_idx))])
        df = HyperGraph.to_contacts(sub_raw_A, sub_involved_vertices, min_weight=min_weight, output=None)
        df = df.to_pandas()
        
        tmp_contacts_path = k_workdir / f"contacts.{hap_group}.table"
        df.to_csv(tmp_contacts_path, sep='\t', header=None, index=None)

        tmp_collapsed_list = k_workdir / f"collapsed.{hap_group}.list"
        with open(tmp_collapsed_list, 'w') as out:
            for contig in all_collapsed.intersection(involved_contigs):
                print(contig, file=out)

        prune_table_path = k_workdir / f"prune.{hap_group}.table"
        cmd = ["cphasing-rs", "kprune", str(tmp_allele_path), str(tmp_contacts_path), 
               str(prune_table_path), "-t", str(threads), "--whitelist", str(tmp_collapsed_list), "-p"]
        
        run_cmd(cmd, log=f"{log_dir}/collapsed.kprune.{hap_group}.log")

        return prune_table_path

    def _prepared_family_matrices(self, families, vertices_idx):
        """Build independent contact matrices ahead of the ordered copy-placement loop."""
        def inputs_for_families():
            for hap_group, groups in families.items():
                if len(groups) < 2:
                    continue

                # One graph vertex per source, even when it has several placed copies.
                contigs = list(dict.fromkeys(list_flatten(groups)))
                contigs_idx = [vertices_idx[c] for c in contigs if c in vertices_idx]
                sub_old2new_idx = dict(zip(contigs_idx, range(len(contigs_idx))))
                P_allelic_idx = P_allelic_sim = P_allelic_cov = None
                if self.alleletable is not None:
                    data = self.alleletable.data
                    sub_alleletable = data[data[1].isin(contigs) & data[2].isin(contigs)].copy()
                    for col in (1, 2):
                        sub_alleletable[col] = sub_alleletable[col].map(vertices_idx.get).map(sub_old2new_idx.get)
                    sub_alleletable.dropna(subset=[1, 2], inplace=True)
                    P_allelic_idx = [sub_alleletable[col].astype(int) for col in (1, 2)]
                    P_allelic_sim = sub_alleletable['similarity'].astype(float).values
                    if {'mz1', 'mz2', 'mzShared'}.issubset(sub_alleletable.columns):
                        mz1 = pd.to_numeric(sub_alleletable['mz1'], errors='coerce').to_numpy(dtype=float)
                        mz2 = pd.to_numeric(sub_alleletable['mz2'], errors='coerce').to_numpy(dtype=float)
                        mzs = pd.to_numeric(sub_alleletable['mzShared'], errors='coerce').to_numpy(dtype=float)
                        with np.errstate(divide='ignore', invalid='ignore'):
                            cov1 = np.where((mz1 > 0) & np.isfinite(mzs), np.minimum(1.0, mzs / mz1), np.nan)
                            cov2 = np.where((mz2 > 0) & np.isfinite(mzs), np.minimum(1.0, mzs / mz2), np.nan)
                        P_allelic_cov = (cov1, cov2)
                yield hap_group, groups, (contigs, contigs_idx, sub_old2new_idx, P_allelic_idx, P_allelic_sim, P_allelic_cov)

        def build(task):
            hap_group, groups, inputs = task
            _, contigs_idx, _, P_allelic_idx, _, _ = inputs
            sub_H = extract_incidence_matrix2(self.H, contigs_idx)[0]
            sub_A = self.HG.clique_expansion_init(sub_H, P_allelic_idx=P_allelic_idx, allelic_factor=0)
            return hap_group, groups, (*inputs, sub_A)

        workers = min(self.threads, sum(len(groups) > 1 for groups in families.values()), 4)
        tasks = inputs_for_families()
        # Sparse temporaries scale with the graph. Bound both work and queued results,
        # and keep native MKL calls on one thread per pool worker.
        executor = (ThreadPoolExecutor(max_workers=workers, initializer=mkl_set_num_threads_local, initargs=(1,))
                    if workers > 1 else nullcontext())
        with executor as pool:
            pending = deque(pool.submit(build, next(tasks)) for _ in range(workers)) if pool else None
            for hap_group, groups in families.items():
                if len(groups) < 2:
                    yield hap_group, groups, None
                elif pool is None:
                    yield build(next(tasks))
                else:
                    yield pending.popleft().result()
                    task = next(tasks, None)
                    if task is not None:
                        pending.append(pool.submit(build, task))

    def rescue(self):
        """
        Rescue missing collapsed copies while preserving existing placements.
        """
        original_groups = {g: list(nodes) for g, nodes in self.clustertable.data.items()}
        vertices_idx = self.vertices_idx
        idx_to_vertices = self.idx_to_vertices

        median_len = np.nanmedian(self.contigsizes.values)
        if np.isnan(median_len) or median_len == 0:
            median_len = 1000000

        placed_contigs = set()
        for groups in self.hap_groups.values():
            placed_contigs.update(list_flatten(groups))
        
        all_collapsed = set(self.collapsed_contigs.index)
        unplaced_collapsed = [
            c for c in self.collapsed_contigs.index 
            if c not in placed_contigs and c in vertices_idx
        ]

        P_allelic_idx_list = []
        P_weak_idx_list = []
        P_allelic_sim_list = []
        total_hap_groups = len(self.hap_groups)
        if total_hap_groups == 0:
            raise ValueError(
                "Cannot rescue collapsed contigs: the cluster table contains no groups."
            )
        logger.info(f"Segmenting rescue into {total_hap_groups} homological groups to parallelize kprune...")
        # Reused workers may still have a previous pipeline stage's cwd.
        kprune_workdir = Path("collapsed_kprune_workdir").resolve()
        kprune_workdir.mkdir(exist_ok=True)
        log_dir = str(Path(self.log_dir).resolve())
    

        max_workers = min(self.threads, total_hap_groups, 8) 
        kprune_threads = max(1, self.threads // max_workers)
        if self.alleletable is not None:
            full_alleletable_data = self.alleletable.data.copy()
            results = Parallel(n_jobs=max_workers, backend=PolarsLimitedLokyBackend(), require=None)(
                delayed(self._run_single_kprune_static)(
                    hap_group, 
                    groups, 
                    vertices_idx, 
                    idx_to_vertices,
                    self.min_weight, 
                    full_alleletable_data[
                        full_alleletable_data[1].isin(set(list_flatten(groups))) & 
                        full_alleletable_data[2].isin(set(list_flatten(groups)))
                    ].copy(),
                    kprune_threads, 
                    extract_incidence_matrix2(self.H, [vertices_idx[c] for c in dict.fromkeys(list_flatten(groups)) if c in vertices_idx])[0],
                    all_collapsed, 
                    str(kprune_workdir), 
                    log_dir
                )
                for hap_group, groups in self.hap_groups.items()
            )
            for prune_table_path in results:
                if prune_table_path and prune_table_path.exists() and prune_table_path.stat().st_size > 0:
                    prune_table = pd.read_csv(prune_table_path, sep='\t', header=None)
                    prune_table[0] = prune_table[0].map(vertices_idx.get)
                    prune_table[1] = prune_table[1].map(vertices_idx.get)
                    
                    prune_table.dropna(subset=[0, 1], inplace=True)
                    prune_table[0] = prune_table[0].astype(int)
                    prune_table[1] = prune_table[1].astype(int)

                    allelic_table = prune_table[prune_table[6] == 0]
                    cross_allelic_table = prune_table[prune_table[6] == 1]

                    P_allelic_idx_list.append([allelic_table[0].values, allelic_table[1].values])
                    P_weak_idx_list.append([cross_allelic_table[0].values, cross_allelic_table[1].values])
                    P_allelic_sim_list.append(allelic_table[5].values)

        if kprune_workdir.exists():
            shutil.rmtree(kprune_workdir)

        if P_allelic_idx_list:
            global_allelic_rows = np.concatenate([x[0] for x in P_allelic_idx_list])
            global_allelic_cols = np.concatenate([x[1] for x in P_allelic_idx_list])
            P_allelic_idx = [global_allelic_rows, global_allelic_cols]
            
            global_weak_rows = np.concatenate([x[0] for x in P_weak_idx_list])
            global_weak_cols = np.concatenate([x[1] for x in P_weak_idx_list])
            P_weak_idx = [global_weak_rows, global_weak_cols]

            P_allelic_sim = np.concatenate(P_allelic_sim_list)
        else:
            P_allelic_idx = None
            P_weak_idx = None
            P_allelic_sim = None


        valid_placed = [c for c in placed_contigs if c in vertices_idx]
        all_involved = valid_placed + unplaced_collapsed
        involved_idx = [vertices_idx[c] for c in all_involved]
        
        sub_old2new = dict(zip(involved_idx, range(len(involved_idx))))
        sub_new2old = {v: k for k, v in sub_old2new.items()} 
        
        sub_H = extract_incidence_matrix2(self.H, involved_idx)[0]
        first_candidate = len(valid_placed)
        sub_raw_A = _candidate_clique(sub_H, first_candidate, self.min_weight)

        # if self.alleletable is None:
        #     P_allelic_idx = None
        #     P_weak_idx = None
        #     P_allelic_sim = None

        # else:
        #     sub_alleletable = self.alleletable.data[
        #         self.alleletable.data[1].isin(all_involved)
        #         & self.alleletable.data[2].isin(all_involved)
        #     ].copy()
        #     sub_alleletable[1] = (
        #         sub_alleletable[1].map(vertices_idx.get).map(sub_old2new.get)
        #     )
        #     sub_alleletable[2] = (
        #         sub_alleletable[2].map(vertices_idx.get).map(sub_old2new.get)
        #     )
        #     sub_alleletable.dropna(axis=0, inplace=True)
        #     P_allelic_idx = [
        #         sub_alleletable[1].astype(int),
        #         sub_alleletable[2].astype(int),
        #     ]
        #     P_allelic_sim = sub_alleletable['similarity'].astype(float).values
        #     P_weak_idx = None


        #     sub_involved_vertices = np.array([idx_to_vertices[sub_new2old[i]] for i in range(len(involved_idx))])

        #     df = HyperGraph.to_contacts(sub_raw_A, sub_involved_vertices, min_weight=self.min_weight, output=None)

        
        #     df = df.to_pandas()

        #     df.to_csv("collapsed.hypergraph.expansion.contacts", sep='\t', header=None, index=None)
        #     tmp_collapsed_contigs_list = "tmp.collapsed.contigs.list"
        #     with open(tmp_collapsed_contigs_list, 'w') as out:
        #         for contig in all_collapsed:
        #             print(contig, file=out)

        #     cmd = ["cphasing-rs", "kprune", self.alleletable.filename, "collapsed.hypergraph.expansion.contacts", 
        #            "collapsed.prune.table", "-t", str(self.threads), "--whitelist", tmp_collapsed_contigs_list, "-p"]
        #     flag = run_cmd(cmd, log=f"{self.log_dir}/collapsed.hyperpartition_kprune.log")
        #     assert flag == 0, "Failed to execute command, please check log."

        #     if Path(tmp_collapsed_contigs_list).exists():
        #         Path(tmp_collapsed_contigs_list).unlink()

        #     if not Path("collapsed.prune.table").exists() or Path("collapsed.prune.table").stat().st_size == 0:
        #         logger.warning("No pruned results from kprune, skipping rescue.")
        #         P_allelic_idx = None
        #         P_weak_idx = None
        #         P_allelic_sim = None
        #         P_mz_shared = None
        #     else:
        #         prune_table = pd.read_csv("collapsed.prune.table", sep='\t', header=None)
        #         prune_table[0] = prune_table[0].map(vertices_idx.get).map(sub_old2new.get)
        #         prune_table[1] = prune_table[1].map(vertices_idx.get).map(sub_old2new.get)

        #         allelic_table = prune_table[prune_table[6] == 0]
        #         cross_allelic_table = prune_table[prune_table[6] == 1]
        #         P_allelic_idx = [allelic_table[0].astype(int), allelic_table[1].astype(int)]
        #         P_weak_idx = [cross_allelic_table[0].astype(int), cross_allelic_table[1].astype(int)]
        #         P_allelic_sim = allelic_table[5].astype(float).values
        #         P_mz_shared = allelic_table[4].astype(float).values
        
        # sub_A = HyperGraph.reweight_adjacency_matrix(sub_raw_A, P_allelic_idx=P_allelic_idx, P_weak_idx=P_weak_idx, allelic_factor=0)
        if isinstance(self.contigsizes, pd.Series):
            contig_len_db = self.contigsizes.to_dict()
        elif isinstance(self.contigsizes, pd.DataFrame):
            contig_len_db = self.contigsizes.iloc[:, 0].to_dict()
        else:
            contig_len_db = {}

        def _get_contig_len(name):
            val = contig_len_db.get(name, median_len)
            if np.isnan(val) or val == 0:
                return median_len
            return float(val)

        pre_allele_db = defaultdict(dict)
        pre_unique_edges = set()
        if P_allelic_idx is not None:
            keep_mask = np.isin(P_allelic_idx[0], involved_idx) & np.isin(P_allelic_idx[1], involved_idx)
            rows = np.vectorize(sub_old2new.get)(P_allelic_idx[0][keep_mask]).astype(int)
            cols = np.vectorize(sub_old2new.get)(P_allelic_idx[1][keep_mask]).astype(int)
            sims = P_allelic_sim[keep_mask] if P_allelic_sim is not None else np.ones(len(rows), dtype=float)
            for r, c, sim in zip(rows, cols, sims):
                if r != c:
                    pre_unique_edges.add((min(r, c), max(r, c)))
                    u_name = idx_to_vertices[sub_new2old[r]]
                    v_name = idx_to_vertices[sub_new2old[c]]
                    self._merge_allele_entry(pre_allele_db, u_name, v_name, float(sim), None, None)

        if self.alleletable is not None and not self.alleletable.data.empty:
            involved_set = set(all_involved)
            at_sub = self.alleletable.data[
                self.alleletable.data[1].isin(involved_set) &
                self.alleletable.data[2].isin(involved_set)
            ]
            has_mz = {'mz1', 'mz2', 'mzShared'}.issubset(at_sub.columns)
            if has_mz:
                mz1 = pd.to_numeric(at_sub['mz1'], errors='coerce').to_numpy(dtype=float)
                mz2 = pd.to_numeric(at_sub['mz2'], errors='coerce').to_numpy(dtype=float)
                mzs = pd.to_numeric(at_sub['mzShared'], errors='coerce').to_numpy(dtype=float)
                with np.errstate(divide='ignore', invalid='ignore'):
                    cov1_arr = np.where((mz1 > 0) & np.isfinite(mzs), np.minimum(1.0, mzs / mz1), np.nan)
                    cov2_arr = np.where((mz2 > 0) & np.isfinite(mzs), np.minimum(1.0, mzs / mz2), np.nan)
                row_iter = zip(at_sub[1], at_sub[2], at_sub['similarity'], cov1_arr, cov2_arr)
            else:
                row_iter = ((u, v, sim, None, None) for u, v, sim in zip(at_sub[1], at_sub[2], at_sub['similarity']))

            for u_name, v_name, sim, c1, c2 in row_iter:
                if u_name == v_name or float(sim) < self.allelic_similarity:
                    continue
                self._merge_allele_entry(pre_allele_db, u_name, v_name, float(sim), c1, c2)
                r = sub_old2new[vertices_idx[u_name]]
                c = sub_old2new[vertices_idx[v_name]]
                if r != c:
                    pre_unique_edges.add((min(r, c), max(r, c)))

        if pre_unique_edges:
            sub_P_allelic_idx = [
                np.array([e[0] for e in pre_unique_edges], dtype=int),
                np.array([e[1] for e in pre_unique_edges], dtype=int),
            ]
        else:
            sub_P_allelic_idx = None

        if P_allelic_idx is not None and P_weak_idx is not None:
            keep_mask_weak = np.isin(P_weak_idx[0], involved_idx) & np.isin(P_weak_idx[1], involved_idx)
            rows_weak = np.vectorize(sub_old2new.get)(P_weak_idx[0][keep_mask_weak]).astype(int)
            cols_weak = np.vectorize(sub_old2new.get)(P_weak_idx[1][keep_mask_weak]).astype(int)

            unique_edges_weak = set()
            for r, c in zip(rows_weak, cols_weak):
                if r != c:
                    unique_edges_weak.add((min(r, c), max(r, c)))

            if unique_edges_weak:
                sub_P_weak_idx = [
                    np.array([e[0] for e in unique_edges_weak], dtype=int),
                    np.array([e[1] for e in unique_edges_weak], dtype=int),
                ]
            else:
                sub_P_weak_idx = None
        else:
            sub_P_weak_idx = None
            
        sub_A = HyperGraph.reweight_adjacency_matrix(
            sub_raw_A, 
            P_allelic_idx=_candidate_mask(sub_P_allelic_idx, first_candidate),
            P_weak_idx=_candidate_mask(sub_P_weak_idx, first_candidate),
            allelic_factor=0
        )
        group_to_idx = {}
        for hap_group, groups in self.hap_groups.items():
            for i, g_contigs in enumerate(groups):
                g_name = self.hap_group_names[hap_group][i]
                group_to_idx[g_name] = [sub_old2new[vertices_idx[c]] for c in g_contigs if c in vertices_idx]

        allele_db = defaultdict(dict)
        if P_allelic_idx is not None:
            for u, v, sim in zip(P_allelic_idx[0], P_allelic_idx[1], P_allelic_sim):
                allele_db[u][v] = sim
                allele_db[v][u] = sim

        if unplaced_collapsed:
            u_lengths = self.contigsizes.reindex(unplaced_collapsed).values.flatten()
            u_lengths[np.isnan(u_lengths)] = 0
            unplaced_collapsed = [
                c for _, c in sorted(zip(u_lengths, unplaced_collapsed), reverse=True)
            ]
            
            logger.info(f"Attempting to pre-rescue {len(unplaced_collapsed)} unplaced collapsed contigs...")
          
            # Cache invariant lengths and family membership. Preserve the exact
            # original member order so floating-point means and tie breaks match.
            source_names = [idx_to_vertices[sub_new2old[i]]
                            for i in range(sub_raw_A.shape[1])]
            lengths = self.contigsizes.reindex(source_names).values.flatten()
            lengths[np.isnan(lengths) | (lengths == 0)] = median_len
            relative_lengths = lengths / median_len

            def family_indices(hap_group):
                return np.fromiter(dict.fromkeys(
                    idx for name in self.hap_group_names[hap_group]
                    for idx in group_to_idx.get(name, [])
                ), dtype=np.intp)

            family_members = {hap: family_indices(hap) for hap in self.hap_groups}

            for u_contig in unplaced_collapsed:
                u_idx_new = sub_old2new[vertices_idx[u_contig]]
                # Expand one sparse row per candidate, instead of repeatedly
                # slicing CSR for each chromosome family and haplotype.
                row_index = u_idx_new - first_candidate
                raw_contact_row = np.asarray(sub_raw_A[row_index, :].toarray(), dtype=float).ravel()
                raw_row = raw_contact_row / relative_lengths
                raw_pruned_row = None
                pruned_row = None

                best_hap_group = None
                best_hg_score = 0.0
                prior_fam = self.first_family_prior.get(u_contig)
                if prior_fam in family_members and len(family_members[prior_fam]) > 0:
                    hg_idx_new = family_members[prior_fam]
                    prior_score = self._score_local_neighbors(
                        raw_row[hg_idx_new], raw_contact_row[hg_idx_new], self.min_weight
                    )
                    if prior_score > 0.01:
                        best_hap_group = prior_fam
                        best_hg_score = prior_score

                if best_hap_group is None:
                    hap_group_scores = {}
                    for hap_group, groups in self.hap_groups.items():
                        hg_idx_new = family_members[hap_group]
                        if len(hg_idx_new) == 0:
                            continue
                        hap_group_scores[hap_group] = self._score_local_neighbors(
                            raw_row[hg_idx_new], raw_contact_row[hg_idx_new], self.min_weight
                        )

                    if not hap_group_scores:
                        continue

                    best_hap_group = max(hap_group_scores, key=hap_group_scores.get)
                    best_hg_score = hap_group_scores[best_hap_group]

                    if best_hg_score <= 0.01:
                        continue
        
                best_sub_score = 0
                best_sub_idx = None
                u_len = _get_contig_len(u_contig)
                u_alleles = pre_allele_db.get(u_contig, {})
                
                groups = self.hap_groups[best_hap_group]
                for i in range(len(groups)):
                    g_name = self.hap_group_names[best_hap_group][i]
                    if self._conflicts_with_fixed(u_contig, g_name):
                        continue
                    if not self.disable_conflict_check and u_alleles:
                        has_conflict, _ = self._check_allelic_conflict(
                            u_len, groups[i], u_alleles, _get_contig_len, self.allelic_similarity
                        )
                        if has_conflict:
                            continue
                    g_idx_new = group_to_idx.get(g_name)
                    if not g_idx_new:
                        continue

                    if pruned_row is None:
                        raw_pruned_row = np.asarray(sub_A[row_index, :].toarray(), dtype=float).ravel()
                        pruned_row = raw_pruned_row / relative_lengths
                    score = self._score_local_neighbors(
                        pruned_row[g_idx_new], raw_pruned_row[g_idx_new], self.min_weight
                    )

                    if score > best_sub_score:
                        best_sub_score = score
                        best_sub_idx = i
                
                if best_sub_idx is not None and best_sub_score > 0.01:
                    self.hap_groups[best_hap_group][best_sub_idx].append(u_contig)
                    best_g_name = self.hap_group_names[best_hap_group][best_sub_idx]
                    group_to_idx[best_g_name].append(u_idx_new)
                    # Accepted candidates affect subsequent scores. Recompute
                    # only this family, including its original deduplication order.
                    family_members[best_hap_group] = family_indices(best_hap_group)
                    logger.debug(f"Pre-rescued unplaced {u_contig} to {best_g_name} (HG Score: {best_hg_score:.2f}, Sub Score: {best_sub_score:.2f})")
                # elif best_hg_score > 0.01:
                #     self.hap_groups[best_hap_group].append([u_contig])
                #     new_idx = len(self.hap_groups[best_hap_group])
                #     best_g_name = f"{best_hap_group}g{new_idx}"
                #     group_to_idx[best_g_name] = [u_idx_new]
                #     logger.debug(f"Pre-rescued unplaced {u_contig} to NEW group {best_g_name} (HG Score: {best_hg_score:.2f})")

            current_placed = set()
            for groups in self.hap_groups.values():
                current_placed.update(list_flatten(groups))
                
            pre_rescued_contigs = [c for c in unplaced_collapsed if c in current_placed]
            pre_rescued_count = len(pre_rescued_contigs)
            
            if pre_rescued_count > 0:
                pre_rescued_length = int(np.nansum(self.contigsizes.reindex(pre_rescued_contigs).values))
            else:
                pre_rescued_length = 0

            logger.info(
                f"Pre-rescued {pre_rescued_count} unplaced collapsed contigs, total length: {pre_rescued_length:,} bp"
            )

        
        new_cluster_data = {}
        copy_inventory = Counter(c for gs in self.hap_groups.values() for g in gs for c in g)
        is_unphased = all(names == [hap] for hap, names in self.hap_group_names.items())
        if is_unphased:
            groups_list = []
            original_names = []
            for hg, gs in self.hap_groups.items():
                groups_list.append(gs[0])
                original_names.append(self.hap_group_names[hg][0])
            working_hap_groups = {"_GLOBAL_": groups_list}
            global_name_map = {"_GLOBAL_": original_names}
        else:
            working_hap_groups = self.hap_groups
            global_name_map = self.hap_group_names

        # The pre-rescue matrices can be released before allocating the family matrices.
        del sub_H, sub_raw_A, sub_A
        for hap_group, groups, prepared in self._prepared_family_matrices(working_hap_groups, vertices_idx):
            if prepared is None:
                for i, g_contigs in enumerate(groups):
                    if global_name_map:
                        g_name = global_name_map[hap_group][i]
                    else:
                        g_name = f"{hap_group}g{i+1}"
                    new_cluster_data[g_name] = g_contigs
                continue

            contigs, contigs_idx, sub_old2new_idx, P_allelic_idx, P_allelic_sim, P_allelic_cov, sub_A = prepared

            current_groups_idx = list(
                map(
                    lambda x: list(
                        filter(lambda x: x is not None, map(vertices_idx.get, x))
                    ),
                    groups,
                )
            )
            groups_new_idx = list(
                map(lambda x: list(map(sub_old2new_idx.get, x)), current_groups_idx)
            )

            # Keep CN values aligned with the vertices that survived rescue
            # filtering. Filtering only the index list pairs later vertices
            # with the CN of an earlier, excluded contig.
            sub_collapsed_contigs = self.collapsed_contigs.reindex(
                [c for c in contigs if c in vertices_idx]
            ).dropna(axis=0)
            sub_collapsed_contigs_idx_new = [
                sub_old2new_idx.get(vertices_idx.get(idx))
                for idx in sub_collapsed_contigs.index
            ]
            sub_collapsed_contigs_idx_new = [
                int(idx) for idx in sub_collapsed_contigs_idx_new if idx is not None
            ]
            sub_collapsed_contigs_cn_dict = dict(
                zip(sub_collapsed_contigs_idx_new, sub_collapsed_contigs["CN"])
            )
            allele_db = defaultdict(dict)
            if P_allelic_idx is not None and P_allelic_sim is not None:
                if P_allelic_cov is not None:
                    for u, v, sim, c1, c2 in zip(
                        P_allelic_idx[0], P_allelic_idx[1], P_allelic_sim, P_allelic_cov[0], P_allelic_cov[1]
                    ):
                        self._merge_allele_entry(allele_db, u, v, float(sim), c1, c2)
                else:
                    for u, v, sim in zip(P_allelic_idx[0], P_allelic_idx[1], P_allelic_sim):
                        self._merge_allele_entry(allele_db, u, v, float(sim), None, None)
            original_groups_new_idx = [list(g) for g in groups_new_idx]
            if not self.only_unplaced_rescue:
                family_names = np.asarray([idx_to_vertices[idx] for idx in contigs_idx], dtype=object)

                def relative_lengths(names):
                    lengths = self.contigsizes.reindex(names).values.flatten()
                    lengths[np.isnan(lengths) | (lengths == 0)] = median_len
                    return lengths / median_len

                # With partial size tables pandas may promote only groups containing
                # a missing name to float. Preserve their original fill and division.
                complete_sizes = (self.contigsizes.index.get_indexer(family_names) >= 0).all()
                family_lengths = relative_lengths(family_names) if complete_sizes else None

                def group_members(members):
                    indices = np.asarray(members, dtype=np.intp)
                    lengths = None if complete_sizes else relative_lengths(family_names[indices])
                    return indices, lengths

                member_cache = [group_members(members) for members in groups_new_idx]

                for j in sub_collapsed_contigs_idx_new:
                    j_name = idx_to_vertices[contigs_idx[j]]
                    if j_name in self.fixed_assignments:
                        continue
                    copy_number = sub_collapsed_contigs_cn_dict[j]
                    if np.isfinite(copy_number) and round(copy_number) <= copy_inventory[j_name]:
                        continue
                    interactions = sub_A[j:j + 1]
                    if hasattr(interactions, "toarray"):
                        interactions = interactions.toarray()
                    row = np.asarray(interactions).ravel()
                    if complete_sizes:
                        row = row / family_lengths
                    group_scores = []
                    for i, members in enumerate(groups_new_idx):
                        indices, lengths = member_cache[i]
                        # Both placement paths only append. Refresh on the next score
                        # so it sees the new member in exactly the original order.
                        if indices.size != len(members):
                            indices, lengths = member_cache[i] = group_members(members)
                        values = row[indices]
                        if lengths is not None:
                            values = values / lengths
                        group_scores.append(values.mean() if indices.size else 0)

                    group_scores = np.array(group_scores)

                    best_group_idx = np.argmax(group_scores)
                    primary_score = group_scores[best_group_idx]

                    if primary_score <= 0.01:
                        continue

                    cn = int(round(copy_number))
                    remaining_copies = cn - copy_inventory[j_name]
                    if remaining_copies <= 0:
                        continue

                    candidates = []
                    for idx, s in enumerate(group_scores):
                        
                        # Preserve existing placements; the best-scoring group
                        # is still eligible if it does not already have a copy.
                        if j in groups_new_idx[idx]:
                            continue
                        if self._conflicts_with_fixed(j_name, global_name_map[hap_group][idx]):
                            continue
                        if s > 0.01:
                            candidates.append((idx, s))

                    candidates.sort(key=lambda x: x[1], reverse=True)

                    rescued_count = 0
                    j_name = idx_to_vertices[contigs_idx[j]]
                    j_len = contig_len_db.get(j_name, median_len)
                    if np.isnan(j_len) or j_len == 0:
                        j_len = median_len
                    j_alleles = allele_db.get(j, {})
                    conflicted_candidates = []

                    for candidate_idx, score in candidates:
                        contig_name = idx_to_vertices[contigs_idx[j]]
                        logger.debug(
                            f"Evaluating candidate group {candidate_idx} for "
                            f"contig {contig_name} (Score: {score:.2f}, "
                            f"Primary: {primary_score:.2f})"
                        )
                        if rescued_count >= remaining_copies:
                            break

                        if score < (primary_score * 0.025):
                            continue
                        
                        has_conflict = False
                        if not self.disable_conflict_check:
                            candidate_members = groups_new_idx[candidate_idx]
                            has_conflict, _ = self._check_allelic_conflict(
                                j_len,
                                candidate_members,
                                j_alleles,
                                lambda idx: _get_contig_len(idx_to_vertices[contigs_idx[idx]]),
                                self.allelic_similarity,
                            )

                        if has_conflict:
                            conflicted_candidates.append((candidate_idx, score))
                            continue

                        if j not in groups_new_idx[candidate_idx]:
                            groups_new_idx[candidate_idx].append(j)
                            logger.debug(
                                f"Rescued {idx_to_vertices[contigs_idx[j]]} to group {candidate_idx} (Score: {score:.2f})"
                            )
                            rescued_count += 1
                            copy_inventory[j_name] += 1

                    if rescued_count < remaining_copies and conflicted_candidates:
                        logger.debug(
                            f"Skipped {remaining_copies - rescued_count} copy placement(s) for {j_name} "
                            f"due to strong allelic conflict in {len(conflicted_candidates)} candidate group(s)."
                        )

                    # while rescued_count < (cn - 1):
                    #         groups_new_idx.append([j])
                    #         new_idx = len(groups_new_idx) - 1
                    #         logger.debug(
                    #             f"[New Group] Rescued {j_name} by creating a new group {new_idx} due to lack of candidates"
                    #         )
                    #         rescued_count += 1
            for k, idx_list in enumerate(groups_new_idx):
                # The rescue graph controls evidence for additional copies,
                # not membership of the input clusters. In particular, its
                # contact/end-window filters can exclude previously placed
                # contigs which must remain in their original groups.
                converted_names = list(groups[k]) + [
                    idx_to_vertices[contigs_idx[i]] for i in idx_list
                ]
                
              
                if global_name_map and k < len(global_name_map[hap_group]):
                    g_name = global_name_map[hap_group][k]
                else:
                    g_name = f"{hap_group}g{k+1}"
                new_cluster_data[g_name] = list(
                    OrderedDict.fromkeys(converted_names)
                ) 


        if self.joint_evidence is not None:
            new_cluster_data = apply_joint_rescue(
                original_groups, new_cluster_data, self.joint_evidence,
                self.collapsed_contigs["CN"].to_dict(), "collapsed.rescue.joint",
                max_groups=self.joint_max_groups,
            )
        for contig, targets in self.fixed_assignments.items():
            actual = {g for g, nodes in new_cluster_data.items() if contig in nodes}
            if actual != set(targets):
                raise RuntimeError(f"Collapsed rescue changed protected reassignment for {contig}")
            if self.joint_evidence is not None:
                for group in targets:
                    if set(new_cluster_data[group]) & self.joint_evidence.conflicts.get(contig, set()):
                        raise RuntimeError(f"Collapsed rescue introduced an allelic conflict for {contig} in {group}")
        self.clustertable.data = new_cluster_data

        new_contigs_all = self.clustertable.contigs
        count_stats = Counter(new_contigs_all)
        rescued_contigs = [c for c, count in count_stats.items() if count > 1]

        with open("collapsed.rescue.contigs.list", "w") as out:
            for contig in rescued_contigs:
                for i in range(2, count_stats[contig] + 1):
                    print(f"{contig}\t{contig}_d{i}", file=out)

        if rescued_contigs:
            lengths = self.contigsizes.reindex(rescued_contigs).values.flatten()
            lengths[np.isnan(lengths)] = 0
            extra_copies = np.array([count_stats[c] - 1 for c in rescued_contigs])
            
            rescued_length = int(np.sum(lengths * extra_copies))
            rescued_copies_count = int(np.sum(extra_copies))
        else:
            rescued_length = 0
            rescued_copies_count = 0

        logger.info(
            f"Rescued {rescued_copies_count} copies from {len(rescued_contigs)} unique contigs, total rescued length: {rescued_length:,} bp"
        )
        stat_table = self.clustertable.get_stat_table(self.contigsizes)
        _console = Console(file=io.StringIO(), force_terminal=False)
        _console.print(stat_table)
        
        logger.info(
            f"Cluster stats after rescue:\n{_console.file.getvalue()}"
        )
        self.clustertable.save("collapsed.rescue.clusters.txt")


class CollapsedRescue2:
    """
    Rescue the collapsed contigs into a ordered and oriented group
    """

    def __init__(
        self,
        HG,
        agp,
        fasta,
        alleletable,
        split_contacts,
        collapsed_contigs,
        allelic_similarity: float = 0.85,
    ):
        self.HG = HG
        self.agp_file = agp

        self.cluster_df = agp2cluster(self.agp_file, store=False)
        self.cluster_df = self.cluster_df.reset_index()
        self.cluster_df = self.cluster_df[
            self.cluster_df["id"].apply(lambda x: len(x) > 0)
        ]
        self.cluster_df.set_index("chrom", inplace=True)
        self.cluster_data = self.cluster_df.to_dict()["id"]

        self.fasta = fasta
        self.fasta_path = Path(self.fasta).absolute()

        self.contigsizes = read_chrom_sizes(
            str(get_contig_size_from_fasta(self.fasta_path))
        )
        self.alleletable = alleletable
        self.alleletable.data = self.alleletable.data[
            self.alleletable.data["similarity"] >= allelic_similarity
        ]
        # self.alleletable.data = self.alleletable.data[
        #     self.alleletable.data["mzShared"] > 200
        # ]

        self.split_contacts = split_contacts

        if self.split_contacts:
            self.split_link_df = pl.read_csv(
                self.split_contacts,
                separator="\t",
                has_header=False,
                dtypes={
                    "column_1": pl.Categorical,
                    "column_2": pl.Categorical,
                    "column_3": pl.UInt32,
                },
            ).to_pandas()
            self.split_link_df.columns = [0, 1, 2]

        else:
            self.split_link_df = None

        self.collapsed_contigs = collapsed_contigs
        self.allelic_similarity = allelic_similarity

        self.H = HG.incidence_matrix()
        self.vertices = self.HG.nodes

    @property
    def hap_groups(self):
        db = OrderedDict()
        for group in self.cluster_data:
            try:
                hap, idx = group.rsplit("g", 1)
            except:
                if group not in db:
                    db[group] = []
                db[group].append(self.cluster_data[group])
                continue
            finally:
                try:
                    if hap not in db:
                        db[hap] = []

                    db[hap].append(self.cluster_data[group])
                except UnboundLocalError:
                    logger.warning(
                        "Unexpect group name `{group}`, must be Chr[\d+]g[\d+]"
                    )

        return db

    @property
    def vertices_idx(self):
        return dict(zip(self.vertices, range(len(self.vertices))))

    @property
    def idx_to_vertices(self):
        idx_to_vertices = dict(zip(range(len(self.vertices)), self.vertices))

        return idx_to_vertices

    def get_group_with_orientation(self):
        db = agp2tour(self.agp_file, store=False)
        for group in db:
            db[group] = OrderedDict(db[group])

        return db

    @staticmethod
    def _rescue(
        A,
    ):
        pass

    def rescue(self):
        vertices_idx = self.vertices_idx
        idx_to_vertices = self.idx_to_vertices
        new_cluster_data = {}
        rescued_data = OrderedDict()
        for k, hap_group in enumerate(self.hap_groups):
            groups = self.hap_groups[hap_group]
            if len(groups) < 2:
                continue
            contigs = list_flatten(groups)
            contigs_idx = list(
                filter(lambda x: x is not None, map(vertices_idx.get, contigs))
            )

            sub_old2new_idx = dict(zip(contigs_idx, range(len(contigs_idx))))
            sub_alleletable = self.alleletable.data[
                self.alleletable.data[1].isin(contigs)
                & self.alleletable.data[2].isin(contigs)
            ]
            sub_alleletable[1] = (
                sub_alleletable[1].map(vertices_idx.get).map(sub_old2new_idx.get)
            )
            sub_alleletable[2] = (
                sub_alleletable[2].map(vertices_idx.get).map(sub_old2new_idx.get)
            )
            P_allelic_idx = [sub_alleletable[1], sub_alleletable[2]]
            sub_alleletable.set_index([1], inplace=True)

            sub_H, _ = extract_incidence_matrix2(self.H, contigs_idx)
            sub_A = self.HG.clique_expansion_init(
                sub_H, P_allelic_idx=P_allelic_idx, allelic_factor=0
            )

            # sub_allelic = set(map(tuple, sub_alleletable[[1, 2]].values.tolist()))

            groups_idx = list(
                map(
                    lambda x: list(
                        filter(lambda x: x is not None, map(vertices_idx.get, x))
                    ),
                    groups,
                )
            )

            groups_new_idx = list(
                map(lambda x: list(map(sub_old2new_idx.get, x)), groups_idx)
            )
            groups_new_idx_db = {}
            rescued_new_idx_db = OrderedDict()
            for i in range(len(groups_new_idx)):
                groups_new_idx_db.update(
                    dict(zip(groups_new_idx[i], [i] * len(groups_new_idx[i])))
                )

            sub_collapsed_contigs = self.collapsed_contigs.reindex(contigs).dropna(
                axis=0
            )
            sub_collapsed_contigs_idx = list(
                map(vertices_idx.get, sub_collapsed_contigs.index.tolist())
            )
            sub_collapsed_contigs_idx_new = list(
                map(sub_old2new_idx.get, sub_collapsed_contigs_idx)
            )

            res = []

            for j in sub_collapsed_contigs_idx_new:
                try:
                    tmp_allelic_table = sub_alleletable.loc[j]
                    try:
                        tmp_allelic_table.set_index([2], inplace=True)
                    except:
                        tmp_allelic_table.to_frame().set_index([2], inplace=True)

                except KeyError:
                    tmp_allelic_table = []
                shared_similarity = np.zeros(len(groups))
                tmp_res = []
                for i in range(len(groups)):
                    if i == groups_new_idx_db[j]:
                        tmp_res.append(0)
                    else:
                        if len(tmp_allelic_table) > 1:
                            tmp = tmp_allelic_table.reindex(groups_new_idx[i]).dropna()
                            if len(tmp) > 1:
                                shared_similarity[i] = tmp["mzShared"].sum()

                        tmp_res.append(sub_A[j, groups_new_idx[i]].mean())

                max_idx = np.argmax(tmp_res)
                groups_new_idx[max_idx].append(j)
                if max_idx not in rescued_new_idx_db:
                    rescued_new_idx_db[max_idx] = []
                rescued_new_idx_db[max_idx].append(j)
                res.append(tmp_res)

            new_rescued_groups = []
            new_groups = []
            for n, group_idx in enumerate(groups_new_idx):
                tmp = list(map(lambda x: contigs_idx[x], group_idx))
                tmp = list(map(idx_to_vertices.get, tmp))
                new_groups.append(tmp)

                tmp = list(map(lambda x: contigs_idx[x], rescued_new_idx_db[n]))
                tmp = list(map(idx_to_vertices.get, tmp))
                new_rescued_groups.append(tmp)

            for k, group in enumerate(new_rescued_groups):
                rescued_data[f"{hap_group}g{k+1}"] = group

            for k, group in enumerate(new_groups):
                new_cluster_data[f"{hap_group}g{k+1}"] = group

        self.rescued_data = rescued_data

    def assign(self):
        """
        assign rescue collapsed contigs into correct position and orientation
        """
        split_contig_size_df = self.contigsizes // 2
        split_contig_size_db = split_contig_size_df.to_dict()['length']

        
        self.split_link_df['contig1'] = self.split_link_df[0].str.rsplit('_', n=1).str[0]
        self.split_link_df['contig2'] = self.split_link_df[1].str.rsplit('_', n=1).str[0]

        self.split_link_df['length1'] = self.split_link_df['contig1'].map(split_contig_size_db.get)
        self.split_link_df['length2'] = self.split_link_df['contig2'].map(split_contig_size_db.get)

        self.split_link_df[2] = self.split_link_df[2] / (self.split_link_df['length1'] * self.split_link_df['length2'])
        
        self.split_link_df.drop(['contig1', 'contig2', 'length1', 'length2'], inplace=True, axis=1)
        split_link_df2 = self.split_link_df.copy()
        split_link_df2.columns = [1, 0, 2]
        self.split_link_df = pd.concat([self.split_link_df, split_link_df2], axis=0)
        self.split_link_df = self.split_link_df.drop_duplicates(subset=[0, 1], keep='first')
        self.split_link_df.set_index([0, 1], inplace=True)


        assign_result = OrderedDict()
        for group in self.rescued_data:
            contigs = self.cluster_data[group]
            split_contigs = list_flatten([list(map(lambda x: f"{x}_0", contigs)), 
                                          list(map(lambda x: f"{x}_1", contigs))])
            res = []
            for contig in self.rescued_data[group]:
                contig1 = f"{contig}_0"
                contig2 = f"{contig}_1"
                tmp_data = self.split_link_df.reindex(list(set(list(product([contig1, contig2], split_contigs))))).dropna()
                tmp_data = tmp_data.reset_index()
                tmp_data = tmp_data.loc[tmp_data[0].str.rsplit("_", n=1).str[0] != tmp_data[1].str.rsplit("_", n=1).str[0]]
                tmp_data = tmp_data.sort_values(2, ascending=False)
                
                if tmp_data.empty:
                    continue
                split_contigs.append(contig1)
                split_contigs.append(contig2)

               
                res.append(tmp_data.loc[tmp_data[2].idxmax()][[0, 1]].values.tolist())
                
            assign_result[group] = res
        
        
        db = self.get_group_with_orientation()
        for group in assign_result:
            tmp_orientations = db[group]
    
            for pair in assign_result[group]:
                contig1, contig2 = pair
                contig1, suffix1 = contig1.rsplit("_", 1)
                contig2, suffix2 = contig2.rsplit("_", 1)

                
                strand2 = tmp_orientations[contig2]
                tmp_orientations = list(tmp_orientations.items())
                idx = tmp_orientations.index((contig2, strand2))
                if strand2 == "+":
                    if suffix2 == "1":
                        idx = idx + 1
                        if suffix1 == "0":
                            strand1 = "+"
                        else:
                            strand1 = "-"
                    else:
                        idx = idx
                        if suffix1 == "0":
                            strand1 = "-"
                        else:
                            strand1 = "+"
                else:
                    if suffix2 == "1":
                        idx = idx
                        if suffix1 == "0":
                            strand1 = "-"
                        else:
                            strand1 = "+"
                    else:
                        idx = idx + 1 
                        if suffix1 == "0":
                            strand1 = "+"
                        else:
                            strand1 = "-"

                
                
                tmp_orientations.insert(idx, (contig1, strand1))
                tmp_orientations = OrderedDict(tmp_orientations)
            db[group] = tmp_orientations

        outdir = "tour"
        Path(outdir).mkdir(exist_ok=True)
        tour = Tour
        for group in db:
            db[group] = list(db[group].items())

            tour.from_tuples(db[group])
            with open(f'{str(outdir)}/{group}.tour', 'w') as out:
                print(' '.join(map(str, tour.data)), file=out)
                logger.debug(f'Output tour: `{out.name}`')
        

        os.chdir(outdir)
        try:
            build.main(args=[str(self.fasta_path),
                            "-oa", "groups.dup.raw.agp",
                            "--only-agp",], 
                       prog_name="build")

        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e
            
        
        try:
            agp2fasta.main(args=["groups.dup.raw.agp", 
                                 str(self.fasta_path), 
                                 "--contigs", "-o", 
                                 "contigs.fasta"],
                            prog_name="agp2fasta")
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e

        try:
            agp_dup.main(args=["groups.dup.raw.agp", 
                                "-o",
                                "groups.dup.renamed.agp"
                                 ],
                            prog_name="agp2fasta")
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0
            
            if exit_code != 0:
                raise e
            
        shutil.copy(f"groups.dup.raw.agp", "../")
        shutil.copy(f"groups.dup.renamed.agp", "../")
        shutil.copy(f"contigs.collapsed.contig.list", "../")
        shutil.copy(f"contigs.fasta", "../contigs.dup.fasta")

        os.chdir("..")
        
        shutil.rmtree(outdir)

    def run(self):
        self.rescue()
        if self.split_link_df is not None:
            self.assign()


def convert_matrix_with_dup_contigs(cool, dup_contig_path, output, threads=4):
    """
    Params:
    --------
    cool: str
        Path to cool file
    dup_contigs: str
        Path of two columns of `raw_contig dup_contig`
    output: str
        Path of output cool
    """
    pandarallel.initialize(nb_workers=threads, verbose=0)

    cool = cooler.Cooler(cool)
    bins = cool.bins()[:]

    bins_chrom_idx_db = bins.reset_index().groupby('chrom')['index'].apply(list).to_dict()
    bins_chrom = bins.reset_index().set_index('chrom')
    max_bin_id = len(bins)

    matrix = cool.matrix(balance=False, sparse=True)[:].tocsr().astype('float64')
 
    dup_contigs_db = defaultdict(list)
    with open(dup_contig_path) as fp:
        for line in fp:
            line_list = line.strip().split()[:2]
            dup_contigs_db[line_list[0]].append(line_list[1])

   
    bin_res = [bins.reset_index()]
    res = []

    for contig in dup_contigs_db:
        dup_contigs = dup_contigs_db[contig]
        cn = len(dup_contigs) + 1
        
        idxes = bins_chrom_idx_db[contig]
        tmp_bins = bins_chrom.loc[contig]
        tmp_raw_matrix = matrix[idxes]
        
       

        for i, dup_contig in enumerate(dup_contigs):
            
            length_of_tmp_bins = len(tmp_bins)
            tmp_bins_2 = tmp_bins.copy()
            tmp_bins_2['index'] = range(max_bin_id, max_bin_id + length_of_tmp_bins)
            
            tmp_bins_2['chrom'] = dup_contig 
            row_bin_idx_db = dict(zip(range(0, length_of_tmp_bins), 
                                      range(max_bin_id, max_bin_id + length_of_tmp_bins)))
            col_bin_idx_db = dict(zip(tmp_bins['index'].values.tolist(), 
                                    tmp_bins_2['index'].values.tolist()))
            bin_res.append(tmp_bins_2)
            max_bin_id += length_of_tmp_bins
            

            tmp_matrix = (tmp_raw_matrix / cn ).tocoo()
            
            tmp_pixels = pd.Series.sparse.from_coo(tmp_matrix)
            tmp_pixels = (
                            tmp_pixels.reset_index()
                                    .rename(columns={'level_0': 'bin1_id', 
                                                    'level_1': 'bin2_id',
                                                    0: 'count'})
                        )

            def get_col_idx(x):
                try:
                    return col_bin_idx_db[x]
                except KeyError:
                    return x
            
            tmp_pixels['bin1_id'] = tmp_pixels['bin1_id'].parallel_apply(lambda x: row_bin_idx_db[x])
            tmp_pixels['bin2_id'] = tmp_pixels['bin2_id'].parallel_apply(get_col_idx)
            res.append(tmp_pixels) 
        
        rows, cols = triu(matrix).tocsr()[idxes].nonzero()
        matrix[rows, cols] /= float(cn)
        rows, cols = triu(matrix).tocsr()[:, idxes].nonzero()
        matrix[rows, cols] /= float(cn)

    pixels = pd.Series.sparse.from_coo(triu(matrix).tocoo())
    
    pixels = pixels.reset_index()
    pixels.columns = ['bin1_id', 'bin2_id', 'count']
    
    del matrix
    gc.collect()
    new_pixels = pd.concat(res, axis=0)
    
    new_pixels_up = new_pixels[new_pixels['bin1_id'] <= new_pixels['bin2_id']]
    new_pixels_lower = new_pixels[new_pixels['bin1_id'] > new_pixels['bin2_id']]
    new_pixels_lower.columns = ['bin2_id', 'bin1_id', 'count']
    
    new_pixels = pd.concat([pixels, new_pixels_up, new_pixels_lower], axis=0)

    new_pixels = new_pixels.drop_duplicates(subset=['bin1_id', 'bin2_id'])

    bins = pd.concat(bin_res, axis=0)
    bins = bins.drop(['index'], axis=1)

    cooler.create_cooler(output, bins, new_pixels, dtypes={'count': 'float64'})

    
def get_dup_prune_pairs():
    pass



def fasta_dup(fasta, collapsed_list, output):
    fasta = read_fasta(fasta)
    collapsed_db = {}
    with open(collapsed_list) as fp:
        for line in fp:
            line = line.strip().split()
            if line[0] not in collapsed_db:
                collapsed_db[line[0]] = []
            collapsed_db[line[0]].append(line[1])
    
    
    for contig in fasta:
        if contig in collapsed_db:
            for dup_contig in collapsed_db[contig]:
                print(f">{dup_contig}\n{fasta[contig]}", file=output)            
        print(f">{contig}\n{fasta[contig]}", file=output)

    
if __name__ == "__main__":  
    cool = sys.argv[1]
    dup_contigs_path = sys.argv[2]
    output = sys.argv[3]
    convert_matrix_with_dup_contigs(cool, dup_contigs_path, output)
