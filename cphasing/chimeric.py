#!/usr/bin/env python
# -*- coding:utf-8 -*-

import argparse
import logging
import re
import os
import os.path as op
import sys
import gc
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

import numpy as np
import pandas as pd
import polars as pl 
import pyranges as pr  

from Bio.Seq import Seq
from collections import defaultdict
from joblib import Parallel, delayed
from ._threads import configure_polars_threads
from multiprocessing import Pool
from pathlib import Path
from scipy.signal import find_peaks, peak_widths
from sklearn.metrics import mean_squared_error

try: 
    from .core import PairHeader
    from .pqs import PQS
    from .utilities import read_fasta_yield, xopen, run_cmd
except ImportError:
    pass

logger = logging.getLogger(__name__)

def process_chunk(args):
    df, min_mapq, window_size, contigsizes = args
    df = df[df['chrom1'] == df['chrom2']]
    df.drop('chrom2', axis=1, inplace=True)
    if min_mapq > 0:
        df = df.query('mapq > @min_mapq').drop('mapq')
    
    df['chrom1'] = df['chrom1'].astype('category')
    mask = df['pos1'] > df['pos2']
    df['pos1'].mask(mask, df['pos2'], inplace=True)
    df['pos2'].mask(mask, df['pos1'], inplace=True)
    df['pos1'] = (df['pos1'] - 1) // window_size
    df['pos2'] = (df['pos2'] - 1) // window_size

    depth_dict = {}
    for contig, tmp_df in df.groupby('chrom1', as_index=True):
        contig_length = contigsizes[contig]
        if contig not in depth_dict:
            depth_dict[contig] = np.zeros(contig_length//window_size, dtype=np.uint32)
        
        for pos1, pos2 in tmp_df[['pos1', 'pos2']].values:
            depth_dict[contig][pos1: pos2+1] +=1
    
    return depth_dict

def _calculate_depth(contig, contig_length, window_size, position_data):
    num_bins = contig_length // window_size
    if num_bins == 0 or len(position_data) == 0:
        return contig, np.zeros(num_bins, dtype=np.int32)

    positions = np.asarray(position_data, dtype=np.int64)
    starts = np.clip(positions[:, 0], 0, num_bins)
    stops = np.clip(positions[:, 1] + 1, 0, num_bins)
    valid = starts < stops

    # Each contact adds one to every bin in [start, stop). Record only its two
    # boundary events, then recover the depth with one cumulative sum. This is
    # O(number of contacts + number of bins), rather than O(total contact span).
    events = np.bincount(starts[valid], minlength=num_bins + 1)
    events -= np.bincount(stops[valid], minlength=num_bins + 1)
    data = np.cumsum(events[:-1], dtype=np.int64).astype(np.int32, copy=False)

    return contig, data 

def import_pairs_chunks(pairs, window_size=500, min_mapq=0, 
                        chunksize=1e7, threads=4):
    dtype = {
            # 'chrom1': 'category', 
             'pos1': np.uint32,
            #  'chrom2': 'category',
             'pos2': np.uint32,
             'mapq': np.uint8}
    
    ph = PairHeader([])
    ph.from_file(pairs)
    contigsizes = ph.chromsize

    columns = [1, 2, 3, 4, 7] if min_mapq > 0 else [1, 2, 3, 4]
    new_columns = (['chrom1', 'pos1', 'chrom2', 'pos2', 'mapq'] 
                        if min_mapq > 0 else ['chrom1', 'pos1', 'chrom2', 'pos2'])

    chunks = (pd.read_csv(pairs, sep='\t', header=None, index_col=None,
                        comment="#", usecols=columns, names=new_columns,
                        dtype=dtype, chunksize=chunksize))
    
    # category = pd.CategoricalDtype(contigsizes.keys())
    # depth_dict = {}
    # for df in chunks:
    #     df = df[df['chrom1'] == df['chrom2']]
    #     df.drop('chrom2', axis=1, inplace=True)
    #     if min_mapq > 0:
    #         df = df.query('mapq > @min_mapq').drop('mapq')
        
    #     df['chrom1'] = df['chrom1'].astype(category)
    #     # df['pos1'], df['pos2'] = np.where(df['pos1'] > df['pos2'], 
    #     #                                   [df['pos2'], df['pos1']], [df['pos1'], df['pos2']])
    #     mask = df['pos1'] > df['pos2']
    #     df['pos1'].mask(mask, df['pos2'], inplace=True)
    #     df['pos2'].mask(mask, df['pos1'], inplace=True)
    #     df['pos1'] = (df['pos1'] - 1) // window_size
    #     df['pos2'] = (df['pos2'] - 1) // window_size

    #     for contig, tmp_df in df.groupby('chrom1', as_index=True):
    #         contig_length = contigsizes[contig]
    #         if contig not in depth_dict:
    #             depth_dict[contig] = np.zeros(contig_length//window_size, dtype=np.uint32)
            
    #         for pos1, pos2 in tmp_df[['pos1', 'pos2']].values:
    #             depth_dict[contig][pos1: pos2+1] +=1

    # return depth_dict, contigsizes

    def _args():
        for chunk in chunks:
            yield chunk, min_mapq, window_size, contigsizes
            
    args = _args()
    with Pool(processes=threads) as pool:
        results = pool.map(process_chunk, args)
    
    final_depth_dict = {}
    for depth_dict in results:
        for contig, depth in depth_dict.items():
            if contig not in final_depth_dict:
                final_depth_dict[contig] = depth
            else:
                final_depth_dict[contig] += depth
        
    return final_depth_dict, contigsizes


def import_pairs(pairs, window_size=500, min_mapq=0, threads=4):
    configure_polars_threads(threads)
    dtype = {'chrom1': pl.Categorical, 
            'pos1': pl.UInt32,
            'chrom2': pl.Categorical, 
            'pos2': pl.UInt32,
            'mapq': pl.Int8}
    
    ph = PairHeader([])
    ph.from_file(pairs)
    contigsizes = ph.chromsize

    columns = [1, 2, 3, 4, 7] if min_mapq > 0 else [1, 2, 3, 4]
    new_columns = ['chrom1', 'pos1', 'chrom2', 'pos2', 'mapq'] if min_mapq > 0 else ['chrom1', 'pos1', 'chrom2', 'pos2']
    
    
    try:
        p = (pl.read_csv(pairs, separator='\t', has_header=False,
                            comment_prefix="#", columns=columns,
                            new_columns=new_columns,
                            dtypes=dtype, low_memory=True
                            ).filter(pl.col('chrom1') == pl.col('chrom2'))
                            .drop('chrom2')
                        )
        
        if min_mapq > 0:
            p = p.filter(pl.col('mapq') >= min_mapq).drop('map1')

    except pl.exceptions.OutOfBoundsError:
        p = (pl.read_csv(pairs, separator='\t', has_header=False,
                            comment_prefix="#", columns=[1, 2, 3, 4],
                            new_columns=['chrom1', 'pos1', 'chrom2', 'pos2'],
                            dtypes=dtype
                            ).filter(pl.col('chrom1') == pl.col('chrom2'))
                                .drop('chrom2')
                                )

    p = p.with_columns(
        (pl.when(pl.col('pos1') > pl.col('pos2'))
            .then(pl.col('pos2'))
            .otherwise(pl.col('pos1'))).alias('pos1'),
        (pl.when(pl.col('pos1') > pl.col('pos2'))
            .then(pl.col('pos1'))
            .otherwise(pl.col('pos2'))).alias('pos2')
    )

    p = p.with_columns(
        (pl.col('pos1') - 1) // window_size,
        (pl.col('pos2') - 1) // window_size,
    )
    
    p = p.to_pandas()

    return p, contigsizes

def import_pairs_pqs(pairs, window_size=500, min_mapq=0, threads=4):
    p = PQS(pairs, threads=threads)
    p.init_read()

    chunks = p.read(return_as="files", min_mapq=min_mapq)

    pairs_df = p.to_cis_depth_df(chunks, window_size=window_size, min_mapq=min_mapq)
    contigsizes = p.contigsizes_db


    return pairs_df, contigsizes

def calculate_depth(p, contigsizes, window_size=500, output_depth=False, threads=4):

    args = []
    for contig, tmp_df in p.groupby('chrom1', as_index=True):
        args.append((contig, contigsizes[contig], window_size, tmp_df[['pos1', 'pos2']].values))
    
    del p
    gc.collect()

    res = Parallel(n_jobs=threads, return_as="generator")(
        delayed(_calculate_depth)(*arg)
            for arg in args
    )

    res_db = dict(list(res))
    
    return res_db
    

def correct(depth_dict, window_size=500, min_windows=50, threads=4):
    args = []
    for contig in depth_dict:
        b = depth_dict[contig]
        if len(b) <= min_windows * 2:
            continue
        if b.mean() < 10:
            continue
        args.append((contig, b, min_windows))
    
    res = Parallel(n_jobs=threads)(
        delayed(find_break_point)(i, j, k)
            for i, j, k in args
    )
    
    res = list(filter(lambda x: x is not None, res))

    break_res = []
    for contig, break_points, _ in res:
        for break_point in break_points:
            break_res.append((contig, break_point * (window_size) + window_size))
    
    break_points_df =  pd.DataFrame(break_res)
    try:
        contig_num = len(set(break_points_df[0].values.tolist()))
        break_points_df = break_points_df.sort_values(by=0)
    except KeyError:
        contig_num = 0

    logger.info(f"Identified `{len(break_points_df)}` "
                    f"break points in `{contig_num}` contigs.")

    return break_points_df

def edge_index(pos, length):
    """
    ------|-^----
    """
    mid_point = length // 2 
    if (length - pos) < mid_point:
        ## right 
        edge_index_value = (length - pos) / (length - mid_point)
    else:
        ## left 
        edge_index_value =  (mid_point - pos) / (mid_point - 0)
    
    return edge_index_value

def find_nearest(array, value):
    """
    https://stackoverflow.com/questions/2566412/find-nearest-value-in-numpy-array
    """
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()

    return idx, array[idx]


def peak_width_at_fraction(p1, peak_x, fraction=0.5):


    peak_y = p1(peak_x)
    target_y = peak_y * fraction

    x_left = peak_x
    while x_left > 0:

        if p1(x_left - 1) < target_y:
            y1 = p1(x_left - 1)
            y2 = p1(x_left)
            if abs(y2 - y1) < 1e-9:
                x_left = x_left - 1
            else:
                ratio = (target_y - y1)/(y2 - y1)
                x_left = (x_left - 1) + ratio
            break
        x_left -= 1

    x_right = peak_x

    max_x = 9999999999
    while x_right < max_x:
        if p1(x_right + 1) < target_y:
            y1 = p1(x_right)
            y2 = p1(x_right + 1)
            if abs(y2 - y1) < 1e-9:
                x_right = x_right + 1
            else:
                ratio = (target_y - y1)/(y2 - y1)
                x_right = x_right + ratio
            break
        x_right += 1

    return x_left, x_right

def find_break_point(contig, b, min_windows=50):
    b_len = len(b)
    a = np.arange(b_len)
    rmse = mean_squared_error(b, pd.DataFrame(b).shift(1).fillna(0))
    if rmse < 1.0 :
        return None
    
    try:
        z1 = np.polyfit(a, b, 50)
        p1 = np.poly1d(z1)
    except SystemError:
        return 
    yvalues = p1(a)
    trough_ind = find_peaks(-yvalues, distance=10, rel_height=0.4)[0]
    trough_ind = list(filter(lambda x: x >= 1000 and x <= (len(b) - 1000), list(trough_ind)))
    peak_ind = find_peaks(yvalues, distance=10)[0]

    peak_ind = list(filter(lambda x: x >= 1000 and x <= (len(b) - 1000), list(peak_ind)))
    if len(peak_ind) <= 1:
        return None

    
    peak_widths_result = peak_widths(yvalues, peak_ind, rel_height=0.4)
    trough_widths_result = list(peak_widths(-yvalues, trough_ind, rel_height=.4))

    trough_widths_result[1] = -trough_widths_result[1] 
    trough_widths_x = list(zip(*trough_widths_result[2:]))
    trough_widths_y = list(trough_widths_result[1])
    peak_widths_x = list(zip(*peak_widths_result[2:]))   
    peak_widths_y = list(peak_widths_result[1])

    for idx, (x1, x2) in enumerate(peak_widths_x):
        if x2 - x1 < 250:
            peak_widths_x.pop(idx)
            peak_widths_y.pop(idx)
            peak_ind.pop(idx)
    
    for idx, (x1, x2) in enumerate(trough_widths_x):
        if x2 - x1 < 300:
            trough_widths_x.pop(idx)
            trough_widths_y.pop(idx)
            trough_ind.pop(idx)

        elif (x2 - x1) > 2500:
            trough_widths_x.pop(idx)
            trough_widths_y.pop(idx)
            trough_ind.pop(idx)
   
    for idx, y in enumerate(trough_widths_y):
        trough_y = b[trough_ind[idx]]

        if (abs(y - trough_y)) < 20:
            trough_widths_x.pop(idx)
            trough_widths_y.pop(idx)
            trough_ind.pop(idx)
    
    # for idx, trough in enumerate(trough_ind):
    #     pos = np.searchsorted(peak_ind, trough)
    #     left_peak_idx = pos - 1 if pos > 0 else None
    #     right_peak_idx = pos if pos < len(peak_ind) else None
    #     if left_peak_idx is None or right_peak_idx is None:
    #         continue
        
    #     left_peak_width_x = peak_widths_x[left_peak_idx]
    #     right_peak_width_x = peak_widths_x[right_peak_idx]
    #     left_peak_width_x = list(map(int, left_peak_width_x))
    #     right_peak_width_x = list(map(int, right_peak_width_x))
       
        # try:
        #     peak1 = b[left_peak_width_x[0]:left_peak_width_x[1]].argmax() + left_peak_width_x[0]
        #     peak2 = b[right_peak_width_x[0]: right_peak_width_x[1]].argmax() + right_peak_width_x[0]
        # except ValueError:
        #     continue
        # peak1_y = p1(peak1)
        # peak2_y = p1(peak2)
        # trough_width_x = list(map(int, trough_widths_x[idx]))
        # new_trough = b[trough_width_x[0]: trough_width_x[1]].argmin() + trough_width_x[0]
        # trough_y = p1(new_trough)

        # if trough_width_x[0] < left_peak_width_x[1]:
        #     height = (peak1_y - trough_y)//2 / peak1_y

        #     x1, x2 = peak_width_at_fraction(p1, peak1, 1 - height)

        #     peak_widths_x[left_peak_idx] = (x1, x2)
      
        #     peak_widths_y[left_peak_idx] = int((1 - height) * peak1_y)
        #     peak_widths_result[1][left_peak_idx] = int((1 - height) * peak1_y)
        #     peak_widths_result[2][left_peak_idx] = x1 
        #     peak_widths_result[3][left_peak_idx] = x2

        # if trough_width_x[1] > right_peak_width_x[0]:
        #     height = (peak2_y - trough_y)//2 / peak2_y

        #     x1, x2 = peak_width_at_fraction(p1, peak2, 1 - height)

        #     peak_widths_x[right_peak_idx] = (x1, x2)
        #     peak_widths_y[right_peak_idx] = int((1 - height) * peak2_y)
        #     peak_widths_result[1][right_peak_idx] = int((1 - height) * peak2_y)
        #     peak_widths_result[2][right_peak_idx] = x1 
        #     peak_widths_result[3][right_peak_idx] = x2

    new_trough_ind = []
    suspicious_trough = []
    for idx, trough in enumerate(trough_ind):
        trough_width_x = trough_widths_x[idx]
        nearest_peak_idx, nearest_peak = find_nearest(peak_ind, trough)
        
        if nearest_peak == 0 or nearest_peak == len(peak_ind) - 1:
            continue

        if trough > nearest_peak:
            try:
                nearest_peak2 = peak_ind[nearest_peak_idx + 1]
                nearest_peak2_idx = nearest_peak_idx + 1
            except IndexError:
                continue 
        else:
            try:
                nearest_peak2 = peak_ind[nearest_peak_idx - 1]
                nearest_peak2_idx = nearest_peak_idx - 1

                nearest_peak, nearest_peak2 = nearest_peak2, nearest_peak
                nearest_peak_idx, nearest_peak2_idx = nearest_peak2_idx, nearest_peak_idx
            except IndexError:
                continue 
        
        if nearest_peak_idx < 0 or nearest_peak2_idx < 0:
            continue
        
        if trough_widths_y[idx] < peak_widths_y[nearest_peak_idx] \
            and trough_widths_y[idx] < peak_widths_y[nearest_peak2_idx]:

            peak_width_x1 = list(map(int, peak_widths_x[nearest_peak_idx]))
            peak_width_x2 = list(map(int, peak_widths_x[nearest_peak2_idx]))
            if ((peak_width_x1[1] - peak_width_x1[0]) < 50) or ((peak_width_x2[1] - peak_width_x2[0]) < 50):
                continue

            peak1 = b[peak_width_x1[0]:peak_width_x1[1]].argmax() + peak_width_x1[0]
            peak2 = b[peak_width_x2[0]: peak_width_x2[1]].argmax() + peak_width_x2[0]
            peak1_edge = edge_index(peak1, b_len)
            peak2_edge = edge_index(peak2, b_len)
            trough_edge = edge_index(trough, b_len)
            # peak1_edge = edge_index(trough_width_x[0], b_len)
            # peak2_edge = edge_index(trough_width_x[1], b_len)
            peak1_y = b[peak_width_x1[0]:peak_width_x1[1]].mean()
            peak2_y = b[peak_width_x2[0]: peak_width_x2[1]].mean()


            if peak1_y < 10 or peak2_y < 10:
                continue
            # peak1_y = b[peak1]
            # peak2_y = b[peak2]
            trough_width_x = list(map(int, trough_widths_x[idx]))
            new_trough = b[trough_width_x[0]: trough_width_x[1]].argmin() + trough_width_x[0] 
            trough_y = b[new_trough]
            if trough_y < 10:
                continue

            
            # print(new_trough, trough_y, peak1_y, peak2_y, peak1, peak2, peak1_edge, peak2_edge)
            # print(trough_y, peak1_y / (1 + .5 * (peak1_edge )), peak2_y / (1 + .5 * (peak2_edge)))
            if (trough_y < (peak1_y / (1 + .5 * (peak1_edge )))) and (trough_y < (peak2_y / (1 + .5 * (peak2_edge)))):
                new_trough_ind.append(new_trough)

            # elif (trough_y > (peak1_y / 1.2)) and (trough_y > (peak2_y / 1.2)):
            #     suspicious_trough.append((new_trough, peak1, peak2))
    
    # if suspicious_trough:
    #     print(contig, suspicious_trough)

    new_new_trough_ind = []

    for new_trough in new_trough_ind:
        left_b = b[: new_trough]
        right_b = b[new_trough:]
        left_rmse = mean_squared_error(left_b, pd.DataFrame(left_b).shift(1).fillna(0))
        right_rmse = mean_squared_error(right_b, pd.DataFrame(right_b).shift(1).fillna(0))

        if left_rmse < .95 or right_rmse < .95:
            continue 
        
        new_new_trough_ind.append(new_trough)


    if new_new_trough_ind:
        return contig, new_new_trough_ind, (trough_ind, peak_ind, trough_widths_result, peak_widths_result)
    else:
        return

def is_telomere(seq, motif="CCCTAA", window=2000):

    regex_right = re.compile(str(Seq(motif).complement()[::-1]))
    res_right = regex_right.finditer(seq[-window:])
    regex_left = re.compile(motif)
    res_left = regex_left.finditer(seq[0: window])

    res_left_pos = [x.start(0) for x in res_left]
    res_right_pos = [x.start(0) for x in res_right]
    
    if len(res_right_pos) > 30 or len(res_left_pos) > 30:
        return True
    
    else:
        return False 


def _fragment_has_telomere(seq, start, end, motif="CCCTAA", window=2000):
    """Check terminal windows of a fragment with 1-based inclusive bounds."""
    start -= 1
    if end - start > 2 * window:
        fragment_ends = (
            str(seq[start:start + window])
            + str(seq[end - window:end])
        )
    else:
        fragment_ends = str(seq[start:end])

    return is_telomere(fragment_ends, motif, window=window)


def _temporary_fasta_path(output):
    output = Path(output)
    if output.suffix == ".gz":
        return output.with_name(
            f".{output.stem}.tmp.{os.getpid()}{output.suffix}"
        )
    return output.with_name(f".{output.name}.tmp.{os.getpid()}")


def _filter_telomeres_and_write_fasta(
        fasta, break_point_res, contigsizes, output,
        motif="CCCTAA", window=2000):
    """Filter candidate breaks and write the corrected FASTA in one scan."""
    corrected_positions = break_points_to_regions(break_point_res, contigsizes)
    regions_by_contig = defaultdict(list)
    for row in corrected_positions.itertuples(index=False):
        regions_by_contig[row.chrom].append((int(row.start), int(row.end)))

    breakpoints_by_contig = defaultdict(list)
    for index, row in break_point_res.iterrows():
        breakpoints_by_contig[row[0]].append((index, int(row[1])))

    pending_contigs = set(regions_by_contig)
    drop_indices = set()
    output_path = Path(output)
    temporary_path = _temporary_fasta_path(output_path)
    source_path = Path(fasta)
    source_is_gzip = (
        source_path.suffix == ".gz" or source_path.resolve().suffix == ".gz"
    )

    if os.path.lexists(temporary_path):
        os.unlink(temporary_path)

    try:
        with xopen(temporary_path, "w") as out:
            for contig, seq in read_fasta_yield(str(fasta)):
                if contig in pending_contigs:
                    telomeric_regions = [
                        (start, end)
                        for start, end in regions_by_contig[contig]
                        if _fragment_has_telomere(
                            seq, start, end, motif=motif, window=window
                        )
                    ]

                    for index, position in breakpoints_by_contig[contig]:
                        if any(
                            position <= end and position >= start - 1
                            for start, end in telomeric_regions
                        ):
                            drop_indices.add(index)

                    retained_indices = [
                        index for index, _ in breakpoints_by_contig[contig]
                        if index not in drop_indices
                    ]
                    if retained_indices:
                        retained_breaks = break_point_res.loc[retained_indices]
                        retained_regions = break_points_to_regions(
                            retained_breaks, contigsizes
                        )
                        seq_str = str(seq)
                        for row in retained_regions.itertuples(index=False):
                            out.write(
                                f">{row.name}\n{seq_str[row.start - 1:row.end]}\n"
                            )
                    else:
                        out.write(f">{contig}\n{str(seq)}\n")

                    pending_contigs.remove(contig)
                    if (
                        not pending_contigs
                        and len(break_point_res.drop(index=list(drop_indices))) == 0
                        and not source_is_gzip
                    ):
                        break
                else:
                    out.write(f">{contig}\n{str(seq)}\n")

        if pending_contigs:
            missing = ", ".join(sorted(map(str, pending_contigs)))
            raise KeyError(f"Candidate contigs are absent from FASTA: {missing}")

        filtered_breaks = break_point_res.drop(index=list(drop_indices))
        filtered_positions = break_points_to_regions(filtered_breaks, contigsizes)

        if filtered_breaks.empty and not source_is_gzip:
            os.unlink(temporary_path)
            temporary_path.symlink_to(source_path.resolve())
            os.replace(temporary_path, output_path)
            linked_source = True
        else:
            os.replace(temporary_path, output_path)
            linked_source = False

        return filtered_breaks, filtered_positions, len(drop_indices), linked_source
    except Exception:
        if os.path.lexists(temporary_path):
            os.unlink(temporary_path)
        raise
    

def split_contigs(previous_break_points, contigsizes, pairs_df, split_num=2):
    split_contigsizes = {}
    split_contig_fragment_sizes = {}
    for contig in contigsizes:
        if len(previous_break_points) > 0:
            if contig in set(previous_break_points[0].values.tolist()): 
                continue 
        split_contig_fragment_size = contigsizes[contig] // split_num 
        split_contig_fragment_sizes[contig] = split_contig_fragment_size
        for i in range(split_num):
            new_contig = f"{contig}_{i}"
            split_contigsizes[new_contig] = split_contig_fragment_size
    
    pairs_df['split_length'] = pairs_df['chrom1'].map(split_contig_fragment_sizes.get)

    pairs_df['suffix_1'] = pairs_df['pos1'] // pairs_df['split_length']
    pairs_df['suffix_2'] = pairs_df['pos2'] // pairs_df['split_length']
    pairs_df = pairs_df.query('suffix_1 == suffix_2')
    pairs_df['pos1'] = (pairs_df['pos1'] - pairs_df['split_length'] * pairs_df['suffix_1']).astype(int)
    pairs_df['pos2'] = (pairs_df['pos2'] - pairs_df['split_length'] * pairs_df['suffix_2']).astype(int)
    pairs_df['chrom1'] = pairs_df['chrom1'].astype(str) + "_" + pairs_df['suffix_1'].astype(int).astype(str)
    pairs_df.drop(['split_length', 'suffix_1', 'suffix_2'], axis=1, inplace=True)
    
    
    return split_contigsizes, pairs_df


def break_points_to_regions(break_points_df, contigsizes):
    """Return 1-based inclusive regions, matching pairs-break/concat-break."""
    correct_contig_list = []
    for i, tmp_df in break_points_df.groupby(0):
        length = contigsizes[i]
        pos = tmp_df[1].values
        start = np.r_[[1], pos + 1]
        end = np.r_[pos, [length]]
        pos_list = list(zip(start, end))

        for start, end in pos_list:
            correct_contig_list.append((i, int(start), int(end), f"{i}:{start}-{end}"))

    correct_contig_list = pd.DataFrame(
        correct_contig_list, columns=['chrom', 'start', 'end', 'name'])

    return correct_contig_list

def write_fasta(fasta, corrected_positions, output):
    fasta_db = read_fasta_yield(str(fasta))
    regions_dict = defaultdict(list)
    for row in corrected_positions.itertuples(index=False):
        regions_dict[row.chrom].append((row.start, row.end, row.name))
    
    with xopen(output, 'w') as out:
        for contig, seq in fasta_db:
            seq_str = str(seq)
            if contig in regions_dict:
                write_buf = "".join(
                    f">{name}\n{seq_str[start - 1:end]}\n"
                    for start, end, name in regions_dict[contig]
                )
                out.write(write_buf)
            else:
                out.write(f">{contig}\n{str(seq)}\n") 

def corrected_pairs(pairs, break_bed, output, threads=8):
    cmd = [
        "cphasing-rs", "pairs-break", pairs, break_bed,
        "-o", output, "--threads", str(threads),
    ]
    log_dir = Path("logs")
    log_dir.mkdir(parents=True, exist_ok=True)
    flag = run_cmd(cmd, log=f"logs/pairs-break.log")
    assert flag == 0, "Failed to execute command, please check log."


def run(fasta, pairs, window_size=500, min_mapq=0,
        correct_round=1, telo_motif="CCCTAA",
        break_pairs=True, 
        output_depth=False, outprefix="output", 
        low_memory=False, threads=4):
    configure_polars_threads(threads)
    logger.info("Running chimeric correction ...")

    if Path(pairs).is_dir():
        p = PQS(pairs, threads=threads)
        p.init_read()
        assert p.is_pairs(pairs) and p.is_pqs(pairs), "The input directory is not a pairs.pqs directory."
        
        pairs_df, contigsizes = import_pairs_pqs(pairs, window_size=window_size, min_mapq=min_mapq, threads=threads)
        
        depth_dict = calculate_depth(pairs_df, contigsizes, window_size=window_size, 
                                    output_depth=output_depth, threads=threads)

    else:
        if low_memory:
            depth_dict, contigsizes = import_pairs_chunks(pairs, window_size=window_size, 
                                                        min_mapq=min_mapq, threads=threads)
            pairs_df = None
        else:
            pairs_df, contigsizes = import_pairs(pairs, window_size=window_size, min_mapq=min_mapq, 
                                                threads=threads)
            depth_dict = calculate_depth(pairs_df, contigsizes, window_size=window_size, 
                                            output_depth=output_depth, threads=threads)
    
    if output_depth:
        with open(f"{outprefix}.cis.w{window_size}.depth", 'w') as out:
            for contig in depth_dict:
                tmp_depths = depth_dict[contig]
                for i, tmp_depth in enumerate(tmp_depths):
                    print(f"{contig}\t{i*window_size}\t{(i+1)*window_size}\t{tmp_depth}", file=out)

    break_point_res = correct(depth_dict, window_size=window_size, threads=threads)
    
    del depth_dict  
    gc.collect()

    i = 1
    split_contigsizes = contigsizes.copy()
    new_break_point_res_df_list = []
    while correct_round - i and pairs_df:
        split_contigsizes, split_pairs_df = split_contigs(
                        break_point_res, split_contigsizes, pairs_df, split_num=2)
        split_depth_dict = calculate_depth(
                                split_pairs_df, split_contigsizes,
                                window_size=window_size, threads=threads)
        new_break_point_res = correct(
                                split_depth_dict, window_size=window_size, threads=threads)

        i += 1

        if len(new_break_point_res) > 0:
            # for i, tmp_df in new_break_point_res.iterrows():
            #     pass 
            new_break_point_res['length'] = new_break_point_res[0].map(split_contigsizes.get)
            new_break_point_res[['contig', 'suffix']] = new_break_point_res[0].str.split("_", expand=True)
            new_break_point_res[1] = new_break_point_res[1] + \
                    new_break_point_res['suffix'].astype(int) * new_break_point_res['length']
            new_break_point_res.drop(['length', 'suffix', 0], axis=1, inplace=True)
            new_break_point_res = new_break_point_res.rename(columns={'contig': 0})
            new_break_point_res_df_list.append(new_break_point_res)

    if len(new_break_point_res_df_list) > 0:
        break_point_res = pd.concat([break_point_res, 
                                     pd.concat(new_break_point_res_df_list, axis=0)], axis=0)

        del split_pairs_df, split_depth_dict
    
    if pairs_df is not None:
        del pairs_df
        gc.collect()

    if len(break_point_res) > 0:
        break_point_res = break_point_res.sort_values(by=[0, 1])
        corrected_fasta = f"{outprefix}.corrected.fasta"
        (
            break_point_res,
            corrected_positions,
            filtered_count,
            linked_source,
        ) = _filter_telomeres_and_write_fasta(
            fasta,
            break_point_res,
            contigsizes,
            corrected_fasta,
            motif=telo_motif,
        )

        if filtered_count > 0:
            logger.info(f"Filtered out {filtered_count} break points, "
                            "because they contain telomere tandem repeats.")
        break_point_res.to_csv(f"{outprefix}.breakPos.txt", 
                                        sep='\t', index=None, header=None)
        
        output_break_bed = f"{outprefix}.chimeric.contigs.bed"
        corrected_positions.to_csv(output_break_bed, 
                                    header=None, index=None, sep='\t')
        if break_point_res.empty:
            action = "linked" if linked_source else "copied"
            logger.info(
                "No chimeric break points remain after telomere filtering; "
                f"{action} unchanged FASTA to `{corrected_fasta}`."
            )
            return

        logger.info(f"Output corrected fasta in `{corrected_fasta}`")

        if break_pairs:
            output_pairs_prefix = Path(Path(pairs).stem).with_suffix('')
            while output_pairs_prefix.suffix in {'.pairs', '.gz', '.pqs'}:
                output_pairs_prefix = output_pairs_prefix.with_suffix('')
            if ".gz" in pairs:
                suffix = ".gz"
            elif ".pqs" in pairs:
                suffix = ".pqs"
            else:
                suffix = ""
            output_pairs = f"{output_pairs_prefix}.corrected.pairs{suffix}"
            corrected_pairs(
                pairs, output_break_bed, output_pairs, threads=threads
            )
        else:
            output_pairs = pairs 
        return output_break_bed, corrected_fasta, output_pairs
    
    else:
        logger.info(f"There is not chimeric contigs in `{fasta}`")
        return 

        
def main(args):
    from cphasing.core import PairHeader
    from cphasing.utilities import read_fasta, xopen
    p = argparse.ArgumentParser(prog=__file__,
                        description=__doc__,
                        formatter_class=argparse.RawTextHelpFormatter,
                        conflict_handler='resolve')
    pReq = p.add_argument_group('Required arguments')
    pOpt = p.add_argument_group('Optional arguments')
    pReq.add_argument('depth', 
            help='')
    pOpt.add_argument('-h', '--help', action='help',
            help='show help message and exit.')
    
    args = p.parse_args(args)
    
    df = pd.read_csv(args.depth, sep='\t', index_col=None, header=None)

    contig = df[0].values.tolist()[0]
    b = df[3].values
    res = find_break_point(contig, b)
  
    z1 = np.polyfit(df.index.values, df[3].values, 50)
    p1 = np.poly1d(z1)   
    yvalues = p1(df.index.values)
   
    if res is not None:
        trough_ind, peak_ind, trough_widths_result, peak_widths_result = res[2]
        trough_widths_result[1] = -trough_widths_result[1]
    else:
        peak_ind = find_peaks(yvalues, distance=10)[0]
        trough_ind = find_peaks(-yvalues, distance=10)[0]

        peak_widths_result = peak_widths(yvalues, peak_ind, rel_height=0.4)
        trough_widths_result = peak_widths(-yvalues, trough_ind, rel_height=.5)

    plt.rcParams['font.family'] = 'Arial'
    plt.subplots(figsize=(5.5, 5))

    plt.plot(df.index.values, df[3].values, color="#209093")
    plt.plot(df.index.values, yvalues, color='#cb6e7f')

    try:
        for point in res[1]:
            plt.axvline(x=point, linewidth=1, color='#cb6e7f', linestyle='-')
    except TypeError:
        pass

    for trough in trough_ind:
        plt.axvline(x=trough, linewidth=1, color='#bcbcbc', linestyle='--')

    plt.hlines(*peak_widths_result[1:], color="C2")
    plt.hlines(-trough_widths_result[1], *trough_widths_result[2:], colors="C3")

    plt.legend()
    plt.xticks(fontsize=12)
    plt.yticks(fontsize=12)
    plt.xlabel("Position (index)", fontsize=16)
    plt.ylabel("Depth", fontsize=16)

    outprefix = Path(args.depth).stem
    plt.savefig(f'{outprefix}.output.png', bbox_inches='tight')


if __name__ == "__main__":
    main(sys.argv[1:])
