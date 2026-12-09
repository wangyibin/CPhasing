#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
the algorithms of travelling salesman problem
"""

import argparse
import gzip
import logging
import glob
import math
import os
import os.path as op
import sys
import tempfile
import warnings

from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

warnings.simplefilter("ignore")

import cooler
import random
import igraph as ig
import gc
import numpy as np
import networkx as nx
import networkx.algorithms.approximation as nx_app
import multiprocessing
import pandas as pd
import polars as pl
import re
import scipy
import shutil

from collections import defaultdict, deque, OrderedDict, Counter
from joblib import Parallel, delayed, cpu_count
from itertools import combinations, permutations, product
from pathlib import Path
from pytools import natsorted
from string import ascii_uppercase, ascii_lowercase
from scipy.sparse import tril, coo_matrix
from sklearn.cluster import AgglomerativeClustering
from subprocess import Popen

from ..agp import agp2fasta, agp2tour, import_agp
from ..algorithms.hypergraph import IRMM
from .._config import *
from .._threads import configure_polars_threads
from ..core import AlleleTable, CountRE, ClusterTable, Tour

_CORE_ALLELE_TABLE = AlleleTable
from ..paf import read_paf_identities
from ..utilities import (
    decompress_cmd,
    cmd_exists,
    choose_software_by_platform,
    run_cmd,
    read_fasta,
    read_fasta_yield,
    command_script_preamble,
    ensure_plain_clm,
)


logger = logging.getLogger(__name__)


def _corrected_agp_path(path):
    path = Path(path)
    return path.with_name(f"{path.stem}.corrected.agp")


# from line_profiler import profile

_EMPTY_ALIGN_ALLELE_SCHEMA = {
    "u": pl.String,
    "v": pl.String,
    "ov1": pl.Float64,
    "ov2": pl.Float64,
    "sh": pl.Float64,
    "sim": pl.Float64,
    "st": pl.Int8,
}

_HOMOLOG_STEM_RES = (
    # Standard CPhasing / ALLHiC style: Chr01g1, ChrXg2, group1g1, LG01g2
    re.compile(r"^(.+)g\d+$"),
    # Explicit hap/hp/h/pat/mat suffix: Chr01_hap1, LG01-hapA, chr1_h2, chr1_paternal
    re.compile(
        r"^(.+?)[_.-](?:(?:hap|Hap|HAP|hp|HP)[A-Za-z0-9]+|[hH]\d+|(?:pat|mat|paternal|maternal))$"
    ),
)


def _extract_homolog_group(tour_path):
    """Extract homologous chromosome group from a tour filename stem, or `None` if ungrouped."""
    stem = Path(str(tour_path)).stem
    for rx in _HOMOLOG_STEM_RES:
        m = rx.match(stem)
        if m is not None:
            return m.group(1)
    return None


def _open_maybe_gz(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def _parse_align_strand(tok: str) -> int:
    s = tok.strip()
    if s in ("-1", "-"):
        return -1
    if s in ("1", "+1", "+"):
        return 1
    try:
        v = int(float(s))
        if v < 0:
            return -1
        if v > 0:
            return 1
    except ValueError:
        pass
    return 0


def _read_allele_table_fast_for_align(path: Path, min_sim: float = 0.85):
    """Fast multi-threaded Polars loader for `allele2` files (plain text or `.gz`).

    Returns `(header_lengths, df)` where `df` has columns `(u, v, ov1, ov2, sh, sim, st)`.
    Falls back to streaming pure Python for space-delimited or ragged inputs.
    """
    p = Path(path)
    if not p.is_file():
        return {}, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA)

    header_lengths = {}
    is_tab = False
    ncols = 0
    has_data = False
    with _open_maybe_gz(p) as fh:
        for line in fh:
            if not line or line == "\n" or line == "\r\n":
                continue
            if line[0] == "#":
                hp = line[1:].strip().split()
                if len(hp) >= 2:
                    try:
                        ln = float(hp[1])
                        if ln > 0.0:
                            header_lengths[hp[0]] = ln
                    except ValueError:
                        pass
                continue
            has_data = True
            if "\t" in line:
                is_tab = True
                ncols = len(line.rstrip("\r\n").split("\t"))
            else:
                ncols = len(line.split())
            break

    if not has_data:
        return header_lengths, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA)

    if is_tab and ncols >= 8:
        use_st = ncols >= 9
        cols_idx = [2, 3, 4, 5, 6, 7, 8] if use_st else [2, 3, 4, 5, 6, 7]
        schema_overrides = {
            "column_3": pl.String,
            "column_4": pl.String,
            "column_5": pl.Float64,
            "column_6": pl.Float64,
            "column_7": pl.Float64,
            "column_8": pl.Float64,
        }
        if use_st:
            schema_overrides["column_9"] = pl.String
        new_names = (
            ["u", "v", "ov1", "ov2", "sh", "sim", "st_raw"]
            if use_st
            else ["u", "v", "ov1", "ov2", "sh", "sim"]
        )
        try:
            df = pl.read_csv(
                str(p),
                separator="\t",
                has_header=False,
                comment_prefix="#",
                columns=cols_idx,
                new_columns=new_names,
                schema_overrides=schema_overrides,
                ignore_errors=False,
            )
            mask = (pl.col("u") != pl.col("v")) & pl.col("sim").is_not_null()
            if min_sim > 0.0:
                mask = mask & (pl.col("sim") >= float(min_sim))
            df = df.filter(mask)
            if use_st:
                st_clean = pl.col("st_raw").str.strip_chars()
                st_num = st_clean.cast(pl.Float64, strict=False)
                st_expr = (
                    pl.when(st_clean.is_in(["-1", "-"]) | (st_num < 0.0))
                    .then(pl.lit(-1, dtype=pl.Int8))
                    .when(st_clean.is_in(["1", "+1", "+"]) | (st_num > 0.0))
                    .then(pl.lit(1, dtype=pl.Int8))
                    .otherwise(pl.lit(0, dtype=pl.Int8))
                    .alias("st")
                )
                df = df.with_columns(st_expr).drop("st_raw")
            else:
                df = df.with_columns(pl.lit(0, dtype=pl.Int8).alias("st"))
            return header_lengths, df.select(["u", "v", "ov1", "ov2", "sh", "sim", "st"])
        except Exception:
            pass

    # Pure-Python fallback for whitespace-delimited or ragged files
    us, vs, ov1s, ov2s, shs, sims, sts = [], [], [], [], [], [], []
    with _open_maybe_gz(p) as fh:
        for line in fh:
            if not line or line[0] == "#" or line == "\n" or line == "\r\n":
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                parts = line.split()
                if len(parts) < 8:
                    continue
            u, v = parts[2], parts[3]
            if u == v:
                continue
            try:
                ov1 = float(parts[4])
                ov2 = float(parts[5])
                sh = float(parts[6])
                sim = float(parts[7])
            except ValueError:
                continue
            if sim < min_sim:
                continue
            st = _parse_align_strand(parts[8]) if len(parts) >= 9 else 0
            us.append(u)
            vs.append(v)
            ov1s.append(ov1)
            ov2s.append(ov2)
            shs.append(sh)
            sims.append(sim)
            sts.append(st)
    if not us:
        return header_lengths, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA)
    return header_lengths, pl.DataFrame(
        {
            "u": pl.Series(us, dtype=pl.String),
            "v": pl.Series(vs, dtype=pl.String),
            "ov1": pl.Series(ov1s, dtype=pl.Float64),
            "ov2": pl.Series(ov2s, dtype=pl.Float64),
            "sh": pl.Series(shs, dtype=pl.Float64),
            "sim": pl.Series(sims, dtype=pl.Float64),
            "st": pl.Series(sts, dtype=pl.Int8),
        }
    )


def _allele_table_to_polars_for_align(at, min_sim: float = 0.85):
    """Normalize a file path or `AlleleTable` object to `(header_lengths, df, valid)`."""
    if at is None:
        return {}, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA), False

    if isinstance(at, (str, Path)):
        hdrs, df = _read_allele_table_fast_for_align(Path(at), min_sim=min_sim)
        return hdrs, df, True

    header_lengths = {}
    info = getattr(at, "info", None)
    if isinstance(info, dict):
        for k, vals in info.items():
            if isinstance(vals, (list, tuple)) and len(vals) >= 2:
                try:
                    ln = float(vals[1])
                    if ln > 0.0:
                        header_lengths[str(k)] = ln
                except (ValueError, TypeError):
                    pass

    data = getattr(at, "data", None)
    if data is None or not isinstance(data, pd.DataFrame) or data.empty:
        return header_lengths, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA), False

    cols = set(data.columns)
    if 1 in cols and 2 in cols:
        c_u, c_v = 1, 2
    elif "contig1" in cols and "contig2" in cols:
        c_u, c_v = "contig1", "contig2"
    else:
        return header_lengths, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA), False

    if "mzShared" not in cols or "similarity" not in cols:
        return header_lengths, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA), False

    u_arr = data[c_u].astype(str).to_numpy()
    v_arr = data[c_v].astype(str).to_numpy()
    sh_arr = pd.to_numeric(data["mzShared"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    sim_arr = pd.to_numeric(data["similarity"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    ov1_arr = (
        pd.to_numeric(data["mz1"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
        if "mz1" in cols
        else sh_arr
    )
    ov2_arr = (
        pd.to_numeric(data["mz2"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
        if "mz2" in cols
        else sh_arr
    )
    if "strand" in cols:
        raw_st = data["strand"]
        if pd.api.types.is_numeric_dtype(raw_st):
            num_st = raw_st.fillna(0).to_numpy(dtype=np.float64)
            st_arr = np.where(num_st < 0, -1, np.where(num_st > 0, 1, 0)).astype(np.int8)
        else:
            st_arr = np.fromiter(
                (_parse_align_strand(str(x)) for x in raw_st.tolist()),
                dtype=np.int8,
                count=len(raw_st),
            )
    else:
        st_arr = np.zeros(len(data), dtype=np.int8)

    mask = (u_arr != v_arr) & (sim_arr >= float(min_sim))
    if not np.any(mask):
        return header_lengths, pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA), True

    df = pl.DataFrame(
        {
            "u": pl.Series(u_arr[mask], dtype=pl.String),
            "v": pl.Series(v_arr[mask], dtype=pl.String),
            "ov1": pl.Series(ov1_arr[mask], dtype=pl.Float64),
            "ov2": pl.Series(ov2_arr[mask], dtype=pl.Float64),
            "sh": pl.Series(sh_arr[mask], dtype=pl.Float64),
            "sim": pl.Series(sim_arr[mask], dtype=pl.Float64),
            "st": pl.Series(st_arr[mask], dtype=pl.Int8),
        }
    )
    return header_lengths, df, True


def _align_weighted_midranks(vals: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Compute exact weighted mid-ranks in `[0, sum(weights)]` in vectorized NumPy."""
    n = len(vals)
    if n == 0:
        return np.empty(0, dtype=np.float64)
    ord_i = np.argsort(vals, kind="mergesort")
    sv = vals[ord_i]
    sw = weights[ord_i]
    change = np.flatnonzero(sv[1:] != sv[:-1]) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [n]))
    csum = np.cumsum(sw)
    end_cum = csum[ends - 1]
    start_cum = np.empty_like(end_cum)
    start_cum[0] = 0.0
    if len(starts) > 1:
        start_cum[1:] = end_cum[:-1]
    run_mid = 0.5 * (start_cum + end_cum)
    ranks = np.empty(n, dtype=np.float64)
    ranks[ord_i] = np.repeat(run_mid, ends - starts)
    return ranks


def _align_weighted_spearman(
    xs: np.ndarray,
    ys: np.ndarray,
    ws: np.ndarray,
    len_a: float,
    len_b: float,
    min_unique: int = 3,
    min_std_frac: float = 0.04,
):
    """Return `(rho, cov_a, cov_b, total_weight)` guarded by uniqueness and spread."""
    if len(ws) < min_unique:
        return 0.0, 0.0, 0.0, 0.0
    if not np.all(ws > 0.0):
        pos_mask = ws > 0.0
        xs, ys, ws = xs[pos_mask], ys[pos_mask], ws[pos_mask]
    if len(ws) < min_unique:
        return 0.0, 0.0, 0.0, 0.0
    w_tot = float(ws.sum())
    if w_tot <= 0.0:
        return 0.0, 0.0, 0.0, 0.0
    if len(np.unique(xs)) < min_unique or len(np.unique(ys)) < min_unique:
        return 0.0, 0.0, 0.0, w_tot

    la = max(1.0, float(len_a))
    lb = max(1.0, float(len_b))
    mx = float(np.dot(ws, xs) / w_tot)
    my = float(np.dot(ws, ys) / w_tot)
    sx = math.sqrt(max(0.0, float(np.dot(ws, (xs - mx) ** 2) / w_tot)))
    sy = math.sqrt(max(0.0, float(np.dot(ws, (ys - my) ** 2) / w_tot)))
    if sx < min_std_frac * la or sy < min_std_frac * lb:
        return 0.0, 0.0, 0.0, w_tot

    rx = _align_weighted_midranks(xs, ws)
    ry = _align_weighted_midranks(ys, ws)
    dx = rx - 0.5 * w_tot
    dy = ry - 0.5 * w_tot
    vx = float(np.dot(ws, dx * dx))
    vy = float(np.dot(ws, dy * dy))
    if vx <= 1e-12 or vy <= 1e-12:
        return 0.0, 0.0, 0.0, w_tot
    rho = max(-1.0, min(1.0, float(np.dot(ws, dx * dy) / math.sqrt(vx * vy))))
    cov_a = min(1.0, 3.5 * sx / la)
    cov_b = min(1.0, 3.5 * sy / lb)
    return rho, cov_a, cov_b, w_tot


def _align_refine_signs_local(M: np.ndarray, sigma: np.ndarray) -> np.ndarray:
    """Deterministic exact 1-flip (and 2-flip for m <= 64) coordinate ascent on `s^T M s`."""
    m = len(sigma)
    s = sigma.astype(np.float64, copy=True)
    for _ in range(10 * m):
        fields = s * (M @ s)
        worst = int(np.argmin(fields))
        if fields[worst] < -1e-9:
            s[worst] = -s[worst]
        else:
            break
    if m <= 64:
        for _ in range(4 * m):
            fields = s * (M @ s)
            best_gain = 1e-9
            best_pair = None
            for i in range(m):
                fi = fields[i]
                si = s[i]
                for j in range(i + 1, m):
                    gain = -2.0 * (fi + fields[j]) + 4.0 * si * s[j] * M[i, j]
                    if gain > best_gain:
                        best_gain = gain
                        best_pair = (i, j)
            if best_pair is None:
                break
            i_b, j_b = best_pair
            s[i_b] = -s[i_b]
            s[j_b] = -s[j_b]
            for _ in range(2 * m):
                fields = s * (M @ s)
                worst = int(np.argmin(fields))
                if fields[worst] < -1e-9:
                    s[worst] = -s[worst]
                else:
                    break
    return s


def _align_mst_sign_seed(M: np.ndarray) -> np.ndarray:
    """Global Kruskal Maximum Spanning Tree over `|M_ij|` with full Union-Find merging."""
    m = M.shape[0]
    edges = []
    for i in range(m):
        for j in range(i + 1, m):
            w = float(M[i, j])
            aw = abs(w)
            if aw > 1e-9:
                edges.append((aw, i, j, 1.0 if w >= 0.0 else -1.0))
    edges.sort(key=lambda e: (-e[0], e[1], e[2]))

    parent = list(range(m))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    adj = [[] for _ in range(m)]
    taken = 0
    for _aw, u, v, sgn in edges:
        ru, rv = _find(u), _find(v)
        if ru != rv:
            parent[ru] = rv
            adj[u].append((v, sgn))
            adj[v].append((u, sgn))
            taken += 1
            if taken == m - 1:
                break

    sigma = np.zeros(m, dtype=np.float64)
    for start in range(m):
        if sigma[start] != 0.0:
            continue
        sigma[start] = 1.0
        q = deque([start])
        while q:
            u = q.popleft()
            for v, sgn in adj[u]:
                if sigma[v] == 0.0:
                    sigma[v] = sigma[u] * sgn
                    q.append(v)
    return sigma


def _solve_consensus_signs(S: np.ndarray, lengths, plus_minus_bp, names, exact_max_m: int = 14):
    """Reference-free global parallel orientation sign solver (`+1` keep / `-1` reverse).

    Solves `max_{s in {+-1}^m} s^T S s` per connected component (exact vectorized
    enumeration for `m <= 14`; spectral synchronization + Kruskal MST + coordinate
    ascent for `m > 14`), then selects global polarity (`+s` vs `-s`) by consensus
    majority rather than anchoring to `tours[0]` or the longest homolog.
    """
    k = len(names)
    if k < 2:
        return [1] * k
    S_sym = 0.5 * (np.asarray(S, dtype=np.float64) + np.asarray(S, dtype=np.float64).T)
    np.fill_diagonal(S_sym, 0.0)

    visited = [False] * k
    comps = []
    for start in range(k):
        if visited[start]:
            continue
        comp = []
        q = deque([start])
        visited[start] = True
        while q:
            u = q.popleft()
            comp.append(u)
            for v in range(k):
                if not visited[v] and abs(float(S_sym[u, v])) > 1e-9:
                    visited[v] = True
                    q.append(v)
        comp.sort()
        comps.append(comp)

    signs = [1] * k
    for comp in comps:
        m = len(comp)
        if m < 2:
            continue
        M = S_sym[np.ix_(comp, comp)].copy()
        np.fill_diagonal(M, 0.0)

        if m <= exact_max_m:
            n_states = 1 << (m - 1)
            idx = np.arange(n_states, dtype=np.uint32)
            bits = np.ones((n_states, m), dtype=np.float64)
            for b in range(1, m):
                bits[:, b] = np.where((idx >> (b - 1)) & 1, 1.0, -1.0)
            scores = ((bits @ M) * bits).sum(axis=1)
            max_sc = float(scores.max())
            tie_idx = np.where(scores >= max_sc - 1e-9 * max(1.0, abs(max_sc)))[0]
            if len(tie_idx) == 1:
                best = bits[int(tie_idx[0])].copy()
            else:
                maj = np.abs(bits[tie_idx].sum(axis=1))
                best = bits[int(tie_idx[int(np.argmax(maj))])].copy()
        else:
            deg = np.maximum(np.abs(M).sum(axis=1), 1e-12)
            inv_sq = 1.0 / np.sqrt(deg)
            M_norm = M * inv_sq[:, None] * inv_sq[None, :]
            _, evecs = np.linalg.eigh(M_norm)
            seed_spec = np.where(evecs[:, -1] >= 0.0, 1.0, -1.0)
            seed_mst = _align_mst_sign_seed(M)
            seed_id = np.ones(m, dtype=np.float64)

            best = None
            best_obj = -1e300
            for seed in (seed_spec, seed_mst, seed_id):
                cand = _align_refine_signs_local(M, seed)
                obj = float(cand @ M @ cand)
                if best is None or obj > best_obj + 1e-9:
                    best = cand
                    best_obj = obj
                elif abs(obj - best_obj) <= 1e-9 and abs(float(cand.sum())) > abs(float(best.sum())):
                    best = cand

        fields = best * (M @ best)
        decisive = [idx for idx in range(m) if fields[idx] > 1e-9]
        if not decisive:
            continue

        c_str = np.maximum(0.0, fields)
        v_cnt = sum(float(best[idx]) for idx in decisive)
        v_con = sum(float(c_str[idx] * best[idx]) for idx in decisive)
        c_tot = sum(float(c_str[idx]) for idx in decisive)
        v_pm = sum(float(plus_minus_bp[comp[idx]] * best[idx]) for idx in decisive)
        v_len = sum(float(lengths[comp[idx]] * best[idx]) for idx in decisive)

        flip_global = False
        if v_cnt < -1e-9:
            flip_global = True
        elif abs(v_cnt) <= 1e-9:
            if abs(v_con) > 1e-6 * max(1.0, c_tot):
                flip_global = v_con < 0.0
            elif abs(v_pm) > 1e-6:
                flip_global = v_pm < 0.0
            elif abs(v_len) > 1e-6:
                flip_global = v_len < 0.0
            else:
                first_idx = min(decisive, key=lambda idx: names[comp[idx]])
                flip_global = best[first_idx] < 0.0

        if flip_global:
            best = -best

        for idx in range(m):
            if fields[idx] <= 1e-9:
                best[idx] = 1.0
            signs[comp[idx]] = 1 if best[idx] >= 0.0 else -1

    return signs


def _extract_homolog_anchors_polars(
    df: pl.DataFrame,
    loc_elems,
    loc_fams,
    loc_objs,
    loc_mids,
    loc_oris,
    n_objs: int,
    min_sim: float = 0.85,
):
    """Extract sorted zero-copy NumPy `(pid, xa, xb, w)` anchors and strand votes in Rust."""
    empty_i = np.empty(0, dtype=np.int64)
    empty_f = np.empty(0, dtype=np.float64)
    if df.is_empty() or not loc_elems:
        return empty_i, empty_f, empty_f, empty_f, {}

    loc_df = pl.DataFrame(
        {
            "e": pl.Series(loc_elems, dtype=pl.String),
            "f": pl.Series(loc_fams, dtype=pl.Int32),
            "o": pl.Series(loc_objs, dtype=pl.Int32),
            "m": pl.Series(loc_mids, dtype=pl.Float64),
            "ori": pl.Series(loc_oris, dtype=pl.Int8),
        }
    )
    ef_df = (
        loc_df.group_by("e")
        .agg([pl.col("f").first().alias("f1"), pl.col("f").n_unique().alias("nf")])
        .with_columns(pl.when(pl.col("nf") == 1).then(pl.col("f1")).otherwise(None).alias("f"))
        .select(["e", "f"])
    )

    sub = (
        df.filter((pl.col("sim") >= float(min_sim)) & (pl.col("u") != pl.col("v")))
        .join(ef_df.rename({"e": "u", "f": "fu"}), on="u", how="inner")
        .join(ef_df.rename({"e": "v", "f": "fv"}), on="v", how="inner")
        .filter((pl.col("fu") == pl.col("fv")) | pl.col("fu").is_null() | pl.col("fv").is_null())
        .with_columns(
            [
                pl.when(pl.col("sh") > 0.0)
                .then(pl.col("sh"))
                .otherwise(pl.min_horizontal(pl.col("ov1"), pl.col("ov2")))
                .alias("w"),
                pl.when(pl.col("u") < pl.col("v")).then(pl.col("u")).otherwise(pl.col("v")).alias("u_min"),
                pl.when(pl.col("u") < pl.col("v")).then(pl.col("v")).otherwise(pl.col("u")).alias("v_max"),
            ]
        )
        .filter(pl.col("w") > 0.0)
        .sort("w", descending=True)
        .unique(subset=["u_min", "v_max"], keep="first")
        .select(["u_min", "v_max", "w", "st"])
    )
    if sub.is_empty():
        return empty_i, empty_f, empty_f, empty_f, {}

    n_i64 = int(n_objs)
    exp = (
        sub.join(
            loc_df.rename({"e": "u_min", "f": "fa", "o": "oa", "m": "ma", "ori": "oria"}),
            on="u_min",
            how="inner",
        )
        .join(
            loc_df.rename({"e": "v_max", "f": "fb", "o": "ob", "m": "mb", "ori": "orib"}),
            on="v_max",
            how="inner",
        )
        .filter((pl.col("fa") == pl.col("fb")) & (pl.col("oa") != pl.col("ob")))
        .with_columns(
            [
                pl.when(pl.col("oa") < pl.col("ob"))
                .then(pl.col("oa").cast(pl.Int64) * n_i64 + pl.col("ob").cast(pl.Int64))
                .otherwise(pl.col("ob").cast(pl.Int64) * n_i64 + pl.col("oa").cast(pl.Int64))
                .alias("pid"),
                pl.when(pl.col("oa") < pl.col("ob")).then(pl.col("ma")).otherwise(pl.col("mb")).alias("xa"),
                pl.when(pl.col("oa") < pl.col("ob")).then(pl.col("mb")).otherwise(pl.col("ma")).alias("xb"),
                (
                    pl.col("w")
                    * (
                        pl.col("oria").cast(pl.Float64)
                        * pl.col("orib").cast(pl.Float64)
                        * pl.col("st").cast(pl.Float64)
                    )
                ).alias("stv"),
            ]
        )
        .sort("pid")
    )
    if exp.is_empty():
        return empty_i, empty_f, empty_f, empty_f, {}

    st_dict = {}
    st_sub = exp.filter(pl.col("st") != 0)
    if not st_sub.is_empty():
        st_agg = st_sub.group_by("pid").agg([pl.col("stv").sum().alias("vs"), pl.col("w").sum().alias("ws")])
        for pid_v, vs_v, ws_v in zip(
            st_agg["pid"].to_list(), st_agg["vs"].to_list(), st_agg["ws"].to_list()
        ):
            st_dict[int(pid_v)] = (float(vs_v), float(ws_v))

    return (
        exp["pid"].to_numpy(),
        exp["xa"].to_numpy(),
        exp["xb"].to_numpy(),
        exp["w"].to_numpy(),
        st_dict,
    )


class HaplotypeAlign:
    """
    Align homologous tours within each chromosome group into a mutually parallel direction
    via reference-free all-pairs global consensus (never anchored to `tours[0]` or longest).

    Combines macro-positional weighted Spearman correlation and direct sequence strand
    concordance over shared collapsed contigs and `allele2` pairs using Polars + NumPy.

    Params:
    --------
    at: AlleleTable | str | Path
        AlleleTable (`allele2` format) or direct path to `allele.table` (supports `.gz`).
    tour_list: list
        List of tour file paths.
    workdir: str
        Output directory for saving reversed tour files.
    threads: int
        Polars thread budget.
    contig_lengths: dict | None
        Optional `{contig: length_bp}` mapping; falls back to `#` header lengths in
        `allele.table` and then ordinal contig positions (`1.0`).
    min_sim: float
        Minimum allelic similarity threshold (default `0.85`).
    """

    def __init__(
        self,
        at,
        tour_list: list,
        workdir=".",
        threads: int = 4,
        contig_lengths=None,
        min_sim: float = 0.85,
    ):
        self.tour_list = list(tour_list)
        self.workdir = workdir
        self.threads = threads
        self.min_sim = float(min_sim)
        self.hap_tour_db = self.get_hap_tour_db(self.tour_list)
        self._has_multi_hap = any(len(tours) >= 2 for tours in self.hap_tour_db.values())
        self.allele_df = pl.DataFrame(schema=_EMPTY_ALIGN_ALLELE_SCHEMA)
        self.contig_lengths = (
            {str(k): float(v) for k, v in contig_lengths.items() if float(v) > 0.0}
            if contig_lengths
            else {}
        )
        self._valid = True

        if not self._has_multi_hap:
            return

        hdr_lengths, df, valid = _allele_table_to_polars_for_align(at, min_sim=self.min_sim)
        if not valid:
            logger.warning("Allele table is empty, skipped HaplotypeAlign.")
            self._valid = False
            return

        self.allele_df = df
        if not self.contig_lengths and hdr_lengths:
            self.contig_lengths = hdr_lengths

    def get_hap_tour_db(self, tour_list):
        db = defaultdict(list)
        for tour in tour_list:
            hap = _extract_homolog_group(tour)
            key = hap if hap is not None else Path(str(tour)).stem
            db[key].append(Tour(tour))
        return db

    def _tour_save_path(self, tour: Tour) -> Path:
        p = Path(str(tour.filename))
        if p.is_absolute():
            return p
        wd = Path(str(self.workdir))
        cand = wd / p
        if cand.parent.exists():
            return cand
        return wd / p.name

    def run(self):
        active_fams = {}
        tour_by_name = {}
        scaffolds_layout = {}
        scaffold_lengths = {}

        for hap, tours in sorted(self.hap_tour_db.items()):
            if len(tours) < 2:
                continue
            fam_names = []
            for idx_t, t in enumerate(tours):
                tuples = t.to_tuples(strand_value=1)
                if not tuples:
                    continue
                t_name = t.group if t.group not in tour_by_name else f"{t.group}__{idx_t}"
                tour_by_name[t_name] = t
                fam_names.append(t_name)
                pos = 0.0
                items = []
                for ctg, ori in tuples:
                    span = float(self.contig_lengths.get(ctg, 1.0))
                    if span <= 0.0:
                        span = 1.0
                    items.append((ctg, pos + 0.5 * span, span, 1 if ori >= 0 else -1))
                    pos += span
                scaffolds_layout[t_name] = items
                scaffold_lengths[t_name] = max(1.0, pos)
            if len(fam_names) >= 2:
                active_fams[hap] = fam_names

        if not active_fams:
            logger.info("Skipping haplotype alignment because no chromosome has multiple tours.")
            return 0

        if not self._valid:
            return 0

        logger.info("Adjust the tours to parallel among different haplotypes.")

        # Index placed elements belonging to multi-homolog families
        elem_locs = defaultdict(list)
        plus_minus_bp = {}
        for fam, gs in active_fams.items():
            for obj in gs:
                pm = 0.0
                for elem_id, mid_bp, span_bp, ori in scaffolds_layout[obj]:
                    elem_locs[elem_id].append((fam, obj, mid_bp, span_bp, ori))
                    pm += float(ori) * span_bp
                plus_minus_bp[obj] = pm

        pair_coll_anc = defaultdict(list)
        pair_st_coll = defaultdict(lambda: [0.0, 0.0])
        pair_st_al = defaultdict(lambda: [0.0, 0.0])

        # 1) Shared collapsed contigs across distinct homologs of the same family
        for _elem_id, locs in elem_locs.items():
            if len(locs) < 2:
                continue
            n_loc = len(locs)
            for i in range(n_loc):
                fa, oa, ma, spa, oria = locs[i]
                for j in range(i + 1, n_loc):
                    fb, ob, mb, spb, orib = locs[j]
                    if fa != fb or oa == ob:
                        continue
                    w = max(1.0, min(spa, spb) / 50.0)
                    if oa < ob:
                        key = (oa, ob)
                        xa, xb = ma, mb
                    else:
                        key = (ob, oa)
                        xa, xb = mb, ma
                    pair_coll_anc[key].append((xa, xb, w))
                    slot = pair_st_coll[key]
                    slot[0] += w * float(oria * orib)
                    slot[1] += w

        # 2) Zero-copy Polars + NumPy intra-family allelic anchors and strand votes
        pair_al_arrays = {}
        if not self.allele_df.is_empty():
            obj_list = sorted(plus_minus_bp.keys())
            obj2id = {g: i for i, g in enumerate(obj_list)}
            fam2id = {fam: i for i, fam in enumerate(sorted(active_fams.keys()))}
            n_objs = len(obj_list)
            loc_elems, loc_fams, loc_objs, loc_mids, loc_oris = [], [], [], [], []
            for fam, gs in active_fams.items():
                fid = fam2id[fam]
                for obj in gs:
                    oid = obj2id[obj]
                    for elem_id, mid_bp, _span_bp, ori in scaffolds_layout[obj]:
                        loc_elems.append(elem_id)
                        loc_fams.append(fid)
                        loc_objs.append(oid)
                        loc_mids.append(mid_bp)
                        loc_oris.append(ori)

            pids, xas, xbs, ws_arr, st_by_pid = _extract_homolog_anchors_polars(
                self.allele_df,
                loc_elems,
                loc_fams,
                loc_objs,
                loc_mids,
                loc_oris,
                n_objs=n_objs,
                min_sim=self.min_sim,
            )
            if len(pids) > 0:
                splits = np.flatnonzero(np.diff(pids)) + 1
                starts = np.concatenate(([0], splits))
                ends = np.concatenate((splits, [len(pids)]))
                for s_idx, e_idx in zip(starts.tolist(), ends.tolist()):
                    pid_val = int(pids[s_idx])
                    oa = obj_list[pid_val // n_objs]
                    ob = obj_list[pid_val % n_objs]
                    key = (oa, ob)
                    pair_al_arrays[key] = (xas[s_idx:e_idx], xbs[s_idx:e_idx], ws_arr[s_idx:e_idx])
                    st_rec = st_by_pid.get(pid_val)
                    if st_rec is not None:
                        slot = pair_st_al[key]
                        slot[0] += st_rec[0]
                        slot[1] += st_rec[1]

        # 3) Compute per-pair positional Spearman and cross-check allele-strand trustworthiness
        pair_pos_stats = {}
        n_st_agree = 0
        n_st_disagree = 0
        for key in set(pair_coll_anc.keys()) | set(pair_al_arrays.keys()):
            oa, ob = key
            la = scaffold_lengths.get(oa, 1.0)
            lb = scaffold_lengths.get(ob, 1.0)
            al_arr = pair_al_arrays.get(key)
            coll_anc = pair_coll_anc.get(key)
            if al_arr is not None and not coll_anc:
                rho, cov_a, cov_b, w_pos = _align_weighted_spearman(al_arr[0], al_arr[1], al_arr[2], la, lb)
            elif al_arr is not None and coll_anc:
                cx = np.fromiter((a[0] for a in coll_anc), dtype=np.float64, count=len(coll_anc))
                cy = np.fromiter((a[1] for a in coll_anc), dtype=np.float64, count=len(coll_anc))
                cw = np.fromiter((a[2] for a in coll_anc), dtype=np.float64, count=len(coll_anc))
                rho, cov_a, cov_b, w_pos = _align_weighted_spearman(
                    np.concatenate((al_arr[0], cx)),
                    np.concatenate((al_arr[1], cy)),
                    np.concatenate((al_arr[2], cw)),
                    la,
                    lb,
                )
            else:
                cx = np.fromiter((a[0] for a in coll_anc), dtype=np.float64, count=len(coll_anc))
                cy = np.fromiter((a[1] for a in coll_anc), dtype=np.float64, count=len(coll_anc))
                cw = np.fromiter((a[2] for a in coll_anc), dtype=np.float64, count=len(coll_anc))
                rho, cov_a, cov_b, w_pos = _align_weighted_spearman(cx, cy, cw, la, lb)
            pair_pos_stats[key] = (rho, cov_a, cov_b, w_pos)
            st_slot = pair_st_al.get(key)
            if st_slot is not None and st_slot[1] > 0.0 and abs(rho) >= 0.35:
                r_al = st_slot[0] / st_slot[1]
                if abs(r_al) >= 0.25:
                    if rho * r_al > 0.0:
                        n_st_agree += 1
                    else:
                        n_st_disagree += 1

        trust_allele_strand = True
        if (n_st_agree + n_st_disagree) >= 5:
            conc = n_st_agree / float(n_st_agree + n_st_disagree)
            if conc < 0.80:
                trust_allele_strand = False
                logger.warning(
                    "Allele-table strand column disagrees with positional synteny (%d/%d = %.1f%%); "
                    "falling back to positional synteny + shared collapsed contigs.",
                    n_st_agree,
                    n_st_agree + n_st_disagree,
                    100.0 * conc,
                )

        # 4) Assemble symmetric signed affinity matrix per family, solve globally, and reverse flagged tours
        total_flips = 0
        for fam, gs in active_fams.items():
            k = len(gs)
            S = np.zeros((k, k), dtype=np.float64)
            for i in range(k):
                oi = gs[i]
                for j in range(i + 1, k):
                    oj = gs[j]
                    key = (oi, oj) if oi < oj else (oj, oi)

                    s_pos = 0.0
                    ps = pair_pos_stats.get(key)
                    if ps is not None:
                        rho, cov_a, cov_b, w_pos = ps
                        if abs(rho) >= 0.15 and w_pos > 0.0:
                            s_pos = 1.5 * rho * abs(rho) * math.sqrt(cov_a * cov_b) * math.log1p(w_pos)

                    v_st = 0.0
                    w_st = 0.0
                    c_slot = pair_st_coll.get(key)
                    if c_slot is not None:
                        v_st += c_slot[0]
                        w_st += c_slot[1]
                    if trust_allele_strand:
                        a_slot = pair_st_al.get(key)
                        if a_slot is not None:
                            v_st += a_slot[0]
                            w_st += a_slot[1]
                    s_st = 0.0
                    if w_st > 0.0:
                        r_st = v_st / w_st
                        if abs(r_st) >= 0.15:
                            s_st = 1.0 * r_st * abs(r_st) * math.log1p(w_st)

                    S[i, j] = S[j, i] = s_pos + s_st

            fam_signs = _solve_consensus_signs(
                S,
                lengths=[scaffold_lengths.get(g, 0.0) for g in gs],
                plus_minus_bp=[plus_minus_bp.get(g, 0.0) for g in gs],
                names=gs,
            )
            for g, sgn in zip(gs, fam_signs):
                t = tour_by_name[g]
                if sgn < 0:
                    logger.debug(f"    Reversing {t.filename} (global consensus)")
                    t.reverse()
                    t.save(str(self._tour_save_path(t)))
                    total_flips += 1
                else:
                    logger.debug(f"    Keeping {t.filename} (global consensus)")

        return total_flips

    def run_mst(self):
        return self.run()


class HaplotypeCluster:
    """
    Cluster subgenome by haplotype similarity
    """

    def __init__(self, at: AlleleTable, tour_list: list, workdir=".", threads: int = 4):
        self.tour_list = tour_list
        try:
            self.allele_data = at.data.set_index([1, 2])
        except KeyError:
            logger.warning("Allele table is empty, skipped HaplotypeAlign.")
            return
        self.hap_tour_db = self.get_hap_tour_db(self.tour_list)
        self.workdir = workdir
        self.threads = threads

    def get_hap_tour_db(self, tour_list):
        db = defaultdict(list)
        for tour in tour_list:
            try:
                hap, idx = tour.rsplit("g", 1)
            except:
                if "single" not in db:
                    db["single"] = []
                db["single"].append(Tour(tour))
                continue

            db[hap].append(Tour(tour))

        return db

    @staticmethod
    def cluster(group, tour_list, data, workdir):
        n = len(tour_list)
        if n == 0:
            return
        matrix = np.zeros((n, n), dtype=float)

        hap_series = []
        for tour in tour_list:
            hap_dict = tour.to_dict(1)
            s = pd.Series(hap_dict, name=tour.filename)
            hap_series.append(s)

        for i in range(n):
            s1 = hap_series[i]
            for j in range(n):
                if i == j:
                    matrix[i, j] = 1.0
                    continue
                s2 = hap_series[j]
                df = data.reindex(
                    index=pd.MultiIndex.from_product([s1.index, s2.index])
                ).dropna()
                if df.empty:
                    matrix[i, j] = 0.0
                    continue

                mzshared_sum = df["mzShared"].to_numpy().sum()
                w = df["mzShared"].to_numpy(dtype=float) / mzshared_sum
                sim = df["similarity"].to_numpy(dtype=float)

                if mzshared_sum > 0:
                    matrix[i, j] = float((w * sim).sum())
                else:
                    matrix[i, j] = 0.0

        dist = 1.0 - matrix
        np.fill_diagonal(dist, 0.0)
        dist = np.clip(dist, 0.0, 1.0)
        n_clusters = None
        sim_threshold = 0.95
        if sim_threshold is not None:
            distance_threshold = max(0.0, 1.0 - sim_threshold)
            cluster_model = AgglomerativeClustering(
                metric="precomputed",
                linkage="average",
                distance_threshold=distance_threshold,
                n_clusters=None,
            )
        elif n_clusters is not None and n_clusters > 1:
            cluster_model = AgglomerativeClustering(
                metric="precomputed",
                linkage="average",
                n_clusters=n_clusters,
            )
        else:
            labels = np.zeros(n, dtype=int)
            cluster_model = None

        if cluster_model is not None:
            labels = cluster_model.fit_predict(dist)

        unique_labels = np.unique(labels)
        k = len(unique_labels)

        cluster_sim = np.zeros((k, k), dtype=float)
        label_to_idx = {lbl: idx for idx, lbl in enumerate(unique_labels)}
        idx_labels = np.array([label_to_idx[l] for l in labels])

        for a in range(k):
            for b in range(k):
                mask_a = idx_labels == a
                mask_b = idx_labels == b
                if not mask_a.any() or not mask_b.any():
                    continue
                sub = matrix[np.ix_(mask_a, mask_b)]
                if sub.size == 0:
                    continue
                if a == b:
                    if sub.shape[0] > 1:
                        diag = np.eye(sub.shape[0], dtype=bool)
                        vals = sub[~diag]
                        if vals.size > 0:
                            cluster_sim[a, b] = float(vals.mean())
                    else:
                        cluster_sim[a, b] = 1.0
                else:
                    cluster_sim[a, b] = float(sub.mean())

        visited = [False] * k
        order = []

        sim_upper = np.triu(cluster_sim, k=1)
        if (sim_upper > 0).any():
            start_a, start_b = divmod(sim_upper.argmax(), k)
            order.append(start_a)
            visited[start_a] = True
            if start_b != start_a:
                order.append(start_b)
                visited[start_b] = True
        else:
            order = list(range(k))
            visited = [True] * k

        while len(order) < k:
            last = order[-1]
            best_cand = None
            best_sim = -1.0
            for c in range(k):
                if visited[c]:
                    continue
                s = cluster_sim[last, c]
                if s > best_sim:
                    best_sim = s
                    best_cand = c
            if best_cand is None:
                for c in range(k):
                    if not visited[c]:
                        best_cand = c
                        break
            order.append(best_cand)
            visited[best_cand] = True

        cluster_rank = {}
        for rank, c_idx in enumerate(order):
            orig_label = unique_labels[c_idx]
            cluster_rank[orig_label] = rank
        size_per_label = pd.Series(labels).value_counts().to_dict()

        def parse_g_index(name: str) -> int:
            stem = Path(name).stem
            try:
                hap, idx = stem.rsplit("g", 1)
                return int(idx)
            except Exception:
                return 10**9

        info = []
        for idx, tour in enumerate(tour_list):
            old_fname = tour.filename
            old_idx = parse_g_index(old_fname)
            lbl = int(labels[idx])
            rank = int(cluster_rank[lbl])
            size = int(size_per_label.get(lbl, 0))
            info.append(
                {
                    "idx_in_list": idx,
                    "old_fname": old_fname,
                    "old_idx": old_idx,
                    "cluster_label": lbl,
                    "cluster_rank": rank,
                    "cluster_size": size,
                }
            )
        info_df = pd.DataFrame(info)

        info_df = info_df.sort_values(
            by=["cluster_rank", "old_idx"], ascending=[True, True]
        ).reset_index(drop=True)

        rename_map = {}
        for new_pos, row in info_df.iterrows():
            old_fname = row["old_fname"]
            old_fname = Path(old_fname).name
            suffix = Path(old_fname).suffix
            new_idx = new_pos + 1
            new_name = f"{group}g{new_idx}{suffix}"
            rename_map[old_fname] = new_name

        new_tour_list = []
        for tour in tour_list:
            old_path = Path(tour.filename)
            old_name = old_path.name
            new_name = rename_map[old_name]
            new_path = Path(workdir) / new_name
            tour.filename = str(new_path)
            tour.save(str(new_path))
            new_tour_list.append(str(new_path))

        natsorted(new_tour_list)

        out_tsv = op.join(workdir, f"{group}.hap_cluster.rename.tsv")
        with open(out_tsv, "w") as out:
            print("old_tour\tnew_tour\tcluster_label\tcluster_rank\tsize", file=out)
            for _, row in info_df.iterrows():
                old_fname = row["old_fname"]
                old_name = Path(old_fname).name
                new_fname = rename_map[old_name]
                print(
                    f"{old_fname}\t{new_fname}\t{row['cluster_label']}\t{row['cluster_rank']}\t{row['cluster_size']}",
                    file=out,
                )

        return new_tour_list

    def run(self):
        if len(list(filter(lambda x: (len(x) > 2), self.hap_tour_db.values()))) == 0:
            return
        logger.info(
            "Sorting group by pairwise similarity, set `--disable-haplotype-cluster` to close it."
        )
        args = []
        for group, tour_list in self.hap_tour_db.items():
            if len(tour_list) <= 2:
                continue
            args.append((group, tour_list, self.allele_data, self.workdir))

        try:
            Parallel(n_jobs=min(len(self.hap_tour_db), self.threads))(
                delayed(self.cluster)(*a) for a in args
            )
        except:
            logger.warning("Failed to run HaplotypeCluster. skipped")


class RefGuidedScaffolding:
    """Generate cluster-local initial tours from assembly-to-reference PAF.

    Reference guidance is an initializer, analogous to HapHiC fast sorting.  It
    never moves a contig between clusters; downstream optimizers may refine the
    generated tours with contact evidence.
    """

    PAF_COLUMNS = [
        "query", "query_length", "query_start", "query_end", "strand",
        "target", "target_length", "target_start", "target_end", "matches",
        "block_length", "mapq",
    ]

    def __init__(
        self,
        clustertable,
        paf,
        output_dir=".",
        min_mapq=1,
        min_identity=0.90,
        require_mapped=False,
    ):
        self.clustertable = (
            clustertable
            if isinstance(clustertable, ClusterTable)
            else ClusterTable(clustertable)
        )
        self.paf = Path(paf).absolute()
        self.output_dir = Path(output_dir).absolute()
        self.min_mapq = int(min_mapq)
        self.min_identity = float(min_identity)
        self.require_mapped = require_mapped

    @staticmethod
    def _natural_key(value):
        return [
            (1, int(part)) if part.isdigit() else (0, part.lower())
            for part in re.split(r"(\d+)", str(value))
        ]

    def read_paf(self):
        if not self.paf.is_file() or self.paf.stat().st_size == 0:
            raise ValueError(
                f"Reference-guided PAF is missing or empty: {self.paf}"
            )

        try:
            df = pd.read_csv(
                self.paf,
                sep=r"\s+",
                header=None,
                usecols=range(12),
                names=self.PAF_COLUMNS,
                comment="#",
            )
        except (OSError, pd.errors.ParserError, ValueError) as exc:
            raise ValueError(
                f"Failed to parse reference-guided PAF `{self.paf}`: {exc}"
            ) from exc

        identities = read_paf_identities(self.paf)
        if len(identities) != len(df):
            raise ValueError(
                "PAF identity records do not match parsed PAF rows: "
                f"{self.paf}"
            )

        numeric_columns = [
            "target_start", "target_end", "query_start", "query_end",
            "matches", "block_length", "mapq",
        ]
        for column in numeric_columns:
            df[column] = pd.to_numeric(df[column], errors="coerce")
        df["identity"] = pd.to_numeric(identities, errors="coerce")
        df = df.dropna(subset=numeric_columns + ["target", "query", "strand"])
        df = df[
            (df["mapq"] >= self.min_mapq)
            & (df["identity"] >= self.min_identity)
            & df["strand"].isin(["+", "-"])
        ].copy()
        if df.empty:
            return df

        # Merge split alignments before resolving the best reference placement.
        df["identity_weighted"] = df["identity"] * df["block_length"]
        df = (
            df.groupby(["target", "query", "strand"], sort=False, as_index=False)
            .agg(
                target_start=("target_start", "min"),
                target_end=("target_end", "max"),
                matches=("matches", "sum"),
                block_length=("block_length", "sum"),
                mapq=("mapq", "max"),
                identity_weighted=("identity_weighted", "sum"),
            )
        )
        df["identity"] = (
            df["identity_weighted"] / df["block_length"].replace(0, np.nan)
        )
        df = df.drop(columns="identity_weighted")
        df["reference_position"] = (
            df["target_start"] + df["target_end"]
        ) / 2.0
        return df[df["identity"] >= self.min_identity]

    def _group_tour(self, group, contigs, alignments):
        contig_set = set(contigs)
        group_alignments = alignments[alignments["query"].isin(contig_set)]
        placements = {}

        if not group_alignments.empty:
            target_support = group_alignments.groupby("target")["matches"].sum()
            dominant_target = sorted(
                target_support.items(),
                key=lambda item: (-item[1], self._natural_key(item[0])),
            )[0][0]
            dominant = group_alignments[group_alignments["target"] == dominant_target]
            for contig, candidates in dominant.groupby("query", sort=False):
                best = candidates.sort_values(
                    ["matches", "mapq", "identity"], ascending=False
                ).iloc[0]
                placements[contig] = (
                    float(best["reference_position"]),
                    str(best["strand"]),
                )

        if self.require_mapped and not placements:
            raise ValueError(
                f"Reference guidance produced no usable placements for group `{group}`."
            )

        original_rank = {contig: rank for rank, contig in enumerate(contigs)}
        mapped = sorted(
            placements,
            key=lambda contig: (placements[contig][0], original_rank[contig]),
        )
        unmapped = [contig for contig in contigs if contig not in placements]
        return [
            f"{contig}{placements[contig][1]}" for contig in mapped
        ] + [f"{contig}+" for contig in unmapped]

    def run(self):
        self.output_dir.mkdir(parents=True, exist_ok=True)
        alignments = self.read_paf()
        tours = []
        mapped_contigs = set(alignments["query"]) if not alignments.empty else set()
        cluster_contigs = set(self.clustertable.contigs)
        logger.info(
            "Generating reference-guided initial tours (%d/%d clustered contigs mapped).",
            len(mapped_contigs & cluster_contigs),
            len(cluster_contigs),
        )

        for group, contigs in self.clustertable.data.items():
            tour_path = self.output_dir / f"{group}.tour"
            tour = self._group_tour(group, contigs, alignments)
            with open(tour_path, "w") as stream:
                stream.write(">INIT\n")
                stream.write(" ".join(tour) + "\n")
            tours.append(str(tour_path))
        return tours


class Rename:
    ## wfmash
    PAF_HEADER = [
        "contig1",
        "length1",
        "start1",
        "end1",
        "strand",
        "contig2",
        "length2",
        "start2",
        "end2",
        "mismatch",
        "matches",
        "mapq",
        "identity",
    ]
    ## minimap2
    PAF_HEADER2 = [
        "contig1",
        "length1",
        "start1",
        "end1",
        "strand",
        "contig2",
        "length2",
        "start2",
        "end2",
        "aln_len",
        "matches",
        "mapq",
    ]

    def __init__(
        self,
        ref,
        fasta,
        agp,
        hap_pattern=r"(Chr\d+)g(\d+)",
        contig_prefix=r"ctg|utg|tig|ptg|p_utg|p_ctg",
        hap_aligned=True,
        output="groups.renamed.agp",
        suffix_style="number",
        threads=4,
        log_dir="logs",
        tmp_dir="rename_workdir",
        force=False,
        aligner="wfmash",
        rename_groups=True,
        orient_groups=True,
        order_groups=True,
        preserve_unmapped=False,
        require_mapped_groups=False,
        reuse_alignment=False,
        min_mapq=0,
        min_identity=0.0,
        disable_output_fasta=False,
    ):
        if reuse_alignment:
            aligner = (aligner or "").lower().strip()
            if aligner not in {"wfmash", "minigraph", "minimap2"}:
                raise ValueError(f"Unsupported aligner: {aligner}")
            self.aligner = aligner
        else:
            self.aligner = self._pick_aligner(aligner)

        self.ref = Path(ref).absolute()
        self.fasta = Path(fasta).absolute()
        self.agp = Path(agp).absolute() if agp else None
        self.paf = f"ref.{self.aligner}.paf"
        if hap_pattern:
            self.hap_pattern = r"{}".format(hap_pattern)
        else:
            self.hap_pattern = r"(Chr\d+)g(\d+)"
        self.contig_prefix = contig_prefix
        self.hap_aligned = hap_aligned
        self.suffix_style = suffix_style
        self.output = Path(output).absolute()
        self.output_prefix = Path(self.output.stem).absolute()
        self.threads = threads
        self.tmp_dir = tmp_dir
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        self.force = force
        self.rename_groups = rename_groups
        self.orient_groups = orient_groups
        self.order_groups = order_groups
        self.preserve_unmapped = preserve_unmapped
        self.require_mapped_groups = require_mapped_groups
        self.min_mapq = int(min_mapq)
        self.min_identity = float(min_identity)
        self.disable_output_fasta = disable_output_fasta
       



    @staticmethod
    def _pick_aligner(requested: str, fallback_order=None) -> str:
        """
        Pick an available aligner.
        - If requested exists, return it.
        - Else fall back to first available in fallback_order and warn.
        """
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
        """intervals: List[(s,e)] 0-based half-open or closed doesn't matter for union-length as long consistent.
        Here PAF is 0-based, end-exclusive by convention.
        """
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
        """
        Merge split/chained PAF segments produced by minimap2/minigraph (or any split mapper).
        Output columns are compatible with downstream logic:
          contig1, contig2, strand, matches, aln_len, mapq
        We compute:
          matches_sum, aln_len_sum (simple sum)
          q_cov = union_len(start2,end2)  (query coverage in contig2)
          t_cov = union_len(start1,end1)  (target coverage in contig1)
          mapq_max
        """
        if df.empty:
            return df

        work = df.copy()
        # ensure numeric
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
                    "contig2": q,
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

    def get_pseudo_agp(self):
        from ..cli import pseudo_agp
        from ..utilities import get_contig_size_from_fasta, read_chrom_sizes

        real_list = "real.list"
        output_agp = "pseudo.agp"
        contigsizes = "input.contigsizes"

        get_contig_size_from_fasta(self.fasta, output=contigsizes)
        with open(real_list, "w") as out:
            df = read_chrom_sizes(contigsizes)
            for chrom in df.index.tolist():
                print(chrom, chrom, sep="\t", file=out)

        try:
            pseudo_agp.main(
                args=[
                    real_list,
                    contigsizes,
                    "--output",
                    output_agp,
                ],
                prog_name="cphasing pseudo-agp",
            )
        except SystemExit as e:
            exc_info = sys.exc_info()
            exit_code = e.code
            if exit_code is None:
                exit_code = 0

            if exit_code != 0:
                raise e

        self.agp = output_agp

    def get_contigs(self):
        agp_df, _ = import_agp(self.agp)
        agp_df = agp_df.reset_index()
        # agp_df = agp_df.loc[agp_df['chrom'] != agp_df['id']]
        # agp_df = agp_df.reset_index()
        agp_df["chrom"] = agp_df["chrom"].astype("object")
        agp_df = agp_df[
            agp_df["chrom"].str.contains(self.contig_prefix, regex=True, na=False)
            == False
        ]
        hap_db = OrderedDict()

        contigs_db = OrderedDict()
        for chrom, cluster in agp_df.groupby("chrom", sort=False):
            if cluster.empty:
                continue
            # if chrom == cluster['id'].values[0]:
            #     continue

            try:
                if self.hap_aligned:
                    hap = re.match(self.hap_pattern, chrom)
                    hap = hap.groups() if hap is not None else [chrom]
                else:
                    raise AssertionError
            except:
                hap = [chrom]

            if hap[0] not in hap_db:
                hap_db[hap[0]] = []

            hap_db[hap[0]].append(chrom)
            contigs_db[chrom] = cluster["id"].values.tolist()

        first_contigs = OrderedDict()
        first_chrom_to_other_chroms = OrderedDict()
        required_contigs = set()
        for hap in hap_db:
            chroms = hap_db[hap]
            chrom = chroms[0]
            first_chrom_to_other_chroms[chrom] = chroms
            first_contigs[chrom] = contigs_db[chrom]

            required_contigs.update(first_contigs[chrom])

        with open("tmp.first.contigs.fasta", "w") as out:
            fasta_db = read_fasta_yield(self.fasta)

            for contig, seq in fasta_db:
                if contig in required_contigs:
                    out.write(f">{contig}\n")
                    out.write(str(seq) + "\n")

        self.first_contig = "tmp.first.contigs.fasta"

        return "tmp.first.contigs.fasta", first_contigs, first_chrom_to_other_chroms

    # def read_paf(self, first_contigs_db):
    #     logger.info(f"Load alignments results `{self.paf}`")
    #     df = pd.read_csv(self.paf, sep='\t', header=None, usecols=range(13),
    #                      names=self.PAF_HEADER, index_col=None)
    #     df['identity'] = df['identity'].map(lambda x: x.replace("id:f:", ""))

    #     df = df.sort_values(['contig2', 'start2'])

    #     contig_to_chrom_db = dict()
    #     for chrom, contigs in first_contigs_db.items():
    #         for contig in contigs:
    #             contig_to_chrom_db[contig] = chrom

    #     df['group'] = df['contig1'].map(contig_to_chrom_db.get)
    #     df['strand'] = df['strand'].map(lambda x: 1 if x == "+" else -1)
    #     self.paf_df = df

    #     return df
    def read_paf(self, first_contigs_db):
        logger.info(f"Load alignments results `{self.paf}`")
        contig_to_chrom_db = {
            contig: chrom
            for chrom, contigs in first_contigs_db.items()
            for contig in contigs
        }

        df = pd.read_csv(
            self.paf,
            sep="\t",
            header=None,
            usecols=range(12),
            names=self.PAF_HEADER2,
            index_col=None,
        )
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

        df = df[
            (df["mapq"] >= self.min_mapq)
            & (df["identity"] >= self.min_identity)
        ]
        sort_columns = ["contig2"]
        if "start2" in df.columns:
            sort_columns.append("start2")
        df = df.sort_values(sort_columns)
        df["group"] = df["contig1"].map(contig_to_chrom_db.get)

        df["strand"] = df["strand"].map(lambda x: 1 if x == "+" else -1)
        self.paf_df = df

        return df

    def modify_agp(self, agp_file, rename_actions, out_agp_file):
        """
        Directly manipulate the AGP format to reorient and rename groups without using tours constraints,
        preserving local overlaps/contig states natively present in the input AGP.
        """
        tmp_out = f"{out_agp_file}.tmp"
        output_sort_keys = {}
        with open(tmp_out, "w") as out:

            def process_group(group_lines):
                if not group_lines:
                    return []
                chrom = group_lines[0].split("\t")[0]
                action = rename_actions.get(
                    chrom,
                    {"new_name": chrom, "reverse": False, "sort_key": chrom},
                )
                output_sort_keys[action["new_name"]] = action.get(
                    "sort_key", action["new_name"]
                )

                new_lines = []
                if action["reverse"]:
                    group_lines.reverse()

                current_pos = 1
                part_num = 1

                for line in group_lines:
                    parts = line.strip().split("\t")
                    parts[0] = action["new_name"]
                    parts[3] = str(part_num)
                    part_num += 1

                    comp_len = int(parts[2]) - int(parts[1]) + 1
                    parts[1] = str(current_pos)
                    parts[2] = str(current_pos + comp_len - 1)
                    current_pos += comp_len

                    if action["reverse"] and parts[4] not in ["N", "U"]:
                        strand = parts[8]
                        if strand == "+":
                            parts[8] = "-"
                        elif strand == "-":
                            parts[8] = "+"

                    new_lines.append("\t".join(map(str, parts)) + "\n")
                return new_lines

            with open(agp_file, "r") as f:
                last_chrom = None
                group_lines = []
                for line in f:
                    if line.startswith("#"):
                        out.write(line)
                        continue
                    chrom = line.split("\t")[0]
                    if last_chrom is not None and chrom != last_chrom:
                        out.writelines(process_group(group_lines))
                        group_lines = []
                    group_lines.append(line)
                    last_chrom = chrom

                if group_lines:
                    out.writelines(process_group(group_lines))
        header_lines = []
        body_rows = []
        with open(tmp_out, "r") as f:
            for line in f:
                if line.startswith("#"):
                    header_lines.append(line)
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 4:
                    continue
                obj = parts[0]
                try:
                    obj_beg = int(parts[1])
                except Exception:
                    obj_beg = 0
                try:
                    part_num = int(parts[3])
                except Exception:
                    part_num = 0
                sort_key = output_sort_keys.get(obj, obj)
                body_rows.append((sort_key, obj, obj_beg, part_num, line))

        def natural_key(value):
            return [
                (1, int(part)) if part.isdigit() else (0, part.lower())
                for part in re.split(r"(\d+)", str(value))
            ]

        body_rows.sort(
            key=lambda x: (natural_key(x[0]), natural_key(x[1]), x[2], x[3])
        )

        with open(out_agp_file, "w") as out:
            out.writelines(header_lines)
            out.writelines([r[4] for r in body_rows])

        try:
            os.remove(tmp_out)
        except OSError:
            pass

    def global_align(self):
        logger.info("Mapping ...")
        if self.aligner == "wfmash":
            cmd = [
                "wfmash",
                str(self.ref),
                self.first_contig,
                "-m",
                "-s",
                "50k",
                "-l",
                "250k",
                "-p",
                "90",
                "-t",
                str(self.threads),
            ]
        elif self.aligner == "minigraph":
            cmd = [
                "minigraph",
                "-x",
                "asm",
                "-t",
                str(self.threads),
                str(self.ref),
                str(self.first_contig),
            ]
        else:
            cmd = [
                "minimap2",
                "-x",
                "asm5",
                "-t",
                str(self.threads),
                str(self.ref),
                str(self.first_contig),
            ]
        pipelines = []
        try:
            pipelines.append(
                Popen(
                    cmd,
                    stdout=open(self.paf, "w"),
                    stderr=open(f"../{self.log_dir}/ref.align.log", "w"),
                    bufsize=-1,
                )
            )
            pipelines[-1].wait()
        except:
            raise Exception("Failed to execute command:" f"\t{cmd}.")
        finally:
            for p in pipelines:
                if p.poll() is None:
                    p.terminate()
                else:
                    assert (
                        pipelines != []
                    ), "Failed to execute command, please check log."
                if p.returncode != 0:
                    raise Exception('Failed to execute command:' f'\t{" ".join(cmd)}.')

    def align(self, paf, first_chrom_to_other_chroms, workdir):
        res = OrderedDict()
        for group, tmp_df in paf.groupby("group"):
            assign_ref_group = tmp_df.groupby("contig2")["matches"].sum().idxmax()
            tmp_df2 = tmp_df[tmp_df["contig2"] == assign_ref_group]

            res[group] = (assign_ref_group, tmp_df2[["contig1", "strand", "matches"]])

        chrom_to_first_chrom = {}
        for chrom in first_chrom_to_other_chroms:
            for chrom2 in first_chrom_to_other_chroms[chrom]:
                chrom_to_first_chrom[chrom2] = chrom

        tours = glob.glob("raw_tour/*.tour")
        tours = list(map(Tour, tours))

        renamed_chrom = []
        hap_idx_db = {}
        tour_results = {}
        for chrom1 in first_chrom_to_other_chroms:
            try:
                tmp_res = res[chrom1]
            except KeyError:
                for chrom2 in first_chrom_to_other_chroms[chrom1]:
                    tour_results[chrom2] = (
                        f"unrenamed_{chrom2}",
                        f"unrenamed_{chrom2}",
                        Tour(f"raw_tour/{chrom2}.tour"),
                    )
                    renamed_chrom.append(f"unrenamed_{chrom2}")
                continue

            tour = Tour(f"raw_tour/{chrom1}.tour")

            tour_dict = tour.to_dict()
            tmp_df = tmp_res[1]
            tmp_df["tour_strand"] = tmp_df["contig1"].map(tour_dict.get)
            tmp_df["tour_strand"] = tmp_df["tour_strand"].map(
                lambda x: 1 if x == "+" else -1
            )

            v = tmp_df.eval("strand * matches * tour_strand").sum()

            for chrom2 in first_chrom_to_other_chroms[chrom1]:
                tour = Tour(f"raw_tour/{chrom2}.tour")
                if v < 0:
                    logger.debug(f"Reverse {tour.group}")
                    tour.reverse()
                # hap = tour.group.rsplit("g", 1)
                hap = re.match(self.hap_pattern, tour.group)
                hap = hap.groups() if hap is not None else []

                if len(hap) > 1 and self.hap_aligned:
                    if self.suffix_style == "lowerletter":
                        new_chrom = f"{tmp_res[0]}{ascii_lowercase[int(hap[1]) - 1]}"
                    elif self.suffix_style == "upperletter":
                        new_chrom = f"{tmp_res[0]}{ascii_uppercase[int(hap[1]) - 1]}"
                    else:
                        new_chrom = f"{tmp_res[0]}g{hap[1]}"
                    tour_results[chrom2] = (tmp_res[0], new_chrom, tour)

                    renamed_chrom.append(f"{tmp_res[0]}")
                else:
                    if f"{tmp_res[0]}" not in hap_idx_db:
                        hap_idx_db[tmp_res[0]] = 1

                        renamed_chrom.append(f"{tmp_res[0]}")
                    else:
                        hap_idx_db[tmp_res[0]] += 1
                        renamed_chrom.append(f"{tmp_res[0]}")

                    if self.suffix_style == "lowerletter":
                        new_chrom = f"{tmp_res[0]}{ascii_lowercase[int(hap_idx_db[tmp_res[0]]) - 1]}"
                    elif self.suffix_style == "upperletter":
                        new_chrom = f"{tmp_res[0]}{ascii_uppercase[int(hap_idx_db[tmp_res[0]]) - 1]}"
                    else:
                        new_chrom = f"{tmp_res[0]}g{int(hap_idx_db[tmp_res[0]])}"

                    tour_results[chrom2] = (tmp_res[0], new_chrom, tour)

        renamed_counts = Counter(renamed_chrom)
        with open(f"{self.output_prefix}.rename.list", "w") as out:
            for chrom, (ref_chrom, new_chrom, tour) in tour_results.items():
                if renamed_counts[ref_chrom] == 1:
                    logger.debug(f"Rename {chrom} to {ref_chrom}")
                    tour.save(f"{workdir}/{ref_chrom}.tour")
                    print(f"{chrom}\t{ref_chrom}", file=out)
                else:
                    logger.debug(f"Rename {chrom} to {new_chrom}")
                    tour.save(f"{workdir}/{new_chrom}.tour")
                    print(f"{chrom}\t{new_chrom}", file=out)

        logger.info(
            "Rename done, output the rename list into "
            f"{self.output_prefix}.rename.list"
        )

    def align1(self, paf, first_chrom_to_other_chroms, workdir):
        tours = {chrom: Tour(chrom) for chrom in glob.glob("raw_tour/*.tour")}

        tours = {Path(k).stem: v for k, v in tours.items()}

        tour_results = {}
        renamed_chrom_ref_list = []
        hap_idx_db = {}

        for ref_first_chrom, chrom_list in first_chrom_to_other_chroms.items():
            sub_df = paf[paf["group"] == ref_first_chrom]
            if sub_df.empty:
                for chrom2 in chrom_list:
                    t = tours.get(chrom2, Tour(f"raw_tour/{chrom2}.tour"))
                    tag = f"unrenamed_{chrom2}"
                    tour_results[chrom2] = (tag, tag, t)
                    renamed_chrom_ref_list.append(tag)
                continue

            assign_ref_group = sub_df.groupby("contig2")["matches"].sum().idxmax()
            sub_df = sub_df[sub_df["contig2"] == assign_ref_group]

            anchor_chrom = chrom_list[0]
            anchor_tour = tours.get(anchor_chrom, Tour(f"raw_tour/{anchor_chrom}.tour"))
            orient_map = anchor_tour.to_dict()
            orient_series = pd.Series(orient_map, name="tour_orient")
            orient_series = orient_series.map(lambda x: 1 if x == "+" else -1)

            sub_df = sub_df.assign(tour_strand=sub_df["contig1"].map(orient_series.get))
            w = sub_df["matches"].astype(float)
            strand_val = sub_df["strand"].astype(int)
            tour_val = sub_df["tour_strand"].fillna(0).astype(int)

            val = w * strand_val * tour_val
            score = float(val.sum())
            pos_w = float(w[val > 0].sum())
            neg_w = float(w[val < 0].sum())
            total_w = pos_w + neg_w + 1e-9
            neg_ratio = neg_w / total_w
            pos_ratio = pos_w / total_w
            margin = 0.05

            reverse_flag = (neg_w > pos_w * (1.0 + margin)) or (
                score < 0 and neg_ratio > 0.50
            )

            for chrom2 in chrom_list:
                t = tours.get(chrom2, Tour(f"raw_tour/{chrom2}.tour"))
                if reverse_flag:
                    logger.debug(f"Reverse {t.group} (neg_ratio={neg_ratio:.3f})")
                    t.reverse()

                hap = re.match(self.hap_pattern, t.group)
                hap = hap.groups() if hap is not None else []

                if len(hap) > 1 and self.hap_aligned:
                    if self.suffix_style == "lowerletter":
                        new_chrom = (
                            f"{assign_ref_group}{ascii_lowercase[int(hap[1]) - 1]}"
                        )
                    elif self.suffix_style == "upperletter":
                        new_chrom = (
                            f"{assign_ref_group}{ascii_uppercase[int(hap[1]) - 1]}"
                        )
                    else:
                        new_chrom = f"{assign_ref_group}g{hap[1]}"
                    tour_results[chrom2] = (assign_ref_group, new_chrom, t)
                    renamed_chrom_ref_list.append(f"{assign_ref_group}")
                else:
                    if assign_ref_group not in hap_idx_db:
                        hap_idx_db[assign_ref_group] = 1
                        renamed_chrom_ref_list.append(f"{assign_ref_group}")
                    else:
                        hap_idx_db[assign_ref_group] += 1
                        renamed_chrom_ref_list.append(f"{assign_ref_group}")

                    if self.suffix_style == "lowerletter":
                        new_chrom = f"{assign_ref_group}{ascii_lowercase[hap_idx_db[assign_ref_group] - 1]}"
                    elif self.suffix_style == "upperletter":
                        new_chrom = f"{assign_ref_group}{ascii_uppercase[hap_idx_db[assign_ref_group] - 1]}"
                    else:
                        new_chrom = f"{assign_ref_group}g{hap_idx_db[assign_ref_group]}"
                    tour_results[chrom2] = (assign_ref_group, new_chrom, t)

        renamed_counts = Counter(renamed_chrom_ref_list)
        with open(f"{self.output_prefix}.rename.list", "w") as out:
            for chrom, (ref_chrom, new_chrom, tour) in tour_results.items():
                if renamed_counts[ref_chrom] == 1:
                    logger.debug(f"Rename {chrom} to {ref_chrom}")
                    tour.save(f"{workdir}/{ref_chrom}.tour")
                    print(f"{chrom}\t{ref_chrom}", file=out)
                else:
                    logger.debug(f"Rename {chrom} to {new_chrom}")
                    tour.save(f"{workdir}/{new_chrom}.tour")
                    print(f"{chrom}\t{new_chrom}", file=out)

        logger.info(f"Rename done, output list: {self.output_prefix}.rename.list")

    def align2(self, paf, first_chrom_to_other_chroms, workdir):
        rename_actions = {}
        renamed_chrom_ref_list = []
        hap_idx_db = {}

        def get_orient_map(chrom):
            orient_map = {}
            with open(self.agp, "r") as f:
                for line in f:
                    if line.startswith("#"):
                        continue
                    parts = line.strip().split("\t")
                    if parts[0] == chrom and parts[4] not in ["N", "U"]:
                        orient_map[parts[5]] = parts[8]
            return orient_map

        for ref_first_chrom, chrom_list in first_chrom_to_other_chroms.items():
            sub_df = paf[paf["group"] == ref_first_chrom]
            if sub_df.empty:
                logger.warning(
                    f"No usable reference mapping for scaffold group(s): "
                    f"{', '.join(map(str, chrom_list))}."
                )
                for chrom2 in chrom_list:
                    unmapped_name = (
                        chrom2 if self.preserve_unmapped else f"unrenamed_{chrom2}"
                    )
                    rename_actions[chrom2] = {
                        "new_name": unmapped_name,
                        "ref_chrom": unmapped_name,
                        "reverse": False,
                    }
                    renamed_chrom_ref_list.append(unmapped_name)
                continue

            assign_ref_group = sub_df.groupby("contig2")["matches"].sum().idxmax()
            sub_df = sub_df[sub_df["contig2"] == assign_ref_group]

            anchor_chrom = chrom_list[0]
            orient_map = get_orient_map(anchor_chrom)
            orient_series = pd.Series(orient_map, name="tour_orient")
            orient_series = orient_series.map(lambda x: 1 if x == "+" else -1)

            sub_df = sub_df.assign(tour_strand=sub_df["contig1"].map(orient_series.get))
            w = sub_df["matches"].astype(float)
            strand_val = sub_df["strand"].astype(int)
            tour_val = sub_df["tour_strand"].fillna(0).astype(int)

            val = w * strand_val * tour_val
            score = float(val.sum())
            pos_w = float(w[val > 0].sum())
            neg_w = float(w[val < 0].sum())
            total_w = pos_w + neg_w + 1e-9
            neg_ratio = neg_w / total_w

            margin = 0.05
            reverse_flag = (neg_w > pos_w * (1.0 + margin)) or (
                score < 0 and neg_ratio > 0.50
            )
            for chrom2 in chrom_list:
                action = {"reverse": reverse_flag}

                hap = re.match(self.hap_pattern, chrom2)
                hap = hap.groups() if hap is not None else []

                if len(hap) > 1 and self.hap_aligned:
                    if self.suffix_style == "lowerletter":
                        new_chrom = (
                            f"{assign_ref_group}{ascii_lowercase[int(hap[1]) - 1]}"
                        )
                    elif self.suffix_style == "upperletter":
                        new_chrom = (
                            f"{assign_ref_group}{ascii_uppercase[int(hap[1]) - 1]}"
                        )
                    else:
                        new_chrom = f"{assign_ref_group}g{hap[1]}"
                    action["new_name"] = new_chrom
                    action["ref_chrom"] = assign_ref_group
                    renamed_chrom_ref_list.append(assign_ref_group)
                else:
                    if assign_ref_group not in hap_idx_db:
                        hap_idx_db[assign_ref_group] = 1
                    else:
                        hap_idx_db[assign_ref_group] += 1

                    if self.suffix_style == "lowerletter":
                        new_chrom = f"{assign_ref_group}{ascii_lowercase[hap_idx_db[assign_ref_group] - 1]}"
                    elif self.suffix_style == "upperletter":
                        new_chrom = f"{assign_ref_group}{ascii_uppercase[hap_idx_db[assign_ref_group] - 1]}"
                    else:
                        new_chrom = f"{assign_ref_group}g{hap_idx_db[assign_ref_group]}"
                    action["new_name"] = new_chrom
                    action["ref_chrom"] = assign_ref_group
                    renamed_chrom_ref_list.append(assign_ref_group)

                rename_actions[chrom2] = action

        renamed_counts = Counter(renamed_chrom_ref_list)
        final_actions = {}
        with open(f"{self.output_prefix}.rename.list", "w") as out_rename, open(
            f"{self.output_prefix}.reverse.list", "w"
        ) as out_reverse:
            for chrom, action in rename_actions.items():
                ref_chrom = action["ref_chrom"]
                if renamed_counts[ref_chrom] == 1:
                    final_name = ref_chrom
                else:
                    final_name = action["new_name"]
                effective_name = final_name if self.rename_groups else chrom
                effective_reverse = (
                    action["reverse"] if self.orient_groups else False
                )
                sort_key = ref_chrom if self.order_groups else chrom
                orient = "-" if effective_reverse else "+"

                final_actions[chrom] = {
                    "new_name": effective_name,
                    "reverse": effective_reverse,
                    "sort_key": sort_key,
                }
                logger.debug(
                    f"Reference guidance for {chrom}: name={effective_name}, "
                    f"reference={ref_chrom}, reverse={effective_reverse}"
                )
                print(f"{chrom}\t{effective_name}\t{orient}", file=out_rename)

                if effective_reverse:
                    print(f"{chrom}", file=out_reverse)

        logger.info(f"Rename list output: {self.output_prefix}.rename.list")
        logger.info(f"Reverse list output: {self.output_prefix}.reverse.list")

        self.modify_agp(self.agp, final_actions, self.output)
        logger.info(f"Modified AGP has been written to {self.output}.")

    def run(self):
        start_dir = Path.cwd()
        tmp_dir = Path(self.tmp_dir)
        if not tmp_dir.is_absolute():
            tmp_dir = start_dir / tmp_dir

        if tmp_dir.exists():
            logger.info(f"Working on existing directory: {tmp_dir}")
        else:
            tmp_dir.mkdir(parents=True, exist_ok=True)
            logger.info(f"Working on directory: {tmp_dir}")

        pseudo_agp_generated = False
        try:
            os.chdir(tmp_dir)
            workdir = os.getcwd()

            if not self.agp:
                logger.info("No AGP provided, generating pseudo AGP from input FASTA.")
                self.get_pseudo_agp()
                pseudo_agp_generated = True

            _, first_contigs_db, first_chrom_to_other_chroms = self.get_contigs()
            if not first_contigs_db:
                raise ValueError(
                    f"No scaffold groups could be read from AGP: {self.agp}"
                )

            if (
                Path(self.paf).exists()
                and Path(self.paf).stat().st_size > 0
                and not self.force
            ):
                logger.warning(
                    f"PAF file `{self.paf}` exists, skipped mapping step, "
                    "use --force or --mono-force to rerun mapping."
                )
            else:
                self.global_align()

            ref_align_df = self.read_paf(first_contigs_db)
            ref_align_df = ref_align_df.dropna(subset=["group"])
            if ref_align_df.empty and self.require_mapped_groups:
                raise ValueError(
                    "Reference guidance produced no usable alignments for the "
                    "scaffold groups."
                )

            self.align2(ref_align_df, first_chrom_to_other_chroms, workdir)

            if not self.output.is_file() or self.output.stat().st_size == 0:
                raise ValueError(
                    f"Reference-guided AGP output is missing or empty: {self.output}"
                )
            if not self.disable_output_fasta:
                agp2fasta(
                    self.output,
                    str(self.fasta),
                    f"{self.output_prefix}.fasta",
                )

            if Path(self.first_contig).exists():
                os.remove(self.first_contig)

            if pseudo_agp_generated and self.output.exists():
                os.remove(self.output)
        finally:
            os.chdir(start_dir)


class AllhicOptimize:
    def __init__(
        self,
        clustertable,
        count_re,
        clm,
        ref_guided_paf=None,
        ref_guided_min_mapq=1,
        ref_guided_min_identity=0.90,
        allele_table=None,
        fasta=None,
        corrected=False,
        output="groups.agp",
        disable_output_fasta=False,
        tmp_dir="scaffolding_tmp",
        allhic_path="allhic",
        enable_haplotype_cluster=False,
        keep_temp=False,
        log_dir="logs",
        seed=42,
        npop=100,
        ngen=5000,
        mutpb=0.2,
        logDist=False,
        threads=4,
        inversion_refiner=None,
    ):
        self.clusterfile = str(Path(clustertable).absolute())
        self.clustertable = ClusterTable(clustertable)
        self.inversion_refiner = inversion_refiner

        self.count_re = CountRE(count_re, minRE=1)
        self.clm_file = str(Path(clm).absolute())
        self.ref_guided_paf = (
            Path(ref_guided_paf).absolute() if ref_guided_paf else None
        )
        self.ref_guided_min_mapq = ref_guided_min_mapq
        self.ref_guided_min_identity = ref_guided_min_identity
        self.allele_table = str(Path(allele_table).absolute()) if allele_table else None
        self.fasta = Path(fasta).absolute() if fasta else None
        self.corrected = corrected
        self.output = output
        self.disable_output_fasta = disable_output_fasta
        self.tmp_dir = tmp_dir
        self.enable_haplotype_cluster = enable_haplotype_cluster
        self.delete_temp = False if keep_temp else True
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        self.threads = threads
        self.seed = seed
        self.npop = npop
        self.ngen = ngen
        self.mutpb = mutpb
        self.logDist = logDist

        self.allhic_path = allhic_path
        configure_polars_threads(self.threads)

    @property
    def clm(self):
        # df = pd.read_csv(self.clm_file, sep='\t', header=None, index_col=0)

        df = pl.scan_csv(
            self.clm_file,
            separator="\t",
            has_header=False,
            low_memory=True,
            dtypes={"column_2": pl.datatypes.UInt32},
        )

        return df

    @staticmethod
    def extract_count_re(group, contigs, count_re):
        tmp_df = count_re.data.reindex(contigs)
        tmp_df.dropna(inplace=True, axis=0)
        tmp_df = tmp_df.astype({"RECounts": int, "Length": int})
        tmp_df.to_csv(f"{group}.txt", sep="\t", header=None)

        return f"{group}.txt"

    @staticmethod
    def extract_clm_rust(clm_file, cluster_file, log_dir):
        cmd = ["cphasing-rs", "splitclm", clm_file, cluster_file, "--output-format", "clm"]

        flag = run_cmd(cmd, log=f"../{log_dir}/splitclm.log", out2err=True)

        assert flag == 0, "Failed to execute command, please check log."

    @staticmethod
    def run_allhic_optimize(
        allhic_path, count_re, clm, seed, npop, ngen, mutpb, logDist,
        resume=False,
    ):
        clm = ensure_plain_clm(clm)
        cmd = [
            allhic_path,
            "optimize",
            count_re,
            clm,
            "--seed",
            str(seed),
            "--npop",
            str(npop),
            "--ngen",
            str(ngen),
            "--mutapb",
            str(mutpb),
        ]
        if logDist:
            cmd.append("--logDist")
        if resume:
            cmd.append("--resume")
        flag = run_cmd(cmd, log=os.devnull, out2err=True)
        if flag != 0:
            raise RuntimeError(
                f"ALLHiC optimize failed with exit status {flag} for `{clm}`"
            )
        return count_re.replace(".txt", ".tour")

    @staticmethod
    def resolve_group_clm(clm):
        """Resolve the split CLM/CLMB file produced for one group."""
        path = Path(clm)
        if path.is_file():
            return str(path)

        name = path.name
        for suffix in (".clm.gz", ".clmb", ".clm"):
            if name.endswith(suffix):
                name = name[: -len(suffix)]
                break
        candidates = (
            path.parent / f"{name}.clmb",
            path.parent / f"{name}.clm.gz",
            path.parent / f"{name}.clm",
        )
        resolved = next((candidate for candidate in candidates if candidate.is_file()), None)
        if resolved is None:
            expected = ", ".join(str(candidate) for candidate in candidates)
            raise FileNotFoundError(
                f"Missing split CLM/CLMB for group `{name}`; expected one of: {expected}"
            )
        return str(resolved)

    @staticmethod
    def _run(allhic_path, count_re, clm, workdir, seed, npop, ngen, mutpb,
             logDist, resume=False):
        os.chdir(workdir)

        try:
            contigs = []
            with open(count_re, "r") as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    parts = line.split("\t")
                    if len(parts) >= 1 and parts[0]:
                        contigs.append(parts[0])
            contigs = [c for c in contigs if c]
        except Exception as e:
            contigs = []
            logger.warning(f"Failed to parse count_re file {count_re}: {e}")

        out_tour = count_re.replace(".txt", ".tour")
        if len(contigs) == 1:
            if resume and Path(out_tour).is_file() and Path(out_tour).stat().st_size > 0:
                logger.info(
                    f"Keep reference-guided tour for singleton group ({contigs[0]}): "
                    f"{out_tour}"
                )
                return out_tour
            ctg = contigs[0]
            with open(out_tour, "w") as out:
                out.write(f"{ctg}+\n")
            logger.info(
                f"Skip ALLHiC optimize for singleton group ({ctg}); wrote {out_tour}"
            )
            return out_tour

        clm = AllhicOptimize.resolve_group_clm(clm)
        tmp_res = AllhicOptimize.run_allhic_optimize(
            allhic_path, count_re, clm, seed, npop, ngen, mutpb, logDist,
            resume=resume,
        )

        return tmp_res

    @staticmethod
    def _process_group(args):
        group, contigs, count_re, allhic_path, workdir, seed, npop, ngen, mutpb, logDist, resume = args
        tmp_count_re = AllhicOptimize.extract_count_re(group, contigs, count_re)
        tmp_clm = f"{group}.clm"
        return (allhic_path, tmp_count_re, tmp_clm, workdir, seed, npop, ngen, mutpb, logDist, resume)

    def run(self):
        from ..cli import build

        tmpDir = tempfile.mkdtemp(prefix=self.tmp_dir, dir="./")
        logger.info("Working on temporary directory: {}".format(tmpDir))
        os.chdir(tmpDir)
        workdir = os.getcwd()
        args = []

        groups = list(self.clustertable.data.keys())
        args = []
        # for group in groups:
        #     contigs = self.clustertable.data[group]
        #     args.append((group, contigs, clm))

        # clms = Parallel(n_jobs=min(len(args), self.threads))(delayed(
        #     AllhicOptimize.extract_clm)(i, j, k) for i, j, k in args
        # )
        args = []
        for group in groups:
            contigs = self.clustertable.data[group]
            args.append(
                (
                    group,
                    contigs,
                    self.count_re,
                    self.allhic_path,
                    workdir,
                    self.seed,
                    self.npop,
                    self.ngen,
                    self.mutpb,
                    self.logDist,
                    bool(self.ref_guided_paf),
                )
            )

        with multiprocessing.Pool(processes=min(10, self.threads)) as pool:
            args = pool.map(AllhicOptimize._process_group, args)

        AllhicOptimize.extract_clm_rust(self.clm_file, self.clusterfile, self.log_dir)

        if self.ref_guided_paf:
            RefGuidedScaffolding(
                self.clustertable,
                self.ref_guided_paf,
                output_dir=workdir,
                min_mapq=self.ref_guided_min_mapq,
                min_identity=self.ref_guided_min_identity,
            ).run()

        total_cpu_of_machine = cpu_count()
        if self.threads * 2 > total_cpu_of_machine:
            threads = self.threads // 2
            logger.info(f"Use {threads} threads to run optimize.")
        else:
            threads = self.threads

        logger.info("Running scaffolding in each group ...")
        tour_res = Parallel(n_jobs=min(len(args), threads))(
            delayed(self._run)(*t) for t in args)
        

        os.chdir(workdir)
        if self.inversion_refiner is not None:
            self.inversion_refiner.run(
                tour_res, self.count_re.data["Length"].to_dict(), self.threads
            )

        if self.allele_table and len(tour_res) > 1:
            contig_lengths = self.count_re.data["Length"].to_dict()
            if not self.enable_haplotype_cluster and AlleleTable is _CORE_ALLELE_TABLE:
                hap_align = HaplotypeAlign(
                    self.allele_table, tour_res, workdir, self.threads, contig_lengths
                )
                hap_align.run()
            else:
                at = AlleleTable(
                    self.allele_table, sort=False, fmt="allele2", load_self=True
                )
                if at.data.shape[0] == 0:
                    logger.warning(
                        "Allele table is empty, skipped Haplotype parallel process."
                    )
                else:
                    hap_align = HaplotypeAlign(
                        at, tour_res, workdir, self.threads, contig_lengths
                    )
                    hap_align.run()
                    if self.enable_haplotype_cluster:
                        hap_cluster = HaplotypeCluster(at, tour_res, workdir, self.threads)
                        hap_cluster.run()

        if not self.fasta:
            for file in glob.glob("*.tour"):
                shutil.copy(file, "../")
        else:
            output_fasta = f"{self.output.replace('.agp', '')}.asm.fasta"
            if self.corrected:
                build_args = [str(self.fasta), "-oa", self.output, "--corrected"]
            else:
                build_args = [str(self.fasta), "-oa", self.output]
            if not self.disable_output_fasta:
                build_args.extend(["-o", output_fasta])
            else:
                build_args.append("--only-agp")

            try:
                if self.corrected:
                    build.main(args=build_args, prog_name="build")
                else:
                    build.main(args=build_args, prog_name="build")
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0

                if exit_code != 0:
                    raise e

            shutil.copy(f"{self.output}", "../")
            if Path(output_fasta).exists():
                shutil.copy(output_fasta, "../")
            if self.corrected:
                corrected_output = _corrected_agp_path(self.output)
                if corrected_output.exists():
                    shutil.copy(corrected_output, "../")

        os.chdir("../")
        if self.delete_temp is True:
            shutil.rmtree(tmpDir)
            logger.info("Removed temporary directory.")

        logger.info("Scaffolding done.")


class AllhicReorient:
    def __init__(self, clm, tour):
        self.clm = clm
        self.tour = tour

    def reorient(self):
        pass


class HapHiCSort:
    from cphasing.algorithms.HapHiC_sort import parse_arguments, run

    def __init__(
        self,
        clustertable,
        count_re,
        clm,
        split_contacts,
        ref_guided_paf=None,
        ref_guided_min_mapq=1,
        ref_guided_min_identity=0.90,
        skip_allhic=False,
        allele_table=None,
        fasta=None,
        corrected=False,
        output="groups.agp",
        disable_output_fasta=False,
        tmp_dir="scaffolding_tmp",
        allhic_path="allhic",
        precision_optimizer="allhic",
        enable_haplotype_cluster=False,
        keep_temp=False,
        log_dir="logs",
        seed=42,
        npop=100,
        ngen=5000,
        mutpb=0.2,
        logDist=True,
        threads=4,
        backbone=True,
        inversion_refiner=None,
    ):
        self.clusterfile = str(Path(clustertable).absolute())
        self.clustertable = ClusterTable(clustertable)
        self.inversion_refiner = inversion_refiner
        self.count_re_path = Path(count_re).absolute()
        self.count_re = CountRE(count_re, minRE=1)

        self.clm_file = str(Path(clm).absolute()) if clm else None
        self.split_contacts = Path(split_contacts).absolute()
        self.ref_guided_paf = (
            Path(ref_guided_paf).absolute() if ref_guided_paf else None
        )
        self.ref_guided_min_mapq = ref_guided_min_mapq
        self.ref_guided_min_identity = ref_guided_min_identity
        self.skip_allhic = skip_allhic
        self.allele_table = str(Path(allele_table).absolute()) if allele_table else None
        self.fasta = Path(fasta).absolute() if fasta else None
        self.corrected = corrected
        self.output = output
        self.disable_output_fasta = disable_output_fasta
        self.enable_haplotype_cluster = enable_haplotype_cluster
        self.delete_temp = False if keep_temp else True
        self.tmp_dir = tmp_dir
        self.log_dir = Path(log_dir)
        self.log_dir.mkdir(parents=True, exist_ok=True)
        self.threads = threads

        self.seed = seed
        self.npop = npop
        self.ngen = ngen
        self.mutpb = mutpb
        self.logDist = logDist

        self.log_dir = "logs"
        Path(self.log_dir).mkdir(exist_ok=True)

        self.allhic_path = allhic_path
        self.precision_optimizer = precision_optimizer
        self.backbone = backbone

        configure_polars_threads(self.threads)

    @property
    def clm(self):
        # df = pd.read_csv(self.clm_file, sep='\t', header=None, index_col=0)
        df = pl.scan_csv(
            self.clm_file,
            separator="\t",
            has_header=False,
            low_memory=True,
            dtypes={"column_2": pl.datatypes.UInt32},
        )

        return df

    @staticmethod
    def extract_count_re(group, contigs, count_re):
        tmp_df = count_re.data.reindex(contigs)
        tmp_df.dropna(inplace=True, axis=0)
        tmp_df = tmp_df.astype({"RECounts": int, "Length": int})
        tmp_df.to_csv(f"{group}.txt", sep="\t", header=None)

        return f"{group}.txt"

    @staticmethod
    def extract_clm_rust(clm_file, cluster_file, log_dir):
        cmd = ["cphasing-rs", "splitclm", clm_file, cluster_file, "--output-format", "clm"]

        flag = run_cmd(cmd, log=f"../{log_dir}/splitclm.log", out2err=True)
        assert flag == 0, "Failed to execute command, please check log."

    @staticmethod
    def stage_pre_split_clm(clm_directory, groups, workdir):
        clm_directory = Path(clm_directory)
        workdir = Path(workdir)
        for group in groups:
            candidates = (
                clm_directory / f"{group}.clm",
                clm_directory / f"{group}.clmb",
                clm_directory / f"{group}.clm.gz",
            )
            source = next((path for path in candidates if path.is_file()), None)
            if source is None:
                # Empty legacy placeholder; HapHiC only reaches it when no
                # CLMB was produced for the group.
                (workdir / f"{group}.clm").touch()
            else:
                if source.name.endswith(".clm"):
                    shutil.copyfile(source, workdir / source.name)
                else:
                    ensure_plain_clm(source, workdir / f"{group}.clm")

    @staticmethod
    def extract_clm(group, contigs, clm):
        if len(contigs) > 1:
            contig_pairs = list(permutations(contigs, 2))
            contig_with_orientation_pairs = set(
                f"{pair[0]}{strand1} {pair[1]}{strand2}"
                for pair in contig_pairs
                for strand1, strand2 in [("+", "+"), ("+", "-"), ("-", "+"), ("-", "-")]
            )
            tmp_df = clm.filter(
                pl.col("column_1").is_in(contig_with_orientation_pairs)
            ).collect()

            tmp_df.write_csv(f"{group}.clm", separator="\t", include_header=False)
        else:
            with open(f"{group}.clm", "w") as out:
                pass

        return f"{group}.clm"

    @staticmethod
    def run_haphic_optimize(
        total_count_re,
        split_contacts,
        tmp_dir,
        seed=42,
        npop=100,
        ngen=5000,
        mutpb=0.2,
        logDist=False,
        allhic_path="allhic",
        skip_allhic=False,
        skip_fast_sort=False,
        threads=4,
        log_dir="logs",
        optimizer="allhic",
        backbone=True,
    ):
        script_realpath = os.path.dirname(os.path.realpath(__file__))
        haphic_sort = f"{script_realpath}/HapHiC_sort.py"

        txt = natsorted(glob.glob(f"{tmp_dir}/*.txt"))

        if skip_allhic:
            cmd = [
                "python",
                haphic_sort,
                "--skip_allhic",
                "--mutprob",
                str(mutpb),
                "--seed",
                str(seed),
                "--ngen",
                str(ngen),
                "--npop",
                str(npop),
                "--processes",
                str(threads),
                str(total_count_re),
                str(split_contacts),
                tmp_dir,
            ]
        else:
            optimizer_path = "cphasing-rs" if optimizer == "cphasing" else allhic_path
            cmd = [
                "python",
                haphic_sort,
                "--mutprob",
                str(mutpb),
                "--seed",
                str(seed),
                "--ngen",
                str(ngen),
                "--npop",
                str(npop),
                "--allhic_path",
                optimizer_path,
                "--optimizer",
                optimizer,
                "--processes",
                str(threads),
                str(total_count_re),
                str(split_contacts),
                tmp_dir,
            ]

        if logDist:
            cmd.append("--logDist")
        if skip_fast_sort:
            cmd.append("--skip_fast_sort")
        if optimizer == "cphasing" and not backbone:
            cmd.append("--no-backbone")
        cmd.extend(txt)
        with open("HapHiC_sort.cmd.sh", "w") as out:
            print("#!/usr/bin/bash", file=out)
            out.write(command_script_preamble())
            print(" ".join(cmd), file=out)

        log_path = f"../{log_dir}/HapHiC_sort.log"
        flag = run_cmd(cmd, log=log_path, out2err=True)
        if flag != 0:
            raise RuntimeError(
                f"HapHiC sorting failed with exit status {flag}; "
                f"check {log_path}."
            )

    @staticmethod
    def _run(
        total_count_re,
        split_contacts,
        workdir,
        skip_allhic=True,
        skip_fast_sort=False,
        seed=42,
        npop=100,
        ngen=5000,
        mutpb=0.2,
        logDist=False,
        allhic_path="allhic",
        threads=4,
        log_dir="logs",
        optimizer="allhic",
        backbone=True,
    ):
        HapHiCSort.run_haphic_optimize(
            total_count_re,
            split_contacts,
            workdir,
            seed=seed,
            npop=npop,
            ngen=ngen,
            mutpb=mutpb,
            logDist=logDist,
            allhic_path=allhic_path,
            skip_allhic=skip_allhic,
            skip_fast_sort=skip_fast_sort,
            threads=threads,
            log_dir=log_dir,
            optimizer=optimizer,
            backbone=backbone,
        )

    @staticmethod
    def _process_group(args):
        group, contigs, count_re, allhic_path, workdir = args
        tmp_count_re = HapHiCSort.extract_count_re(group, contigs, count_re)
        tmp_clm = f"{group}.clm"

        return (allhic_path, tmp_count_re, tmp_clm, workdir)

    def run(self):
        from ..cli import build

        tmpDir = tempfile.mkdtemp(prefix=self.tmp_dir, dir="./")
        logger.info("Working on temporary directory: {}".format(tmpDir))
        os.chdir(tmpDir)
        workdir = os.getcwd()

        args = []
        for group in self.clustertable.data.keys():
            contigs = self.clustertable.data[group]
            args.append((group, contigs, self.count_re, self.allhic_path, workdir))

        with multiprocessing.Pool(processes=min(4, self.threads)) as pool:
            pool.map(HapHiCSort._process_group, args)

        if self.skip_allhic:
            logger.info("The scaffolding method is `fast`. Skipped clm splitting step.")
        elif self.precision_optimizer == "cphasing":
            CPhasingOptimize.prepare_clmb(
                "cphasing-rs",
                self.clm_file,
                self.clusterfile,
                Path("..") / self.log_dir,
            )
        elif Path(self.clm_file).is_dir():
            HapHiCSort.stage_pre_split_clm(
                self.clm_file, self.clustertable.data, workdir
            )
        else:
            HapHiCSort.extract_clm_rust(self.clm_file, self.clusterfile, self.log_dir)

        if self.ref_guided_paf:
            RefGuidedScaffolding(
                self.clustertable,
                self.ref_guided_paf,
                output_dir=workdir,
                min_mapq=self.ref_guided_min_mapq,
                min_identity=self.ref_guided_min_identity,
            ).run()

        total_cpu_of_machine = cpu_count()
        if self.threads * 2 > total_cpu_of_machine:
            threads = total_cpu_of_machine // 2
            logger.info(f"Use {threads} threads to run optimize.")
        else:
            threads = self.threads
        if not (self.ref_guided_paf and self.skip_allhic):
            HapHiCSort._run(
                self.count_re_path,
                self.split_contacts,
                "./",
                seed=self.seed,
                npop=self.npop,
                ngen=self.ngen,
                mutpb=self.mutpb,
                logDist=self.logDist,
                allhic_path=self.allhic_path,
                optimizer=self.precision_optimizer,
                skip_allhic=self.skip_allhic,
                skip_fast_sort=bool(self.ref_guided_paf),
                threads=threads,
                log_dir=self.log_dir,
                backbone=self.backbone,
            )

        os.chdir(workdir)

        tour_res = natsorted(glob.glob("./*.tour"))

        if len(tour_res) == 0:
            logger.warning("Failed to run HapHiC sort, please check log file in logs.")
            sys.exit(-1)

        if self.inversion_refiner is not None:
            self.inversion_refiner.run(
                tour_res, self.count_re.data["Length"].to_dict(), self.threads
            )

        if self.allele_table and len(tour_res) >= 2:
            contig_lengths = self.count_re.data["Length"].to_dict()
            if not self.enable_haplotype_cluster and AlleleTable is _CORE_ALLELE_TABLE:
                hap_align = HaplotypeAlign(
                    self.allele_table, tour_res, workdir, self.threads, contig_lengths
                )
                hap_align.run()
            else:
                at = AlleleTable(
                    self.allele_table, sort=False, fmt="allele2", load_self=True
                )
                if at.data.shape[0] == 0:
                    logger.warning(
                        "Allele table is empty, skipped Haplotype parallel process."
                    )
                else:
                    hap_align = HaplotypeAlign(
                        at, tour_res, workdir, self.threads, contig_lengths
                    )
                    hap_align.run()

                    if self.enable_haplotype_cluster:
                        hap_cluster = HaplotypeCluster(at, tour_res, workdir, self.threads)
                        hap_cluster.run()

        output_fasta = f"{self.output.replace('.agp', '')}.asm.fasta"
        if not self.fasta:
            for file in glob.glob("*.tour"):
                shutil.copy(file, "../")
        else:
            if self.corrected:
                build_args = [str(self.fasta), "-oa", self.output, "--corrected"]
            else:
                build_args = [str(self.fasta), "-oa", self.output]
            if not self.disable_output_fasta:
                build_args.extend(["-o", output_fasta])
            else:
                build_args.append("--only-agp")

            try:
                if self.corrected:
                    build.main(args=build_args, prog_name="build")
                else:
                    build.main(args=build_args, prog_name="build")
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0

                if exit_code != 0:
                    raise e

            # os.system(f"cp {self.output} ../")
            shutil.copy(self.output, "../")
            if Path(output_fasta).exists():
                shutil.copy(output_fasta, "../")
            if self.corrected:
                corrected_output = _corrected_agp_path(self.output)
                if corrected_output.exists():
                    shutil.copy(corrected_output, "../")

        os.chdir("../")

        if self.delete_temp:
            shutil.rmtree(tmpDir)
            logger.info("Removed temporary directory.")

        logger.info("Scaffolding done.")


class CPhasingOptimize:
    MAX_OPTIMIZE_WORKERS = 10
    PRIORITY_OPTIMIZE_WIDTHS = (4, 2, 2)

    def __init__(
        self,
        clustertable,
        count_re,
        clm,
        ref_guided_paf=None,
        ref_guided_min_mapq=1,
        ref_guided_min_identity=0.90,
        allele_table=None,
        fasta=None,
        corrected=False,
        output="groups.agp",
        disable_output_fasta=False,
        tmp_dir="scaffolding_tmp",
        enable_haplotype_cluster=False,
        keep_temp=False,
        log_dir="logs",
        cphasing_path="cphasing-rs",
        seed=42,
        npop=100,
        ngen=5000,
        mutpb=0.2,
        logDist=False,
        threads=4,
        backbone=True,
        split_contacts=None,
        initializer=None,
        skip_ga=False,
        inversion_refiner=None,
    ):
        self.clusterfile = str(Path(clustertable).absolute())
        self.clustertable = ClusterTable(clustertable)
        self.inversion_refiner = inversion_refiner

        self.count_re = CountRE(count_re, minRE=1)
        self.clm_file = Path(clm).absolute()
        self.ref_guided_paf = (
            Path(ref_guided_paf).absolute() if ref_guided_paf else None
        )
        self.ref_guided_min_mapq = ref_guided_min_mapq
        self.ref_guided_min_identity = ref_guided_min_identity
        self.allele_table = str(Path(allele_table).absolute()) if allele_table else None
        self.fasta = Path(fasta).absolute() if fasta else None
        self.corrected = corrected
        self.output = output
        self.disable_output_fasta = disable_output_fasta
        self.tmp_dir = tmp_dir
        self.enable_haplotype_cluster = enable_haplotype_cluster
        self.delete_temp = False if keep_temp else True
        self.log_dir = Path(log_dir).absolute()
        self.log_dir.mkdir(parents=True, exist_ok=True)
        self.threads = threads
        self.seed = seed
        self.npop = npop
        self.ngen = ngen
        self.mutpb = mutpb
        self.logDist = logDist
        self.backbone = backbone
        self.split_contacts = (
            Path(split_contacts).absolute() if split_contacts else None
        )
        self.initializer = initializer
        self.skip_ga = skip_ga

        self.cphasing_path = cphasing_path
        configure_polars_threads(self.threads)

    @staticmethod
    def extract_count_re(group, contigs, count_re):
        tmp_df = count_re.data.reindex(contigs)
        tmp_df.dropna(inplace=True, axis=0)
        tmp_df = tmp_df.astype({"RECounts": int, "Length": int})
        tmp_df.to_csv(f"{group}.txt", sep="\t", header=None)

        return f"{group}.txt"

    @staticmethod
    def prepare_clmb(cphasing_path, clm_file, cluster_file, log_dir):
        """Stage per-group CLMB files required by the Rust optimizer."""
        clm_file = Path(clm_file)
        if clm_file.is_dir():
            groups = ClusterTable(cluster_file).data
            for group in groups:
                source = clm_file / f"{group}.clmb"
                if not source.is_file():
                    raise FileNotFoundError(
                        f"Missing pre-split CLMB for group `{group}`: {source}"
                    )
                shutil.copyfile(source, Path.cwd() / source.name)
            return

        source_clmb = clm_file
        if clm_file.suffix.lower() != ".clmb":
            source_clmb = Path.cwd() / "contacts.clmb"
            cmd = [
                cphasing_path,
                "clm",
                "convert",
                str(clm_file),
                "--output",
                str(source_clmb),
            ]
            log_path = Path(log_dir) / "clm-convert.log"
            flag = run_cmd(cmd, log=log_path, out2err=True)
            if flag != 0:
                raise RuntimeError(
                    f"CLM-to-CLMB conversion failed with exit status {flag}; "
                    f"check {log_path}."
                )

        cmd = [cphasing_path, "splitclm", str(source_clmb), str(cluster_file)]
        log_path = Path(log_dir) / "splitclm.log"
        flag = run_cmd(cmd, log=log_path, out2err=True)
        if flag != 0:
            raise RuntimeError(
                f"CLMB splitting failed with exit status {flag}; check {log_path}."
            )

    @staticmethod
    def prepare_split_contacts(
        cphasing_path, split_contacts, cluster_file, log_dir
    ):
        """Stage per-group half-contig contacts for endpoint initializers."""
        if split_contacts is None:
            return
        split_contacts = Path(split_contacts)
        groups = ClusterTable(cluster_file).data
        if split_contacts.is_dir():
            for group in groups:
                source = split_contacts / f"{group}.split.contacts.gz"
                if not source.is_file():
                    raise FileNotFoundError(
                        f"Missing split contacts for group `{group}`: {source}"
                    )
                shutil.copyfile(source, Path.cwd() / source.name)
            return

        cmd = [
            cphasing_path,
            "splitcontacts",
            str(split_contacts),
            str(cluster_file),
        ]
        log_path = Path(log_dir) / "splitcontacts.log"
        flag = run_cmd(cmd, log=log_path, out2err=True)
        if flag != 0:
            raise RuntimeError(
                "Split-contact partitioning failed with exit status "
                f"{flag}; check {log_path}."
            )

    @staticmethod
    def run_cphasing_optimize(
        cphasing_path,
        count_re,
        clmb,
        seed,
        npop,
        ngen,
        mutpb,
        logDist,
        threads,
        log_dir,
        resume=False,
        backbone=True,
        split_contacts=None,
        initializer=None,
        skip_ga=False,
    ):
        cmd = [
            cphasing_path,
            "optimize",
            count_re,
            clmb,
            "--seed",
            str(seed),
            "--npop",
            str(npop),
            "--ngen",
            str(ngen),
            "--mutapb",
            str(mutpb),
            "--threads",
            str(max(1, threads)),
        ]
        if logDist:
            cmd.append("--logDist")
        if resume:
            cmd.append("--resume")
        if not backbone:
            cmd.append("--no-backbone")
        if split_contacts is not None:
            cmd.extend(["--split-contacts", str(split_contacts)])
        if initializer is not None:
            cmd.extend(["--initializer", initializer])
        if skip_ga:
            cmd.append("--skipGA")
        log_path = Path(log_dir) / f"{Path(count_re).stem}.optimize.log"
        flag = run_cmd(cmd, log=log_path, out2err=True, log_command=False)
        if flag != 0:
            raise RuntimeError(
                f"CPhasing optimize failed with exit status {flag}; check {log_path}."
            )
        return count_re.replace(".txt", ".tour")

    @staticmethod
    def _run(
        cphasing_path,
        count_re,
        clmb,
        workdir,
        seed,
        npop,
        ngen,
        mutpb,
        logDist,
        threads,
        log_dir,
        resume=False,
        backbone=True,
        split_contacts=None,
        initializer=None,
        skip_ga=False,
    ):
        os.chdir(workdir)

        contigs = []
        with open(count_re) as stream:
            for line in stream:
                fields = line.split()
                if fields:
                    contigs.append(fields[0])

        out_tour = count_re.replace(".txt", ".tour")
        if len(contigs) == 1:
            if resume and Path(out_tour).is_file() and Path(out_tour).stat().st_size:
                logger.info(
                    "Keep reference-guided tour for singleton group (%s): %s",
                    contigs[0],
                    out_tour,
                )
                return out_tour
            Path(out_tour).write_text(f"{contigs[0]}+\n")
            return out_tour

        tmp_res = CPhasingOptimize.run_cphasing_optimize(
            cphasing_path,
            count_re,
            clmb,
            seed,
            npop,
            ngen,
            mutpb,
            logDist,
            threads,
            log_dir,
            resume=resume,
            backbone=backbone,
            split_contacts=split_contacts,
            initializer=initializer,
            skip_ga=skip_ga,
        )

        return tmp_res

    @staticmethod
    def _process_group(args):
        (
            group,
            contigs,
            count_re,
            cphasing_path,
            workdir,
            seed,
            npop,
            ngen,
            mutpb,
            logDist,
            threads,
            log_dir,
            resume,
            backbone,
            split_contacts,
            initializer,
            skip_ga,
        ) = args
        tmp_count_re = CPhasingOptimize.extract_count_re(group, contigs, count_re)
        tmp_clmb = f"{group}.clmb"
        return (
            cphasing_path,
            tmp_count_re,
            tmp_clmb,
            workdir,
            seed,
            npop,
            ngen,
            mutpb,
            logDist,
            threads,
            log_dir,
            resume,
            backbone,
            split_contacts,
            initializer,
            skip_ga,
        )

    @staticmethod
    def _worker_layout(group_count, thread_budget):
        """Return optimize worker count and threads assigned to each worker."""
        if group_count < 1:
            raise ValueError("group_count must be positive")
        thread_budget = max(1, thread_budget)
        worker_count = min(
            group_count,
            thread_budget,
            CPhasingOptimize.MAX_OPTIMIZE_WORKERS,
        )
        return worker_count, max(1, thread_budget // worker_count)

    @staticmethod
    def _group_schedule_order(group_sizes):
        """Return stable largest-group-first indices for optimize submission."""
        return sorted(range(len(group_sizes)), key=lambda index: -group_sizes[index])

    @staticmethod
    def _group_thread_widths(group_sizes, thread_budget):
        """Assign wider optimize jobs to the largest scaffold groups.

        With a ten-thread budget, the initial preferred layout is 4:2:2:1:1.
        Larger budgets retain the historical per-worker capacity for the tail,
        while singleton groups always use one token because they skip optimize.
        """
        if not group_sizes:
            raise ValueError("group_sizes must not be empty")
        thread_budget = max(1, thread_budget)
        worker_count, baseline_width = CPhasingOptimize._worker_layout(
            len(group_sizes), thread_budget
        )
        schedule_order = CPhasingOptimize._group_schedule_order(group_sizes)
        widths = [1] * len(group_sizes)

        for rank, index in enumerate(schedule_order):
            if group_sizes[index] <= 1:
                continue
            if rank < len(CPhasingOptimize.PRIORITY_OPTIMIZE_WIDTHS):
                preferred_width = CPhasingOptimize.PRIORITY_OPTIMIZE_WIDTHS[rank]
                if thread_budget > 15:
                    preferred_width = max(preferred_width, baseline_width)
                widths[index] = min(thread_budget, preferred_width)
            elif thread_budget > 15:
                widths[index] = baseline_width

        active_indices = schedule_order[:worker_count]
        active_width = sum(widths[index] for index in active_indices)
        if active_width < thread_budget:
            expandable = [
                index for index in active_indices if group_sizes[index] > 1
            ]
            for offset in range(thread_budget - active_width):
                if not expandable:
                    break
                widths[expandable[offset % len(expandable)]] += 1

        return widths

    @staticmethod
    def _take_runnable(pending, task_threads, free_threads, free_workers):
        """Take fitting jobs in priority order without blocking smaller jobs."""
        selected = []
        remaining = []
        for index in pending:
            width = max(1, task_threads[index])
            if len(selected) < free_workers and width <= free_threads:
                selected.append(index)
                free_threads -= width
            else:
                remaining.append(index)
        return selected, remaining, free_threads

    @staticmethod
    def _run_optimize_schedule(
        args, schedule_order, thread_budget, worker_count
    ):
        """Run optimize jobs under a dynamically released thread-token budget."""
        task_threads = [max(1, int(task_args[9])) for task_args in args]
        pending = list(schedule_order)
        running = {}
        results = {}
        free_threads = max(1, thread_budget)

        with ProcessPoolExecutor(max_workers=worker_count) as executor:
            while pending or running:
                selected, pending, free_threads = (
                    CPhasingOptimize._take_runnable(
                        pending,
                        task_threads,
                        free_threads,
                        worker_count - len(running),
                    )
                )
                for index in selected:
                    width = max(1, task_threads[index])
                    future = executor.submit(CPhasingOptimize._run, *args[index])
                    running[future] = (index, width)
                    logger.debug(
                        "Started optimize group index %d with %d threads "
                        "(%d thread tokens free).",
                        index,
                        width,
                        free_threads,
                    )

                if not running:
                    raise RuntimeError(
                        "No optimize group fits the available thread budget."
                    )

                done, _ = wait(running, return_when=FIRST_COMPLETED)
                for future in done:
                    index, width = running.pop(future)
                    results[index] = future.result()
                    free_threads += width
                    logger.debug(
                        "Finished optimize group index %d; released %d thread "
                        "tokens (%d free).",
                        index,
                        width,
                        free_threads,
                    )

        return [results[index] for index in range(len(args))]

    def run(self):
        from ..cli import build

        tmpDir = tempfile.mkdtemp(prefix=self.tmp_dir, dir="./")
        logger.info("Working on temporary directory: {}".format(tmpDir))
        os.chdir(tmpDir)
        workdir = os.getcwd()
        groups = list(self.clustertable.data.keys())
        if not groups:
            raise ValueError("The cluster table contains no scaffold groups.")

        total_cpu_of_machine = cpu_count()
        if self.threads * 2 > total_cpu_of_machine:
            threads = max(1, self.threads // 2)
            logger.info(f"Use {threads} threads to run optimize.")
        else:
            threads = max(1, self.threads)
        group_sizes = [len(self.clustertable.data[group]) for group in groups]
        worker_count, _ = self._worker_layout(len(groups), threads)
        group_threads = self._group_thread_widths(group_sizes, threads)
        schedule_order = self._group_schedule_order(group_sizes)
        initial_indices, _, _ = self._take_runnable(
            schedule_order,
            group_threads,
            threads,
            worker_count,
        )
        logger.info(
            "Run optimize with a %d-thread dynamic budget and up to %d workers; "
            "initial worker widths: %s.",
            threads,
            worker_count,
            ":".join(str(group_threads[index]) for index in initial_indices),
        )

        args = []
        for index, group in enumerate(groups):
            contigs = self.clustertable.data[group]
            args.append(
                (
                    group,
                    contigs,
                    self.count_re,
                    self.cphasing_path,
                    workdir,
                    self.seed,
                    self.npop,
                    self.ngen,
                    self.mutpb,
                    self.logDist,
                    group_threads[index],
                    self.log_dir,
                    bool(self.ref_guided_paf),
                    self.backbone,
                    (
                        f"{group}.split.contacts.gz"
                        if self.split_contacts is not None
                        else None
                    ),
                    self.initializer,
                    self.skip_ga,
                )
            )

        with multiprocessing.Pool(processes=worker_count) as pool:
            args = pool.map(CPhasingOptimize._process_group, args)

        CPhasingOptimize.prepare_clmb(
            self.cphasing_path,
            self.clm_file,
            self.clusterfile,
            self.log_dir,
        )
        CPhasingOptimize.prepare_split_contacts(
            self.cphasing_path,
            self.split_contacts,
            self.clusterfile,
            self.log_dir,
        )

        if self.ref_guided_paf:
            RefGuidedScaffolding(
                self.clustertable,
                self.ref_guided_paf,
                output_dir=workdir,
                min_mapq=self.ref_guided_min_mapq,
                min_identity=self.ref_guided_min_identity,
            ).run()

        logger.info("Running scaffolding in each group ...")
        logger.debug(
            "Schedule optimize groups by descending contig count: %s",
            ", ".join(
                f"{groups[index]}={group_sizes[index]}(t{group_threads[index]})"
                for index in schedule_order
            ),
        )
        tour_res = self._run_optimize_schedule(
            args,
            schedule_order,
            threads,
            worker_count,
        )

        os.chdir(workdir)
        if self.inversion_refiner is not None:
            self.inversion_refiner.run(
                tour_res, self.count_re.data["Length"].to_dict(), self.threads
            )

        if self.allele_table and len(tour_res) > 1:
            contig_lengths = self.count_re.data["Length"].to_dict()
            if not self.enable_haplotype_cluster and AlleleTable is _CORE_ALLELE_TABLE:
                hap_align = HaplotypeAlign(
                    self.allele_table, tour_res, workdir, self.threads, contig_lengths
                )
                hap_align.run()
            else:
                at = AlleleTable(
                    self.allele_table, sort=False, fmt="allele2", load_self=True
                )
                if at.data.shape[0] == 0:
                    logger.warning(
                        "Allele table is empty, skipped Haplotype parallel process."
                    )
                else:
                    hap_align = HaplotypeAlign(
                        at, tour_res, workdir, self.threads, contig_lengths
                    )
                    hap_align.run()
                    if self.enable_haplotype_cluster:
                        hap_cluster = HaplotypeCluster(at, tour_res, workdir, self.threads)
                        hap_cluster.run()

        if not self.fasta:
            for file in glob.glob("*.tour"):
                shutil.copy(file, "../")
        else:
            output_fasta = f"{self.output.replace('.agp', '')}.asm.fasta"
            if self.corrected:
                build_args = [str(self.fasta), "-oa", self.output, "--corrected"]
            else:
                build_args = [str(self.fasta), "-oa", self.output]
            if not self.disable_output_fasta:
                build_args.extend(["-o", output_fasta])
            else:
                build_args.append("--only-agp")

            try:
                if self.corrected:
                    build.main(args=build_args, prog_name="build")
                else:
                    build.main(args=build_args, prog_name="build")
            except SystemExit as e:
                exc_info = sys.exc_info()
                exit_code = e.code
                if exit_code is None:
                    exit_code = 0

                if exit_code != 0:
                    raise e

            shutil.copy(f"{self.output}", "../")
            if Path(output_fasta).exists():
                shutil.copy(output_fasta, "../")
            if self.corrected:
                corrected_output = _corrected_agp_path(self.output)
                if corrected_output.exists():
                    shutil.copy(corrected_output, "../")

        os.chdir("../")
        if self.delete_temp is True:
            shutil.rmtree(tmpDir)
            logger.info("Removed temporary directory.")

        logger.info("Scaffolding done.")


##Deprecated
class OldOptimize0:
    def __init__(self, contigs, clm, threads=10):
        self.contigs = natsorted(contigs)
        self.contig_idx = dict(zip(self.contigs, range(len(self.contigs))))

        self.clm = clm

        self.data = self.parse()

    def parse(self):
        df = self.clm.dk_df

        res = dict(zip(df.to_dict("split")["index"], df.to_dict("split")["data"]))

        return res

    def filter(self, as_idx=False):
        """
        only retain the max score in different orientation pairs

        """
        score_res = {}
        orientation_res = {}
        for pair in self.data:
            scores = self.data[pair]
            max_index = np.argmax(scores)
            max_score = scores[max_index]
            if max_score == 0:
                continue

            score_res[pair] = max_score
            orientation_res[pair] = max_index

        graph_df = pd.DataFrame(score_res, index=["weight"]).T
        graph_df = graph_df.reset_index()
        graph_df.columns = ["source", "target", "weight"]

        if as_idx:
            graph_df["source"] = graph_df["source"].map(self.contig_idx.get)
            graph_df["target"] = graph_df["target"].map(self.contig_idx.get)
            graph_df = graph_df.dropna()
            graph_df["source"] = graph_df["source"].astype("int")
            graph_df["target"] = graph_df["target"].astype("int")

        return graph_df, orientation_res

    def save(self, output):
        """
        save the score data.

        Params:
        --------
        output: str

        Examples:
        --------
        >>> so2.save("out.score.txt")

        """
        with open(output, "w") as out:
            for pair in self.data:
                for i, s in enumerate(self.data[pair]):
                    _pair = list(zip(pair, self.orientations[i]))
                    _pair = list(map(lambda x: "".join(x), _pair))
                    print(f"{_pair[0]} {_pair[1]}\t{s:f}", file=out)
        logger.info(f"Successful output the score of contig pairs into {output}")

    def graph(self):
        """
        construct a graph
        """
        graph_df, orientation_res = self.filter(as_idx=True)
        # graph_df['weight'] = 1 / graph_df['weight']
        import igraph as ig
        G = ig.Graph.DataFrame(graph_df, directed=False)

        return G

    def _dfs(self, start):
        pass

    def dfs(self):
        pass

    def minimum_spanning_tree(self):
        pass


class OldOptimize:
    orientations = ["++", "+-", "-+", "--"]

    def __init__(self, contigs, clm, threads=10):
        self.contigs = natsorted(contigs)
        self.contig_idx = dict(zip(self.contigs, range(len(self.contigs))))

        self.clm = clm

        self.data = self.parse()

    def parse(self):
        df = self.clm.dk_df

        res = dict(zip(df.to_dict("split")["index"], df.to_dict("split")["data"]))

        return res

    def filter(self, as_idx=False):
        """
        only retain the max score in different orientation pairs

        """
        score_res = {}
        orientation_res = {}
        for pair in self.data:
            scores = self.data[pair]
            max_index = np.argmax(scores)
            max_score = scores[max_index]
            if max_score == 0:
                continue

            score_res[pair] = max_score
            orientation_res[pair] = max_index

        graph_df = pd.DataFrame(score_res, index=["weight"]).T
        graph_df = graph_df.reset_index()
        graph_df.columns = ["source", "target", "weight"]

        if as_idx:
            graph_df["source"] = graph_df["source"].map(self.contig_idx.get)
            graph_df["target"] = graph_df["target"].map(self.contig_idx.get)
            graph_df = graph_df.dropna()
            graph_df["source"] = graph_df["source"].astype("int")
            graph_df["target"] = graph_df["target"].astype("int")

        return graph_df, orientation_res

    def save(self, output):
        """
        save the score data.

        Params:
        --------
        output: str

        Examples:
        --------
        >>> so2.save("out.score.txt")

        """
        with open(output, "w") as out:
            for pair in self.data:
                for i, s in enumerate(self.data[pair]):
                    _pair = list(zip(pair, self.orientations[i]))
                    _pair = list(map(lambda x: "".join(x), _pair))
                    print(f"{_pair[0]} {_pair[1]}\t{s:f}", file=out)
        logger.info(f"Successful output the score of contig pairs into {output}")

    def graph(self):
        """
        construct a graph
        """
        graph_df, orientation_res = self.filter(as_idx=True)
        # graph_df['weight'] = 1 / graph_df['weight']
        import igraph as ig
        G = ig.Graph.DataFrame(graph_df, directed=False)

        return G

    def _dfs(self, start):
        pass

    def dfs(self):
        pass

    def minimum_spanning_tree(self):
        mst_tree = self.G.spanning_tree()


class SimpleOptimize:
    """ """

    orientations = ["++", "+-", "-+", "--"]

    def __init__(self, contigs, cool, threads=10):
        self.cool = cool
        self.contigs = sorted(contigs, key=lambda x: self.cool.chromnames.index(x))
        self.contig_idx = dict(zip(self.contigs, range(len(self.contigs))))

        self.matrix = cool.matrix(balance=False, sparse=True)

        self.threads = threads

        self.data = self.parse()

    @staticmethod
    def _parse(matrix, pair):
        """
        single pair parser
        """
        res = []
        contig1, contig2 = pair
        sub_matrix = matrix.fetch(contig1, contig2)
        if sub_matrix.getnnz() == 0:
            return

        sub_matrix = sub_matrix.tocsr()
        l1, l2 = sub_matrix.shape
        d1 = float(int(np.ceil(l1 / 2)))
        d2 = float(int(np.ceil(l2 / 2)))

        k = l2 - l1 if l1 < l2 else 0

        ## contig+ contig+
        c = tril(sub_matrix[d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}+ {contig2}+\t{s}")

        ## contig+ contig-
        c = tril(sub_matrix[:, ::-1][d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}+ {contig2}-\t{s}")

        ## contig- contig+
        c = tril(sub_matrix[::-1, :][d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}- {contig2}+\t{s}")

        ##contig- contig-
        c = tril(sub_matrix[::-1, ::-1][d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}- {contig2}-\t{s}")

        return pair, res

    def parse(self):
        """
        calculate the score between different contig pairs

        |------||--------|
        """

        res = defaultdict(list)

        args = []
        for pair in combinations(self.contigs, 2):
            args.append((self.matrix, pair))

        res = Parallel(n_jobs=self.threads)(
            delayed(SimpleOptimize._parse)(i, j) for i, j in args
        )

        ## remove None value
        res = dict(filter(lambda x: x is not None, res))

        return res

    def filter(self, as_idx=False):
        """
        only retain the max score in different orientation pairs

        """
        score_res = {}
        orientation_res = {}
        for pair in self.data:
            scores = self.data[pair]
            max_index = np.argmax(scores)
            max_score = scores[max_index]
            if max_score == 0:
                continue

            score_res[pair] = max_score
            orientation_res[pair] = max_index

        graph_df = pd.DataFrame(score_res, index=["weight"]).T
        graph_df = graph_df.reset_index()
        graph_df.columns = ["source", "target", "weight"]

        if as_idx:
            graph_df["source"] = graph_df["source"].map(self.contig_idx.get)
            graph_df["target"] = graph_df["target"].map(self.contig_idx.get)

        return graph_df, orientation_res

    def save(self, output):
        """
        save the score data.

        Params:
        --------
        output: str

        Examples:
        --------
        >>> so2.save("out.score.txt")

        """
        with open(output, "w") as out:
            for pair in self.data:
                for i, s in enumerate(self.data[pair]):
                    _pair = list(zip(pair, self.orientations[i]))
                    _pair = list(map(lambda x: "".join(x), _pair))
                    print(f"{_pair[0]} {_pair[1]}\t{s}", file=out)
        logger.info(f"Successful output the score of contig pairs into {output}")

    def graph(self):
        """
        construct a graph
        """
        graph_df, orientation_res = self.filter(as_idx=True)
        # graph_df['weight'] = 1 / graph_df['weight']
        import igraph as ig
        G = ig.Graph.DataFrame(graph_df, directed=False)

        return G

    def _dfs(self, start):
        pass

    def dfs(self):
        pass

    def minimum_spanning_tree(self):
        pass


##Deprecated
class SimpleOptimize2:
    """ """

    orientations = ["++", "+-", "-+", "--"]

    def __init__(self, contigs, cool, method="so", threads=10):
        self.cool = cool
        self.contigs = (
            contigs  # sorted(contigs, key=lambda x: self.cool.chromnames.index(x))
        )
        self.contig_idx = dict(zip(self.contigs, range(len(self.contigs))))
        self.idx_to_contig = dict(zip(range(len(self.contigs)), self.contigs))

        self.matrix = cool.matrix(balance=False, sparse=True)

        self.method = method
        self.threads = threads

        self.data = self.parse()
        self.score_df, self.orientation_res = self.filter(mode="score")

    @staticmethod
    def _parse_by_so(matrix, pair):
        """
        single pair parser
        """
        res = []
        contig1, contig2 = pair
        sub_matrix = matrix.fetch(contig1, contig2)
        if sub_matrix.getnnz() == 0:
            return
        sub_matrix = sub_matrix.tocsr()
        l1, l2 = sub_matrix.shape
        d1 = int(np.ceil(l1 / 2))
        d2 = int(np.ceil(l2 / 2))

        k = l2 - l1 if l1 < l2 else 0

        ## contig+ contig+
        c = tril(sub_matrix[d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}+ {contig2}+\t{s}")

        ## contig+ contig-
        c = tril(sub_matrix[:, ::-1][d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}+ {contig2}-\t{s}")

        ## contig- contig+
        c = tril(sub_matrix[::-1, :][d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}- {contig2}+\t{s}")

        ##contig- contig-
        c = tril(sub_matrix[::-1, ::-1][d1:, :d2], k).sum()
        s = c / (d1 * d2)
        res.append(s)
        # print(f"{contig1}- {contig2}-\t{s}")

        return pair, res

    @staticmethod
    def _parse_by_so2(matrix, pair):
        """
        single pair parser
        """
        res = []
        contig1, contig2 = pair
        sub_matrix = matrix.fetch(contig1, contig2)
        if sub_matrix.getnnz() == 0:
            return
        sub_matrix = sub_matrix.tocsr()
        l1, l2 = sub_matrix.shape
        d1 = int(np.ceil(l1 / 2))
        d2 = int(np.ceil(l2 / 2))

        d_matrix = np.zeros((l1, l2))
        for i in range(l1):
            for j in range(l2):
                d_matrix[i, j] = i + j + 1
        d_matrix = d_matrix[::-1]

        ## contig+ contig+
        s = (sub_matrix[d1:, :d2] / d_matrix[d1:, :d2]).sum()

        res.append(s)
        # print(f"{contig1}+ {contig2}+\t{s}")

        ## contig+ contig-
        s = (sub_matrix[:, ::-1][d1:, :d2] / d_matrix[d1:, :d2]).sum()
        res.append(s)
        # print(f"{contig1}+ {contig2}-\t{s}")

        ## contig- contig+
        s = (sub_matrix[::-1, :][d1:, :d2] / d_matrix[d1:, :d2]).sum()
        res.append(s)
        # print(f"{contig1}- {contig2}+\t{s}")

        ##contig- contig-
        s = (sub_matrix[::-1, ::-1][d1:, :d2] / d_matrix[d1:, :d2]).sum()
        res.append(s)
        # print(f"{contig1}- {contig2}-\t{s}")

        return pair, res

    def parse(self):
        """
        calculate the score between different contig pairs

        |------||--------|
        """

        res = defaultdict(list)

        args = []
        for pair in combinations(self.contigs, 2):
            args.append((self.matrix, pair))

        _parse = (
            SimpleOptimize2._parse_by_so
            if self.method == "so"
            else SimpleOptimize2._parse_by_so2
        )

        res = Parallel(n_jobs=self.threads)(delayed(_parse)(i, j) for i, j in args)

        ## remove None value
        res = dict(filter(lambda x: x is not None, res))

        return res

    def filter(self, mode="graph", as_idx=False):
        """
        only retain the max score in different orientation pairs

        """
        score_res = {}
        orientation_res = {}
        for pair in self.data:
            scores = self.data[pair]
            max_index = np.argmax(scores)
            max_score = scores[max_index]
            if max_score == 0:
                continue

            score_res[pair] = max_score
            orientation_res[pair] = max_index

        if mode == "graph":
            graph_df = pd.DataFrame(score_res, index=["weight"]).T
            graph_df = graph_df.reset_index()
            graph_df.columns = ["source", "target", "weight"]

            if as_idx:
                graph_df["source"] = graph_df["source"].map(self.contig_idx.get)
                graph_df["target"] = graph_df["target"].map(self.contig_idx.get)

            return graph_df, orientation_res

        elif mode == "score":
            score_df = pd.DataFrame(score_res, index=["score"]).T
            score_df = score_df.reset_index()
            score_df.columns = ["contig1", "contig2", "score"]
            score_df2 = score_df.rename(
                columns={"contig1": "contig2", "contig2": "contig1"}
            )
            score_df = pd.concat([score_df, score_df2], axis=0)

            score_df.set_index(["contig1", "contig2"], inplace=True)

            return score_df, orientation_res
        else:
            raise ValueError("mode must in {'graph', 'score'}")

    def save_score(self, output):
        """
        save the score data.

        Params:
        --------
        output: str

        Examples:
        --------
        >>> so2.save("out.score.txt")

        """
        with open(output, "w") as out:
            for pair in self.data:
                for i, s in enumerate(self.data[pair]):
                    _pair = list(zip(pair, self.orientations[i]))
                    _pair = list(map(lambda x: "".join(x), _pair))
                    print(f"{_pair[0]} {_pair[1]}\t{s}", file=out)
        logger.info(f"Successful output the score of contig pairs into {output}")

    def graph(self):
        """
        construct a graph
        """

        graph_df, self.orientation_info = self.filter(as_idx=True)

        graph_df2 = graph_df[["target", "source", "weight"]]
        graph_df2.columns = ["source", "target", "weight"]

        graph_df = pd.concat([graph_df, graph_df2], axis=0)
        graph_df["weight"] = 1 / graph_df["weight"]
        # graph_df['weight'] = max(graph_df['weight']) - graph_df['weight']
        # graph_df['weight'] = graph_df['weight'].astype(int)
        import igraph as ig
        G = ig.Graph.DataFrame(graph_df, directed=False)

        return G, graph_df

    def get_global_score(self, order_list):
        order_pairs = [(i, j) for i, j in zip(order_list[:-1], order_list[1:])]

        scores = self.graph_df.reindex(order_pairs, fill_value=0)

        score = sum(scores["weight"])

        return score

    def bfs(self, start):
        res = self.G.bfs(start)[0]

        if len(res) == 1:
            return None
        # res = list(map(self.idx_to_contig.get, res[0]))
        return self.get_global_score(res), res

    def dfs(self, start):
        res = self.G.dfs(start)[0]

        if len(res) == 1:
            return None
        # res = list(map(self.idx_to_contig.get, res[0]))
        return self.get_global_score(res), res

    def order(self, algorithm="dfs"):
        args = []
        for idx in range(len(self.contigs)):
            args.append(idx)

        res = Parallel(n_jobs=self.threads)(
            delayed(getattr(self, algorithm))(i) for i in args
        )

        res = list(filter(lambda x: x is not None, res))
        res = sorted(res, key=lambda x: x[0])

        print(list(map(self.idx_to_contig.get, res[0][1])))
        return list(map(self.idx_to_contig.get, res[0][1]))

    def tsp_order(self):
        import networkx as nx

        tsp = nx.approximation.traveling_salesman_problem

        G = self.G.to_networkx()
        # SA_tsp = nx.approximation.simulated_annealing_tsp
        # method = lambda G, wt: SA_tsp(G, "greedy", weight=wt, move='1-0', temp=500)
        # path = tsp(G, cycle=False, method=method)

        path = tsp(G, cycle=False)

        return list(map(self.idx_to_contig.get, path))

    def lkh_order(self):
        import elkai
        import networkx as nx

        G = self.G.to_networkx()
        M = nx.adjacency_matrix(G).todense()
        print(M)
        path = elkai.solve_int_matrix(M)

        return list(map(self.idx_to_contig.get, path))

    def nn_tsp(self, contigs, score_df, start=0):
        start_contig = "Chr5.ctg1"  # contigs[start]
        candicate_contigs = set(set(contigs) - {start_contig})
        tour = [start_contig]
        print(start_contig)
        added_contigs = set()
        added_contigs.add(start_contig)

        while candicate_contigs:
            next_contig = score_df.loc[tour[-1]].idxmax().values[0]
            tmp_df = score_df.loc[tour[-1]].sort_values(by=["score"], ascending=False)
            if next_contig in added_contigs:
                # print(score_df.loc[tour[-1]]['score'].nlargest(2, keep='all'))
                next_contig = (
                    score_df.loc[tour[-1]]["score"].nlargest(2, keep="all").index[1]
                )
                i = 1
                while next_contig in added_contigs:
                    i += 1
                    next_contig = tmp_df.index[i]

            if next_contig not in contigs:
                continue

            print(next_contig)
            added_contigs.add(next_contig)
            tour.append(next_contig)

            candicate_contigs.remove(next_contig)

        return tour

    def orientation(self):
        for i, j in zip(self.ordering[:-1], self.ordering[1:]):
            try:
                print(i, j, self.orientations[self.orientation_info[(i, j)]])
            except:
                print(i, j)

    def save(self, output):
        with open(output, "w") as out:
            print("\n".join(self.ordering), file=out)

    def minimum_spanning_tree(self):
        pass


##Deprecated
class SAOptimizer:
    """
    Simulated Annealing
    """

    def __init__(self) -> None:
        pass

    def cooling_schedule(self, t):
        return 0.99 * t

    def acceptance_probability(self, energy, new_energy, temperature):
        if new_energy < energy:
            return 1.0
        return np.exp((energy - new_energy) / temperature)

    def simulated_annealing(self, graph, start, iterations=1000):
        """
        Simulated Annealing

        Params:
        -------
        graph: np.array
            adjacency matrix
        start: list
            start node
        iterations: int
            number of iterations

        Returns:
        --------
        current_path: list
        current_cost: int

        Example:
        --------
        >>> graph = np.array([[0, 1, 2, 3],
                                [1, 0, 4, 5],
                                [2, 4, 0, 6],
                                [3, 5, 6, 0]])
        >>> start = 0
        >>> iterations = 1000
        >>> sa = SA()
        >>> current_path, current_cost = sa.simulated_annealing(graph, start, iterations)
        >>> print(current_path, current_cost)
        [0, 1, 2, 3] 12
        """
        # initial state
        current_path = [start]
        current_cost = 0
        unvisited_nodes = set(range(len(graph))) - {start}

        # iteration
        for i in range(iterations):
            # cooling
            T = self.cooling_schedule(iterations / i)

            # random neighbour
            current_node = current_path[-1]
            next_node = random.sample(unvisited_nodes, 1)[0]

            # calculate current and neighbour path cost
            current_cost += graph[current_node][next_node]
            new_cost = (
                current_cost
                - graph[current_node][next_node]
                + graph[next_node][current_node]
            )

            # accept neighbour or not
            if self.acceptance_probability(current_cost, new_cost, T) > random.random():
                current_cost = new_cost
                current_path.append(next_node)
                unvisited_nodes.remove(next_node)

        return current_path, current_cost


class HyperOptimize:
    def __init__(self, HG, split_num=2, mutapb=0.2, npop=100, ngen=5000):
        self.H = HG.incidence_matrix().T
        # print(self.H.shape)
        # print(self.H.sum(axis=0)[self.H.sum(axis=0) == 3].T.shape)
        # l = list(set(list(map(tuple, self.H.T.tolil().rows))))
        # rows, cols, vals = [], [], []
        # for row_idx, row in enumerate(l):
        #     rows.extend([row_idx] * len(row))
        #     cols.extend(row)
        #     vals.extend([1] * len(row))
        # self.H = coo_matrix((vals, (rows, cols))).tocsr()

        self.split_num = split_num
        self.nodes = HG.nodes
        self.contigs = (
            pd.DataFrame(self.nodes)[0]
            .str.rsplit("_")
            .map(lambda x: x[0])
            .astype("category")
        )
        self.contigsizes = HG.edges.contigsizes

        self.contig_idx = self.contigs.cat.codes

        self.mutapb = mutapb
        self.npop = npop
        self.ngen = ngen
        self.order = self.init_order()

    def init_order(self):
        order = np.arange(len(self.nodes))

        return order

    def shuffle(self):
        split_num = self.split_num
        length = len(self.order)
        reshaped_order = np.reshape(self.order, (length // split_num, split_num))

        np.random.shuffle(reshaped_order)

        return reshaped_order.reshape(length)

    def init_population(self):
        population = [self.shuffle() for i in range(self.npop)]

        return population

    def fitness(self, order):
        a = self.H[:, order].tolil().rows
        a = list(map(lambda x: tuple(x), a))
        a = set(a)
        a = list(map(lambda x: np.array(x, dtype=np.float32), a))
        value = sum(list(map(lambda x: 1 / (np.prod(x[1:] - x[:-1])), a)))

        return value

    @staticmethod
    def splice(order, split_num):
        length = len(order)
        pos = random.randint(0, length)
        pos = pos - pos % split_num

        a, b = list(range(pos)), list(range(pos, length))

        return order[b + a]

    @staticmethod
    def permute(order, split_num):
        length = len(order)
        reshaped_order = np.reshape(order, (length // split_num, split_num))
        p, q = (
            random.randint(0, length // split_num - 1),
            random.randint(0, length // split_num - 1),
        )

        if p == q:
            return order

        reshaped_order[[p, q]] = reshaped_order[[q, p]]

        return reshaped_order.reshape(length)

    @staticmethod
    def insertion(order, split_num):
        length = len(order)

        reshaped_order = np.reshape(order, (length // split_num, split_num))
        p, q = (
            random.randint(0, length // split_num - 1),
            random.randint(0, length // split_num - 1),
        )

        if p == q:
            return order

        if random.random() < 0.5:
            temp = reshaped_order[q].copy()
            reshaped_order[q] = reshaped_order[p]

            reshaped_order = np.vstack((np.delete(reshaped_order, p, axis=0), temp))
        else:
            temp = reshaped_order[p].copy()
            reshaped_order[p] = reshaped_order[q]

            reshaped_order = np.vstack((np.delete(reshaped_order, q, axis=0), temp))

        return reshaped_order.reshape(length)

    @staticmethod
    def inversion(order, split_num):
        length = len(order)

        p, q = random.randint(0, length), random.randint(0, length)

        reshaped_order = np.reshape(order, (length // split_num, split_num))
        p, q = (
            random.randint(0, length // split_num - 1),
            random.randint(0, length // 5 - 1),
        )

        if p == q:
            return order

        if p > q:
            p, q = q, p

        reshaped_order = np.vstack(
            (reshaped_order[:p], reshaped_order[p:q][::-1], reshaped_order[q:])
        )

        return reshaped_order.reshape(length)

    def mutate(self, order):
        split_num = self.split_num
        random_num = random.random()

        if random_num < 0.2:
            new_order = self.permute(order, split_num)
        elif random_num < 0.4:
            new_order = self.splice(order, split_num)
        elif random_num < 0.7:
            new_order = self.insertion(order, split_num)
        else:
            new_order = self.inversion(order, split_num)

        return new_order

    def crossover(self, order1, order2):
        split_num = self.split_num
        length = len(order1)

        order1 = np.reshape(order1, (length // split_num, split_num))
        order2 = np.reshape(order2, (length // split_num, split_num))

        offspring = np.ones(shape=(length // split_num, split_num))
        offspring = -offspring
        random_num_1 = random.randint(0, length - 1)
        random_num_2 = random.randint(random_num_1, length)

        offspring[random_num_1:random_num_2] = order2[random_num_1:random_num_2]

        return offspring.reshape(length).astype(int)

    def select():
        pass

    def evaluate(self):
        population = self.init_population()

        total_population = 0
        generation = 0
        stable_round = 0

        while True:
            generation += 1
            total_population += len(population)

            if generation != 1:
                scores = [self.fitness(order) for order in population]
                index = list(range(len(scores)))
                scores = dict(zip(index, scores))
                best = max(scores.items(), key=lambda x: x[1])
                print(best)
                selected = []
                while len(selected) < self.npop:
                    tmp = max(
                        [(i, scores[i]) for i in random.sample(index, 3)],
                        key=lambda x: x[1],
                    )
                    selected.append(tmp[0])

                selected = [population[i] for i in selected]

                population = selected

            new_population = []
            for i in range(0, len(population) - 1, 2):
                try:
                    order1 = population[i]
                    order2 = population[i + 1]
                    if random.random() < self.mutapb:
                        new_population.append(self.mutate(order1))
                        new_population.append(self.mutate(order2))
                    else:
                        new_population.append(order1)
                        new_population.append(order2)
                        # new_population.append(self.crossover(order1, order2))
                        # new_population.append(self.crossover(order1, order2))
                except:
                    new_population.append(population[-1])

            population = new_population

            if generation > self.ngen:
                break

            if generation > 2:
                if best[1] - previous_best[1] < 0.01:
                    stable_round += 1
                else:
                    stable_round = 0
            if generation > 2:
                print(best)
                print(population[best[0]])
            if stable_round >= 10:
                print(stable_round)
                print(best)
                print(population[best[0]])
                break

            if generation > 1:
                previous_best = best


def test(args):
    p = argparse.ArgumentParser(
        prog=__file__,
        description=__doc__,
        formatter_class=argparse.RawTextHelpFormatter,
        conflict_handler="resolve",
    )
    pReq = p.add_argument_group("Required arguments")
    pOpt = p.add_argument_group("Optional arguments")
    pReq.add_argument("count_re", help="contig group in countRE table")
    pReq.add_argument("cool", help="Path to cool file")

    pOpt.add_argument("-h", "--help", action="help", help="show help message and exit.")

    args = p.parse_args(args)

    contigs = CountRE(args.count_re).contigs
    cool = cooler.Cooler(args.cool)
    so = SimpleOptimize(contigs, cool)
    so.parse()


class HyperScaffolding:
    def __init__(self, HG, contigs, resolution=1.0, min_contacts=1):
        self.min_contacts = min_contacts
        self.HG = HG
        HG.extract_rows(contigs)
        self.resolution = resolution

        self.H = self.HG.incidence_matrix(min_contacts=self.min_contacts)
        self.length_array = np.array([self.HG.contigsizes[x] for x in self.HG.nodes])
        self.NW = self.get_normalize_weight()

    def get_normalize_weight(self):
        NW = np.outer(self.length_array, self.length_array)

        return NW

    def cluster(self):
        self.A, cluster_assignments, self.K = IRMM(self.H, resolution=self.resolution)
        self.NA = np.array(self.A / self.NW)
        print(len(self.K))
        logger.debug(f"Partition contigs into {len(self.K)} group.")

    def orientation(self):
        pathes = []
        for sub_group in self.K:
            if len(sub_group) <= 2:
                pathes.append(list(sub_group))
                continue
            sub_group_idx = dict(zip(range(len(sub_group)), list(sub_group)))
            sub_NA = self.NA[list(sub_group), :][:, list(sub_group)]
            # sub_NA[np.where(sub_NA < 200)] = 0.0
            import igraph as ig
            G = ig.Graph.Weighted_Adjacency(
                1 / sub_NA, mode="undirected", loops=False
            ).to_networkx()
            # tree = nx.minimum_spanning_tree(G)
            ring_path = nx_app.christofides(G, weight="weight")

            print(self.HG.nodes[ring_path])
            ## break ring path

            tmp_res = {}
            for i in range(0, len(ring_path) - 1):
                j = i + 1
                i_idx, j_idx = ring_path[i], ring_path[j]
                tmp_res[(i, j)] = sub_NA[i_idx, j_idx]

            print(tmp_res)
            break_pos = sorted(tmp_res, key=lambda x: tmp_res[x])
            print(break_pos)
            break_pos = break_pos[0]
            logger.debug(f"Break ring path at {break_pos}.")

            path = []
            path.extend(ring_path[break_pos[1] :])
            path.extend(ring_path[: break_pos[1]][1:])
            new_path = [sub_group_idx[x] for x in path]

            pathes.append(new_path)

        if len(pathes) <= 1:
            return pathes[0]

        split_length_array = np.zeros(len(pathes) * 2)
        split_pathes = []
        print(pathes)
        for i in range(len(pathes)):
            split_pos = 0
            length = self.length_array[pathes[i]].sum()
            cum_length = 0
            for idx in pathes[i]:
                cum_length += self.length_array[idx]
                split_pos += 1
                if cum_length > length // 2:
                    if (cum_length - length // 2) > (
                        self.length_array[idx] - (cum_length - length // 2)
                    ):
                        split_pos -= 1
                        cum_length -= self.length_array[idx]
                    break

            split_length_array[i * 2] = cum_length
            split_length_array[i * 2 + 1] = length - cum_length
            split_pathes.append((pathes[i][:split_pos], pathes[i][split_pos:]))

        split_group_A = np.zeros(shape=(len(pathes) * 2, len(pathes) * 2))
        for i in range(0, len(pathes) - 1):
            for j in range(i, len(pathes)):
                if i == j:
                    continue

                i1, j1, i2, j2 = i * 2, j * 2, i * 2 + 1, j * 2 + 1
                pathes_2, pathes_1 = split_pathes[i], split_pathes[j]
                # print(list(map(lambda x: self.HG.nodes[x], pathes_1)), list(map(lambda x: self.HG.nodes[x], pathes_2)))
                v1 = self.A[pathes_1[0], :][:, pathes_2[0]].sum()
                v3 = self.A[pathes_1[0], :][:, pathes_2[1]].sum()
                v4 = self.A[pathes_1[1], :][:, pathes_2[0]].sum()
                v2 = self.A[pathes_1[1], :][:, pathes_2[1]].sum()
                a = np.array([[v1, v3], [v4, v2]])

                split_group_A[i1, j1] = v1 / (
                    split_length_array[i1] * split_length_array[j1]
                )
                split_group_A[i2, j2] = v2 / (
                    split_length_array[i2] * split_length_array[j2]
                )
                split_group_A[i2, j1] = v3 / (
                    split_length_array[i2] * split_length_array[j1]
                )
                split_group_A[i1, j2] = v4 / (
                    split_length_array[i1] * split_length_array[j2]
                )

        split_group_A += split_group_A.T - np.diag(split_group_A.diagonal())
        import igraph as ig
        G = ig.Graph.Weighted_Adjacency(
            1 / split_group_A, mode="undirected", loops=False
        ).to_networkx()
        # tree = nx.minimum_spanning_tree(G)
        ring_path = nx_app.christofides(G, weight="weight")

        group_A = np.zeros(shape=(len(pathes), len(pathes)))
        for i in range(len(pathes) - 1):
            for j in range(i + 1, len(pathes)):
                if i == j:
                    continue
                idx1 = pathes[i]
                idx2 = pathes[j]
                length1 = self.length_array[idx1].sum()
                length2 = self.length_array[idx2].sum()
                group_A[i, j] = self.NA[idx1, :][:, idx2].sum() / (length1 * length2)

        group_A += group_A.T - np.diag(group_A.diagonal())
        print(group_A)
        import igraph as ig
        G = ig.Graph.Weighted_Adjacency(
            1 / group_A, mode="undirected", loops=False
        ).to_networkx()
        ring_path = nx_app.christofides(G, weight="weight")
        tmp_res = {}
        for i in range(0, len(ring_path) - 1):
            j = i + 1
            i_idx, j_idx = ring_path[i], ring_path[j]
            tmp_res[(i, j)] = group_A[i_idx, j_idx]

        break_pos = min(tmp_res, key=lambda x: tmp_res[x])
        logger.debug(f"Break ring path at {break_pos}.")

        path = []
        path.extend(ring_path[break_pos[1] :])
        path.extend(ring_path[: break_pos[1]][1:])

        new_path = []
        for idx1 in range(len(path) - 1):
            idx2 = idx1 + 1
            a = np.array(
                [
                    [
                        split_group_A[idx1 * 2, idx2 * 2],
                        split_group_A[idx1 * 2 + 1, idx2 * 2],
                    ],
                    [
                        split_group_A[idx1 * 2, idx2 * 2 + 1],
                        split_group_A[idx1 * 2 + 1, idx2 * 2 + 1],
                    ],
                ]
            )

            max_idx = a.argmax()

            if max_idx == 0:
                if idx1 == 0:
                    new_path.extend(pathes[idx1][::-1])

                new_path.extend(pathes[idx2])
            elif max_idx == 1:
                if idx1 == 0:
                    new_path.extend(pathes[idx1])

                new_path.extend(pathes[idx2])
            elif max_idx == 3:
                if idx1 == 0:
                    new_path.extend(pathes[idx1])
                new_path.extend(pathes[idx2][::-1])
            else:
                if idx1 == 0:
                    new_path.extend(pathes[idx1])

                new_path.extend(pathes[idx2])

        return new_path

    def orient(self):
        pass


def raw_sort(K, A, length_array, threads=4):
    def func(sub_group, A, length_array):
        sub_group = list(sub_group)
        if len(sub_group) <= 2:
            return sub_group
        NW = np.outer(length_array[sub_group], length_array[sub_group])

        sub_group_idx = dict(zip(range(len(sub_group)), list(sub_group)))

        sub_A = A[sub_group, :][:, sub_group]
        sub_NA = sub_A / NW
        try:
            sub_NA2 = 1 / sub_NA
        except TypeError:
            sub_NA = sub_NA.toarray()
            sub_NA2 = 1 / sub_NA

        try:
            import igraph as ig
            G = ig.Graph.Weighted_Adjacency(
                sub_NA2, mode="undirected", loops=False
            ).to_networkx()

            ring_path = nx_app.christofides(G, weight="weight")
        except:
            return sub_group
        tmp_res = {}
        for i in range(0, len(ring_path) - 1):
            j = i + 1
            i_idx, j_idx = ring_path[i], ring_path[j]
            tmp_res[(i, j)] = sub_NA[i_idx, j_idx]

        break_pos = sorted(tmp_res, key=lambda x: tmp_res[x])
        break_pos = break_pos[0]
        path = []
        path.extend(ring_path[break_pos[1] :])
        path.extend(ring_path[: break_pos[1]][1:])
        new_path = [sub_group_idx[x] for x in path]

        return new_path

    args = [(k, A, length_array) for k in K]
    # res = []
    # for i, j, k in args:
    #     res.append(func(i, j, k))
    if len(args) < 1:
        return K
    res = Parallel(n_jobs=min(threads, len(args)))(
        delayed(func)(i, j, k) for i, j, k in args
    )

    return res


def test_hyperscaffold(args):
    p = argparse.ArgumentParser(
        prog=__file__,
        description=__doc__,
        formatter_class=argparse.RawTextHelpFormatter,
        conflict_handler="resolve",
    )
    pReq = p.add_argument_group("Required arguments")
    pOpt = p.add_argument_group("Optional arguments")
    pReq.add_argument("hg")
    pReq.add_argument("contig_list", help="contig list")

    pOpt.add_argument("-h", "--help", action="help", help="show help message and exit.")

    args = p.parse_args(args)

    import msgspec
    from cphasing.algorithms.hypergraph import HyperEdges, HyperGraph

    contigs = [i.strip() for i in open(args.contig_list)]

    he = msgspec.msgpack.decode(open(args.hg, "rb").read(), type=HyperEdges)
    he.to_numpy()
    hg = HyperGraph(he)

    hs = HyperScaffolding(hg, contigs)
    hs.cluster()
    res = hs.orientation()
    print(hs.HG.nodes[res])


if __name__ == "__main__":
    test_hyperscaffold(sys.argv[1:])
