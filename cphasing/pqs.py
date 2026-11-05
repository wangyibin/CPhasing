#!/usr/bin/env python
# -*- coding:utf-8 -*-

"""
Library of .pqs file format, which is dictory contain several parquet files and a _contigsizes file.
"""

import argparse
from .pqs_validation import validate_pqs
import hashlib
import logging
import datetime
import os
import os.path as op
import sys
import io 
import shutil
import pprint 
from time import perf_counter

import pandas as pd
import numpy as np

import bisect
import polars as pl 
import glob 

from collections import defaultdict
from multiprocessing import Pool    
from pytools import natsorted
from joblib import Parallel, delayed
from pathlib import Path
from tempfile import TemporaryDirectory
from polars import String, Categorical, UInt32, UInt64, Utf8, UInt8

from .__init__ import __url__
from ._config import *
from ._threads import configure_polars_threads, PolarsLimitedLokyBackend
from .core import Pairs2
from .utilities import read_chrom_sizes, list_flatten, run_cmd
from .utilities import xopen, binnify, decompress_cmd, adaptive_cooler_storage


logger = logging.getLogger(__name__)


__PQS_VERSION__ = "0.1.0"

PAIRS_HEADER = [
    "read_idx",
    "chrom1",
    "pos1",
    "chrom2",
    "pos2",
    "strand1",
    "strand2",
    "mapq",
]
PAIRS_HEADER_WITHOUT_MAPQ = [
    "read_idx",
    "chrom1",
    "pos1",
    "chrom2",
    "pos2",
    "strand1",
    "strand2",
]
PAIRS_SCHEMA_32 = {
    "read_idx": pl.Utf8,
    "chrom1": pl.Categorical,
    "pos1": pl.UInt32,
    "chrom2": pl.Categorical,
    "pos2": pl.UInt32,
    "strand1": pl.Categorical,
    "strand2": pl.Categorical,
    "mapq": pl.UInt8
}

PAIRS_SCHEMA_64 = {
    "read_idx": pl.Utf8,
   "chrom1": pl.Categorical,
    "pos1": pl.UInt64,
    "chrom2": pl.Categorical,
    "pos2": pl.UInt64,
    "strand1": pl.Categorical,
    "strand2": pl.Categorical,
    "mapq": pl.UInt8
}

PAIRS_DTYPES_32 = {
    "read_idx": "U",
    "chrom1": "U",
    "pos1": "uint32",
    "chrom2": "U",
    "pos2": "uint32",
    "strand1": "U",
    "strand2": "U",
    "mapq": "uint8"
}

PAIRS_DTYPES_64 = {
    "read_idx": "U",
    "chrom1": "U",
    "pos1": "uint64",
    "chrom2": "U",
    "pos2": "uint64",
    "strand1": "U",
    "strand2": "U",
    "mapq": "uint8"
}


_README = """
# .pqs file format
The _contigsizes file contains the size of each contig in the .pqs file.
The _metadata file contains the metadata of the .pqs file.
The q0, q1 directory contains the parquet files of the data.

q0 mean the mapping quality of data >= 0.
q1 mean the mapping quality of data >= 1.

.pqs/  
|-- _contigsizes 
|-- _metadata
|-- _readme 
|-- q0/
|   |-- 0.parquet
|   |-- 1.parquet
|   |-- ...
|-- q1/
|   |-- 0.parquet
|   |-- 1.parquet
|   |-- ...
"""


def _read_metadata_counts(pqs_path: str):
    path = Path(pqs_path) / "_metadata_counts"
    if not path.exists():
        return None
    q0 = q1 = None
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            k, *rest = line.split()
            if not rest:
                continue
            v = rest[0]
            if k == "q0_records":
                q0 = int(v)
            elif k == "q1_records":
                q1 = int(v)
    if q0 is None or q1 is None:
        return None
    
    return {"q0_records": q0, "q1_records": q1}

class PQS:
    """
    A class to represent a .pqs file.
    """
    def __init__(self, path=None, threads=10):
        self._readme = _README
        self.path = path 
        self.threads = threads

        configure_polars_threads(self.threads)


    @property
    def contigsizes(self):
        """
        Get the contig sizes of the .pqs file.
        """

        return self._contigsizes

    @property
    def contigsizes_db(self):
        """
        Get the contig sizes of the .pqs file as dict.
        """

        return self.contigsizes.to_dict()['length']

    @property
    def chromsizes(self):
        """
        Get the contig sizes of the .pqs file.
        """

        return self._contigsizes

    @property
    def metadata(self):
        """
        Get the metadata of the .pqs file.
        """

        return self._metadata
    
    @property
    def readme(self):
        """
        Get the readme of the .pqs file.
        """
        return self._readme
    
    @property
    def q0(self):
        """
        Get the q0 directory of the .pqs file.
        """
        return self._q0
    
    @property
    def q1(self):
        """
        Get the q1 directory of the .pqs file.
        """
        return self._q1
    
    @property
    def schema(self):
        """
        Get the schema of the .pqs file.
        """
        return self._schema

    @staticmethod
    def is_changed(path):
        """
        Check if the .pqs file is changed.
        """
        assert PQS.is_pqs(path), "The given path is not a .pqs file."
        with open(Path(path) / "_metadata", "r") as f:
            metadata = eval(f.read())
        
        input_file_path = Path(path).absolute()
        file_name = f"_metadata"
        prefix = f"_metadata"

        flag = True
      
        if Path(f"{input_file_path}/._metadata.md5.txt").exists():
            text = os.popen(f"md5sum -c {input_file_path}/.{prefix}.md5.txt 2>/dev/null").read()
            if not text.strip():
                flag =  True
            if text.strip().split()[-1] == "OK":
                flag = False
            else:
                os.system(f"md5sum {input_file_path}/{file_name} > {input_file_path}/.{prefix}.md5.txt")
                flag = True
        else:
            os.system(f"md5sum {input_file_path}/{file_name} > {input_file_path}/.{prefix}.md5.txt")
            flag =  True
                
        return flag

    @staticmethod
    def is_pqs(path):
        """Return whether the archive passes the shared integrity check."""
        return validate_pqs(path).valid

    def is_pairs(self, path=None):
        return validate_pqs(self.path if path is None else path, "pairs").valid

    def is_concat(self, path=None):
        result = validate_pqs(self.path if path is None else path)
        return result.valid and result.contact_format in {"concat", "porec"}

    @property
    def read_idx_scope(self):
        """Scope declared for read_idx: ``global`` or ``shard``."""
        return self._metadata.get("read_idx_scope", "global")

    @staticmethod
    def _sorted_parquet_files(path):
        def sort_key(file):
            try:
                return (0, int(file.stem))
            except ValueError:
                return (1, file.name)

        return sorted(Path(path).glob("*.parquet"), key=sort_key)

    def concat_shards(self, min_mapq=0):
        """Return ordered Parquet shards for a concat/porec PQS.

        q1 is selected for ``min_mapq >= 1`` and q0 otherwise. A read is
        guaranteed to remain entirely within one returned shard.
        """
        if not hasattr(self, "_metadata"):
            self.init_read()
        if not self.is_concat():
            raise ValueError(f"{self.path} is not a concat.pqs/porec.pqs")

        subdir = "q1" if self._metadata.get("is_with_mapq", True) and min_mapq >= 1 else "q0"
        return self._sorted_parquet_files(Path(self.path) / subdir)

    def read_concat(self, column_names=None, min_mapq=0,
                    return_as="generator", include_shard_id=None):
        """Read concat PQS shard-by-shard without joining unrelated read IDs.

        For linked merges whose metadata declares ``read_idx_scope=shard``,
        ``_shard_id`` is added by default. The safe read key is then
        ``(_shard_id, read_idx)``. Set ``include_shard_id=False`` only when
        every shard is processed independently.
        """
        if not hasattr(self, "_metadata"):
            self.init_read()
        if not self.is_concat():
            raise ValueError(f"{self.path} is not a concat.pqs/porec.pqs")
        if return_as not in {"generator", "dataframe", "files"}:
            raise ValueError("return_as must be 'generator', 'dataframe', or 'files'")

        shards = self.concat_shards(min_mapq=min_mapq)
        if return_as == "files":
            return iter(shards)

        if include_shard_id is None:
            include_shard_id = self.read_idx_scope == "shard"
        columns = list(column_names) if column_names is not None else None
        read_columns = None if columns is None else list(columns)
        drop_filter_column = False
        if (
            min_mapq > 1
            and read_columns is not None
            and "mapping_quality" not in read_columns
        ):
            read_columns.append("mapping_quality")
            drop_filter_column = True

        def frames():
            for ordinal, shard in enumerate(shards):
                df = pl.read_parquet(shard, columns=read_columns)
                if min_mapq > 1:
                    df = df.filter(pl.col("mapping_quality") >= min_mapq)
                    if drop_filter_column:
                        df = df.drop("mapping_quality")
                if include_shard_id:
                    try:
                        shard_id = int(shard.stem)
                    except ValueError:
                        shard_id = ordinal
                    df = df.with_columns(
                        pl.lit(shard_id).cast(pl.UInt64).alias("_shard_id")
                    )
                yield df

        if return_as == "generator":
            return frames()
        frames_list = list(frames())
        if not frames_list:
            return pl.DataFrame()
        return pl.concat(frames_list, how="vertical_relaxed")
        

    def init_read(self, path=None):
        """
        load chromsizes and metadata
        """
        assert path is not None or self.path is not None, "Please provide a path of .pqs."
        if path is None:
            path = self.path
        else:
            self.path = path
        
        result = validate_pqs(path)
        if not result.valid:
            raise ValueError(f"Invalid PQS `{path}`: {result.error}")

        self._contigsizes = read_chrom_sizes(Path(path) / "_contigsizes").sort_index()
        self._contigsizes = self._contigsizes[~self._contigsizes.index.duplicated(keep='first')]
    
        with open(Path(path) / "_metadata", "r") as f:
            self._metadata = eval(f.read())

        self._schema = self._metadata["schema"]
    
    def read(self, path=None, column_names=None,
                columns=None, min_mapq=0, 
                return_as="generator", low_memory=True):
        """
        Read the .pqs file from the given path.
        """
        assert path is not None or self.path is not None, "Please provide a path of .pqs."
        if path is None:
            path = self.path

        if (not hasattr(self, "_metadata") or self.path is None
                or Path(path) != Path(self.path)):
            self.init_read(path)

        # Legacy pairs metadata can declare read_idx although shards use
        # read_id or omit the ID entirely. Use physical names, not metadata
        # offsets; with no projection, read all actual columns.
        if column_names is not None:
            if columns is not None:
                logger.warning(
                    "Both columns and column_names are provided, column_names will be used."
                )
            columns = list(column_names)
            if self._metadata["is_with_mapq"]:
                if "mapq" not in columns:
                    columns.append("mapq")
            elif "mapq" in columns:
                columns.remove("mapq")
        
        self._q0 = Path(path) / "q0"
        self._q1 = Path(path) / "q1"
        
        if self._metadata["is_with_mapq"]:
            if min_mapq == 0:
                target_dir = self._q0
                is_filter = False
            else:
                target_dir = self._q1
                if min_mapq > 1:
                    is_filter = True
                else:
                    is_filter = False
        else:
            target_dir = self._q0
            is_filter = False

        if min_mapq > 0:
            logger.info(f"Filtered the data with mapq >= {min_mapq}.")
        
        if return_as == "generator":
            if not any(target_dir.glob("*.parquet")):
                return
            if low_memory:
                for file in target_dir.iterdir():
                    df = pl.read_parquet(file, columns=columns)
                    if is_filter:
                        df = df.filter(pl.col("mapq") >= min_mapq)
                    else:
                        if self._metadata['is_with_mapq']:
                            if column_names:
                                if 'mapq' not in column_names:
                                    df = df.drop('mapq')
                
                    yield df
            else:
                df = pl.read_parquet(target_dir/"*.parquet", columns=columns)
                if is_filter:
                    df = df.filter(pl.col("mapq") >= min_mapq).drop('mapq')
                else:
                    if self._metadata['is_with_mapq']:
                            if column_names:
                                if 'mapq' not in column_names:
                                    df = df.drop('mapq')

                yield df

        elif return_as == "files":
            for file in target_dir.iterdir():
                yield file 
        
        else:
            raise ValueError("The return_as must be 'generator' or 'files'.")
        

    def to_depth(self, chunks, output, min_mapq=0, binsize=10000):
        """
        Convert the .pqs file to depth file.
        """
        is_with_mapq = self._metadata["is_with_mapq"]
        chromsizes_db = self.contigsizes_db
        chrom_list = []
        start_list = []
        end_list = []
        
        for chrom, clen in chromsizes_db.items():
            n_bins = int(np.ceil(clen / binsize))
            binedges = np.arange(0, (n_bins + 1)) * binsize
            binedges[-1] = clen
            chrom_list.extend([chrom] * n_bins)
            start_list.extend(binedges[:-1])
            end_list.extend(binedges[1:])

        bins = pd.DataFrame({
            "chrom": chrom_list,
            "start": start_list,
            "end": end_list
        })

        bins['count'] = 0
        
        def process_chunk(chunk):
            chunk = chunk.with_columns(
                ((pl.col('pos1')) // binsize).alias('pos1'),
                ((pl.col('pos2')) // binsize).alias('pos2')
            )
            chunk1 = (
                chunk.select(["chrom1", "pos1", "mapq"])
                .group_by(["chrom1", "pos1"])
                .agg([pl.col("mapq").count().alias("count")])
            )
            chunk2 = (
                chunk.select(["chrom2", "pos2", "mapq"])
                .group_by(["chrom2", "pos2"])
                .agg([pl.col("mapq").count().alias("count")])
            )

            # chunk = chunk1.join(
            #     chunk2,
            #     left_on=["chrom1", "pos1"],
            #     right_on=["chrom2", "pos2"],
            #     how="outer",

            # )

            # chunk = chunk.drop_nulls(subset=["chrom1", "pos1", "chrom2", "pos2" ])
        
            # chunk = chunk.with_columns(
            #     (pl.col('count') + pl.col('count_right')).alias('count')
            # )
  
            # chunk = chunk.drop(['count_right'])
            # chunk = chunk.with_columns(
            #     ((pl.col('pos1') + 1) * binsize - binsize).alias('start'),
            #     ((pl.col('pos1') + 1) * binsize).alias('end')
            # ).drop(['pos1'])

            # chunk = chunk.select(['chrom1', 'start', 'end', 'count'])
            # chunk.columns = ['chrom', 'start', 'end', 'count']
            # chunk = chunk.to_pandas()
     
            # chunk['chrom'] = chunk['chrom'].astype(str)
            # chunk['length'] = chunk['chrom'].map(chromsizes_db.get)
            # chunk["end"] = np.where(
            #     chunk["end"] > chunk["length"], chunk["length"], chunk["end"]
            # )
            # chunk.drop(['length'], axis=1, inplace=True)
            # chunk.fillna(0, inplace=True)
            # chunk['end']  = chunk['end'].astype(int)
            # chunk.set_index(['chrom', 'start', 'end'], inplace=True)

            # return chunk

    
            chunk1 = chunk1.with_columns(
                ((pl.col('pos1') + 1) * binsize - binsize).alias('start'),
                ((pl.col('pos1') + 1) * binsize).alias('end')
            ).drop(['pos1'])

            chunk2 = chunk2.with_columns(
                ((pl.col('pos2') + 1) * binsize - binsize).alias('start'),
                ((pl.col('pos2') + 1) * binsize).alias('end')
            ).drop(['pos2'])

            chunk1 = chunk1.select(['chrom1', 'start', 'end', 'count'])
            chunk2 = chunk2.select(['chrom2', 'start', 'end', 'count'])

            chunk1.columns = ['chrom', 'start', 'end', 'count']
            chunk2.columns = ['chrom', 'start', 'end', 'count']
            

            chunk1 = chunk1.with_columns([
                pl.col('chrom').map_elements(chromsizes_db.get).alias('length')
            ])

            chunk1 = chunk1.with_columns([
                pl.when(pl.col('end') > pl.col('length'))
                .then(pl.col('length'))
                .otherwise(pl.col('end'))
                .alias('end')
            ])
            chunk1 = chunk1.drop(['length'])

            chunk2 = chunk2.with_columns([
                pl.col('chrom').map_elements(chromsizes_db.get).alias('length')
            ])

            chunk2 = chunk2.with_columns([
                pl.when(pl.col('end') > pl.col('length'))
                .then(pl.col('length'))
                .otherwise(pl.col('end'))
                .alias('end')
            ])
            chunk2 = chunk2.drop(['length'])

            return chunk1, chunk2
        
        def process_chunk_to_depth(chunks):
            for chunk in chunks:
                yield process_chunk(chunk)
        
       
        # iterator = process_chunk_to_depth(chunks)
        
        iterator = Parallel(n_jobs=self.threads, return_as='generator',
                            backend=PolarsLimitedLokyBackend())(
            delayed(process_chunk_to_depth_global)(*arg) for arg in ((chunk, binsize, chromsizes_db, min_mapq, is_with_mapq) for chunk in chunks)
        )
        
        bins = pl.DataFrame(bins)
        bins = bins.cast(
            {
                "chrom": pl.Utf8,
                "start": self._schema["pos1"],
                "end": self._schema["pos1"],
                "count": pl.UInt32,
            }
        )

        for i, results in enumerate(iterator):
            for result in results:
                result = result.cast(
                    {
                        "chrom": pl.Utf8,
                        "start": self._schema["pos1"],
                        "end": self._schema["pos1"],
                        "count": pl.UInt32,
                    }
                )
              
                bins = bins.join(
                    result, how="left", on=["chrom", "start", "end"], suffix="_right"
                )

                bins = bins.with_columns([pl.col("count").fill_null(0) + pl.col("count_right").fill_null(0)])
                
                bins = bins.drop(["count_right"])
                bins = bins.cast(
                    {
                        "chrom": pl.Utf8,
                        "start": self._schema["pos1"],
                        "end": self._schema["pos1"],
                        "count": pl.UInt32,
                    }
                )
        
        configure_polars_threads(self.threads)

        bins.write_csv(output, separator='\t', include_header=False)
        logger.info(f"Successful output depth file into `{output}`.")

    def _load_cn_info(self):
        """Load optional ``cn.info`` records as ``contig -> CN``."""
        path = Path(self.path) / "cn.info"
        if not path.is_file():
            logger.info(
                "No optional copy-number file `%s` was found; all contigs use CN=1.",
                path,
            )
            return {}

        copy_numbers = {}
        with path.open() as stream:
            for line_number, line in enumerate(stream, 1):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                fields = line.split()
                if len(fields) != 2:
                    raise ValueError(
                        f"Invalid {path} record at line {line_number}: "
                        "expected '<contig> <CN>'"
                    )
                contig, raw_cn = fields
                try:
                    copy_number = int(raw_cn)
                except ValueError as error:
                    raise ValueError(
                        f"Invalid copy number {raw_cn!r} for {contig!r} "
                        f"at {path}:{line_number}"
                    ) from error
                if copy_number < 1:
                    raise ValueError(
                        f"Copy number for {contig!r} at {path}:{line_number} "
                        "must be at least 1"
                    )
                if contig in copy_numbers:
                    raise ValueError(f"Duplicate contig {contig!r} in {path}")
                copy_numbers[contig] = copy_number
        return copy_numbers

    @staticmethod
    def _copy_name(contig, copy_index):
        return contig if copy_index == 1 else f"{contig}_d{copy_index}"

    @staticmethod
    def _stable_rotation(*values, modulus):
        if modulus <= 1:
            return 0
        digest = hashlib.blake2b(digest_size=8, person=b"cphasing-cn")
        for value in values:
            digest.update(str(value).encode())
            digest.update(b"\0")
        return int.from_bytes(digest.digest(), "little") % modulus

    def to_cool(self, chunks, output,
                binsize=10000, min_mapq=1, low_memory=False, use_cn=False):
        """
        Convert the .pqs file to .cool file.
        """
        import cooler 
        from cooler.create import create, create_cooler

        total_started = perf_counter()
        bin_table_started = perf_counter()

        is_with_mapq = self._metadata["is_with_mapq"]

        raw_contigsizes = self.contigsizes['length']
        copy_numbers = self._load_cn_info() if use_cn else {}
        expanded_lengths = []
        existing_contigs = set(raw_contigsizes.index)
        for contig, length in raw_contigsizes.items():
            copy_number = copy_numbers.get(contig, 1)
            for copy_index in range(1, copy_number + 1):
                copy_contig = self._copy_name(contig, copy_index)
                if copy_index > 1 and copy_contig in existing_contigs:
                    raise ValueError(
                        f"Generated duplicate contig {copy_contig!r} conflicts with "
                        "an existing contig"
                    )
                expanded_lengths.append((copy_contig, length))
        unknown_contigs = sorted(set(copy_numbers) - existing_contigs)
        if unknown_contigs:
            raise ValueError(
                f"Contigs from {Path(self.path) / 'cn.info'} are absent from "
                f"_contigsizes: {', '.join(unknown_contigs)}"
            )
        expanded_contigsizes = pd.Series(
            dict(expanded_lengths), name=raw_contigsizes.name
        )

        raw_bins = binnify(raw_contigsizes, binsize=binsize)
        raw_bin_counts = raw_bins.groupby('chrom', sort=False).size()
        raw_bin_offsets = raw_bin_counts.cumsum().shift(1, fill_value=0).astype(int)
        bins = binnify(expanded_contigsizes, binsize=binsize)
        bin_counts = bins.groupby('chrom', sort=False).size()
        bin_offset = bin_counts.cumsum().shift(1, fill_value=0).astype(int)
        bin_offset_db = bin_offset.to_dict()
        logger.debug(
            "pairs2cool bin-table initialization completed in %.3f s (%d bins).",
            perf_counter() - bin_table_started,
            len(bins),
        )

        if len(bins) > 2**32:
            self.bin_id_dtype = pl.UInt64
        elif len(bins) > 2**16:
            self.bin_id_dtype = pl.UInt32
        elif len(bins) > 2**8:
            self.bin_id_dtype = pl.UInt16
        else:
            self.bin_id_dtype = pl.UInt8

        n_bins = len(bins)
        if n_bins < 2**31 - 1:
            bin_id_dtype = np.int32
        else:
            bin_id_dtype = np.int64


        def process_chunk(chunk):
            chrom1_offsets = np.fromiter(
                (bin_offset_db[chrom] for chrom in chunk["chrom1"]),
                dtype=bin_id_dtype,
                count=chunk.height,
            )
            chrom2_offsets = np.fromiter(
                (bin_offset_db[chrom] for chrom in chunk["chrom2"]),
                dtype=bin_id_dtype,
                count=chunk.height,
            )
            bin1_id = (
                chunk["pos1"].to_numpy() // binsize
            ).astype(bin_id_dtype) + chrom1_offsets
            bin2_id = (
                chunk["pos2"].to_numpy() // binsize
            ).astype(bin_id_dtype) + chrom2_offsets
            chunk = chunk.with_columns([
                pl.Series("bin1_id", bin1_id),
                pl.Series("bin2_id", bin2_id),
            ])
            chunk = (
                chunk
                .drop(["chrom1", "chrom2", "pos1", "pos2"])
                .with_columns([
                    pl.min_horizontal("bin1_id", "bin2_id").alias("bin1_id"),
                    pl.max_horizontal("bin1_id", "bin2_id").alias("bin2_id"),
                ])
            )

            chunk = chunk.group_by(["bin1_id", "bin2_id"], maintain_order=True).agg(
                pl.count("bin1_id").alias("count")
            )

            chunk = chunk.sort(['bin1_id', 'bin2_id'])
     
            return chunk
        
        if use_cn and low_memory:
            logger.warning(
                "CN-aware pairs2cool requires global pixel aggregation; "
                "disabling low-memory mode."
            )
            low_memory = False

        if low_memory:
            chunk_read_seconds = 0.0
            low_memory_processing_seconds = 0.0
            pandas_conversion_seconds = 0.0

            def timed_process_chunk_to_cool(chunks):
                nonlocal chunk_read_seconds
                nonlocal low_memory_processing_seconds
                nonlocal pandas_conversion_seconds
                chunk_iterator = iter(chunks)
                while True:
                    started = perf_counter()
                    try:
                        chunk = next(chunk_iterator)
                    except StopIteration:
                        break
                    chunk_read_seconds += perf_counter() - started
                    started = perf_counter()
                    pixels = process_chunk(chunk)
                    low_memory_processing_seconds += perf_counter() - started
                    started = perf_counter()
                    batch = pixels.to_pandas()
                    pandas_conversion_seconds += perf_counter() - started
                    yield batch

            cooler_started = perf_counter()
            with adaptive_cooler_storage(bins) as storage_dtypes:
                logger.info(
                    "Cooler storage dtypes: bin IDs=%s, coordinates=%s",
                    storage_dtypes["bin_id"].name,
                    storage_dtypes["coordinate"].name,
                )
                create_cooler(str(output), bins, timed_process_chunk_to_cool(chunks),
                              triucheck=False, dupcheck=False, boundscheck=False,)
            cooler_total_seconds = perf_counter() - cooler_started
            logger.debug(
                "pairs2cool low-memory Parquet read completed in %.3f s.",
                chunk_read_seconds,
            )
            logger.debug(
                "pairs2cool low-memory chunk bin/group/sort completed in %.3f s.",
                low_memory_processing_seconds,
            )
            logger.debug(
                "pairs2cool Polars-to-Pandas conversion completed in %.3f s.",
                pandas_conversion_seconds,
            )
            logger.debug(
                "pairs2cool Cooler/HDF5 write completed in %.3f s.",
                max(
                    0.0,
                    cooler_total_seconds
                    - chunk_read_seconds
                    - low_memory_processing_seconds
                    - pandas_conversion_seconds,
                ),
            )
        
        else:
            chunks = list(map(lambda x: Path(x).absolute(), chunks))
            chrom_names = list(raw_contigsizes.index)
            bin_offsets = [int(raw_bin_offsets[chrom]) for chrom in chrom_names]
            columns = (
                ["chrom1", "pos1", "chrom2", "pos2", "mapq"]
                if is_with_mapq
                else ["chrom1", "pos1", "chrom2", "pos2"]
            )
            pl.enable_string_cache()
            pixels = pl.scan_parquet(chunks).select(columns)
            if is_with_mapq and min_mapq > 1:
                pixels = pixels.filter(pl.col("mapq") >= min_mapq)

            bin_id_type = (
                pl.Int64 if self._schema["pos1"] == pl.UInt64 else pl.Int32
            )
            chrom_type = pl.Enum(chrom_names)
            offset_db = dict(enumerate(bin_offsets))

            def offset_expr(column):
                return (
                    pl.col(column)
                    .cast(chrom_type)
                    .to_physical()
                    .replace(offset_db, default=None)
                    .cast(bin_id_type)
                )

            pixels = pixels.select(
                (
                    (pl.col("pos1") // binsize).cast(bin_id_type)
                    + offset_expr("chrom1")
                ).alias("bin1_id"),
                (
                    (pl.col("pos2") // binsize).cast(bin_id_type)
                    + offset_expr("chrom2")
                ).alias("bin2_id"),
            ).drop_nulls(subset=["bin1_id", "bin2_id"])
            pixels = pixels.with_columns(
                pl.min_horizontal("bin1_id", "bin2_id").alias("bin1_id"),
                pl.max_horizontal("bin1_id", "bin2_id").alias("bin2_id"),
            )
            pixel_query = (
                pixels.group_by(["bin1_id", "bin2_id"])
                .agg(pl.len().alias("count"))
                .sort(["bin1_id", "bin2_id"])
            )
            pixels, profile = pixel_query.profile()

            profile_rows = list(profile.iter_rows(named=True))
            group_by_seconds = sum(
                (row["end"] - row["start"]) / 1_000_000
                for row in profile_rows
                if "group_by" in row["node"]
            )
            sort_seconds = sum(
                (row["end"] - row["start"]) / 1_000_000
                for row in profile_rows
                if row["node"].startswith("sort(")
            )
            polars_total_seconds = (
                max((row["end"] for row in profile_rows), default=0) / 1_000_000
            )
            scan_and_bin_seconds = max(
                0.0, polars_total_seconds - group_by_seconds - sort_seconds
            )
            logger.debug(
                "pairs2cool Parquet scan and binning completed in %.3f s.",
                scan_and_bin_seconds,
            )
            logger.debug(
                "pairs2cool global pixel group-by completed in %.3f s.",
                group_by_seconds,
            )
            logger.debug(
                "pairs2cool global pixel sort completed in %.3f s.",
                sort_seconds,
            )
            logger.debug(
                "pairs2cool Polars pipeline completed in %.3f s (%d aggregated pixels).",
                polars_total_seconds,
                pixels.height,
            )

            if use_cn and copy_numbers:
                raw_bin_to_contig = np.repeat(
                    np.arange(len(raw_bin_counts), dtype=np.int64),
                    raw_bin_counts.to_numpy(dtype=np.int64),
                )
                raw_bin_local = np.arange(len(raw_bins), dtype=np.int64) - np.repeat(
                    raw_bin_offsets.to_numpy(dtype=np.int64),
                    raw_bin_counts.to_numpy(dtype=np.int64),
                )
                raw_names = list(raw_bin_counts.index)
                expanded_offsets = {
                    contig: [
                        int(bin_offset_db[self._copy_name(contig, copy_index)])
                        for copy_index in range(1, copy_numbers.get(contig, 1) + 1)
                    ]
                    for contig in raw_names
                }
                distributed = defaultdict(int)
                for row in pixels.iter_rows(named=True):
                    bin1 = int(row["bin1_id"])
                    bin2 = int(row["bin2_id"])
                    count = int(row["count"])
                    contig1 = raw_names[raw_bin_to_contig[bin1]]
                    contig2 = raw_names[raw_bin_to_contig[bin2]]
                    local1 = int(raw_bin_local[bin1])
                    local2 = int(raw_bin_local[bin2])
                    offsets1 = expanded_offsets[contig1]
                    offsets2 = expanded_offsets[contig2]
                    if contig1 == contig2:
                        targets = [
                            (offset + local1, offset + local2)
                            for offset in offsets1
                        ]
                    else:
                        targets = [
                            (offset1 + local1, offset2 + local2)
                            for offset1 in offsets1
                            for offset2 in offsets2
                        ]
                    targets = [tuple(sorted(target)) for target in targets]
                    quotient, remainder = divmod(count, len(targets))
                    rotation = self._stable_rotation(
                        bin1, bin2, modulus=len(targets)
                    )
                    for target_index, target in enumerate(targets):
                        target_count = quotient + int(
                            (target_index - rotation) % len(targets) < remainder
                        )
                        if target_count:
                            distributed[target] += target_count
                pixels = pl.DataFrame(
                    {
                        "bin1_id": [target[0] for target in sorted(distributed)],
                        "bin2_id": [target[1] for target in sorted(distributed)],
                        "count": [distributed[target] for target in sorted(distributed)],
                    },
                    schema={
                        "bin1_id": pl.Int64,
                        "bin2_id": pl.Int64,
                        "count": pl.Int64,
                    },
                )

            def pixel_batches():
                nonlocal pandas_conversion_seconds
                batch_size = 1_000_000
                for offset in range(0, pixels.height, batch_size):
                    started = perf_counter()
                    batch = pixels.slice(offset, batch_size).to_pandas()
                    pandas_conversion_seconds += perf_counter() - started
                    yield batch

            pandas_conversion_seconds = 0.0
            cooler_started = perf_counter()
            with adaptive_cooler_storage(bins, threads=self.threads) as storage_dtypes:
                logger.debug(
                    "Cooler storage dtypes: bin IDs=%s, coordinates=%s",
                    storage_dtypes["bin_id"].name,
                    storage_dtypes["coordinate"].name,
                )
                create_cooler(
                    str(output),
                    bins,
                    pixel_batches(),
                    dtypes={"count": np.int32},
                    triucheck=False,
                    dupcheck=False,
                    boundscheck=False,
                    ordered=True,
                )
            cooler_total_seconds = perf_counter() - cooler_started
            logger.debug(
                "pairs2cool Polars-to-Pandas conversion completed in %.3f s.",
                pandas_conversion_seconds,
            )
            logger.debug(
                "pairs2cool Cooler/HDF5 write completed in %.3f s.",
                max(0.0, cooler_total_seconds - pandas_conversion_seconds),
            )
            logger.debug(
                "pairs2cool Cooler output pipeline completed in %.3f s.",
                cooler_total_seconds,
            )

        logger.info(f"Successful output cooler file into `{output}`.")
        logger.info(
            "pairs2cool total conversion completed in %.3f s.",
            perf_counter() - total_started,
        )
    
    def write(self):
        """
        Write the .pqs file to the given path.
        """
        pass
    
    def to_hg_df(self, chunks, contig_idx, 
                 min_mapq=1, edge_length=0,
                 split_length=None, split_contig_boundarys=None,
                 bed=None, hcr_binsize=10000, max_q0_ratio=2.0,
                 shard_reader=None):
        from intervaltree import IntervalTree
        pl.enable_string_cache()
        contigsizes = self.contigsizes_db

        is_with_mapq = self._metadata.get("is_with_mapq", True)
        base = Path(self.path) if self.path else None


        def _map_chunk_path(chunk_path: str) -> Path:
            p = Path(chunk_path)
            if base is None:
                return p

            try:
                rel = p.resolve().relative_to(base.resolve())
            except Exception:
                return p

            if len(rel.parts) >= 2 and rel.parts[0] in ("q0", "q1"):
                fname = rel.parts[-1]
                if is_with_mapq and min_mapq >= 1:
                    return base / "q1" / fname
                else:
                    return base / "q0" / fname
            return p
        
        if is_with_mapq and base is not None:
            chunks = [str(_map_chunk_path(c)) for c in chunks]       

            
        q0_sample_prob = 1.0
        if is_with_mapq and min_mapq == 0 and base is not None and max_q0_ratio is not None and max_q0_ratio != 0:
            mc = _read_metadata_counts(str(base))
            if mc is not None:
                q0_total = mc["q0_records"]
                q1_total = mc["q1_records"]
                q0_only = max(q0_total - q1_total, 0)
                if q0_only > 0 and q1_total >= 0:
                    target = min(q0_only, int(max_q0_ratio * q1_total))
                    q0_sample_prob = min(1.0, target / q0_only) if q0_only > 0 else 1.0
                    logger.info(
                        f"q0 sampling enabled: q1={q1_total}, q0_only={q0_only}, "
                        f"max_q0_ratio={max_q0_ratio} => q0_sample_prob={q0_sample_prob:.4f}"
                    )
            else:
                logger.info("No _metadata_counts found; q0 sampling falls back to full q0_only (prob=1.0).")

        def _to_paths(chunks, subdir: str):
            out = []
            for c in chunks:
                p = Path(c)
                if base is None:
                    out.append(p)
                    continue
                try:
                    rel = p.resolve().relative_to(base.resolve())
                except Exception:
                    if p.name.endswith(".parquet"):
                        out.append(base / subdir / p.name)
                    else:
                        out.append(p)
                    continue
                if len(rel.parts) >= 2 and rel.parts[0] in ("q0", "q1"):
                    out.append(base / subdir / rel.parts[-1])
                else:
                    out.append(p)
            return out

        

        if bed is None:
            bed_dict = None
        else:
            bed_df = pl.read_csv(bed, separator="\t", has_header=False,
                                columns=[0, 1, 2], new_columns=['chrom', 'start', 'end'])

            if edge_length > 0:
                bed_df = bed_df.with_columns([
                    pl.col('chrom').map_elements(contigsizes.get).alias('length')
                ]).filter(
                    (pl.col('start') < edge_length) | (pl.col('end') > pl.col('length') - edge_length)
                )
 
            bed_df = bed_df.to_pandas()
            bed_df.set_index(['chrom'], inplace=True)
            bed_df['region'] = bed_df.apply(lambda x: (x['start'], x['end']), axis=1)
            bed_dict = defaultdict(list)

            for chrom, region in bed_df.groupby(level=0):
                bed_dict[chrom] = region['region'].values.tolist()
                # bed_dict[chrom] = (region['start'].values, region['end'].values)
                # bed_dict[chrom] = IntervalTree.from_tuples(region['region'])

        logger.info("Parsing pqs ...")

        args = []

        if is_with_mapq and min_mapq == 0 and base is not None:
            q1_chunks = _to_paths(chunks, "q1")
            q0_chunks = _to_paths(chunks, "q0")

            for chunk in q1_chunks:
                args.append((Path(chunk).absolute(), bed_dict, contigsizes, contig_idx, 1, edge_length,
                             self.schema, split_length, split_contig_boundarys, True, 1.0))
            for chunk in q0_chunks:
                args.append((Path(chunk).absolute(), bed_dict, contigsizes, contig_idx, 0, edge_length,
                             self.schema, split_length, split_contig_boundarys, True, q0_sample_prob))
        else:
            for chunk in chunks:
                args.append((Path(chunk).absolute(), bed_dict, contigsizes, contig_idx, min_mapq, edge_length,
                             self.schema, split_length, split_contig_boundarys, is_with_mapq, 1.0))


        # Joint rescue shares raw frames before the original graph filters.
        # Its reducer lives in this process, so callback workers use threads.
        parallel_options = {
            "backend": "threading" if shard_reader is not None else PolarsLimitedLokyBackend()
        }
        try:
            results = Parallel(n_jobs=self.threads, return_as='generator', **parallel_options)(
                delayed(process_chunk_hg)(*arg, shard_reader=shard_reader) for arg in args
            )
        except TypeError:
            results = Parallel(n_jobs=self.threads, **parallel_options)(
                delayed(process_chunk_hg)(*arg, shard_reader=shard_reader) for arg in args
            )


        results = list(filter(lambda x: x is not None, results))
        results = list(filter(lambda x: len(x) > 0, results))
        if len(results) == 0:
            logger.warning("No data found in the given region.")
            return
        
        hg_df = pl.concat(results)

        return hg_df

    def to_cis_depth_df(self, chunks, window_size=500, min_mapq=0):
        pl.enable_string_cache()
        is_with_mapq = self._metadata["is_with_mapq"]   
        args = []
        for chunk in chunks:
            args.append((chunk, window_size, min_mapq, is_with_mapq))
        
        results = Parallel(n_jobs=self.threads, backend=PolarsLimitedLokyBackend())(
                    delayed(process_chunk_cis_depth)(*arg) for arg in args
                )
        
        cis_depth_df = pl.concat(results).collect() 

        return cis_depth_df.to_pandas()
    
    def to_clm(self, chunks, output,
               min_mapq=0,
               min_count=1):
        """
        Convert the .pqs file to .clm file.
        """
        pl.enable_string_cache()

        is_with_mapq = self._metadata["is_with_mapq"]    

        args = []
        

        with TemporaryDirectory(suffix="_clm", delete=False, dir="./") as tmpdir:
            for chunk in chunks:
                args.append((chunk, self.contigsizes_db, self._schema, min_mapq, is_with_mapq, tmpdir))
            Parallel(n_jobs=self.threads, backend=PolarsLimitedLokyBackend())(
                delayed(process_chunk_clm)
                (*arg) for arg in args
            )
        
        cmd = ["cphasing-rs", "clm-merge", tmpdir, "-o", output]
        
        flag = run_cmd(cmd, log=os.devnull)
        assert flag == 0, "Failed to merge the clm files."

    
    def intersect(self, chunks, bed, output, min_mapq=1):
        from intervaltree import IntervalTree
        is_with_mapq = self._metadata["is_with_mapq"]
        bed_df = pl.read_csv(bed, separator="\t", has_header=False,
                             columns=[0, 1, 2], new_columns=['chrom', 'start', 'end'])
        bed_df = bed_df.to_pandas()
        bed_df.set_index(['chrom'], inplace=True)
        bed_df['region'] = bed_df.apply(lambda x: (x['start'], x['end']), axis=1)
        bed_dict = defaultdict(list)
        for chrom, region in bed_df.groupby(level=0):
            # bed_dict[chrom] = IntervalTree.from_tuples(region['region'])
            bed_dict[chrom] = region['region'].values.tolist()

        Path(output).mkdir(exist_ok=True)
        Path(f"{output}/q0").mkdir(exist_ok=True)
        Path(f"{output}/q1").mkdir(exist_ok=True)
      
        Parallel(n_jobs=self.threads, backend=PolarsLimitedLokyBackend())(
            delayed(process_chunk_intersect_global)(chunk, bed_dict, is_with_mapq, min_mapq, output) for chunk in chunks
        )

        shutil.copy(f"{self.path}/_contigsizes", output)
        shutil.copy(f"{self.path}/_metadata", output)
        shutil.copy(f"{self.path}/_readme", output)
    
        logger.info(f"Successful output intersect file into `{output}`.")


    def to_pairs(self, chunks, output):
        """
        Convert the .pqs file to .pairs file.
        """
        pass
    
    
    def from_pairs(self, pairs,
                   path=None,
                   chunksize=1e5):
        """
        Create a .pqs file from the given pairs.
        """
        assert path is not None or self.path is not None, "Please provide a path to save the .pqs file."
        if path is None:
            path = self.path
        
        chunksize = int(chunksize)

        if Path(path).exists():
            logger.warning(f"The path `{path}` already exists, the content will be overwritten.")
            try:
                exist_chunksize = int(eval(open(Path(path) / "_metadata", "r").read())["chunksize"])
                if exist_chunksize > chunksize:
                    logger.warning(f"The chunksize of the existing .pqs file is {exist_chunksize}, "
                                    f"which is larger than the given chunksize {chunksize}.")
                    logger.warning(f"Remove the existing .pqs file.")

                    shutil.rmtree(f"{path}/q0")
                    shutil.rmtree(f"{path}/q1")
            except:
                pass 

        p = Pairs2(pairs)
        is_pairs_with_mapq = p.is_pairs_with_mapq()
        logger.debug(f"pairs with mapq: {is_pairs_with_mapq}")
        contigsizes = p.chromsizes
        max_size = max(contigsizes["length"])
        if is_pairs_with_mapq:
            columns = list(range(8))
            if max_size < 2**32:
                schema = PAIRS_SCHEMA_32
                dtypes = PAIRS_DTYPES_32
                HEADER = PAIRS_HEADER
            else:
                schema = PAIRS_SCHEMA_64
                dtypes = PAIRS_DTYPES_64
                HEADER = PAIRS_HEADER
        else:
            columns = list(range(7))
            if max_size < 2**32:
                schema = PAIRS_SCHEMA_32
                schema.pop("mapq")
                dtypes = PAIRS_DTYPES_32
                HEADER = PAIRS_HEADER_WITHOUT_MAPQ
            else:
                schema = PAIRS_SCHEMA_64
                schema.pop("mapq")
                dtypes = PAIRS_DTYPES_64
                HEADER = PAIRS_HEADER_WITHOUT_MAPQ
        

        Path(path).mkdir(exist_ok=True)
        pairs_path = Path(pairs).absolute()
        q0 = Path(path).absolute() / "q0"
        q1 = Path(path).absolute() / "q1"
        q0.mkdir(exist_ok=True)
        q1.mkdir(exist_ok=True)
        with TemporaryDirectory(suffix="_split_pairs", delete=True, dir="./") as tmpdir:
            os.chdir(tmpdir)

            cmd0 = decompress_cmd(str(pairs_path))

            cmd = [
                "cphasing-rs",
                "pairs-split",
                "-",
                "--chunksize",
                str(int(chunksize)),
                " 2>/dev/null",
            ] 
            os.system(" ".join(cmd0) + " 2>/dev/null" + " | " + " ".join(cmd))

            args = []
            for i, chunk in enumerate(natsorted(os.listdir())):
                args.append((i, chunk, q0, q1, columns, schema, is_pairs_with_mapq))


            Parallel(n_jobs=self.threads, backend=PolarsLimitedLokyBackend())(
                delayed(process_chunk_split_pairs)(*arg) for arg in args
            )

            metadata = {
                "format-version": __PQS_VERSION__,
                "format-url": __url__,
                "creation_time": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
                "is_pqs": True,
                "format": "pairs",
                "chunksize": chunksize,
                "is_with_mapq": is_pairs_with_mapq,
                "columns": HEADER,
                "dtypes": dtypes,
                "schema": schema
            }

            os.chdir('..')
        
        contigsizes.to_csv(Path(path) / "_contigsizes", sep="\t", header=False, index=False)
        with open(Path(path) / "_metadata", "w") as f:
            pprint.pprint(metadata, f, sort_dicts=False)
        with open(Path(path) / "_readme", "w") as f:
            f.write(self._readme)

        logger.info(f"Successful output .pqs file into `{path}`.")

    def from_porec_table(self, porec):
        """
        Create a .pqs file from the given porec table.
        """
        pass


def process_chunk_to_depth_global(chunk, binsize, chromsizes_db,
                                 min_mapq, is_with_mapq):

    columns = (
        ["chrom1", "pos1", "chrom2", "pos2", "mapq"]
        if is_with_mapq
        else ["chrom1", "pos1", "chrom2", "pos2"]
    )

    chunk = pl.read_parquet(chunk,
                            columns=columns)
    
    if min_mapq > 1:
        if is_with_mapq:
            chunk = chunk.filter(pl.col("mapq") >= min_mapq)

    chunk = chunk.with_columns(
        ((pl.col('pos1')) // binsize).alias('pos1'),
        ((pl.col('pos2')) // binsize).alias('pos2')
    )
    chunk1 = (
        chunk.select(["chrom1", "pos1", "mapq"])
        .group_by(["chrom1", "pos1"])
        .agg([pl.col("mapq").count().alias("count")])
    )
    chunk2 = (
        chunk.select(["chrom2", "pos2", "mapq"])
        .group_by(["chrom2", "pos2"])
        .agg([pl.col("mapq").count().alias("count")])
    )

    chunk1 = chunk1.with_columns(
        ((pl.col('pos1') + 1) * binsize - binsize).alias('start'),
        ((pl.col('pos1') + 1) * binsize).alias('end')
    ).drop(['pos1'])

    chunk2 = chunk2.with_columns(
        ((pl.col('pos2') + 1) * binsize - binsize).alias('start'),
        ((pl.col('pos2') + 1) * binsize).alias('end')
    ).drop(['pos2'])

    chunk1 = chunk1.select(['chrom1', 'start', 'end', 'count'])
    chunk2 = chunk2.select(['chrom2', 'start', 'end', 'count'])

    chunk1.columns = ['chrom', 'start', 'end', 'count']
    chunk2.columns = ['chrom', 'start', 'end', 'count']
    

    chunk1 = chunk1.with_columns([
        pl.col('chrom').map_elements(chromsizes_db.get).alias('length')
    ])

    chunk1 = chunk1.with_columns([
        pl.when(pl.col('end') > pl.col('length'))
        .then(pl.col('length'))
        .otherwise(pl.col('end'))
        .alias('end')
    ])
    chunk1 = chunk1.drop(['length'])

    chunk2 = chunk2.with_columns([
        pl.col('chrom').map_elements(chromsizes_db.get).alias('length')
    ])

    chunk2 = chunk2.with_columns([
        pl.when(pl.col('end') > pl.col('length'))
        .then(pl.col('length'))
        .otherwise(pl.col('end'))
        .alias('end')
    ])
    chunk2 = chunk2.drop(['length'])

    return chunk1, chunk2

def process_chunk_intersect_global(chunk_name, bed_dict, is_with_mapq, min_mapq, output):

    chunk = pl.read_parquet(chunk_name)
    chunk_name = Path(chunk_name).stem
    if min_mapq > 1:
        chunk = chunk.filter(pl.col("mapq") >= min_mapq)

    chunk = chunk.filter(
        pl.struct(["chrom1", "pos1"]).apply(lambda x: is_in_regions(x["chrom1"], x["pos1"], bed_dict)), 
        pl.struct(["chrom2", "pos2"]).apply(lambda x: is_in_regions(x["chrom2"], x["pos2"], bed_dict))
    )

    chunk.write_parquet(f"{output}/q0/{chunk_name}.parquet")
    if is_with_mapq:
        chunk = chunk.filter(pl.col("mapq") >= 1)
    chunk.write_parquet(f"{output}/q1/{chunk_name}.parquet")

def is_in_regions2(chrom, pos, bed_dict):
    if chrom not in bed_dict:
        return False
    
    return bed_dict[chrom].overlaps(pos)

def is_in_regions(chrom, pos, bed_dict):
    if chrom not in bed_dict:
        return False

    intervals = bed_dict[chrom]
    if len(intervals) == 0:
        return False 
  
    idx = bisect.bisect_right(intervals, (pos, float('inf')))  

    if idx == 0:
        return False
    
    start, end = intervals[idx - 1]

    return start <= pos < end


def process_chunk_hg(chunk_name, bed_dict, contigsizes,
                     contig_idx, min_mapq, edge_length, schema,
                     split_length=None, split_contig_boundarys=None,
                     is_with_mapq=True,
                     q0_only_sample_prob=1.0, shard_reader=None):
    pl.enable_string_cache()
    if not Path(chunk_name).exists():
        return None
    
    
    columns = ["chrom1", "pos1", "chrom2", "pos2"] + (["mapq"] if is_with_mapq else [])
    chunk = (pl.scan_parquet(chunk_name).select(columns) if shard_reader is None else
             shard_reader(chunk_name, columns=columns).lazy())
    chunk_name = Path(chunk_name).stem


    if is_with_mapq:
        if min_mapq > 1:
            chunk = chunk.filter(pl.col("mapq") >= min_mapq)
        elif min_mapq == 0:
            chunk = chunk.filter(pl.col("mapq") == 0)
  
    chunk = chunk.collect()

    if is_with_mapq and min_mapq == 0 and q0_only_sample_prob < 1.0 and chunk.height > 0:
        frac = max(0.0, min(1.0, float(q0_only_sample_prob)))
        chunk = chunk.sample(fraction=frac, with_replacement=False, seed=0)


    if split_length and split_contig_boundarys:
        edge_length = 0

    if edge_length > 0:
        mapping_df = pl.DataFrame(
            {
                "chrom": list(contigsizes.keys()),
                "length": list(contigsizes.values()),
            }
        ).with_columns(
            pl.col("chrom").cast(pl.Categorical)
        )
        
        mapping1 = mapping_df.rename({"chrom": "chrom1"})
        chunk = (
            chunk
            .join(mapping1, on="chrom1", how="inner")
            .rename({"length": "length1"})
        )

        mapping2 = mapping_df.rename({"chrom": "chrom2"})
        chunk = (
            chunk
            .join(mapping2, on="chrom2", how="inner")
            .rename({"length": "length2"})
        )
        chunk = (
            chunk
            .filter(
                (
                    ((pl.col("pos1") < edge_length)
                     | (pl.col("pos1") > (pl.col("length1") - edge_length)))
                    & ((pl.col("pos2") < edge_length)
                       | (pl.col("pos2") > (pl.col("length2") - edge_length)))
                )
            ).select(columns)
        )

    if bed_dict:
        # chunk = chunk.filter(
        #     pl.struct(["chrom1", "pos1"]).apply(
        #         lambda x: is_in_regions(x["chrom1"], x["pos1"], bed_dict),
                
                
        #     ),
        #     pl.struct(["chrom2", "pos2"]).apply(
        #         lambda x: is_in_regions(x["chrom2"], x["pos2"], bed_dict),
                
        #     ),
        # )
        logger.warning("incomplete, skip the filter of bed regions.")
        pass 
    

    if split_length and split_contig_boundarys:

        chunk = (
            chunk.with_columns((pl.col("pos1") // split_length).alias('sub_idx1'),
                               (pl.col("pos2") // split_length).alias('sub_idx2'),
            )   
        )
        split_map = pl.DataFrame(
            {
                "chrom": list(split_contig_boundarys.keys()),
                "init_idx": list(split_contig_boundarys.values()),
            }
        ).with_columns(
            pl.col("chrom").cast(pl.Categorical)
        )

        chunk = (
            chunk
            .join(split_map, left_on="chrom1", right_on="chrom", how="inner")
            .rename({"init_idx": "init_idx1"})
        )
        chunk = (
            chunk
            .join(split_map, left_on="chrom2", right_on="chrom", how="inner")
            .rename({"init_idx": "init_idx2"})
        )
   

        chunk = chunk.with_columns(
            (pl.col("init_idx1") + pl.col("sub_idx1")).alias("chrom1"),
            (pl.col("init_idx2") + pl.col("sub_idx2")).alias("chrom2"),
        ).drop(["sub_idx1", "sub_idx2", "init_idx1", "init_idx2"])

        chunk = chunk.drop_nulls(subset=["chrom1", "chrom2"])

    else: 
        mapping_df = pl.DataFrame(
            {
                "chrom": list(contig_idx.keys()),
                "chrom_idx": list(contig_idx.values()),
            }
        ).with_columns(
            pl.col("chrom").cast(pl.Categorical)
        )
     
        mapping1 = mapping_df.rename({"chrom": "chrom1"})
        chunk = chunk.join(mapping1, on="chrom1", how="inner")
        chunk = chunk.drop("chrom1").rename({"chrom_idx": "chrom1"})
        
        mapping2 = mapping_df.rename({"chrom": "chrom2"})
        chunk = chunk.join(mapping2, on="chrom2", how="inner")
        chunk = chunk.drop("chrom2").rename({"chrom_idx": "chrom2"})

        chunk = chunk.drop_nulls(subset=["chrom1", "chrom2"])

        # chunk = chunk.with_columns(
        #     pl.col("chrom1").map_elements(contig_idx.get, skip_nulls=False).alias("chrom1"),
        #     pl.col("chrom2").map_elements(contig_idx.get, skip_nulls=False).alias("chrom2"),
        # ).drop_nulls(subset=["chrom1", "chrom2"])

    return chunk



def process_chunk_clm(chunk, contigsizes_db, schema,
                      min_mapq=0, is_with_mapq=True,
                      tmp_dir="."):
    pl.enable_string_cache()

    columns = ["chrom1", "pos1", "chrom2", "pos2", "mapq"] if is_with_mapq else ["chrom1", "pos1", "chrom2", "pos2"]
    
    chunk_name = Path(chunk).stem

    chunk = pl.read_parquet(chunk, columns=columns)
    if min_mapq > 1:
        if is_with_mapq:
            chunk = chunk.filter(pl.col("mapq") >= min_mapq).drop("mapq")   

    chunk = chunk.filter(pl.col("chrom1") != pl.col("chrom2"))
    chunk = chunk.with_columns(
        pl.col("chrom1")
        .map_elements(contigsizes_db.get)
        .cast(schema["pos1"])
        .alias("length1"),
        pl.col("chrom2")
        .map_elements(contigsizes_db.get)
        .cast(schema["pos2"])
        .alias("length2"),
    )

    chunk = chunk.with_columns(
        ((pl.col("length1") - pl.col("pos1")) + pl.col("pos2") )
        .cast(pl.String)
        .alias("++"),
        (
            (pl.col("length1") - pl.col("pos1")) 
            + (pl.col("length2") - pl.col("pos2")) 
        )
        .cast(pl.String)
        .alias("+-"),
        (pl.col("pos1") + pl.col("pos2"))
        .cast(pl.String)
        .alias("-+"),
        (pl.col("pos1") + (pl.col("length2") - pl.col("pos2")))
        .cast(pl.String)
        .alias("--"),
    )

    chunk = chunk.drop(['length1', 'length2', 'pos1', 'pos2'])
    try:
        chunk = chunk.unpivot(["++", "+-", "-+", "--"], index=["chrom1", "chrom2"])
    except AttributeError:
        logger.error("The version of polars is too low, please update to the version of >= 1.*")
        sys.exit(1)

    chunk = (
        chunk.group_by(["chrom1", "chrom2", "variable"])
        .agg(pl.col("value"))
        .sort(["chrom1", "chrom2", "variable"])
    )

    chunk = chunk.with_columns(
        (
            pl.col("chrom1")
            + pl.col("variable").str.slice(0, 1)
            + pl.lit(" ")
            + pl.col("chrom2")
            + pl.col("variable").str.slice(1, 1)
        ).cast(Categorical).alias("chrom"),
    ).drop(["chrom1", "chrom2", "variable"])

    chunk = chunk.with_columns(
        # (pl.col("chrom1") + pl.col("variable").str.slice(0, 1) + pl.lit(" ") + pl.col("chrom2") + pl.col("variable").str.slice(1, 1)).alias("chrom"),
        pl.col("value").list.eval(pl.element().len()).alias("count").map_elements(lambda x: x[0]),
        pl.col("value").list.eval(pl.element().str.join(" ")).alias("value").map_elements(lambda x: x[0]),

    ).select(["chrom", "count", "value"])


    chunk.write_csv(f"{tmp_dir}/{chunk_name}.clm", include_header=False, separator="\t")
    
    # return chunk

def process_chunk_cis_depth(chunk, window_size, min_mapq, is_with_mapq):
    chunk = pl.scan_parquet(chunk).select(["chrom1", "pos1", "chrom2", "pos2", "mapq"])
    if is_with_mapq:
        if min_mapq > 1:
            chunk = chunk.filter(pl.col("mapq") >= min_mapq)
        else:
            chunk = chunk.drop("mapq")

    chunk = chunk.filter(pl.col("chrom1") == pl.col("chrom2")).drop("chrom2")

    chunk = chunk.with_columns(
        (pl.when(pl.col('pos1') > pl.col('pos2'))
            .then(pl.col('pos2'))
            .otherwise(pl.col('pos1'))).alias('pos1'),
        (pl.when(pl.col('pos1') > pl.col('pos2'))
            .then(pl.col('pos1'))
            .otherwise(pl.col('pos2'))).alias('pos2')
    )

    chunk = chunk.with_columns(
        (pl.col('pos1') - 1) // window_size,
        (pl.col('pos2') - 1) // window_size,
    )

    return chunk


def process_chunk_split_pairs(i, chunk, q0, q1, columns, schema, is_pairs_with_mapq):
    chunk = pl.read_csv(
        chunk,
        separator="\t",
        has_header=False,
        comment_prefix="#",
        new_columns=PAIRS_HEADER,
        schema=schema,
        columns=columns,
        truncate_ragged_lines=True,
    )
    chunk = chunk.cast(schema)
    chunk.write_parquet(q0 / f"{i}.parquet")
    if is_pairs_with_mapq:
        chunk = chunk.filter(pl.col("mapq") >= 1)
    chunk.write_parquet(q1 / f"{i}.parquet")
