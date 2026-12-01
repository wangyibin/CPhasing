"""Tiny, real Parquet archives for pipeline regression tests."""
from pathlib import Path
import polars as pl


def make_pqs(path, contact_format="pairs", value=1):
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    if contact_format == "pairs":
        data = dict(read_idx=[value], chrom1=["ctg1"], chrom2=["ctg1"],
                    pos1=[1], pos2=[2], strand1=["+"], strand2=["-"], mapq=[60])
    else:
        data = dict(read_idx=[value], read_length=[100], read_start=[0], read_end=[10],
                    strand=["+"], chrom=["ctg1"], start=[1], end=[2],
                    mapping_quality=[60], identity=[1.0], filter_reason=["pass"])
    frame = pl.DataFrame(data)
    for quality in ("q0", "q1"):
        (path / quality).mkdir(exist_ok=True)
        frame.write_parquet(path / quality / "0.parquet")
    (path / "_metadata").write_text(str(dict(is_pqs=True, format=contact_format,
        is_with_mapq=True, schema={}, columns=list(data), read_idx_scope="shard")))
    (path / "_contigsizes").write_text("ctg1\t1000\n")
    (path / "_metadata_counts").write_text("q0_records\t1\nq1_records\t1\n")
    return path
