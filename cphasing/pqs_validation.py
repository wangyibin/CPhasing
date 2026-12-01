"""Shared PQS structural validation (Parquet footers, not full page scans)."""
import ast
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class PQSValidation:
    valid: bool
    contact_format: str = None
    q0_records: int = 0
    q1_records: int = 0
    error: str = None
    with_mapq: bool = True


def validate_pqs(path, expected_format=None):
    """Validate an archive without loading contact tables or evaluating metadata.

    Legacy archives without counts remain readable when both partitions contain
    readable shards. Missing whole shards can only be detected with counts.
    Empty partitions require either a readable zero-row shard or explicit counts.
    """
    try:
        import pyarrow.parquet as pq

        path = Path(path)
        if not path.is_dir():
            raise ValueError("PQS directory does not exist")
        if any(Path(f"{p}.partial").exists() for p in (path, path.resolve())):
            raise ValueError("unfinished .partial output exists")
        tree = ast.parse((path / "_metadata").read_text(), mode="eval").body
        if not isinstance(tree, ast.Dict):
            raise ValueError("_metadata must contain a dictionary")
        fields = {}
        for key, value in zip(tree.keys, tree.values):
            key = ast.literal_eval(key)
            if key in fields:
                raise ValueError(f"duplicate metadata field: {key}")
            fields[key] = value
        if ast.literal_eval(fields["is_pqs"]) is not True:
            raise ValueError("is_pqs must be True")
        contact_format = ast.literal_eval(fields["format"])
        if contact_format not in {"pairs", "concat", "porec"}:
            raise ValueError(f"unsupported PQS format: {contact_format}")
        if expected_format and contact_format != expected_format:
            raise ValueError(f"expected {expected_format} PQS, found {contact_format}")
        contigs = set()
        for line in (path / "_contigsizes").read_text().splitlines():
            if not line.strip():
                continue
            name, length = line.split()
            if name in contigs or int(length) < 0:
                raise ValueError("duplicate contig or negative length in _contigsizes")
            contigs.add(name)
        if not contigs:
            raise ValueError("_contigsizes is empty")
        if contact_format == "pairs":
            required = {"read_idx", "chrom1", "pos1", "chrom2", "pos2", "strand1", "strand2"}
            mapq = "mapq"
        else:
            required = {"read_idx", "chrom", "start", "end"}
            mapq = "mapping_quality"
        with_mapq = ast.literal_eval(fields.get("is_with_mapq", ast.Constant(True)))
        if not isinstance(with_mapq, bool):
            raise ValueError("is_with_mapq must be boolean")
        if with_mapq:
            required.add(mapq)
        # Some legacy concat archives contain only the contact coordinates.
        # When a writer declares additional columns, every shard must have them.
        if "columns" in fields:
            columns = ast.literal_eval(fields["columns"])
            if not isinstance(columns, list) or not all(isinstance(c, str) for c in columns):
                raise ValueError("columns must be a list of column names")
            required.update(columns)
        if contact_format == "pairs":
            # Older pairs writers used read_id (or omitted read IDs) while
            # declaring read_idx in metadata. Each row is already a contact;
            # unlike concat/porec, pairs do not need IDs to group alignments.
            required.discard("read_idx")
        counts = None
        counts_path = path / "_metadata_counts"
        if counts_path.exists():
            counts = {}
            for line in counts_path.read_text().splitlines():
                if not line.strip() or line.lstrip().startswith("#"):
                    continue
                key, value = line.split()
                if key in counts or int(value) < 0:
                    raise ValueError(f"invalid or duplicate count: {key}")
                counts[key] = int(value)
            if not {"q0_records", "q1_records"} <= counts.keys():
                raise ValueError("_metadata_counts must include q0_records and q1_records")
        totals = []
        for quality in ("q0", "q1"):
            directory = path / quality
            if not directory.is_dir():
                raise ValueError(f"missing {quality} directory")
            shards = list(directory.iterdir())
            if not shards and counts is None:
                # Without MAPQ, older writers deliberately leave q1 empty.
                if quality != "q1" or with_mapq:
                    raise ValueError(f"empty {quality} lacks _metadata_counts")
            rows = 0
            for shard in shards:
                if shard.suffix != ".parquet" or not shard.is_file():
                    raise ValueError(f"unexpected partition entry: {shard}")
                try:
                    metadata = pq.read_metadata(shard)
                except Exception as exc:
                    raise ValueError(f"unreadable Parquet footer: {shard}: {exc}") from exc
                missing = required - set(metadata.schema.names)
                if missing:
                    raise ValueError(f"{shard}: missing columns {sorted(missing)}")
                rows += metadata.num_rows
            if counts is not None and rows != counts[f"{quality}_records"]:
                raise ValueError(f"{quality} record count mismatch: found {rows}, expected {counts[f'{quality}_records']}")
            totals.append(rows)
        return PQSValidation(True, contact_format, *totals, with_mapq=with_mapq)
    except Exception as exc:
        return PQSValidation(False, error=str(exc))
