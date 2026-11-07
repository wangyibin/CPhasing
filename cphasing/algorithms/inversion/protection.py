"""Bind accepted inversion directions to the actual AGP passed to GFA rescue."""
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import tempfile


SCHEMA = "cphasing.inversion-protection.v1"


def _digest(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _components(agp):
    objects = defaultdict(list)
    with open(agp) as stream:
        for number, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) != 9:
                raise ValueError(f"Invalid AGP record at {agp}:{number}")
            if fields[4] == "W":
                objects[fields[0]].append((fields[5], int(fields[6]), int(fields[7]), fields[8]))
    return objects


def _reverse(components):
    return [(name, start, end, "+" if sign == "-" else "-")
            for name, start, end, sign in reversed(components)]


def write_protection(agp, output, groups, records, config, block_map=None, run_directory=None):
    """Publish only after matching refined tours to post-alignment AGP objects.

    Haplotype alignment can reverse a whole tour and clustering can rename it.
    Neither is an additional inversion, so match complete signed component
    sequences in either direction instead of comparing to the original AGP.
    Gapless multi-component GFA blocks already have their own legacy-pass guard;
    this record protects changed, individually observable singleton units.
    """
    agp, output = Path(agp), Path(output)
    if agp.resolve() == output.resolve() or (output.exists() and os.path.samefile(agp, output)):
        raise ValueError("Inversion protection output must be distinct from its AGP")
    before = _digest(agp)
    objects = _components(agp)
    indexed = defaultdict(list)
    for obj, components in objects.items():
        indexed[tuple(components)].append(obj)
    blocks = defaultdict(list)
    if block_map:
        with open(block_map) as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                blocks[row["Block"]].append((row["Segment"], int(row["Start"]), int(row["End"]), row["Orientation"]))
    resolution = config["model"]["resolution_bp"]
    protected, carried, rigid, matched = [], [], [], []
    for index, group in enumerate(groups):
        record = records[index]
        if record["status"] != "changed":
            continue
        eligible = set()
        expanded = []
        for node in record["order"]:
            unit, length = group["names"][node], group["lengths"][node]
            members = blocks.get(unit, [(unit, 1, length, "+")])
            expanded.extend(members if record["signs"][node] == 1 else _reverse(members))
            if group["signs"][node] == record["signs"][node]:
                continue
            entry = dict(group=group["name"], unit=unit, length_bp=length)
            if length <= resolution:
                carried.append(entry)
            elif len(members) > 1:
                rigid.append(entry)
            else:
                eligible.add(members[0][0])
        if not eligible:
            continue
        candidates = [(obj, reverse) for reverse, sequence in ((False, expanded), (True, _reverse(expanded)))
                      for obj in indexed.get(tuple(sequence), [])]
        same_name = [item for item in candidates if item[0] == group["name"]]
        if len(same_name or candidates) != 1:
            raise ValueError(f"Cannot match refined tour {group['name']} to one AGP object; "
                             "regenerate scaffolding and its inversion protection together")
        obj, reverse = (same_name or candidates)[0]
        matched.append(dict(group=group["name"], scaffold=obj, reversed=reverse))
        for name, start, end, sign in objects[obj]:
            if name in eligible:
                protected.append(dict(scaffold=obj, component=name, start=start, end=end, orientation=sign))
    if _digest(agp) != before:
        raise ValueError("AGP changed while generating inversion protection; rerun scaffolding")
    data = dict(schema=SCHEMA, agp_sha256=before, resolution_bp=resolution,
                refinement_run=str(run_directory) if run_directory else None,
                groups=matched, protected_components=protected,
                single_bin_carried=carried, gapless_blocks=rigid)
    output.parent.mkdir(parents=True, exist_ok=True)
    fd, staging = tempfile.mkstemp(prefix=".inversion-protection-", dir=output.parent)
    try:
        with os.fdopen(fd, "w") as stream:
            json.dump(data, stream, indent=2, allow_nan=False)
            stream.write("\n")
        os.replace(staging, output)
    finally:
        Path(staging).unlink(missing_ok=True)
    return data


def load_protection(path, agp):
    """Reject stale/malformed records; absence is an explicit caller choice."""
    try:
        data = json.loads(Path(path).read_text())
        if data["schema"] != SCHEMA or data["agp_sha256"] != _digest(agp):
            raise ValueError("schema or AGP checksum mismatch")
        objects = {obj: set(rows) for obj, rows in _components(agp).items()}
        protected = defaultdict(set)
        for row in data["protected_components"]:
            component = (row["component"], row["start"], row["end"], row["orientation"])
            if row["orientation"] not in ("+", "-") or component not in objects.get(row["scaffold"], set()):
                raise ValueError("protected component is absent or has a different orientation")
            protected[row["scaffold"]].add(row["component"])
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        raise ValueError(f"Invalid inversion protection {path}: {exc}; "
                         "use the record generated with this scaffolding AGP") from exc
    return dict(protected), data
