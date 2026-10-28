import importlib
import json
from pathlib import Path
import shlex

import polars as pl
import pytest

pipeline = importlib.import_module("cphasing.pipeline.pipeline")


def _make_pqs(path, contact_format):
    path = Path(path)
    path.mkdir(parents=True)
    if contact_format == "concat":
        data = {"read_idx": [1], "chrom": ["ctg1"], "start": [1],
                "end": [2], "mapping_quality": [60]}
    else:
        data = {"read_idx": [1], "chrom1": ["ctg1"], "pos1": [1],
                "chrom2": ["ctg1"], "pos2": [2], "strand1": ["+"],
                "strand2": ["-"], "mapq": [60]}
    for quality in ("q0", "q1"):
        (path / quality).mkdir()
        pl.DataFrame(data).write_parquet(path / quality / "0.parquet")
    (path / "_metadata").write_text(str({
        "is_pqs": True, "format": contact_format, "is_with_mapq": True,
        "columns": list(data), "schema": {},
    }))
    (path / "_contigsizes").write_text("ctg1\t1000\n")
    return path


@pytest.fixture
def contacts(tmp_path, monkeypatch):
    source = _make_pqs(tmp_path / "selected.concat.pqs", "concat")
    output = tmp_path / "output"
    (output / "0.mapper" / "logs").mkdir(parents=True)
    commands = []

    def convert(command, **kwargs):
        commands.append(command)
        _make_pqs(command[command.index("-o") + 1], "pairs")
        return 0

    monkeypatch.setattr(pipeline, "run_cmd", convert)

    def prepare(threads):
        return pipeline._prepare_pipeline_contacts(
            None, source, None, source / "_contigsizes", 0, threads, output)

    return prepare, commands, source, output


@pytest.mark.parametrize("threads", [1, 7, 10])
def test_concat2pairs_receives_threads_and_records_reproducible_command(contacts, threads):
    prepare, commands, source, output = contacts
    _, selected, pairs = prepare(threads)
    assert selected == source
    assert pairs == output / "0.mapper" / "input.pairs.pqs"
    assert len(commands) == 1
    command = commands[0]
    assert command[:3] == ["cphasing-rs", "concat2pairs", str(source)]
    assert command[command.index("--threads") + 1] == str(threads)
    assert command[command.index("-q") + 1] == "0"

    manifest = json.loads(Path(f"{pairs}.conversion.json").read_text())
    assert manifest["command"] == command
    script = (output / "0.mapper" / "pipeline.cmd.sh").read_text().replace("\\\n", "")
    recorded = next(shlex.split(line) for line in script.splitlines()
                    if line.startswith("cphasing-rs concat2pairs "))
    assert recorded[recorded.index("--threads") + 1] == str(threads)


def test_concat2pairs_resume_respects_thread_budget(contacts):
    prepare, commands, _, _ = contacts
    prepare(1)
    prepare(1)
    assert len(commands) == 1
    prepare(10)
    assert len(commands) == 2
    assert commands[-1][commands[-1].index("--threads") + 1] == "10"
    prepare(10)
    assert len(commands) == 2
