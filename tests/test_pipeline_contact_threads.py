import gzip
import importlib
import json
from pathlib import Path
import shlex
import shutil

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


@pytest.fixture
def text_contacts(tmp_path, monkeypatch):
    source = tmp_path / "selected.porec.gz"
    source.write_bytes(b"text contact fixture")
    sizes = tmp_path / "sizes.tsv"
    sizes.write_text("ctg1\t1000\n")
    output = tmp_path / "output"
    (output / "0.mapper" / "logs").mkdir(parents=True)
    commands = []

    def convert(command, **kwargs):
        commands.append(command)
        contact_format = "concat" if command[1] == "concat2pqs" else "pairs"
        _make_pqs(command[command.index("-o") + 1], contact_format)
        return 0

    monkeypatch.setattr(pipeline, "run_cmd", convert)

    def prepare(threads=7, pairs=None, quality=0):
        return pipeline._prepare_pipeline_contacts(
            None, source, pairs, sizes, quality, threads, output)

    return prepare, commands, source, sizes, output


def test_text_porec_is_converted_before_pairs_and_records_command(text_contacts):
    prepare, commands, source, sizes, output = text_contacts
    original = source.read_bytes()
    _, porec, pairs = prepare()
    assert porec == output / "0.mapper" / "input.concat.pqs"
    assert pairs == output / "0.mapper" / "input.pairs.pqs"
    assert [c[1] for c in commands] == ["concat2pqs", "concat2pairs"]
    assert commands[0][:4] == ["cphasing-rs", "concat2pqs", str(source), str(sizes)]
    assert commands[0][-2:] == ["--threads", "7"]
    assert commands[1][2] == str(porec)
    assert source.read_bytes() == original
    manifest = json.loads(Path(f"{porec}.conversion.json").read_text())
    assert manifest["command"] == commands[0]
    assert [item["path"] for item in manifest["inputs"]] == [str(source), str(sizes)]
    script = (output / "0.mapper" / "pipeline.cmd.sh").read_text().replace("\\\n", "")
    recorded = next(shlex.split(line) for line in script.splitlines()
                    if line.startswith("cphasing-rs concat2pqs "))
    assert recorded[:4] == commands[0][:4]
    assert recorded[recorded.index("--threads") + 1] == "7"


@pytest.mark.parametrize("changed", ["source", "sizes", "threads"])
def test_text_porec_resume_reuses_or_rebuilds_both_conversions(text_contacts, changed):
    prepare, commands, source, sizes, _ = text_contacts
    prepare()
    commands.clear()
    prepare()
    assert commands == []
    if changed == "source":
        source.write_bytes(b"changed contact fixture")
    elif changed == "sizes":
        sizes.write_text("ctg1\t2000\n")
    threads = 3 if changed == "threads" else 7
    prepare(threads)
    assert [c[1] for c in commands] == ["concat2pqs", "concat2pairs"]
    commands.clear()
    prepare(threads)
    assert commands == []
    prepare(threads, quality=2)
    assert [c[1] for c in commands] == ["concat2pairs"]


def test_text_porec_does_not_replace_explicit_pairs(text_contacts, tmp_path):
    prepare, commands, _, _, _ = text_contacts
    explicit = _make_pqs(tmp_path / "explicit.pairs.pqs", "pairs")
    _, porec, pairs = prepare(pairs=explicit)
    assert pipeline._is_concat_pqs(porec)
    assert pairs == explicit
    assert [c[1] for c in commands] == ["concat2pqs"]


@pytest.mark.parametrize("failure", ["exit_code", "invalid_output"])
def test_text_porec_failed_conversion_is_not_reused(text_contacts, monkeypatch, failure):
    prepare, commands, source, _, output = text_contacts
    original = source.read_bytes()

    def fail(command, **kwargs):
        path = Path(command[command.index("-o") + 1])
        if failure == "exit_code":
            _make_pqs(path, "concat")
            return 1
        path.mkdir()
        return 0

    with monkeypatch.context() as patch:
        patch.setattr(pipeline, "run_cmd", fail)
        with pytest.raises(RuntimeError, match="concat2pqs (failed|did not produce)"):
            prepare()
    assert json.loads((output / "0.mapper/input.concat.pqs.conversion.json").read_text()) == {}
    prepare()
    assert [c[1] for c in commands] == ["concat2pqs", "concat2pairs"]
    assert source.read_bytes() == original


def test_pipeline_selects_converted_porec_before_downstream_stages(text_contacts, tmp_path, monkeypatch):
    _, commands, source, _, output = text_contacts
    monkeypatch.chdir(tmp_path)
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    (output / fasta.name).symlink_to(fasta)
    (output / "ref.contigsizes").write_text("ctg1\t4\n")

    class PreparedInputs(Exception):
        pass

    def stop_before_stages(*args, **kwargs):
        raise PreparedInputs

    monkeypatch.setattr("cphasing.resume.PipelineResume", stop_before_stages)
    with pytest.raises(PreparedInputs):
        pipeline.run(str(fasta), None, None, None, None, str(source), None,
                     steps=set(), skip_steps=set(), mode="basal", outdir=str(output))
    assert [c[1] for c in commands] == ["concat2pqs", "concat2pairs"]
    assert (output / "input.concat.pqs").resolve() == output / "0.mapper/input.concat.pqs"
    assert pipeline._collapsed_rescue_contact_input(
        pipeline._porec_pipeline_name(output / "input.concat.pqs"), "--porec"
    ) == ("../input.concat.pqs", "--porec")


@pytest.mark.parametrize("suffix", [".porec.gz", ".porec", ".concat.gz"])
def test_text_porec_native_conversion_preserves_joint_rescue_evidence(tmp_path, suffix):
    if shutil.which("cphasing-rs") is None:
        pytest.skip("cphasing-rs is required for the native conversion check")
    from cphasing.collapse import prepare_evidence, validate_source

    source = tmp_path / f"reads{suffix}"
    text = ("0\t200\t0\t90\t+\tctg1\t10\t100\t60\t0.99\tpass\n"
            "0\t200\t100\t190\t+\tctg2\t20\t110\t60\t0.99\tpass\n"
            "1\t200\t0\t90\t+\tctg1\t30\t120\t60\t0.99\tpass\n"
            "1\t200\t100\t190\t+\tctg2\t40\t130\t60\t0.99\tpass\n"
            "2\t200\t0\t90\t+\tctg1\t50\t140\t0\t0.99\tlow_mapq\n")
    if suffix.endswith(".gz"):
        with gzip.open(source, "wt") as stream:
            stream.write(text)
    else:
        source.write_text(text)
    original = source.read_bytes()
    sizes = tmp_path / "sizes.tsv"
    sizes.write_text("ctg1\t1000\nctg2\t1000\n")
    output = tmp_path / "output"
    (output / "0.mapper/logs").mkdir(parents=True)

    _, porec, pairs = pipeline._prepare_pipeline_contacts(
        None, source, None, sizes, 0, 2, output)
    size_db = {"ctg1": 1000, "ctg2": 1000}
    assert pipeline._is_pairs_pqs(pairs)
    assert validate_source(porec, size_db)
    frame = pl.concat([pl.read_parquet(path) for path in sorted((porec / "q0").glob("*.parquet"))])
    assert frame["read_idx"].to_list() == [0, 0, 1, 1, 2]
    assert frame["read_start"].to_list() == [0, 100, 0, 100, 0]
    assert frame["filter_reason"].to_list() == ["pass"] * 4 + ["low_mapq"]
    evidence = prepare_evidence(porec, size_db, None, tmp_path / "joint")
    assert (evidence.matrices["fit"] + evidence.matrices["heldout"]).toarray().tolist() == [[0., 2.], [2., 0.]]
    assert source.read_bytes() == original
