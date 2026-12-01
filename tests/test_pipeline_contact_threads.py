import gzip
import importlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
from unittest.mock import Mock

import polars as pl
import pytest
from click.testing import CliRunner

from cphasing import cli

pipeline = importlib.import_module("cphasing.pipeline.pipeline")


@pytest.mark.parametrize(("args", "expected"), [
    (["-vv", "pipeline"], "1"), (["pipe"], "1"), (["collapse", "from-gfa"], "1"),
    (["collapsed", "from-gfa"], "1"), (["collapse", "rescue"], "6"),
])
def test_cli_numeric_budget_before_import(args, expected):
    script = """
import os, sys
from cphasing.__main__ import main

class CheckImport:
    def find_spec(self, fullname, path=None, target=None):
        if fullname == "cphasing.cli":
            assert "numpy" not in sys.modules
            print(os.environ["OMP_NUM_THREADS"], os.environ["MKL_NUM_THREADS"])
            raise SystemExit()

sys.meta_path.insert(0, CheckImport())
main()
"""
    env = dict(os.environ, OMP_NUM_THREADS="6", MKL_NUM_THREADS="6")
    result = subprocess.run([sys.executable, "-c", script, *args], env=env,
                            capture_output=True, text=True, check=True)
    assert result.stdout.split() == [expected, expected]


def test_from_gfa_budget_for_loaded_libraries_and_children(tmp_path, monkeypatch):
    from cphasing.collapse import CollapseFromGfa
    from threadpoolctl import threadpool_info, threadpool_limits

    source = tmp_path / "sample.gfa"
    source.touch()
    monkeypatch.setenv("OMP_NUM_THREADS", "4")
    monkeypatch.delenv("BLIS_NUM_THREADS", raising=False)

    def check(_self):
        assert all(p["num_threads"] == 1 for p in threadpool_info()
                   if p["user_api"] in ("blas", "openmp"))
        child = subprocess.check_output([sys.executable, "-c",
            "import os; print(os.environ['OMP_NUM_THREADS'], os.environ['BLIS_NUM_THREADS'])"],
            text=True)
        assert child.strip() == "1 1"
        raise ValueError("fixture failure")

    monkeypatch.setattr(CollapseFromGfa, "run", check)
    with threadpool_limits(limits=3):
        original = {p["filepath"]: p["num_threads"] for p in threadpool_info()}
        with pytest.raises(ValueError, match="fixture failure"):
            cli.from_gfa.main(args=[str(source)], standalone_mode=False)
        restored = {p["filepath"]: p["num_threads"] for p in threadpool_info()}
        assert all(restored[path] == limit for path, limit in original.items())
    assert os.environ["OMP_NUM_THREADS"] == "4"
    assert "BLIS_NUM_THREADS" not in os.environ


def _make_pqs(path, contact_format):
    path = Path(path)
    path.mkdir(parents=True)
    if contact_format in {"concat", "porec"}:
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


@pytest.mark.parametrize("threads", [1, 32])
def test_porec_mapper_passes_threads_to_concat2pairs(tmp_path, monkeypatch, threads):
    from cphasing import mapper

    monkeypatch.chdir(tmp_path)
    Path("ref.fa").write_text(">ctg1\nAAAA\n")
    Path("ref.contigsizes").write_text("ctg1\t4\n")
    monkeypatch.setattr(mapper, "which", lambda tool: tool)
    run_cmd = Mock(return_value=0)
    monkeypatch.setattr(mapper, "run_cmd", run_cmd)

    mapper.PoreCMapper("ref.fa", ["reads.fq"], threads=threads).porec2pairs()

    command = run_cmd.call_args.args[0]
    assert command[:2] == ["cphasing-rs", "concat2pairs"]
    assert command[command.index("--threads") + 1] == str(threads)
    assert shlex.split(Path("reads.mapper.cmd.sh").read_text()) == command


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


@pytest.mark.parametrize("contact_format", ["concat", "porec"])
@pytest.mark.parametrize("selection", ["porec_as_pairs", "pairs_as_porec", "swapped", "correct"])
def test_pipeline_cli_checks_contact_types_before_running(
        tmp_path, monkeypatch, caplog, contact_format, selection):
    monkeypatch.chdir(tmp_path)
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    porec = _make_pqs(tmp_path / "contact.pqs", contact_format)
    pairs = _make_pqs(tmp_path / "alignments.pqs", "pairs")
    if selection == "porec_as_pairs":
        arguments, expected = ["-prs", str(porec)], (str(porec), None)
    elif selection == "pairs_as_porec":
        arguments, expected = ["-pct", str(pairs)], (None, str(pairs))
    elif selection == "swapped":
        arguments = ["-pct", str(pairs), "-prs", str(porec)]
        expected = (str(porec), str(pairs))
    else:
        arguments = ["-pct", str(porec), "-prs", str(pairs)]
        expected = (str(porec), str(pairs))
    output = tmp_path / "output"
    output.mkdir()
    run = Mock()
    monkeypatch.setattr(pipeline, "run", run)
    monkeypatch.setattr(cli, "export_log", Mock())

    result = CliRunner().invoke(cli.pipeline, [
        "-f", str(fasta), "-o", str(output), "-s", "0", *arguments,
    ])

    assert result.exit_code == 0, result.output
    run.assert_called_once()
    assert run.call_args.args[5:7] == expected
    assert ("automatically" in caplog.text) == (selection != "correct")


@pytest.mark.parametrize("option", ["-pct", "-prs"])
def test_pipeline_cli_rejects_invalid_pqs_before_creating_output(
        tmp_path, monkeypatch, option):
    monkeypatch.chdir(tmp_path)
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    damaged = _make_pqs(tmp_path / "damaged.pqs", "concat")
    (damaged / "q0/0.parquet").write_bytes(b"broken parquet")
    output = tmp_path / "output"
    run = Mock()
    monkeypatch.setattr(pipeline, "run", run)
    monkeypatch.setattr(cli, "export_log", Mock())

    result = CliRunner().invoke(cli.pipeline, [
        "-f", str(fasta), option, str(damaged), "-o", str(output), "-s", "0",
    ])

    assert result.exit_code == 2, result.output
    message = " ".join(result.output.replace("│", " ").split())
    assert "Invalid PQS" in message
    assert option in message
    assert "unreadable Parquet footer" in message
    run.assert_not_called()
    assert not output.exists()


@pytest.mark.parametrize("contact_format", ["concat", "pairs"])
def test_pipeline_cli_rejects_conflicting_contact_types(
        tmp_path, monkeypatch, contact_format):
    monkeypatch.chdir(tmp_path)
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    first = _make_pqs(tmp_path / "first.pqs", contact_format)
    second = _make_pqs(tmp_path / "second.pqs", contact_format)
    run = Mock()
    monkeypatch.setattr(pipeline, "run", run)
    monkeypatch.setattr(cli, "export_log", Mock())

    result = CliRunner().invoke(cli.pipeline, [
        "-f", str(fasta), "-pct", str(first), "-prs", str(second),
        "-o", str(tmp_path / "output"), "-s", "0",
    ])

    assert result.exit_code == 2, result.output
    message = " ".join(result.output.replace("│", " ").split())
    assert "already set" in message
    assert "--porectable/-pct" in message
    assert "--pairs/-prs" in message
    run.assert_not_called()


@pytest.mark.parametrize("stale_link", [False, True])
def test_pipeline_converts_concat_passed_as_pairs_before_downstream(
        tmp_path, monkeypatch, stale_link):
    monkeypatch.chdir(tmp_path)
    source = _make_pqs(tmp_path / "sample.concat.pqs", "concat")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    output = tmp_path / "output"
    output.mkdir()
    (output / fasta.name).symlink_to(fasta)
    (output / "ref.contigsizes").write_text("ctg1\t4\n")
    if stale_link:
        (output / "input.pairs.pqs").symlink_to(source, target_is_directory=True)
    commands = []

    def convert(command, **kwargs):
        commands.append(command)
        _make_pqs(command[command.index("-o") + 1], "pairs")
        return 0

    class PreparedInputs(Exception):
        pass

    def stop_before_stages(*args, **kwargs):
        raise PreparedInputs

    monkeypatch.setattr(pipeline, "run_cmd", convert)
    monkeypatch.setattr("cphasing.resume.pipeline_specs", stop_before_stages)
    with pytest.raises(PreparedInputs):
        pipeline.run(str(fasta), None, None, None, None, None, str(source),
                     steps=set(), skip_steps=set(), mode="basal", hcr_flag=True,
                     outdir=str(output))

    assert [command[1] for command in commands] == ["concat2pairs"]
    assert commands[0][2] == str(source)
    assert (output / "input.concat.pqs").resolve() == source
    assert (output / "input.pairs.pqs").resolve() == output / "0.mapper/input.pairs.pqs"
    assert pipeline._is_pairs_pqs(output / "input.pairs.pqs")
    assert pipeline._is_concat_pqs(source)


@pytest.mark.parametrize("thread_args,external_cap,expected", [
    (["-t", "2"], None, 2),
    (["-t3"], None, 3),
    (["--threads=2"], None, 2),
    (["--threads", "2"], "1", 1),
    ([], None, 8),
])
def test_cli_limits_polars_before_pqs_validation(
        tmp_path, thread_args, external_cap, expected):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    source = _make_pqs(tmp_path / "sample.pairs.pqs", "pairs")
    command = ["pipeline", "-f", str(fasta), "-prs", str(source), *thread_args]
    script = r'''
import importlib
import json
import os
import sys
from cphasing.cli import cli
from cphasing.pqs import PQS
from joblib import Parallel, delayed
import polars as pl

pipeline = importlib.import_module("cphasing.pipeline.pipeline")

def inspect_worker():
    import os
    import polars as pl
    from cphasing.pqs import PQS
    PQS(threads=10)
    return os.environ.get("POLARS_MAX_THREADS"), pl.thread_pool_size()

def inspect_inputs(porec, pairs):
    reader = PQS(path=pairs)
    next(reader.read())
    print("THREAD_PROBE " + json.dumps({
        "pool": pl.thread_pool_size(),
        "cap": os.environ.get("POLARS_MAX_THREADS"),
        "workers": Parallel(n_jobs=2)(delayed(inspect_worker)() for _ in range(2)),
    }))
    raise SystemExit(0)

pipeline._normalize_pipeline_contact_inputs = inspect_inputs
cli.main(args=json.loads(sys.argv[1]))
'''
    env = os.environ.copy()
    env.pop("POLARS_MAX_THREADS", None)
    if external_cap is not None:
        env["POLARS_MAX_THREADS"] = external_cap
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env[name] = "1"
    result = subprocess.run(
        [sys.executable, "-c", script, json.dumps(command)], env=env,
        capture_output=True, text=True, timeout=45,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    probe = next(line for line in result.stdout.splitlines()
                 if line.startswith("THREAD_PROBE "))
    actual = json.loads(probe.removeprefix("THREAD_PROBE "))
    assert actual == {"pool": expected, "cap": str(expected), "workers": [["1", 1], ["1", 1]]}


def _worker_pqs_thread_pool():
    from cphasing.pqs import PQS
    import polars as pl

    PQS(threads=10)
    return os.environ.get("POLARS_MAX_THREADS"), pl.thread_pool_size()


def test_pqs_workers_limit_polars_before_initialization(monkeypatch):
    from joblib import Parallel, delayed
    from cphasing._threads import PolarsLimitedLokyBackend

    monkeypatch.setenv("POLARS_MAX_THREADS", "8")
    workers = Parallel(
        n_jobs=2, backend=PolarsLimitedLokyBackend(inner_max_num_threads=1),
    )(delayed(_worker_pqs_thread_pool)() for _ in range(2))

    assert workers == [("1", 1), ("1", 1)]
    assert os.environ["POLARS_MAX_THREADS"] == "8"


def test_pqs_depth_limits_shard_workers_and_preserves_counts(tmp_path, monkeypatch):
    pqs_module = importlib.import_module("cphasing.pqs")
    source = _make_pqs(tmp_path / "depth.pairs.pqs", "pairs")
    (source / "_metadata").write_text(str({
        "is_pqs": True, "format": "pairs", "is_with_mapq": True,
        "schema": {"pos1": pl.UInt32, "pos2": pl.UInt32},
    }))
    monkeypatch.setenv("POLARS_MAX_THREADS", "8")
    reader = pqs_module.PQS(source, threads=2)
    reader.init_read()
    original = pqs_module.process_chunk_to_depth_global
    report = tmp_path / "worker-threads.json"

    def inspect_worker(*args):
        report.write_text(json.dumps({
            "pid": os.getpid(), "pool": pl.thread_pool_size(),
            "cap": os.environ.get("POLARS_MAX_THREADS"),
        }))
        return original(*args)

    monkeypatch.setattr(pqs_module, "process_chunk_to_depth_global", inspect_worker)
    output = tmp_path / "depth.tsv"
    reader.to_depth(reader.read(return_as="files"), output, binsize=10)

    worker = json.loads(report.read_text())
    assert worker["pid"] != os.getpid()
    assert worker["pool"] == 1
    assert worker["cap"] == "1"
    counts = pl.read_csv(output, separator="\t", has_header=False)
    assert counts.row(0) == ("ctg1", 0, 10, 2)


def test_pqs_intersect_passes_requested_thread_budget(tmp_path, monkeypatch):
    pqs_module = importlib.import_module("cphasing.pqs")
    source = _make_pqs(tmp_path / "sample.pairs.pqs", "pairs")
    bed = tmp_path / "regions.bed"
    bed.write_text("ctg1\t0\t100\n")
    reader = Mock()
    factory = Mock(return_value=reader)
    monkeypatch.setattr(pqs_module, "PQS", factory)

    result = CliRunner().invoke(cli.pqs_intersect, [
        str(source), str(bed), "-t", "2", "-o", str(tmp_path / "intersect.pqs"),
    ])

    assert result.exit_code == 0, result.output
    factory.assert_called_once_with(threads=2)


@pytest.mark.parametrize("value", ["0", "-1"])
def test_pipeline_rejects_unbounded_thread_values(tmp_path, monkeypatch, value):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    source = _make_pqs(tmp_path / "sample.pairs.pqs", "pairs")
    check = Mock()
    monkeypatch.setattr(pipeline, "_normalize_pipeline_contact_inputs", check)
    result = CliRunner().invoke(cli.pipeline, [
        "-f", str(fasta), "-prs", str(source), "-t", value,
    ])
    assert result.exit_code == 2, result.output
    message = " ".join(result.output.replace("│", " ").split())
    assert "Thread count must be at least 1" in message
    check.assert_not_called()


def test_pipeline_api_limits_default_process_workers(monkeypatch):
    from joblib import Parallel, delayed

    class CheckedInputs(Exception):
        pass

    observed = []

    def inspect_inputs(*args):
        observed.extend(Parallel(n_jobs=2)(
            delayed(_worker_pqs_thread_pool)() for _ in range(2)))
        raise CheckedInputs

    monkeypatch.setenv("POLARS_MAX_THREADS", "8")
    monkeypatch.setattr(pipeline, "_normalize_pipeline_contact_inputs", inspect_inputs)
    with pytest.raises(CheckedInputs):
        pipeline.run("unused.fa", None, None, None, None, None, None, threads=2)

    assert observed == [("1", 1), ("1", 1)]
    assert os.environ["POLARS_MAX_THREADS"] == "2"


def test_pipeline_passes_thread_budget_to_hitig(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source = _make_pqs(tmp_path / "sample.pairs.pqs", "pairs")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\nACGT\n")
    reads = tmp_path / "ul.fq"
    reads.touch()
    output = tmp_path / "output"
    hitig = importlib.import_module("cphasing.hitig.pipeline")

    class ReachedHitig(Exception):
        pass

    run = Mock(side_effect=ReachedHitig)
    monkeypatch.setattr(hitig, "run", run)
    with pytest.raises(ReachedHitig):
        pipeline.run(str(fasta), None, str(reads), None, None, None, str(source),
                     threads=2, steps=set(), skip_steps=set(), outdir=str(output))

    assert run.call_args.kwargs["threads"] == 2
    script = (output / "0.1.hitig/hitig.cmd.sh").read_text().replace("\\\n", "")
    recorded = next(shlex.split(line) for line in script.splitlines()
                    if line.startswith("cphasing hitig pipeline "))
    assert recorded[recorded.index("-t") + 1] == "2"


@pytest.mark.parametrize(("threads", "cached"), [(1, False), (32, False), (3, True)])
def test_pipeline_passes_threads_to_pairs2cool_and_script(tmp_path, monkeypatch, threads, cached):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("POLARS_MAX_THREADS", str(threads))
    source = _make_pqs(tmp_path / "sample.pairs.pqs", "pairs")
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">ctg1\n" + "A" * 1000 + "\n")
    output = tmp_path / "output"
    scaffolding = output / "4.scaffolding"
    scaffolding.mkdir(parents=True)
    (scaffolding / "groups.final.agp").write_text("chr1\t1\t1000\t1\tW\tctg1\t1\t1000\t+\n")
    (output / "ref.contigsizes").write_text("ctg1\t1000\n")
    matrix = output / "5.plot" / "input.q2.10k.cool"
    if cached:
        matrix.parent.mkdir()
        matrix.touch()

    class ReachedPlot(Exception):
        pass

    resume = Mock(active={"5"}, dirty=set())
    monkeypatch.setattr("cphasing.resume.PipelineResume", Mock(return_value=resume))
    monkeypatch.setattr(pipeline, "is_file_changed", lambda _: False)
    convert = Mock(return_value=True)
    monkeypatch.setattr("cphasing.pairs2cool.convert_with_rust", convert)
    monkeypatch.setattr(pipeline.plot, "main", Mock(side_effect=ReachedPlot))
    with pytest.raises(ReachedPlot):
        pipeline.run(str(fasta), None, None, None, None, None, str(source),
                     steps={"5"}, mode="basal", outdir=str(output), threads=threads)

    if cached:
        convert.assert_not_called()
    else:
        convert.assert_called_once_with("../input.pairs.pqs", "../ref.contigsizes",
                                        matrix.name, 10000, 2, False, threads, None)
    script = (matrix.parent / "plot.cmd.sh").read_text().replace("\\\n", "")
    recorded = next(shlex.split(line) for line in script.splitlines()
                    if line.lstrip().startswith("cphasing pairs2cool "))
    assert recorded[recorded.index("-t") + 1] == str(threads)


@pytest.mark.parametrize("contact_type", ["pairs", "concat"])
def test_extractors_set_budget_before_constructing_polars_frames(tmp_path, contact_type):
    bed = tmp_path / "hcr.bed"
    bed.write_text("ctg1\t0\t1000\n")
    script = r'''
import json
import os
import sys
import polars as pl
from cphasing.hypergraph import Extractor, HyperExtractor

Extractor.generate_edges = lambda self: None
HyperExtractor.import_pore_c_table = lambda self: []
HyperExtractor.generate_edges = lambda self: None
reader = Extractor if sys.argv[1] == "pairs" else HyperExtractor
reader([], {"ctg1": 0}, {"ctg1": 1000}, threads=2,
       hcr_bed=sys.argv[2], log_dir=sys.argv[3])
print("THREAD_PROBE " + json.dumps({
    "pool": pl.thread_pool_size(), "cap": os.environ.get("POLARS_MAX_THREADS"),
}))
'''
    env = os.environ.copy()
    env.pop("POLARS_MAX_THREADS", None)
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        env[name] = "1"
    result = subprocess.run(
        [sys.executable, "-c", script, contact_type, str(bed), str(tmp_path / "logs")],
        env=env, capture_output=True, text=True, timeout=45,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    probe = next(line for line in result.stdout.splitlines()
                 if line.startswith("THREAD_PROBE "))
    assert json.loads(probe.removeprefix("THREAD_PROBE ")) == {"pool": 2, "cap": "2"}
