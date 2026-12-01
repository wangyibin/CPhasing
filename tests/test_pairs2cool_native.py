import gzip
from pathlib import Path

import cooler
import h5py
import polars as pl
import pytest
from click.testing import CliRunner

from cphasing.cli import pairs2cool
from cphasing import pairs2cool as native
from pqs_fixtures import make_pqs


@pytest.fixture
def run(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CPHASING_RS", raising=False)
    binary = Path(__file__).resolve().parents[1] / "bin" / "cphasing-rs"
    if not binary.is_file():
        pytest.skip("bundled cphasing-rs required for native integration tests")
    monkeypatch.setenv("CPHASING_RS", str(binary))

    def invoke(pairs, sizes, *args):
        return CliRunner().invoke(pairs2cool, [str(pairs), str(sizes), "out.cool",
                                              "-bs", "20", "-t", "2", *args])
    return invoke


def check_native(total):
    with h5py.File("out.cool") as h:
        assert h.attrs["generated-by"].startswith("cphasing-rs")
        assert h.attrs["sum"] == total


@pytest.mark.parametrize("low,expected_bin", [(False, 1), (True, 0)])
@pytest.mark.parametrize("compressed", [False, True])
def test_default_text_backend_preserves_mode_boundaries(run, monkeypatch, low, expected_bin, compressed):
    sizes = Path("chrom sizes")
    sizes.write_text("A\t60\n")
    source = Path("input file.pairs.gz" if compressed else "input file.pairs")
    text = ("#chromsize: A 60\n#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 mapq\n"
            "one\tA\t20\tA\t20\t+\t-\t1\ntwo\tA\t1\tA\t21\t+\t-\t0\n").encode()
    source.write_bytes(gzip.compress(text) if compressed else text)
    monkeypatch.setattr(native, "select_pairs2cool_low_memory", lambda *args: low)
    result = run(source, sizes, "-cs", "1")
    assert result.exit_code == 0, (result.output, result.exception)
    check_native(1)
    assert cooler.Cooler("out.cool").pixels()[:].to_dict("list") == {
        "bin1_id": [expected_bin], "bin2_id": [expected_bin], "count": [1]}


def test_pqs_native_handles_cn_replacement_and_failure(run, tmp_path, monkeypatch):
    commands = []
    original_run = native.subprocess.run

    def record(command, **kwargs):
        if "-o" in command:
            commands.append(command[command.index("-o") + 1])
        return original_run(command, **kwargs)

    monkeypatch.setattr(native.subprocess, "run", record)
    src = make_pqs(tmp_path / "sample.pqs")
    sizes = src / "_contigsizes"
    (src / "cn.info").write_text("ctg1 2\n")
    for flags, names in [((), ["ctg1"]), (("--use-cn",), ["ctg1", "ctg1_d2"])]:
        result = run(src, sizes, *flags)
        assert result.exit_code == 0, (result.output, result.exception)
        check_native(1)
        assert cooler.Cooler("out.cool").chromnames == names
        if not flags:
            assert Path("out.cool").stat().st_mode & 0o777 == sizes.stat().st_mode & 0o777
            Path("out.cool").chmod(0o640)
        else:
            assert Path("out.cool").stat().st_mode & 0o777 == 0o640
    original = Path("out.cool").read_bytes()
    (src / "cn.info").write_text("unknown 2\n")
    result = run(src, sizes, "--use-cn")
    assert result.exit_code != 0 and "absent" in result.output
    assert Path("out.cool").read_bytes() == original
    assert commands == [str(tmp_path / "out.cool")] * 3


def test_legacy_pqs_without_mapq_and_incomplete_partition(run, tmp_path):
    src = make_pqs(tmp_path / "sample.pqs")
    sizes = src / "_contigsizes"
    metadata = src / "_metadata"
    metadata.write_text("{'is_pqs':True,'format':'pairs','is_with_mapq':False}")
    for shard in src.glob("q*/*.parquet"):
        frame = pl.read_parquet(shard).drop("mapq")
        frame.write_parquet(shard)
    result = run(src, sizes)
    assert result.exit_code == 0, (result.output, result.exception)
    check_native(1)
    (src / "_metadata_counts").write_text("q0_records 2\nq1_records 1\n")
    result = run(src, sizes)
    assert result.exit_code != 0 and "count mismatch" in result.output

def test_headerless_text_without_mapq_uses_external_sizes(run, monkeypatch):
    sizes = Path("sizes")
    sizes.write_text("A\t60\n")
    pairs = Path("headerless.pairs")
    pairs.write_text("r\tA\t20\tA\t20\t+\t-\n")
    monkeypatch.setattr(native, "select_pairs2cool_low_memory", lambda *args: False)
    result = run(pairs, sizes)
    assert result.exit_code == 0, (result.output, result.exception)
    check_native(1)
    assert cooler.Cooler("out.cool").pixels()[:].bin1_id.tolist() == [1]


def test_old_binary_uses_python_converter(run, monkeypatch, tmp_path):
    src = make_pqs(tmp_path / "sample.pqs")
    metadata = src / "_metadata"
    metadata.write_text(metadata.read_text().replace("'schema': {}", "'schema': {'pos1': UInt32}"))
    old = tmp_path / "older cphasing-rs"
    old.write_text("#!/bin/sh\necho 'unrecognized subcommand' >&2\nexit 2\n")
    old.chmod(0o755)
    monkeypatch.setenv("CPHASING_RS", str(old))
    result = run(src, src / "_contigsizes")
    assert result.exit_code == 0, (result.output, result.exception)
    matrix = cooler.Cooler("out.cool")
    assert matrix.info["sum"] == 1
    assert "cphasing-rs" not in matrix.info["generated-by"]
