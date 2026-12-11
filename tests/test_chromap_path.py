import pytest

from cphasing import mapper


@pytest.fixture
def chromap_env(tmp_path, monkeypatch):
    prefix = tmp_path / "env with spaces"
    bindir = prefix / "bin"
    private = prefix / "libexec" / "cphasing" / "_chromap"
    bindir.mkdir(parents=True)
    private.parent.mkdir(parents=True)
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mapper.sys, "prefix", str(prefix))
    monkeypatch.setenv("PATH", str(bindir))
    monkeypatch.setattr(mapper.ChromapMapper, "get_genome_size", lambda self: 1000)
    return private, bindir


def executable(path, mode=0o755):
    path.write_text("#!/bin/sh\necho '--pairs-pqs requires paired-end reads' >&2\nexit 1\n")
    path.chmod(mode)


def make_mapper(**kwargs):
    return mapper.ChromapMapper("ref.fa", ["sample_R1.fq"], ["sample_R2.fq"], **kwargs)


@pytest.mark.parametrize("path_fork", [False, True])
def test_prefers_private_chromap(chromap_env, path_fork):
    private, bindir = chromap_env
    executable(private)
    if path_fork:
        executable(bindir / "_chromap")
    obj = make_mapper()
    assert obj._path == str(private)
    assert obj.native_pqs


def test_path_fork_without_private_install(chromap_env):
    _, bindir = chromap_env
    executable(bindir / "_chromap")
    obj = make_mapper()
    assert obj._path == "_chromap"
    assert obj.native_pqs


@pytest.mark.parametrize("explicit", [False, True])
def test_official_chromap(chromap_env, explicit):
    private, bindir = chromap_env
    executable(private, 0o755 if explicit else 0o644)
    executable(bindir / "chromap")
    executable(bindir / "pigz")
    obj = make_mapper(path="chromap") if explicit else make_mapper()
    assert obj._path == "chromap"
    assert not obj.native_pqs
    assert obj.min_quality == 1


def test_explicit_path_with_private_install(chromap_env):
    private, bindir = chromap_env
    executable(private)
    custom = bindir / "custom-chromap"
    executable(custom)
    obj = make_mapper(path=custom)
    assert obj._path == str(custom)
    assert obj.native_pqs
