import pytest

from cphasing.pipeline.pipeline import _collapsed_rescue_contact_input, _collapsed_rescue_limit_args


def test_collapsed_rescue_reuses_concat_pqs_hypergraph_input():
    assert _collapsed_rescue_contact_input(
        "input.concat.pqs", "--porec"
    ) == ("../input.concat.pqs", "--porec")


def test_collapsed_rescue_reuses_pairs_graph_input():
    assert _collapsed_rescue_contact_input(
        "input.pairs.pqs", "--pairs"
    ) == ("../input.pairs.pqs", "--pairs")


@pytest.mark.parametrize("streaming", [False, True])
def test_corrected_fasta_preserves_all_bases_and_inclusive_lengths(tmp_path, streaming):
    import pandas as pd
    from cphasing import chimeric
    from cphasing.utilities import read_fasta_yield

    sequence = "ACGTTGCAAGTC"
    fasta = tmp_path / "assembly.fasta"
    fasta.write_text(f">a\n{sequence}\n>b\nTGCA\n")
    breaks = pd.DataFrame([("a", 1), ("a", 5), ("a", 11)], columns=[0, 1])
    positions = chimeric.break_points_to_regions(breaks, {"a": len(sequence)})
    output = tmp_path / "corrected.fasta"
    if streaming:
        _, positions, _, _ = chimeric._filter_telomeres_and_write_fasta(
            fasta, breaks, {"a": len(sequence)}, output)
    else:
        chimeric.write_fasta(fasta, positions, output)
    records = {name: str(seq) for name, seq in read_fasta_yield(output)}
    assert records == {"a:1-1": "A", "a:2-5": "CGTT", "a:6-11": "GCAAGT",
                       "a:12-12": "C", "b": "TGCA"}
    assert "".join(records[row.name] for row in positions.itertuples()) == sequence
    for row in positions.itertuples():
        assert len(records[row.name]) == row.end - row.start + 1


def test_telomere_check_includes_first_base_of_one_based_fragment():
    from cphasing.chimeric import _fragment_has_telomere
    assert _fragment_has_telomere("CCCTAA" * 31, 1, 186)


def test_inclusive_fasta_coordinates_invalidate_old_correction_outputs(tmp_path):
    import importlib
    import inspect
    from cphasing.resume import PipelineResume, STAGE_DIRS, pipeline_specs, snapshot_options

    pipeline = importlib.import_module("cphasing.pipeline.pipeline")
    options = {name: p.default if p.default is not inspect.Parameter.empty else None
               for name, p in inspect.signature(pipeline.run).parameters.items()}
    options.update(mode="phasing", steps={"3"}, skip_steps=set(), chimeric_correct=True)
    source = tmp_path / "ref.fa"
    source.write_text(">a\nACGT\n")
    def specs():
        return pipeline_specs(snapshot_options(options), source, [], "test")
    legacy = specs()
    assert legacy["0.2"]["config"].pop("fasta_coordinate_policy") == "one-based-inclusive-v1"
    tracker = PipelineResume(tmp_path, legacy, {"3"}, set())
    for stage, spec in legacy.items():
        if spec["config"]["enabled"]:
            directory = tmp_path / STAGE_DIRS[stage]
            directory.mkdir(exist_ok=True)
            output = directory / "result.txt"
            output.write_text("result")
            tracker.begin(stage)
            tracker.finish(stage, [output])
    tracker = PipelineResume(tmp_path, specs(), {"3"}, set())
    assert {"0.2", "2", "3", "4", "5", "6"} <= tracker.dirty
    assert {"0.2", "2", "3"} <= tracker.active
    assert (tracker.backup / "0.2.correct" / "result.txt").exists()


def test_pipeline_cli_joint_rescue_default_and_opt_out(tmp_path, monkeypatch):
    import importlib
    from click.testing import CliRunner
    from cphasing import cli

    pipeline = importlib.import_module("cphasing.pipeline.pipeline")
    monkeypatch.chdir(tmp_path)
    fasta, contacts = tmp_path / "ref.fa", tmp_path / "reads.porec.gz"
    fasta.write_text(">a\nACGT\n")
    contacts.write_text("fixture")
    captured = []
    monkeypatch.setattr(pipeline, "run", lambda *args, **kwargs: captured.append(kwargs))
    runner = CliRunner()
    for flags, expected, reassign in [([], True, True), (["--no-joint-rescue"], False, True),
                                     (["--no-rescue-reassign"], True, False)]:
        result = runner.invoke(cli.pipeline, ["-f", str(fasta), "-pct", str(contacts),
                                             "--outdir", str(tmp_path), *flags])
        assert result.exit_code == 0, result.output or repr(result.exception)
        assert captured[-1]["joint_rescue"] == expected
        assert captured[-1]["rescue_reassign"] == reassign
        assert captured[-1]["collapsed_rescue"] is False


def test_joint_toggle_and_evidence_change_invalidate_partition_dependencies(tmp_path):
    import importlib
    import inspect
    from cphasing.resume import pipeline_specs, snapshot_options

    pipeline = importlib.import_module("cphasing.pipeline.pipeline")
    options = {name: p.default if p.default is not inspect.Parameter.empty else None
               for name, p in inspect.signature(pipeline.run).parameters.items()}
    options.update(mode="phasing", steps={"3", "4", "5"}, skip_steps=set())
    source = tmp_path / "ref.fa"
    source.write_text(">a\nACGT\n")
    def specs():
        return pipeline_specs(snapshot_options(options), source, [], "test")
    before = specs()
    from cphasing.collapse import POLICY
    assert before["3"]["config"]["rescue_reassignment_policy"] == POLICY
    options["rescue_reassign"] = False
    disabled = specs()
    assert disabled["3"]["config"] != before["3"]["config"]
    assert "rescue_reassignment_policy" not in disabled["3"]["config"]
    assert disabled["2"] == before["2"] and "3" in disabled["4"]["deps"]
    options["rescue_reassign"] = True
    options["joint_rescue"] = False
    after = specs()
    assert before["3"]["config"] != after["3"]["config"]
    assert before["2"] == after["2"] and "3" in after["4"]["deps"]
    cache = tmp_path / "evidence"
    cache.mkdir()
    manifest = cache / "manifest.json"
    manifest.write_text("{}")
    options.update(joint_rescue=True, joint_rescue_evidence=str(cache))
    cached = specs()
    manifest.write_text('{"version": 2}')
    assert cached["3"]["config"] != specs()["3"]["config"]
    assert before["3"]["config"]["joint_rescue_group_policy"] == "positive-n2-cap-v1"
    options.update(n="10:4", joint_rescue=True, joint_rescue_evidence=None)
    fixed = specs()
    options["n"] = "12:0"
    assert fixed["3"]["config"] != specs()["3"]["config"]


@pytest.mark.parametrize("groups,cn_limit,max_groups", [(["10", 4], 4, 4), (["10", 12], 12, 12),
                                                       (["12", 0], 4, 0), (None, 2, 0), (["0"], 2, 0)])
def test_pipeline_limits_reach_rescue_without_changing_cn_cutoff(tmp_path, monkeypatch, groups, cn_limit, max_groups):
    from click.testing import CliRunner
    from cphasing import cli, collapse
    from cphasing.algorithms.hypergraph import HyperEdges
    import numpy as np

    monkeypatch.chdir(tmp_path)
    source = tmp_path / "input.pairs.pqs"
    source.mkdir()
    names = ["cn2", "cn4", "cn5", "cn12", "cn13"]
    sizes = tmp_path / "sizes"
    sizes.write_text("".join(f"{n}\t1000\n" for n in names))
    clusters = tmp_path / "clusters"
    clusters.write_text("Chr01g1\t5\t" + " ".join(names) + "\n")
    collapsed = tmp_path / "collapsed"
    collapsed.write_text("".join(f"cn{cn}\t20\t{cn}\n" for cn in (2, 4, 5, 12, 13)))
    graph = HyperEdges(idx={n: i for i, n in enumerate(names)}, row=np.array([0, 1]),
                       col=np.array([0, 0]), count=np.ones(2), contigsizes=dict.fromkeys(names, 1000), mapq=[])
    captured = {}

    class Rescue:
        def __init__(self, **kwargs):
            captured.update(kwargs)
        def filter_hypergraph(self):
            pass
        def rescue(self):
            pass

    monkeypatch.setattr(collapse, "CollapsedRescue", Rescue)
    monkeypatch.setattr("cphasing.utilities.needs_cache_rebuild", lambda *a: True)
    monkeypatch.setattr("cphasing.collapse.prepare_evidence_and_hypergraph", lambda *a, **k: (object(), graph))
    result = CliRunner().invoke(cli.rescue, [str(source), str(sizes), str(clusters), str(collapsed),
                                             "--pairs", *_collapsed_rescue_limit_args(groups)])
    assert result.exit_code == 0, result.output or repr(result.exception)
    assert captured["joint_max_groups"] == max_groups
    assert list(captured["collapsed_contigs"].index) == [n for n in names if int(n[2:]) <= cn_limit]
    assert captured["collapsed_contigs"]["CN"].tolist() == [cn for cn in (2, 4, 5, 12, 13) if cn <= cn_limit]


@pytest.mark.parametrize("groups,expected", [(["10", 4], ["-n", "4"]), (["10", 12], ["-n", "12"]),
                                             (["12", 0], ["-n", "4"])])
def test_legacy_rescue_keeps_cn_filter_without_joint_group_option(groups, expected):
    assert _collapsed_rescue_limit_args(groups, joint_rescue=False) == expected


def test_group_limit_is_checked_before_loading_raw_contacts(tmp_path, monkeypatch):
    from click.testing import CliRunner
    from cphasing import cli
    source = tmp_path / "input.pairs.pqs"
    source.mkdir()
    sizes, clusters, collapsed = [tmp_path / name for name in ("sizes", "clusters", "collapsed")]
    sizes.write_text("a\t1000\n")
    clusters.write_text("".join(f"Chr01g{i}\t1\ta\n" for i in range(1, 6)))
    collapsed.write_text("a\t20\t2\n")
    monkeypatch.setattr("cphasing.collapse.prepare_evidence_and_hypergraph",
                        lambda *a, **k: pytest.fail("Group overflow must be checked before graph construction"))
    result = CliRunner().invoke(cli.rescue, [str(source), str(sizes), str(clusters), str(collapsed),
                                             "--pairs", "--joint-rescue-max-groups", "4"])
    assert result.exit_code == 1 and "already has 5 groups" in result.output
    for extra in (["--joint-rescue-max-groups", "-1"],
                  ["--no-joint-rescue", "--joint-rescue-max-groups", "4"]):
        result = CliRunner().invoke(cli.rescue, [str(source), str(sizes), str(clusters), str(collapsed),
                                                 "--pairs", *extra])
        assert result.exit_code == 2
