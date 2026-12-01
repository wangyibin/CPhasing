"""Contact identity, coordinate conversion, publication, and sorter ordering."""
from contextlib import nullcontext
import importlib
import inspect
import json
from pathlib import Path
from types import SimpleNamespace

from click.testing import CliRunner
import numpy as np
import pandas as pd
import pytest

from cphasing.algorithms.inversion import runner
from cphasing.algorithms.inversion.config import settings_for
from cphasing.algorithms.inversion.contacts import (
    POOLS, load_group, map_endpoint, prepare_contacts, source_placements,
)
from cphasing.algorithms.inversion.runner import ScaffoldInversionRefiner, read_tours


def groups():
    return [{"names": ["a", "b"], "lengths": [1000, 2000], "signs": [1, -1]},
            {"names": ["c"], "lengths": [1000], "signs": [1]}]


def write_pairs(path, rows):
    path.write_text("#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 mapq\n"
                    + "".join("\t".join(map(str, row)) + "\n" for row in rows))
    return path


def test_molecule_partition_and_global_weight_include_trans(tmp_path):
    source = write_pairs(tmp_path / "contacts.pairs", [
        ("one", "a", 1, "b", 100, "+", "-", 60),
        ("one", "a", 9, "b", 200, "+", "-", 60),
        ("one", "a", 1, "c", 100, "+", "+", 60),
        ("one", "c", 1, "c", 100, "+", "+", 60),
        ("low", "a", 1, "b", 100, "+", "+", 0),
    ])
    files, stats = prepare_contacts(source, groups(), tmp_path)
    first, second = [load_group(paths, tmp_path) for paths in files]
    nonempty = [pool for pool in POOLS if len(first[pool]["read_id"])]
    assert len(nonempty) == 1
    pool = nonempty[0]
    np.testing.assert_array_equal(first[pool]["read_id"], [second[pool]["read_id"][0]] * 2)
    np.testing.assert_array_equal(first[pool]["weight"], [.25, .25])
    np.testing.assert_array_equal(first[pool]["x"], [.5, 8.5])
    np.testing.assert_array_equal(first[pool]["y"], [1900.5, 1800.5])
    assert stats["trans_pairs"] == 1 and stats["low_mapq_pairs"] == 1


@pytest.mark.parametrize("scope,expected", [("global", 1), ("shard", 2)])
def test_pqs_read_identity_scope_and_no_q0_q1_double_count(tmp_path, scope, expected):
    import pyarrow as pa
    import pyarrow.parquet as pq
    source = tmp_path / "contacts.pqs"
    source.mkdir()
    # Legacy Polars type objects must not be evaluated to read scalar metadata.
    (source / "_metadata").write_text(
        "{'format': 'pairs', 'is_with_mapq': True, 'read_idx_scope': '" + scope
        + "', 'schema': {'pos1': UInt32}}")
    for quality in ("q0", "q1"):
        (source / quality).mkdir()
        for shard in (0, 1):
            pq.write_table(pa.table({"read_idx": [7], "chrom1": ["a"], "pos1": [1],
                                    "chrom2": ["b"], "pos2": [100], "mapq": [60]}),
                           source / quality / f"{shard}.parquet")
    files, stats = prepare_contacts(source, groups(), tmp_path)
    data = load_group(files[0], tmp_path)
    assert stats["input_pairs"] == 2 and stats["molecules"] == expected
    weights = np.concatenate([data[p]["weight"] for p in POOLS])
    np.testing.assert_array_equal(weights, [.5, .5] if scope == "global" else [1., 1.])


def test_gfa_block_mapping_preserves_trim_and_orientations(tmp_path):
    block_map = tmp_path / "blocks.map.tsv"
    block_map.write_text("Block\tSegment\tOrientation\tStart\tEnd\tOffset\n"
                         "block\ta\t+\t11\t110\t0\n"
                         "block\tb\t-\t21\t220\t100\n")
    placements = source_placements([{"names": ["block"], "lengths": [300], "signs": [-1]}], block_map)
    assert map_endpoint(placements, "a", 11)[0] == (0, 0, 299.5)
    assert map_endpoint(placements, "b", 21)[0] == (0, 0, .5)
    assert map_endpoint(placements, "b", 220)[0] == (0, 0, 199.5)
    assert map_endpoint(placements, "a", 10)[0] is None


def test_ambiguous_copies_are_never_assigned_twice():
    placements = source_placements(groups() + [groups()[0]])
    assert map_endpoint(placements, "a", 10) == (None, "ambiguous")


def test_missing_ids_fail_without_touching_tours(tmp_path):
    tour = tmp_path / "chr.tour"
    tour.write_text("a+ b-\n")
    source = write_pairs(tmp_path / "bad.pairs", [(".", "a", 1, "b", 5, "+", "-", 60)])
    refiner = ScaffoldInversionRefiner(source, tmp_path / "audit")
    with pytest.raises(ValueError, match="molecule/read IDs"):
        refiner.run([tour], {"a": 1000, "b": 2000}, threads=1)
    assert tour.read_bytes() == b"a+ b-\n"
    assert len(list((tmp_path / "audit").glob("run-*/failure.json"))) == 1


def test_no_evidence_preserves_all_32_tours_exactly(tmp_path):
    paths, lengths = [], {}
    for index in range(32):
        path = tmp_path / f"group{index}.tour"
        path.write_text(f"# sorter history\na{index}+ b{index}-\n")
        paths.append(path)
        lengths.update({f"a{index}": 1000, f"b{index}": 2000})
    before = [p.read_bytes() for p in paths]
    source = tmp_path / "empty.pairs"
    source.write_text("#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2\n")
    summary = ScaffoldInversionRefiner(source, tmp_path / "audit").run(paths, lengths, threads=2)
    assert summary["groups"] == 32 and summary["changed"] == 0 and summary["skipped"] == 32
    assert [p.read_bytes() for p in paths] == before
    assert len(list(Path(summary["output"]).glob("*.audit.json"))) == 32


def test_refiner_schedules_searchable_groups_by_bin_count(tmp_path, monkeypatch):
    group_lengths = {
        "too_many_units": [1] * 513,
        "three_short_units": [1, 1, 1],
        "too_many_bins": [4095 * 250_000, 250_001],
        "also_three_bins": [250_001, 1],
        "at_both_limits": [2_000_000] * 512,
        "single_unit": [8_000_000],
        "five_bins": [500_001, 250_001],
    }
    tours, lengths = [], {}
    for name, sizes in group_lengths.items():
        units = [f"{name}_{i}" for i in range(len(sizes))]
        lengths.update(zip(units, sizes))
        tour = tmp_path / f"{name}.tour"
        tour.write_text(" ".join(unit + "+" for unit in units) + "\n")
        tours.append(tour)

    submitted = []
    worker = runner._worker

    def record_group(index, group, *args):
        submitted.append(group["name"])
        return worker(index, group, *args)

    monkeypatch.setattr(runner, "_worker", record_group)
    source = write_pairs(tmp_path / "empty.pairs", [])
    summary = ScaffoldInversionRefiner(source, tmp_path / "audit").run(tours, lengths, threads=1)
    assert submitted == ["at_both_limits", "five_bins", "three_short_units", "also_three_bins",
                         "too_many_units", "too_many_bins", "single_unit"]
    for index, tour in enumerate(tours):
        audit = json.loads((Path(summary["output"]) / f"{index}.audit.json").read_text())
        assert audit["group"] == tour.stem
        assert audit["reason"] == ("fewer_than_two_units" if tour.stem == "single_unit"
                                   else "insufficient_independent_molecules")


def test_failure_of_later_group_never_publishes_earlier_change(tmp_path, monkeypatch):
    first, second = tmp_path / "first.tour", tmp_path / "second.tour"
    first.write_text("a+ b+\n")
    second.write_text("c+ d+\n")
    source = tmp_path / "empty.pairs"
    source.write_text("")
    def worker(index, group, *args):
        if index == 1:
            raise RuntimeError("injected worker failure")
        return index, dict(status="changed", order=[1, 0], signs=[-1, -1])
    monkeypatch.setattr(runner, "_worker", worker)
    with pytest.raises(RuntimeError, match="worker failure"):
        ScaffoldInversionRefiner(source, tmp_path / "audit").run(
            [first, second], {name: 1000 for name in "abcd"}, threads=1)
    assert first.read_text() == "a+ b+\n" and second.read_text() == "c+ d+\n"


def test_published_tour_and_audit_use_final_signed_order(tmp_path, monkeypatch):
    tour = tmp_path / "chr.tour"
    tour.write_text("a+ b- c+\n")
    source = tmp_path / "empty.pairs"
    source.write_text("")
    monkeypatch.setattr(runner, "_worker", lambda index, *args: (
        index, dict(status="changed", order=[0, 2, 1], signs=[1, 1, -1])))
    summary = ScaffoldInversionRefiner(source, tmp_path / "audit").run(
        [tour], {name: 1000 for name in "abc"}, threads=1)
    assert tour.read_text() == "a+ c- b+\n"
    output = Path(summary["output"])
    assert (output / "original/0.tour").read_text() == "a+ b- c+\n"
    assert json.loads((output / "0.audit.json").read_text())["order"] == [0, 2, 1]


@pytest.mark.parametrize("sorter", ["AllhicOptimize", "CPhasingOptimize", "HapHiCSort"])
def test_refinement_is_before_haplotype_alignment_for_each_sorter(tmp_path, monkeypatch, sorter):
    module = importlib.import_module("cphasing.algorithms.scaffolding")
    monkeypatch.chdir(tmp_path)
    clusters, counts, contacts = [tmp_path / name for name in ("groups.txt", "counts.txt", "contacts.clm")]
    clusters.write_text("Chr1g1\t2\ta b\nChr1g2\t2\tc d\n")
    counts.write_text("#Contigs\tRECounts\tLength\n" + "".join(f"{n}\t10\t1000\n" for n in "abcd"))
    contacts.write_text("")
    events = []
    def write_tours(*args, **kwargs):
        Path("Chr1g1.tour").write_text("a+ b+\n")
        Path("Chr1g2.tour").write_text("c+ d+\n")
        return ["Chr1g1.tour", "Chr1g2.tour"]
    def refine(tours, lengths, threads):
        events.append("refine")
        assert lengths == {name: 1000 for name in "abcd"}
        Path(tours[0]).write_text("b- a-\n")
    class Align:
        def __init__(self, at, tours, *args):
            assert Path(tours[0]).read_text() == "b- a-\n"
            events.append("align")
        def run(self):
            pass
    monkeypatch.setattr(module, "AlleleTable", lambda *a, **kw: SimpleNamespace(data=pd.DataFrame({"x": [1]})))
    monkeypatch.setattr(module, "HaplotypeAlign", Align)
    monkeypatch.setattr(module.multiprocessing, "Pool", lambda **kw: nullcontext(SimpleNamespace(map=lambda fn, args: args)))
    monkeypatch.setattr(module.AllhicOptimize, "extract_clm_rust", lambda *a: None)
    monkeypatch.setattr(module.CPhasingOptimize, "prepare_clmb", lambda *a: None)
    monkeypatch.setattr(module.CPhasingOptimize, "prepare_split_contacts", lambda *a: None)
    monkeypatch.setattr(module.CPhasingOptimize, "_run_optimize_schedule", lambda *a: write_tours())
    monkeypatch.setattr(module, "Parallel", lambda **kw: lambda jobs: write_tours())
    monkeypatch.setattr(module.HapHiCSort, "_run", write_tours)
    args = [clusters, counts, contacts]
    kwargs = dict(allele_table=str(contacts), threads=1, inversion_refiner=SimpleNamespace(run=refine))
    if sorter == "HapHiCSort":
        args.append(contacts)
        kwargs["skip_allhic"] = True
    getattr(module, sorter)(*args, **kwargs).run()
    assert events == ["refine", "align"]
    assert (tmp_path / "Chr1g1.tour").read_text() == "b- a-\n"


def test_standalone_cli_requires_raw_contacts_and_default_is_disabled(tmp_path):
    from cphasing.cli import scaffolding
    cluster, count, clm = [tmp_path / name for name in ("groups", "counts", "clm")]
    for path in (cluster, count, clm):
        path.touch()
    result = CliRunner().invoke(scaffolding, [str(cluster), str(count), "--clm", str(clm),
                                            "-m", "allhic", "--refine-inversions"])
    assert result.exit_code != 0 and "--inversion-contacts" in result.output
    flag = next(p for p in scaffolding.params if p.name == "refine_inversions")
    assert flag.default is False


@pytest.mark.parametrize('previous_policy', [None, 'regional-v1'])
def test_pipeline_default_invalidates_unrefined_scaffolds_and_downstream(tmp_path, previous_policy):
    from cphasing.resume import PipelineResume, STAGE_DIRS, pipeline_specs, snapshot_options
    module = importlib.import_module("cphasing.pipeline.pipeline")
    options = {name: parameter.default if parameter.default is not inspect.Parameter.empty else None
               for name, parameter in inspect.signature(module.run).parameters.items()}
    options.update(mode="basal", steps={"2", "3", "4", "5"}, skip_steps=set())
    assert options["refine_inversions"] is True
    reference = tmp_path / "ref.fa"
    reference.write_text(">ctg\nACGT\n")
    contacts = tmp_path / "input.pairs"
    contacts.touch()
    after = pipeline_specs(snapshot_options(options), reference, [contacts], "test")
    assert after["4"]["config"]["inversion_refinement"] == "regional-v2-bridge-damage-gfa-protection"
    del options["refine_inversions"]
    assert pipeline_specs(snapshot_options(options), reference, [contacts], "test") == after
    options["refine_inversions"] = False
    before = pipeline_specs(snapshot_options(options), reference, [contacts], "test")
    assert "inversion_refinement" not in before["4"]["config"]
    assert [stage for stage in before if before[stage] != after[stage]] == ["4"]
    if previous_policy:
        before["4"]["config"]["inversion_refinement"] = previous_policy

    tracker = PipelineResume(tmp_path, before, {"2", "3", "4", "5", "6"}, set())
    for stage, spec in before.items():
        if spec["config"]["enabled"]:
            directory = tmp_path / STAGE_DIRS.get(stage, "filter")
            directory.mkdir(exist_ok=True)
            output = directory / "result.txt"
            output.write_text("result")
            tracker.begin(stage)
            tracker.finish(stage, [output])
    resumed = PipelineResume(tmp_path, after, {"5"}, set())
    assert resumed.dirty == {"4", "5", "6"}
    assert resumed.active == {"4", "5"}
    assert (tmp_path / "2.prepare" / "result.txt").exists()
    assert (tmp_path / "3.hyperpartition" / "result.txt").exists()
    assert (resumed.backup / "4.scaffolding" / "result.txt").exists()


@pytest.mark.parametrize("flags,expected", [([], True), (["--refine-inversions"], True),
                                            (["--no-refine-inversions"], False)])
def test_pipeline_cli_default_and_opt_out_are_forwarded(tmp_path, monkeypatch, flags, expected):
    from cphasing import cli
    module = importlib.import_module("cphasing.pipeline.pipeline")
    monkeypatch.chdir(tmp_path)
    reference = tmp_path / "ref.fa"
    reference.write_text(">ctg\nACGT\n")
    contacts = tmp_path / "input.pairs"
    contacts.touch()
    captured = {}
    monkeypatch.setattr(module, "run", lambda *args, **kwargs: captured.update(kwargs))
    monkeypatch.setattr(cli, "export_log", lambda *a, **kw: None)
    (tmp_path / "output").mkdir()
    result = CliRunner().invoke(cli.pipeline, ["-f", str(reference), "--pairs", str(contacts),
                                              "-o", str(tmp_path / "output"), *flags])
    assert result.exit_code == 0, result.output
    assert captured["refine_inversions"] is expected


def test_group_count_never_weakens_prototype_threshold():
    assert settings_for(32)["decision"]["validation_comparison_budget"] == 1280
    assert settings_for(1)["decision"]["minimum_global_z"] == settings_for(32)["decision"]["minimum_global_z"]
    assert settings_for(64)["decision"]["minimum_global_z"] > settings_for(32)["decision"]["minimum_global_z"]
