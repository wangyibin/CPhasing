from pathlib import Path
import errno
import os
import subprocess
import sys
from types import SimpleNamespace

from click.testing import CliRunner
import pandas as pd
import polars as pl
import pytest

from cphasing import cli as cli_module
from cphasing import utilities as memory
from cphasing.algorithms.scaffolding import (
    AllhicOptimize,
    CPhasingOptimize,
    HapHiCSort,
    RefGuidedScaffolding,
    Rename,
)
from cphasing.prepartition import PrePartition
from cphasing.pipeline import pipeline as pipeline_module
from cphasing.plot import plot_reference_dotplot
from cphasing.utilities import (
    command_script_preamble,
    generate_cstudio_import_cmd,
    generate_curation_cmd,
    generate_plot_cmd,
    generate_to_hic_cmd,
)


def _write_inputs(root):
    fasta = root / "assembly.fa"
    reference = root / "mono.fa"
    pairs = root / "contacts.pairs.gz"
    cluster = root / "first.clusters.txt"
    fasta.write_text(">ctg1\nACGT\n")
    reference.write_text(">Chr1\nACGT\n")
    pairs.write_text("placeholder\n")
    cluster.write_text("1\t1\tctg1\n")
    return fasta, reference, pairs, cluster


def test_pipeline_passes_default_mono_guidance_options(monkeypatch):
    captured = {}

    def fake_run(*args, **kwargs):
        captured.update(kwargs)

    monkeypatch.setattr(pipeline_module, "run", fake_run)
    runner = CliRunner()
    with runner.isolated_filesystem():
        root = Path.cwd()
        fasta, reference, pairs, _ = _write_inputs(root)
        output = root / "output"
        output.mkdir()
        result = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--pairs", str(pairs),
                "--mono-ref", str(reference),
                "--output", str(output),
            ],
        )

    assert result.exit_code == 0, result.output
    assert captured["mono_ref"] == str(reference)
    assert captured["mono_aligner"] == "minigraph"
    assert captured["mono_min_mapq"] == 1
    assert captured["mono_min_identity"] == 0.90
    assert captured["disable_mono_prepartition"] is False
    assert captured["disable_mono_guided_scaffolding"] is False
    assert captured["disable_mono_rename"] is False
def test_pipeline_without_mono_reference_keeps_guidance_inactive(monkeypatch):
    captured = {}

    def fake_run(*args, **kwargs):
        captured.update(kwargs)

    monkeypatch.setattr(pipeline_module, "run", fake_run)
    runner = CliRunner()
    with runner.isolated_filesystem():
        root = Path.cwd()
        fasta, _, pairs, _ = _write_inputs(root)
        output = root / "output"
        output.mkdir()
        result = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--pairs", str(pairs),
                "--output", str(output),
            ],
        )

    assert result.exit_code == 0, result.output
    assert captured["mono_ref"] is None


def test_pipeline_passes_disable_gfa_scaffolding(monkeypatch):
    captured = {}

    def fake_run(*args, **kwargs):
        captured["args"] = args
        captured.update(kwargs)

    monkeypatch.setattr(pipeline_module, "run", fake_run)
    runner = CliRunner()
    with runner.isolated_filesystem():
        root = Path.cwd()
        fasta, _, pairs, _ = _write_inputs(root)
        gfa = root / "assembly.gfa"
        gfa.write_text("S\tctg1\t*\tLN:i:4\n")
        output = root / "output"
        output.mkdir()
        result = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--pairs", str(pairs),
                "--gfa", str(gfa),
                "--disable-gfa-scaffolding",
                "--gfa-min-contact-count", "8",
                "--gfa-min-best-buddy", "1.5",
                "--output", str(output),
            ],
        )

    assert result.exit_code == 0, result.output
    assert captured["args"][1] == str(gfa)
    assert captured["disable_gfa_scaffolding"] is True
    assert captured["gfa_min_contact_count"] == 8
    assert captured["gfa_min_best_buddy"] == 1.5


def test_disabling_guided_scaffolding_keeps_final_reference_guidance(monkeypatch):
    captured = {}

    def fake_run(*args, **kwargs):
        captured.update(kwargs)

    monkeypatch.setattr(pipeline_module, "run", fake_run)
    runner = CliRunner()
    with runner.isolated_filesystem():
        root = Path.cwd()
        fasta, reference, pairs, _ = _write_inputs(root)
        output = root / "output"
        output.mkdir()
        result = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--pairs", str(pairs),
                "--mono-ref", str(reference),
                "--disable-mono-guided-scaffolding",
                "--output", str(output),
            ],
        )

    assert result.exit_code == 0, result.output
    assert captured["disable_mono_guided_scaffolding"] is True
    assert captured["disable_mono_rename"] is False
    assert pipeline_module._uses_post_scaffolding_reference_guidance(
        captured["mono_ref"], step4_active=True,
        disable_mono_rename=captured["disable_mono_rename"],
    )


def test_mono_prepartition_uses_natural_reference_chromosome_order():
    prepartition = PrePartition.__new__(PrePartition)
    prepartition.output = "prepartition.clusters.txt"
    prepartition.paf_df = pd.DataFrame(
        [
            {"contig1": "ctg10", "contig2": "Chr10", "matches": 100},
            {"contig1": "ctg2", "contig2": "Chr2", "matches": 100},
            {"contig1": "ctg1", "contig2": "Chr1", "matches": 100},
        ]
    )

    clusters = prepartition.cluster()

    assert list(clusters.data) == [1, 2, 3]
    assert list(clusters.data.values()) == [["ctg1"], ["ctg2"], ["ctg10"]]


def test_mono_prepartition_preserves_numeric_reference_names(tmp_path):
    paf = tmp_path / "numeric-reference.paf"
    paf.write_text(
        "ctg10\t100\t0\t100\t+\t10\t1000\t0\t100\t95\t100\t60\n"
        "ctg2\t100\t0\t100\t+\t2\t1000\t0\t100\t95\t100\t60\n"
        "ctg1\t100\t0\t100\t+\t1\t1000\t0\t100\t95\t100\t60\n"
    )
    prepartition = PrePartition.__new__(PrePartition)
    prepartition.paf = str(paf)
    prepartition.aligner = "minigraph"
    prepartition.min_identity = 0.9
    prepartition.min_mapq = 1
    prepartition.output = str(tmp_path / "prepartition.clusters.txt")

    alignments = prepartition.read_paf()
    clusters = prepartition.cluster()

    assert alignments["contig2"].tolist() == ["10", "2", "1"]
    assert list(clusters.data.values()) == [["ctg1"], ["ctg2"], ["ctg10"]]


def test_pipeline_rejects_unused_mono_reference():
    runner = CliRunner()
    with runner.isolated_filesystem():
        root = Path.cwd()
        fasta, reference, _, _ = _write_inputs(root)
        result = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--mono-ref", str(reference),
                "--disable-mono-prepartition",
                "--disable-mono-guided-scaffolding",
                "--disable-mono-rename",
            ],
        )

    assert result.exit_code == 2
    assert "would be unused" in result.output


def test_first_cluster_requires_disabling_automatic_prepartition(monkeypatch):
    runner = CliRunner()
    with runner.isolated_filesystem():
        root = Path.cwd()
        fasta, reference, pairs, cluster = _write_inputs(root)
        conflict = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--pairs", str(pairs),
                "--mono-ref", str(reference),
                "--first-cluster", str(cluster),
            ],
        )

        captured = {}

        def fake_run(*args, **kwargs):
            captured.update(kwargs)

        monkeypatch.setattr(pipeline_module, "run", fake_run)
        output = root / "output"
        output.mkdir()
        allowed = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--pairs", str(pairs),
                "--mono-ref", str(reference),
                "--disable-mono-prepartition",
                "--first-cluster", str(cluster),
                "--output", str(output),
            ],
        )

    assert conflict.exit_code == 2
    assert "conflicts with --first-cluster" in conflict.output
    assert allowed.exit_code == 0, allowed.output
    assert captured["first_cluster"] == str(cluster)
    assert captured["disable_mono_prepartition"] is True


def test_pipeline_sets_allelic_positive_factor_for_first_cluster(monkeypatch):
    captured = {}

    def fake_run(*args, **kwargs):
        captured.update(kwargs)

    monkeypatch.setattr(pipeline_module, "run", fake_run)
    runner = CliRunner()
    with runner.isolated_filesystem():
        root = Path.cwd()
        fasta, _, pairs, cluster = _write_inputs(root)
        output = root / "output"
        output.mkdir()
        result = runner.invoke(
            cli_module.pipeline,
            [
                "-f", str(fasta),
                "--pairs", str(pairs),
                "--first-cluster", str(cluster),
                "--output", str(output),
            ],
        )

    assert result.exit_code == 0, result.output
    assert captured["allelic_positive_factor"] == 1.0


def test_prepartition_is_generated_then_reused(monkeypatch, tmp_path):
    fasta, reference, _, _ = _write_inputs(tmp_path)
    calls = []

    class FakePrePartition:
        def __init__(self, **kwargs):
            calls.append(kwargs)
            self.output = kwargs["output"]

        def run(self):
            Path(self.output).write_text("1\t1\tctg1\n")
            paf = f"{Path(calls[-1]['ref']).stem}.{Path(calls[-1]['query']).stem}.paf"
            Path(paf).write_text("synthetic paf\n")

    import cphasing.prepartition as prepartition_module

    monkeypatch.setattr(prepartition_module, "PrePartition", FakePrePartition)
    monkeypatch.setattr(pipeline_module.shutil, "which", lambda name: f"/fake/{name}")
    workdir = tmp_path / "3.hyperpartition"
    first = pipeline_module._run_mono_prepartition(
        reference, fasta, workdir, "minigraph", 1, 0.9, False, 4
    )
    second = pipeline_module._run_mono_prepartition(
        reference, fasta, workdir, "minigraph", 1, 0.9, False, 4
    )

    assert first == second
    assert len(calls) == 1
    assert calls[0]["force"] is True
    assert Path(first).name == "prepartition.clusters.txt"
    assert (workdir / "prepartition.manifest.json").is_file()
    assert (workdir / "mono-reference.paf").is_symlink()
    prepartition_script = (
        workdir / "mono-reference-prepartition.cmd.sh"
    ).read_text()
    assert "_run_mono_prepartition" in prepartition_script
    assert "../mono.fa" in prepartition_script
    assert "PosixPath" not in prepartition_script
    subprocess.run(
        ["bash", "-n", str(workdir / "mono-reference-prepartition.cmd.sh")],
        check=True,
    )

    reference.write_text(">Chr1\nACGTA\n")
    pipeline_module._run_mono_prepartition(
        reference, fasta, workdir, "minigraph", 1, 0.9, False, 4
    )
    pipeline_module._run_mono_prepartition(
        reference, fasta, workdir, "minigraph", 1, 0.9, True, 4
    )
    assert len(calls) == 3


def test_guided_scaffolding_can_generate_only_shared_alignment(
    monkeypatch, tmp_path
):
    fasta, reference, _, _ = _write_inputs(tmp_path)
    calls = []

    class FakePrePartition:
        def __init__(self, **kwargs):
            calls.append(kwargs)
            self.ref = kwargs["ref"]
            self.query = kwargs["query"]

        def mapping(self):
            paf = f"{Path(self.ref).stem}.{Path(self.query).stem}.paf"
            Path(paf).write_text("synthetic paf\n")

    import cphasing.prepartition as prepartition_module

    monkeypatch.setattr(prepartition_module, "PrePartition", FakePrePartition)
    monkeypatch.setattr(pipeline_module.shutil, "which", lambda name: f"/fake/{name}")
    workdir = tmp_path / "3.hyperpartition"
    first = pipeline_module._run_mono_alignment(
        reference, fasta, workdir, "minigraph", 1, 0.9, False, 4
    )
    second = pipeline_module._run_mono_alignment(
        reference, fasta, workdir, "minigraph", 1, 0.9, False, 4
    )

    assert first == second
    assert len(calls) == 1
    assert Path(first).name == "mono-reference.paf"
    assert Path(first).is_symlink()
    assert not (workdir / "unused.prepartition.clusters.txt").exists()
    alignment_script = (workdir / "mono-reference-alignment.cmd.sh").read_text()
    assert "_run_mono_alignment" in alignment_script
    assert "PosixPath" not in alignment_script
    subprocess.run(
        ["bash", "-n", str(workdir / "mono-reference-alignment.cmd.sh")],
        check=True,
    )


def test_final_agp_rename_uses_group_spec_not_reference_order(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    agp = workdir / "groups.scaffolding.agp"
    agp.write_text(
        "group10\t1\t4\t1\tW\tctg10\t1\t4\t+\n"
        "group2\t1\t4\t1\tW\tctg2\t1\t4\t-\n"
        "ctg_unplaced\t1\t4\t1\tW\tctg_unplaced\t1\t4\t+\n"
    )

    output = Path(
        pipeline_module._run_standard_agp_rename(agp, workdir, "12:4")
    )
    records = [line.split("\t") for line in output.read_text().splitlines()]

    assert [record[0] for record in records] == [
        "Chr01g1",
        "Chr01g2",
        "ctg_unplaced",
    ]
    assert [record[8] for record in records] == ["-", "+", "+"]
    rename_list = (workdir / "groups.standardized.rename.list").read_text()
    assert "Reference-independent" in rename_list
    assert "group2\tChr01g1" in rename_list
    assert "group10\tChr01g2" in rename_list


def test_final_agp_rename_preserves_existing_haplotype_groups(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    agp = workdir / "groups.scaffolding.agp"
    agp.write_text(
        "Chr2g2\t1\t4\t1\tW\tctg22\t1\t4\t+\n"
        "Chr10g1\t1\t4\t1\tW\tctg101\t1\t4\t+\n"
        "Chr2g1\t1\t4\t1\tW\tctg21\t1\t4\t+\n"
    )

    output = Path(
        pipeline_module._run_standard_agp_rename(agp, workdir, "12:4")
    )

    assert [line.split("\t")[0] for line in output.read_text().splitlines()] == [
        "Chr02g1",
        "Chr02g2",
        "Chr10g1",
    ]


def test_final_agp_rename_uses_reference_oriented_input_order(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    agp = workdir / "groups.reference.oriented.agp"
    agp.write_text(
        "Chr03g1\t1\t4\t1\tW\tctg31\t1\t4\t+\n"
        "Chr03g2\t1\t4\t1\tW\tctg32\t1\t4\t+\n"
        "Chr01g1\t1\t4\t1\tW\tctg11\t1\t4\t+\n"
        "Chr01g2\t1\t4\t1\tW\tctg12\t1\t4\t+\n"
    )

    output = Path(
        pipeline_module._run_standard_agp_rename(
            agp, workdir, "2:2", use_input_order=True
        )
    )

    assert [line.split("\t")[0] for line in output.read_text().splitlines()] == [
        "Chr01g1",
        "Chr01g2",
        "Chr02g1",
        "Chr02g2",
    ]
    rename_list = (workdir / "groups.standardized.rename.list").read_text()
    assert "Chr03g1\tChr01g1" in rename_list
    assert "Chr01g1\tChr02g1" in rename_list


def test_standardize_agp_cli_has_readable_reproducible_interface(tmp_path):
    agp = tmp_path / "groups.dup.agp"
    agp.write_text(
        "group2\t1\t4\t1\tW\tctg2\t1\t4\t+\n"
        "group1\t1\t4\t1\tW\tctg1\t1\t4\t-\n"
    )
    output = tmp_path / "final-names.agp"

    result = CliRunner().invoke(
        cli_module.cli,
        [
            "utils", "standardize-agp", str(agp),
            "-n", "10:0", "-o", str(output),
        ],
    )

    assert result.exit_code == 0, result.output
    assert output.is_file()
    assert output.with_suffix(".rename.list").is_file()
    assert [line.split("\t")[0] for line in output.read_text().splitlines()] == [
        "Chr01g1",
        "Chr02g1",
    ]


def test_reference_orientation_reuses_shared_paf_without_renaming(
    monkeypatch, tmp_path
):
    fasta, reference, _, _ = _write_inputs(tmp_path)
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    input_agp = workdir / "groups.scaffolding.agp"
    input_agp.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")
    shared_paf = tmp_path / "mono-reference.paf"
    shared_paf.write_text(
        "ctg1\t4\t0\t4\t+\tChr1\t4\t0\t4\t4\t4\t60\n"
    )
    captured = {}

    class FakeRename:
        def __init__(self, **kwargs):
            captured.update(kwargs)

        def run(self):
            Path(captured["output"]).write_text(Path(captured["agp"]).read_text())

    import cphasing.algorithms.scaffolding as scaffolding_module

    monkeypatch.setattr(scaffolding_module, "Rename", FakeRename)
    output = Path(pipeline_module._run_mono_agp_orientation(
        ref=reference,
        fasta=fasta,
        input_agp=input_agp,
        workdir=workdir,
        aligner="minigraph",
        force=False,
        threads=4,
        shared_paf=shared_paf,
        min_mapq=1,
        min_identity=0.9,
    ))

    assert output.name == "groups.reference.oriented.agp"
    assert captured["hap_aligned"] is False
    assert captured["rename_groups"] is False
    assert captured["orient_groups"] is True
    assert captured["order_groups"] is True
    assert captured["reuse_alignment"] is True
    assert captured["min_mapq"] == 1
    assert captured["min_identity"] == 0.9
    assert captured["disable_output_fasta"] is True
    reused_paf = workdir / "mono_reference_workdir" / "ref.minigraph.paf"
    assert reused_paf.is_symlink()
    assert reused_paf.resolve() == shared_paf.resolve()


def test_orient_agp_cli_reuses_alignment_without_reference_renaming(
    monkeypatch, tmp_path
):
    fasta, reference, _, _ = _write_inputs(tmp_path)
    agp = tmp_path / "groups.reassemble.agp"
    agp.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")
    shared_paf = tmp_path / "mono-reference.paf"
    shared_paf.write_text(
        "ctg1\t4\t0\t4\t+\tChr1\t4\t0\t4\t4\t4\t60\n"
    )
    output = tmp_path / "oriented.agp"
    captured = {}

    class FakeRename:
        def __init__(self, **kwargs):
            captured.update(kwargs)

        def run(self):
            Path(captured["output"]).write_text(Path(captured["agp"]).read_text())

    import cphasing.algorithms.scaffolding as scaffolding_module

    monkeypatch.setattr(scaffolding_module, "Rename", FakeRename)
    result = CliRunner().invoke(
        cli_module.cli,
        [
            "utils", "orient-agp", str(agp),
            "--ref", str(reference), "--fasta", str(fasta),
            "--shared-paf", str(shared_paf), "--aligner", "minigraph",
            "--output", str(output),
        ],
    )

    assert result.exit_code == 0, result.output
    assert output.is_file()
    assert captured["rename_groups"] is False
    assert captured["orient_groups"] is True
    assert captured["order_groups"] is True
    assert captured["disable_output_fasta"] is True


def test_publish_agp_keeps_intermediate_and_updates_final(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    intermediate = workdir / "groups.dup.agp"
    final = workdir / "groups.final.agp"
    record = "group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n"
    intermediate.write_text(record)
    final.write_text("old\n")

    published = pipeline_module._publish_agp(intermediate, final)

    assert published == str(final.absolute())
    assert final.read_text() == record
    assert intermediate.read_text() == record


def test_final_agp_statistics_are_generated_after_publish(tmp_path):
    final = tmp_path / "groups.final.agp"
    final.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")

    stat = Path(pipeline_module._write_final_agp_stat(final))

    assert stat == tmp_path / "groups.final.agp.stat"
    assert stat.is_file()
    assert stat.stat().st_size > 0


def test_final_fasta_is_generated_from_final_agp(tmp_path):
    fasta = tmp_path / "assembly.fa"
    fasta.write_text(">ctg1\nACGT\n")
    final = tmp_path / "groups.final.agp"
    final.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")

    output = Path(
        pipeline_module._write_final_fasta(
            final, fasta, tmp_path / "groups.final.asm.fasta", threads=1
        )
    )

    assert output.name == "groups.final.asm.fasta"
    assert output.read_text() == ">group1\nACGT\n"


def test_corrected_agp_path_only_changes_filename():
    import cphasing.algorithms.scaffolding as scaffolding_module

    path = Path("agp_results") / "groups.agp"

    assert scaffolding_module._corrected_agp_path(path) == (
        Path("agp_results") / "groups.corrected.agp"
    )


def test_corrected_scaffolding_output_does_not_require_raw_agp(tmp_path):
    corrected = tmp_path / "groups.scaffolding.corrected.agp"
    corrected.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")

    selected = pipeline_module._validate_scaffolding_stage_output(
        tmp_path / "groups.scaffolding.agp", corrected
    )

    assert selected == str(corrected.absolute())
    assert not (tmp_path / "groups.scaffolding.agp").exists()


def test_resume_agp_resolution_excludes_agp_dup_result(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    record = "group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n"
    for name in (
        "groups.scaffolding.agp",
        "groups.corrected.agp",
        "groups.reassemble.agp",
        "groups.dup.agp",
    ):
        (workdir / name).write_text(record)

    assert pipeline_module._resolve_resume_agp(
        workdir, corrected=True, reassembled=True, duplicated=True
    ) == "groups.reassemble.agp"
    (workdir / "groups.reassemble.agp").unlink()
    assert pipeline_module._resolve_resume_agp(
        workdir, corrected=True, reassembled=True, duplicated=True
    ) == "groups.corrected.agp"


def test_resume_agp_resolution_reads_archived_intermediate(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    intermediate_dir = workdir / "intermediate"
    intermediate_dir.mkdir(parents=True)
    record = "group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n"
    (intermediate_dir / "groups.reassemble.agp").write_text(record)

    assert pipeline_module._resolve_resume_agp(
        workdir, reassembled=True
    ) == os.path.join("intermediate", "groups.reassemble.agp")


def test_scaffolding_intermediates_are_archived(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    final = workdir / "groups.final.agp"
    final.write_text("final\n")
    (workdir / "groups.scaffolding.agp").write_text("stage\n")
    (workdir / "groups.reference.oriented.fasta").write_text(">group1\nACGT\n")
    (workdir / "scaffolding.cmd.sh").write_text("#!/bin/bash\n")

    moved = pipeline_module._organize_scaffolding_outputs(
        workdir, workdir / "scaffolding.cmd.sh"
    )

    assert final.read_text() == "final\n"
    assert {path.name for path in moved} == {
        "groups.scaffolding.agp",
        "groups.reference.oriented.fasta",
    }
    assert not (workdir / "groups.scaffolding.agp").exists()
    assert (workdir / "intermediate" / "groups.scaffolding.agp").is_file()
    script = (workdir / "scaffolding.cmd.sh").read_text()
    assert "cphasing utils organize-scaffolding ." in script
    assert "mv -f" not in script


def test_organize_scaffolding_cli_collapses_file_management(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    (workdir / "groups.final.agp").write_text("final\n")
    (workdir / "groups.scaffolding.agp").write_text("stage\n")
    (workdir / "groups.standardized.rename.list").write_text("names\n")

    result = CliRunner().invoke(
        cli_module.cli,
        ["utils", "organize-scaffolding", str(workdir)],
    )

    assert result.exit_code == 0, result.output
    assert (workdir / "groups.final.agp").is_file()
    assert (workdir / "intermediate" / "groups.scaffolding.agp").is_file()
    assert (
        workdir / "intermediate" / "groups.standardized.rename.list"
    ).is_file()


def test_resume_agp_resolution_ignores_newer_agp_dup_result(tmp_path):
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    record = "group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n"
    final = workdir / "groups.final.agp"
    duplicated = workdir / "groups.dup.agp"
    final.write_text(record)
    duplicated.write_text(record)
    os.utime(final, ns=(1, 1))
    os.utime(duplicated, ns=(2, 2))

    assert pipeline_module._resolve_resume_agp(
        workdir, duplicated=True
    ) == "groups.final.agp"

    os.utime(final, ns=(3, 3))
    assert pipeline_module._resolve_resume_agp(
        workdir, duplicated=True
    ) == "groups.final.agp"


def test_mono_stage_reports_missing_configured_aligner(monkeypatch, tmp_path):
    fasta, reference, _, _ = _write_inputs(tmp_path)
    monkeypatch.setattr(pipeline_module.shutil, "which", lambda name: None)

    with pytest.raises(RuntimeError, match="minigraph.*not found"):
        pipeline_module._run_mono_prepartition(
            reference,
            fasta,
            tmp_path / "3.hyperpartition",
            "minigraph",
            1,
            0.9,
            False,
            4,
        )


def test_modify_agp_can_guide_order_without_renaming(tmp_path):
    input_agp = tmp_path / "groups.agp"
    output_agp = tmp_path / "groups.guided.agp"
    input_agp.write_text(
        "group2\t1\t4\t1\tW\tctg2\t1\t4\t+\n"
        "group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n"
    )
    actions = {
        "group2": {"new_name": "group2", "reverse": True, "sort_key": "Chr2"},
        "group1": {"new_name": "group1", "reverse": False, "sort_key": "Chr1"},
    }

    rename = Rename.__new__(Rename)
    rename.modify_agp(input_agp, actions, output_agp)
    records = [line.split("\t") for line in output_agp.read_text().splitlines()]

    assert [record[0] for record in records] == ["group1", "group2"]
    assert records[1][8] == "-"


def test_align2_separates_guidance_from_rename(tmp_path):
    input_agp = tmp_path / "groups.agp"
    input_agp.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")
    alignments = pd.DataFrame(
        [{
            "group": "group1",
            "contig1": "ctg1",
            "contig2": "Chr1",
            "matches": 4,
            "strand": -1,
        }]
    )
    groups = {"group1": ["group1"]}

    guided_output = tmp_path / "groups.guided.agp"
    guided = Rename.__new__(Rename)
    guided.agp = input_agp
    guided.output = guided_output
    guided.output_prefix = tmp_path / "groups.guided"
    guided.hap_pattern = r"(Chr\d+)g(\d+)"
    guided.hap_aligned = True
    guided.suffix_style = "number"
    guided.rename_groups = False
    guided.orient_groups = True
    guided.order_groups = True
    guided.preserve_unmapped = True
    guided.align2(alignments, groups, tmp_path)

    guided_record = guided_output.read_text().strip().split("\t")
    assert guided_record[0] == "group1"
    assert guided_record[8] == "-"

    renamed_output = tmp_path / "groups.renamed.agp"
    renamed = Rename.__new__(Rename)
    renamed.agp = input_agp
    renamed.output = renamed_output
    renamed.output_prefix = tmp_path / "groups.renamed"
    renamed.hap_pattern = guided.hap_pattern
    renamed.hap_aligned = True
    renamed.suffix_style = "number"
    renamed.rename_groups = True
    renamed.orient_groups = False
    renamed.order_groups = False
    renamed.preserve_unmapped = True
    renamed.align2(alignments, groups, tmp_path)

    renamed_record = renamed_output.read_text().strip().split("\t")
    assert renamed_record[0] == "Chr1"
    assert renamed_record[8] == "+"


def test_align2_orients_each_haplotype_group_independently(tmp_path):
    input_agp = tmp_path / "groups.agp"
    input_agp.write_text(
        "Chr01g1\t1\t4\t1\tW\tctg1\t1\t4\t+\n"
        "Chr01g2\t1\t4\t1\tW\tctg2\t1\t4\t+\n"
    )
    alignments = pd.DataFrame([
        {
            "group": "Chr01g1",
            "contig1": "ctg1",
            "contig2": "Chr1",
            "matches": 4,
            "strand": -1,
        },
        {
            "group": "Chr01g2",
            "contig1": "ctg2",
            "contig2": "Chr1",
            "matches": 4,
            "strand": 1,
        },
    ])
    groups = {"Chr01g1": ["Chr01g1"], "Chr01g2": ["Chr01g2"]}

    output = tmp_path / "groups.guided.agp"
    guided = Rename.__new__(Rename)
    guided.agp = input_agp
    guided.output = output
    guided.output_prefix = tmp_path / "groups.guided"
    guided.hap_pattern = r"(Chr\d+)g(\d+)"
    guided.hap_aligned = False
    guided.suffix_style = "number"
    guided.rename_groups = False
    guided.orient_groups = True
    guided.order_groups = True
    guided.preserve_unmapped = True
    guided.align2(alignments, groups, tmp_path)

    records = {
        record[0]: record
        for record in (line.split("\t") for line in output.read_text().splitlines())
    }
    assert records["Chr01g1"][8] == "-"
    assert records["Chr01g2"][8] == "+"


def test_rename_restores_working_directory_after_failure(tmp_path):
    start_dir = Path.cwd()
    rename = Rename.__new__(Rename)
    rename.tmp_dir = tmp_path / "rename_workdir"
    rename.agp = tmp_path / "groups.agp"

    def fail_get_contigs():
        raise RuntimeError("synthetic failure")

    rename.get_contigs = fail_get_contigs
    with pytest.raises(RuntimeError, match="synthetic failure"):
        rename.run()

    assert Path.cwd() == start_dir


def test_ref_guided_scaffolding_generates_cluster_local_tour(tmp_path):
    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t3\tctg_a ctg_b ctg_c\n")
    paf = tmp_path / "mono-reference.paf"
    paf.write_text(
        "ctg_a\t100\t0\t90\t+\tChr1\t1000\t500\t590\t85\t90\t60\n"
        "ctg_a\t100\t0\t95\t+\tChr2\t1000\t20\t115\t90\t95\t60\n"
        "ctg_b\t100\t0\t95\t-\tChr1\t1000\t100\t195\t90\t95\t60\n"
    )

    tours = RefGuidedScaffolding(
        clusters,
        paf,
        output_dir=tmp_path / "tours",
        min_mapq=1,
        min_identity=0.8,
    ).run()

    assert len(tours) == 1
    assert Path(tours[0]).read_text().splitlines() == [
        ">INIT",
        "ctg_b- ctg_a+ ctg_c+",
    ]


def test_ref_guided_initializers_resume_allhic_and_skip_fastsort(
    monkeypatch, tmp_path
):
    import cphasing.algorithms.scaffolding as scaffolding_module

    commands = []
    monkeypatch.setattr(
        scaffolding_module,
        "run_cmd",
        lambda cmd, **kwargs: commands.append(cmd) or 0,
    )
    monkeypatch.chdir(tmp_path)
    (tmp_path / "group1.txt").write_text("ctg1\t1\t100\n")

    HapHiCSort.run_haphic_optimize(
        "counts.txt",
        "contacts.txt",
        ".",
        skip_allhic=False,
        skip_fast_sort=True,
    )
    AllhicOptimize.run_allhic_optimize(
        "allhic",
        "group1.txt",
        "group1.clm",
        42,
        100,
        5000,
        0.2,
        False,
        resume=True,
    )
    CPhasingOptimize.run_cphasing_optimize(
        "cphasing-rs",
        "group1.txt",
        "group1.clmb",
        42,
        100,
        5000,
        0.2,
        False,
        2,
        "logs",
        resume=True,
    )

    assert "--skip_fast_sort" in commands[0]
    assert "--skip_allhic" not in commands[0]
    assert "--resume" in commands[1]
    assert commands[2][:4] == [
        "cphasing-rs",
        "optimize",
        "group1.txt",
        "group1.clmb",
    ]
    assert "--resume" in commands[2]
    assert "--threads" in commands[2]
    assert "--no-backbone" not in commands[2]


def test_allhic_run_resolves_split_clmb_suffix(monkeypatch, tmp_path):
    observed = {}

    def fake_optimize(allhic_path, count_re, clm, *args, **kwargs):
        observed["clm"] = clm
        return count_re.replace(".txt", ".tour")

    monkeypatch.setattr(AllhicOptimize, "run_allhic_optimize", fake_optimize)
    monkeypatch.chdir(tmp_path)
    (tmp_path / "group1.txt").write_text("ctg1\t1\t100\nctg2\t1\t100\n")
    (tmp_path / "group1.clmb").write_bytes(b"placeholder")

    result = AllhicOptimize._run(
        "allhic",
        "group1.txt",
        "group1.clm",
        str(tmp_path),
        42,
        100,
        5000,
        0.2,
        False,
    )

    assert observed["clm"] == "group1.clmb"
    assert result == "group1.tour"


def test_cphasing_optimize_can_disable_backbone(monkeypatch):
    import cphasing.algorithms.scaffolding as scaffolding_module

    commands = []
    monkeypatch.setattr(
        scaffolding_module,
        "run_cmd",
        lambda cmd, **kwargs: commands.append(cmd) or 0,
    )

    CPhasingOptimize.run_cphasing_optimize(
        "cphasing-rs",
        "group1.txt",
        "group1.clmb",
        42,
        100,
        5000,
        0.2,
        False,
        2,
        "logs",
        backbone=False,
    )

    assert "--no-backbone" in commands[0]
    assert commands[0][commands[0].index("--threads") + 1] == "2"


def test_cphasing_optimize_propagates_endpoint_initializer_and_skip_ga(monkeypatch):
    import cphasing.algorithms.scaffolding as scaffolding_module

    commands = []
    monkeypatch.setattr(
        scaffolding_module,
        "run_cmd",
        lambda cmd, **kwargs: commands.append(cmd) or 0,
    )

    CPhasingOptimize.run_cphasing_optimize(
        "cphasing-rs",
        "group1.txt",
        "group1.clmb",
        42,
        100,
        5000,
        0.2,
        False,
        2,
        "logs",
        split_contacts="group1.split.contacts.gz",
        initializer="end-hierarchical",
        skip_ga=True,
    )

    command = commands[0]
    assert command[command.index("--split-contacts") + 1] == "group1.split.contacts.gz"
    assert command[command.index("--initializer") + 1] == "end-hierarchical"
    assert "--skipGA" in command


def test_allhic_optimize_propagates_command_failure(monkeypatch):
    import cphasing.algorithms.scaffolding as scaffolding_module

    monkeypatch.setattr(scaffolding_module, "run_cmd", lambda *args, **kwargs: 7)

    with pytest.raises(RuntimeError, match="exit status 7.*group1.clmb"):
        AllhicOptimize.run_allhic_optimize(
            "allhic",
            "group1.txt",
            "group1.clmb",
            42,
            100,
            5000,
            0.2,
            False,
        )


def test_cphasing_prepare_clmb_converts_then_splits(monkeypatch, tmp_path):
    import cphasing.algorithms.scaffolding as scaffolding_module

    commands = []
    monkeypatch.setattr(
        scaffolding_module,
        "run_cmd",
        lambda cmd, **kwargs: commands.append(cmd) or 0,
    )
    monkeypatch.chdir(tmp_path)
    clm = tmp_path / "contacts.clm"
    clm.write_text("ctg1+ ctg2+\t1\t100\n")
    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t2\tctg1 ctg2\n")

    CPhasingOptimize.prepare_clmb(
        "cphasing-rs", clm, clusters, Path("logs")
    )

    assert commands[0][:4] == [
        "cphasing-rs",
        "clm",
        "convert",
        str(clm),
    ]
    assert commands[1] == [
        "cphasing-rs",
        "splitclm",
        str(tmp_path / "contacts.clmb"),
        str(clusters),
    ]


def test_cphasing_prepare_split_contacts_partitions_by_group(monkeypatch, tmp_path):
    import cphasing.algorithms.scaffolding as scaffolding_module

    commands = []
    monkeypatch.setattr(
        scaffolding_module,
        "run_cmd",
        lambda cmd, **kwargs: commands.append(cmd) or 0,
    )
    contacts = tmp_path / "contacts.split.contacts.gz"
    contacts.write_bytes(b"placeholder")
    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t2\tctg1 ctg2\n")

    CPhasingOptimize.prepare_split_contacts(
        "cphasing-rs", contacts, clusters, tmp_path / "logs"
    )

    assert commands == [
        ["cphasing-rs", "splitcontacts", str(contacts), str(clusters)]
    ]


def test_cphasing_scaffolding_cli_embeds_reference_guidance(monkeypatch, tmp_path):
    import cphasing.algorithms.scaffolding as scaffolding_module

    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t2\tctg1 ctg2\n")
    count_re = tmp_path / "counts.txt"
    count_re.write_text("ctg1\t1\t100\nctg2\t1\t100\n")
    clmb = tmp_path / "contacts.clmb"
    clmb.write_bytes(b"placeholder")
    paf = tmp_path / "reference.paf"
    paf.write_text(
        "ctg1\t100\t0\t100\t+\tChr1\t1000\t0\t100\t95\t100\t60\n"
    )
    observed = {}

    class FakeCPhasingOptimize:
        def __init__(self, clustertable, count_re, clm, **kwargs):
            observed.update(kwargs)
            observed["clm"] = clm

        def run(self):
            observed["ran"] = True

    monkeypatch.setattr(
        scaffolding_module, "CPhasingOptimize", FakeCPhasingOptimize
    )
    result = CliRunner().invoke(
        cli_module.cli,
        [
            "scaffolding",
            str(clusters),
            str(count_re),
            "--clm",
            str(clmb),
            "--method",
            "cphasing",
            "--ref-guided-paf",
            str(paf),
            "--ref-guided-min-mapq",
            "10",
            "--ref-guided-min-identity",
            "0.8",
            "--no-backbone",
        ],
    )

    assert result.exit_code == 0, result.output
    assert observed["ran"] is True
    assert observed["clm"] == str(clmb)
    assert observed["ref_guided_paf"] == str(paf)
    assert observed["backbone"] is False
    assert observed["ref_guided_min_mapq"] == 10
    assert observed["ref_guided_min_identity"] == 0.8


def test_scaffolding_cli_stats_follow_corrected_agp_path(monkeypatch, tmp_path):
    import cphasing.algorithms.scaffolding as scaffolding_module

    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t1\tctg1\n")
    count_re = tmp_path / "counts.txt"
    count_re.write_text("ctg1\t1\t4\n")
    clmb = tmp_path / "contacts.clmb"
    clmb.write_bytes(b"placeholder")
    fasta = tmp_path / "assembly.fa"
    fasta.write_text(">ctg1\nACGT\n")
    output_dir = tmp_path / "results"
    output_dir.mkdir()
    observed = {}

    class FakeCPhasingOptimize:
        def __init__(self, *args, **kwargs):
            self.output = Path(kwargs["output"])

        def run(self):
            record = "group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n"
            self.output.write_text(record)
            self.output.with_name(
                f"{self.output.stem}.corrected.agp"
            ).write_text(record)

    def fake_statagp(args, **kwargs):
        observed["input"] = args[0]
        pd.DataFrame(
            {"value": [100.0, 4, 4]},
            index=[
                "Anchor rate (%):",
                "Total length of contigs (bp):",
                "Total length of anchored contigs (bp):",
            ],
        ).to_csv(args[2], sep="\t")

    monkeypatch.setattr(
        scaffolding_module, "CPhasingOptimize", FakeCPhasingOptimize
    )
    monkeypatch.setattr(cli_module.statagp, "main", fake_statagp)
    monkeypatch.chdir(tmp_path)
    result = CliRunner().invoke(
        cli_module.cli,
        [
            "scaffolding",
            str(clusters),
            str(count_re),
            "--clm",
            str(clmb),
            "--method",
            "cphasing",
            "--fasta",
            str(fasta),
            "--corrected",
            "--disable-output-fasta",
            "--output",
            "results/groups.agp",
        ],
    )

    assert result.exit_code == 0, result.output
    corrected = output_dir / "groups.corrected.agp"
    assert corrected.is_file()
    assert observed["input"] == str(Path("results/groups.corrected.agp"))
    assert Path(f"{corrected}.stat").is_file()


def test_precision_scaffolding_cli_selects_hierarchical_cphasing(monkeypatch, tmp_path):
    import cphasing.algorithms.scaffolding as scaffolding_module

    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t2\tctg1 ctg2\n")
    count_re = tmp_path / "counts.txt"
    count_re.write_text("ctg1\t1\t100\nctg2\t1\t100\n")
    clmb = tmp_path / "contacts.clmb"
    clmb.write_bytes(b"placeholder")
    contacts = tmp_path / "contacts.gz"
    contacts.write_bytes(b"placeholder")
    observed = {}

    class FakeCPhasingOptimize:
        def __init__(self, *args, **kwargs):
            observed.update(kwargs)

        def run(self):
            observed["ran"] = True

    monkeypatch.setattr(
        scaffolding_module, "CPhasingOptimize", FakeCPhasingOptimize
    )
    result = CliRunner().invoke(
        cli_module.cli,
        [
            "scaffolding",
            str(clusters),
            str(count_re),
            "--clm",
            str(clmb),
            "--split-contacts",
            str(contacts),
            "--method",
            "precision",
            "--no-backbone",
        ],
    )

    assert result.exit_code == 0, result.output
    assert observed["ran"] is True
    assert observed["initializer"] == "end-hierarchical"
    assert observed["skip_ga"] is False
    assert observed["split_contacts"] == str(contacts)
    assert observed["backbone"] is False


def test_fast_scaffolding_cli_selects_hierarchical_cphasing_without_ga(
    monkeypatch, tmp_path
):
    import cphasing.algorithms.scaffolding as scaffolding_module

    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t2\tctg1 ctg2\n")
    count_re = tmp_path / "counts.txt"
    count_re.write_text("ctg1\t1\t100\nctg2\t1\t100\n")
    clmb = tmp_path / "contacts.clmb"
    clmb.write_bytes(b"placeholder")
    contacts = tmp_path / "contacts.gz"
    contacts.write_bytes(b"placeholder")
    observed = {}

    class FakeCPhasingOptimize:
        def __init__(self, *args, **kwargs):
            observed.update(kwargs)

        def run(self):
            observed["ran"] = True

    monkeypatch.setattr(
        scaffolding_module, "CPhasingOptimize", FakeCPhasingOptimize
    )
    result = CliRunner().invoke(
        cli_module.cli,
        [
            "scaffolding",
            str(clusters),
            str(count_re),
            "--clm",
            str(clmb),
            "--split-contacts",
            str(contacts),
            "--method",
            "fast",
        ],
    )

    assert result.exit_code == 0, result.output
    assert observed["ran"] is True
    assert observed["initializer"] == "end-hierarchical"
    assert observed["skip_ga"] is True


@pytest.mark.parametrize(
    ("group_count", "thread_budget", "expected"),
    [
        (32, 40, (10, 4)),
        (32, 10, (10, 1)),
        (3, 40, (3, 13)),
        (1, 1, (1, 1)),
    ],
)
def test_cphasing_optimize_worker_layout(group_count, thread_budget, expected):
    assert CPhasingOptimize._worker_layout(group_count, thread_budget) == expected


def test_cphasing_optimize_worker_layout_rejects_empty_groups():
    with pytest.raises(ValueError, match="group_count must be positive"):
        CPhasingOptimize._worker_layout(0, 40)


def test_cphasing_optimize_schedules_largest_groups_first_stably():
    assert CPhasingOptimize._group_schedule_order([3, 10, 10, 1]) == [1, 2, 0, 3]


def test_cphasing_optimize_assigns_priority_thread_widths():
    group_sizes = [453, 279, 219, 216, 199, 168]

    assert CPhasingOptimize._group_thread_widths(group_sizes, 10) == [
        4,
        2,
        2,
        1,
        1,
        1,
    ]


def test_cphasing_optimize_releases_wide_job_as_single_thread_slots():
    task_threads = [4, 2, 2, 1, 1, 1, 1, 1, 1]
    selected, pending, free_threads = CPhasingOptimize._take_runnable(
        list(range(len(task_threads))), task_threads, 10, 10
    )

    assert selected == [0, 1, 2, 3, 4]
    assert pending == [5, 6, 7, 8]
    assert free_threads == 0

    selected, pending, free_threads = CPhasingOptimize._take_runnable(
        pending, task_threads, 4, 6
    )

    assert selected == [5, 6, 7, 8]
    assert pending == []
    assert free_threads == 0


def test_cphasing_optimize_thread_widths_preserve_large_budget_capacity():
    widths = CPhasingOptimize._group_thread_widths(list(range(32, 0, -1)), 40)
    initial, _, free_threads = CPhasingOptimize._take_runnable(
        list(range(32)), widths, 40, 10
    )

    assert sum(widths[index] for index in initial) == 40
    assert free_threads == 0
    assert len(initial) <= CPhasingOptimize.MAX_OPTIMIZE_WORKERS


def test_cphasing_optimize_dynamic_schedule_runs_and_restores_group_order(tmp_path):
    task_threads = [4, 2, 2, 1, 1, 1]
    args = []
    for index, threads in enumerate(task_threads):
        count_re = tmp_path / f"group{index}.txt"
        count_re.write_text(f"ctg{index}\t1\t100\n")
        args.append(
            (
                "unused-cphasing-rs",
                count_re.name,
                f"group{index}.clmb",
                str(tmp_path),
                42,
                100,
                5000,
                0.2,
                False,
                threads,
                tmp_path,
                False,
                True,
                None,
                None,
                False,
            )
        )

    results = CPhasingOptimize._run_optimize_schedule(
        args,
        [1, 2, 0, 3, 4, 5],
        10,
        6,
    )

    assert results == [f"group{index}.tour" for index in range(6)]
    assert all((tmp_path / result).read_text() for result in results)


@pytest.mark.parametrize(
    ("method", "skip_allhic"),
    [("haphic", False), ("haphic_fast", True)],
)
def test_haphic_scaffolding_method_mapping(
    monkeypatch, tmp_path, method, skip_allhic
):
    import cphasing.algorithms.scaffolding as scaffolding_module

    clusters = tmp_path / "clusters.txt"
    clusters.write_text("group1\t2\tctg1 ctg2\n")
    count_re = tmp_path / "counts.txt"
    count_re.write_text("ctg1\t1\t100\nctg2\t1\t100\n")
    clmb = tmp_path / "contacts.clmb"
    clmb.write_bytes(b"placeholder")
    contacts = tmp_path / "contacts.gz"
    contacts.write_bytes(b"placeholder")
    observed = {}

    class FakeHapHiCSort:
        def __init__(self, *args, **kwargs):
            observed.update(kwargs)

        def run(self):
            observed["ran"] = True

    monkeypatch.setattr(scaffolding_module, "HapHiCSort", FakeHapHiCSort)
    args = [
        "scaffolding",
        str(clusters),
        str(count_re),
        "--split-contacts",
        str(contacts),
        "--method",
        method,
    ]
    if method == "haphic":
        args.extend(["--clm", str(clmb)])
    result = CliRunner().invoke(cli_module.cli, args)

    assert result.exit_code == 0, result.output
    assert observed["ran"] is True
    assert observed["skip_allhic"] is skip_allhic
    if method == "haphic":
        assert observed["precision_optimizer"] == "allhic"


def test_haphic_optimize_propagates_sorting_failure(monkeypatch, tmp_path):
    import cphasing.algorithms.scaffolding as scaffolding_module

    monkeypatch.setattr(scaffolding_module, "run_cmd", lambda cmd, **kwargs: 2)
    monkeypatch.chdir(tmp_path)

    with pytest.raises(RuntimeError, match="exit status 2"):
        HapHiCSort.run_haphic_optimize(
            "counts.txt",
            "contacts.txt",
            ".",
            skip_allhic=False,
        )


def test_precision_haphic_command_selects_cphasing_optimizer(monkeypatch, tmp_path):
    import cphasing.algorithms.scaffolding as scaffolding_module

    commands = []
    monkeypatch.setattr(
        scaffolding_module,
        "run_cmd",
        lambda cmd, **kwargs: commands.append(cmd) or 0,
    )
    monkeypatch.chdir(tmp_path)

    HapHiCSort.run_haphic_optimize(
        "counts.txt",
        "contacts.txt",
        ".",
        optimizer="cphasing",
        threads=12,
        backbone=False,
    )

    command = commands[0]
    assert command[command.index("--allhic_path") + 1] == "cphasing-rs"
    assert command[command.index("--optimizer") + 1] == "cphasing"
    assert "--no-backbone" in command


def test_run_cmd_returns_child_exit_status(tmp_path):
    from cphasing.utilities import run_cmd

    status = run_cmd(
        [sys.executable, "-c", "raise SystemExit(7)"],
        log=tmp_path / "command.log",
    )

    assert status == 7


def test_haphic_resumes_from_existing_reference_tour(monkeypatch, tmp_path):
    from cphasing.algorithms import HapHiC_sort

    monkeypatch.chdir(tmp_path)
    (tmp_path / "logs").mkdir()
    (tmp_path / "group1.tour").write_text(">INIT\nctg1+ ctg2-\n")
    captured = {}

    def fake_run(command, **kwargs):
        captured["command"] = command

    monkeypatch.setattr(HapHiC_sort.subprocess, "run", fake_run)
    args = SimpleNamespace(
        mutprob=0.2,
        ngen=10,
        npop=4,
        seed=42,
        logDist=False,
        skip_fast_sort=True,
        skipGA=False,
    )

    HapHiC_sort.run_allhic_optimization(
        args,
        "group1.txt",
        "group1",
        "group1.clm",
        "allhic",
    )

    assert "--resume" in captured["command"]


def test_haphic_passes_thread_budget_to_cphasing_optimizer(monkeypatch, tmp_path):
    from cphasing.algorithms import HapHiC_sort

    monkeypatch.chdir(tmp_path)
    (tmp_path / "logs").mkdir()
    captured = {}

    def fake_run(command, **kwargs):
        captured["command"] = command

    monkeypatch.setattr(HapHiC_sort.subprocess, "run", fake_run)
    args = SimpleNamespace(
        mutprob=0.2,
        ngen=10,
        npop=4,
        seed=42,
        logDist=False,
        skip_fast_sort=True,
        skipGA=False,
        optimizer="cphasing",
        optimizer_threads=6,
        no_backbone=True,
    )

    HapHiC_sort.run_allhic_optimization(
        args,
        "group1.txt",
        "group1",
        "group1.clmb",
        "cphasing-rs",
    )

    assert captured["command"][-3:] == ["--threads", "6", "--no-backbone"]


def test_haphic_caps_allhic_worker_processes():
    from cphasing.algorithms import HapHiC_sort

    assert HapHiC_sort.get_effective_processes(60, 48, skip_allhic=False) == 10
    assert HapHiC_sort.get_effective_processes(60, 48, skip_allhic=True) == 48


def test_haphic_retries_temporary_allhic_launch_failure(monkeypatch, tmp_path):
    from cphasing.algorithms import HapHiC_sort

    monkeypatch.chdir(tmp_path)
    (tmp_path / "logs").mkdir()
    calls = []
    sleeps = []

    def fake_run(command, **kwargs):
        calls.append(command)
        if len(calls) < 3:
            raise OSError(errno.EAGAIN, "Resource temporarily unavailable")

    monkeypatch.setattr(HapHiC_sort.subprocess, "run", fake_run)
    monkeypatch.setattr(HapHiC_sort.time, "sleep", sleeps.append)
    args = SimpleNamespace(
        mutprob=0.2,
        ngen=10,
        npop=4,
        seed=42,
        logDist=False,
        skip_fast_sort=True,
        skipGA=False,
    )

    HapHiC_sort.run_allhic_optimization(
        args, "group1.txt", "group1", "group1.clm", "allhic"
    )

    assert len(calls) == 3
    assert sleeps == [1, 2]


def test_haphic_propagates_allhic_command_failure(monkeypatch, tmp_path):
    from cphasing.algorithms import HapHiC_sort

    monkeypatch.chdir(tmp_path)
    (tmp_path / "logs").mkdir()

    def fake_run(command, **kwargs):
        raise subprocess.CalledProcessError(2, command)

    monkeypatch.setattr(HapHiC_sort.subprocess, "run", fake_run)
    args = SimpleNamespace(
        mutprob=0.2,
        ngen=10,
        npop=4,
        seed=42,
        logDist=False,
        skip_fast_sort=True,
        skipGA=False,
    )

    with pytest.raises(RuntimeError, match="exit status 2"):
        HapHiC_sort.run_allhic_optimization(
            args, "group1.txt", "group1", "group1.clm", "allhic"
        )


def test_haphic_restores_fast_sort_tour_when_allhic_fails(
    monkeypatch, tmp_path, caplog
):
    from cphasing.algorithms import HapHiC_sort

    monkeypatch.chdir(tmp_path)
    (tmp_path / "logs").mkdir()
    original_tour = ">INIT\nctg1+ ctg2-\n"
    (tmp_path / "group1.tour").write_text(original_tour)

    def fake_run(command, **kwargs):
        (tmp_path / "group1.tour").write_text(">GA\npartial+\n")
        raise subprocess.CalledProcessError(2, command)

    monkeypatch.setattr(HapHiC_sort.subprocess, "run", fake_run)
    caplog.set_level("WARNING", logger=HapHiC_sort.__name__)
    args = SimpleNamespace(
        mutprob=0.2,
        ngen=10,
        npop=4,
        seed=42,
        logDist=False,
        skip_fast_sort=False,
        skipGA=False,
    )

    optimized = HapHiC_sort.run_allhic_optimization(
        args, "group1.txt", "group1", "group1.clm", "allhic"
    )

    assert optimized is False
    assert (tmp_path / "group1.tour").read_text() == original_tour
    assert (
        tmp_path / "logs" / "group1.haphic_fallback.tour"
    ).read_text() == original_tour
    assert "Restored the HapHiC sorting result" in caplog.text


def test_haphic_propagates_exhausted_allhic_launch_retries(
    monkeypatch, tmp_path
):
    from cphasing.algorithms import HapHiC_sort

    monkeypatch.chdir(tmp_path)
    (tmp_path / "logs").mkdir()
    calls = []

    def fake_run(command, **kwargs):
        calls.append(command)
        raise OSError(errno.EAGAIN, "Resource temporarily unavailable")

    monkeypatch.setattr(HapHiC_sort.subprocess, "run", fake_run)
    monkeypatch.setattr(HapHiC_sort.time, "sleep", lambda delay: None)
    args = SimpleNamespace(
        mutprob=0.2,
        ngen=10,
        npop=4,
        seed=42,
        logDist=False,
        skip_fast_sort=True,
        skipGA=False,
    )

    with pytest.raises(RuntimeError, match="after 3 attempt"):
        HapHiC_sort.run_allhic_optimization(
            args, "group1.txt", "group1", "group1.clm", "allhic"
        )

    assert len(calls) == 3


def test_reference_dotplot_projects_paf_through_final_agp(tmp_path):
    agp = tmp_path / "groups.final.agp"
    agp.write_text(
        "Chr1g1\t1\t100\t1\tW\tctg1\t1\t100\t+\n"
        "Chr1g2\t1\t100\t1\tW\tctg2\t1\t100\t-\n"
        "ctg_unplaced\t1\t100\t1\tW\tctg_unplaced\t1\t100\t+\n"
    )
    paf = tmp_path / "mono-reference.paf"
    paf.write_text(
        "ctg1\t100\t0\t100\t+\tChr1\t1000\t100\t200\t95\t100\t60\n"
        "ctg2\t100\t0\t100\t+\tChr1\t1000\t300\t400\t95\t100\t60\n"
        "ctg_unplaced\t100\t0\t100\t+\tChr2\t1000\t100\t200\t95\t100\t60\n"
    )
    png = tmp_path / "mono-reference.dotplot.png"
    pdf = tmp_path / "mono-reference.dotplot.pdf"

    stats = plot_reference_dotplot(paf, agp, [png, pdf])

    assert png.is_file() and png.stat().st_size > 0
    assert pdf.is_file() and pdf.stat().st_size > 0
    assert stats["components"] == 2
    assert stats["alignments"] == 2
    assert stats["forward"] == 1
    assert stats["reverse"] == 1
    assert stats["homologs"] == ["Chr1"]
    assert stats["eligible_paf_records"] == 2
    assert stats["excluded_by_explicit_limit"] == 0
    assert stats["agp_objects_before_filter"] == 3
    assert stats["plotted_scaffolds"] == 2
    assert stats["excluded_unanchored_contigs"] == 1
    assert 2.4 <= stats["figure_side_inches"] <= 3.6
    assert 5.5 <= stats["font_size_pt"] <= 8.0

    import matplotlib.pyplot as plt

    rendered = plt.imread(png)
    assert rendered.shape[0] == rendered.shape[1]


def test_mono_curation_omits_chromosome_sort():
    common = dict(
        agp="groups.final.agp",
        fasta="assembly.fa",
        pairs="contacts.pairs.gz",
        binsize=500000,
        cool_binsize=10000,
        output=None,
    )

    normal_script = generate_curation_cmd(**common)
    mono_script = generate_curation_cmd(
        **common,
        skip_chromosome_sort=True,
    )

    assert "cphasing sort-chromosomes" in normal_script
    assert "skip_sort=true # Set to false to run sort-chromosomes" in normal_script
    assert "sort-chromosomes" not in mono_script
    assert "skip_sort" not in mono_script
    assert "cp ../4.scaffolding/groups.final.agp ${active_agp}" in mono_script
    assert command_script_preamble() in normal_script
    assert normal_script.count("'export LC_ALL=C'") == 2
    assert normal_script.count("chmod 755 to_hic") == 2


def test_curation_uses_explicit_chromosome_cool_path():
    script = generate_curation_cmd(
        agp="groups.final.agp",
        fasta="assembly.fa",
        pairs="contacts.pairs.gz",
        binsize=500000,
        cool_binsize=10000,
        chromosome_cool=(
            "../5.plot/groups.corrected.contacts.q1.500k.chrom.cool"
        ),
        contact_cool="../5.plot/contacts.corrected.q1.10k.cool",
        output=None,
    )

    assert (
        "-m ../5.plot/groups.corrected.contacts.q1.500k.chrom.cool"
        in script
    )
    assert "groups.final.contacts.q${min_quality}.500k.chrom.cool" not in script
    assert "-m ../5.plot/contacts.corrected.q1.10k.cool" in script
    assert "contacts.q${min_quality}.10k.cool" not in script


def test_curation_uses_jbat_default_script_name(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    generate_curation_cmd(
        agp="groups.final.agp",
        fasta="../assembly.fa",
        pairs="../input.pairs.gz",
        binsize=500000,
        cool_binsize=10000,
    )

    assert (tmp_path / "curation.JBAT.cmd.sh").is_file()
    assert not (tmp_path / "curation.cmd.sh").exists()


def _write_fake_cstudio_commands(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()

    cphasing = bin_dir / "cphasing"
    cphasing.write_text(
        "#!/usr/bin/env bash\n"
        "set -eu\n"
        "[ \"$1\" = pairs2cool ]\n"
        "printf 'cool-placeholder' > \"$4\"\n"
    )
    cphasing.chmod(0o755)

    cphasing_rs = bin_dir / "cphasing-rs"
    cphasing_rs.write_text(
        "#!/usr/bin/env bash\n"
        "set -eu\n"
        "[ \"$1\" = cool2mcool ]\n"
        "cp -- \"$2\" \"$3\"\n"
    )
    cphasing_rs.chmod(0o755)

    env = os.environ.copy()
    env["PATH"] = f"{bin_dir}{os.pathsep}{env['PATH']}"
    return env


def test_curation_writes_and_runs_cstudio_import_script(tmp_path):
    stage_dir = tmp_path / "6.curation"
    prepare_dir = tmp_path / "2.prepare"
    stage_dir.mkdir()
    prepare_dir.mkdir()

    agp = stage_dir / "groups.final.agp"
    sorted_agp = stage_dir / "groups.final.sorted.agp"
    pairs = tmp_path / "input.pairs.gz"
    contigsizes = tmp_path / "input.contigsizes"
    coverage = prepare_dir / "input.depth"
    gfa = tmp_path / "assembly.gfa"
    reference = tmp_path / "reference.fa"
    reference_paf = tmp_path / "ref.source.paf"
    agp.write_text("Chr01\t1\t10\t1\tW\tctg1\t1\t10\t+\n")
    sorted_agp.write_text("Chr02\t1\t10\t1\tW\tctg1\t1\t10\t-\n")
    pairs.write_text("pairs-placeholder\n")
    contigsizes.write_text("ctg1\t10\n")
    coverage.write_text("ctg1\t0\t10\t4\n")
    gfa.write_text("S\tctg1\tACGT\n")
    reference.write_text(">ref\nACGT\n")
    reference_paf.write_text(
        "ctg1\t10\t0\t10\t+\tref\t10\t0\t10\t10\t10\t60\n"
    )

    curation_script = stage_dir / "curation.JBAT.cmd.sh"
    generate_curation_cmd(
        agp=agp.name,
        fasta="../assembly.fa",
        pairs="../input.pairs.gz",
        binsize=500000,
        cool_binsize=10000,
        mapq=3,
        cstudio_contigsizes="../input.contigsizes",
        cstudio_depth="../2.prepare/input.depth",
        cstudio_gfa="../assembly.gfa",
        cstudio_reference_paf="../ref.source.paf",
        cstudio_reference_fasta="../reference.fa",
        output=curation_script,
    )

    script = stage_dir / "curation.c-studio.cmd.sh"
    script_text = script.read_text()
    assert script.stat().st_mode & 0o111
    assert "cphasing pairs2cool" in script_text
    assert "-q \"$min_quality\" -bs 1000" in script_text
    assert "--low-memory" not in script_text
    assert (
        'cphasing-rs cool2mcool "$base_cool" "$project_dir/input.mcool"'
        in script_text
    )
    assert (
        "bash curation.c-studio.cmd.sh'"
        in curation_script.read_text()
    )
    assert (
        'printf \'%s\\n\' "${active_agp}" > .c-studio.active-agp'
        in curation_script.read_text()
    )

    (stage_dir / ".c-studio.active-agp").write_text(
        f"{sorted_agp.name}\n"
    )

    subprocess.run(
        ["bash", str(script)],
        cwd=stage_dir,
        env=_write_fake_cstudio_commands(tmp_path),
        check=True,
    )

    project = stage_dir / "c-studio_import"
    assert sorted(path.name for path in project.iterdir()) == [
        "README.md",
        "coverage.bg",
        "input.agp",
        "input.gfa",
        "input.mcool",
        "ref.align.paf",
    ]
    assert (project / "input.agp").is_symlink()
    assert (project / "input.agp").resolve() == sorted_agp.resolve()
    assert (project / "input.agp").read_text() == sorted_agp.read_text()
    assert (project / "input.mcool").read_text() == "cool-placeholder"
    assert (project / "coverage.bg").read_text() == coverage.read_text()
    assert (project / "input.gfa").is_symlink()
    assert (project / "input.gfa").resolve() == gfa.resolve()
    assert (project / "ref.align.paf").is_symlink()
    assert (project / "ref.align.paf").resolve() == reference_paf.resolve()
    assert not (project / ".input.1k.cool").exists()
    readme = (project / "README.md").read_text()
    assert readme.startswith("# C-Studio Import Directory Guide\n")
    assert "## Generate ref.align.paf" in readme
    assert "## Generate input.mcool separately" in readme
    assert "## Generate coverage.bg separately" in readme
    assert (
        "minimap2 -x asm5 -t 16 ../reference.fa ../assembly.fa "
        "> c-studio_import/ref.align.paf"
        in readme
    )
    assert (
        "cphasing pairs2cool ../input.pairs.gz ../input.contigsizes "
        "c-studio_import/input.1k.cool -q 3 -bs 1000"
        in readme
    )
    assert "--low-memory" not in readme
    assert (
        "cphasing-rs cool2mcool c-studio_import/input.1k.cool "
        "c-studio_import/input.mcool --force"
        in readme
    )
    assert (
        "cphasing pairs2depth ../input.pairs.gz -b 10000 -q 3 -t 10 "
        "-o c-studio_import/coverage.bg"
        in readme
    )


def test_cstudio_import_script_omits_unavailable_optional_inputs():
    script = generate_cstudio_import_cmd(
        "../input.pairs.gz",
        "../input.contigsizes",
        output=None,
    )

    assert "source_coverage" not in script
    assert "source_gfa" not in script
    assert "source_reference_paf" not in script
    assert 'ln -s -- "$absolute_agp" "$project_dir/input.agp"' in script
    assert '"$project_dir/input.mcool"' in script
    assert '"$project_dir/README.md"' in script


def test_cstudio_coverage_prefers_gfa_then_normalized_then_raw_depth(tmp_path):
    gfa = tmp_path / "assembly.gfa"
    gfa_depth = tmp_path / "assembly.depth"
    hcr_dir = tmp_path / "0.3.hcr"
    prepare_dir = tmp_path / "2.prepare"
    norm_depth = hcr_dir / "input.10000.norm.depth"
    raw_depth = prepare_dir / "input.depth"
    hcr_dir.mkdir()
    prepare_dir.mkdir()
    gfa.write_text("S\tctg1\tACGT\n")
    gfa_depth.write_text("ctg1\t0\t10\t8\n")
    norm_depth.write_text("ctg1\t0\t10\t4\n")
    raw_depth.write_text("ctg1\t0\t10\t2\n")

    select = pipeline_module._select_cstudio_coverage
    args = (gfa, hcr_dir, prepare_dir, "input", 10000)
    assert select(*args) == gfa_depth.absolute()

    gfa_depth.unlink()
    assert select(*args) == norm_depth.absolute()

    norm_depth.unlink()
    assert select(*args) == raw_depth.absolute()


def test_to_hic_script_uses_portable_locale():
    script = generate_to_hic_cmd(
        "groups.final.agp",
        "assembly.fa",
        "contacts.pairs.gz",
        output=None,
    )

    assert "export LC_ALL=C" in script
    assert "export LANG=C" in script
    assert "unset LANGUAGE" in script
    assert command_script_preamble() in script


def test_command_script_runs_from_its_own_directory_after_output_is_moved(tmp_path):
    original_output = tmp_path / "original output"
    stage_dir = original_output / "4.scaffolding"
    stage_dir.mkdir(parents=True)
    script = stage_dir / "scaffolding.cmd.sh"
    script.write_text(
        "#!/bin/bash\n"
        + command_script_preamble()
        + "pwd > script-working-directory.txt\n"
    )

    relocated_output = tmp_path / "renamed output"
    original_output.rename(relocated_output)
    relocated_script = relocated_output / "4.scaffolding" / script.name

    subprocess.run(["bash", str(relocated_script)], cwd=tmp_path, check=True)

    assert (
        (relocated_script.parent / "script-working-directory.txt").read_text().strip()
        == str(relocated_script.parent)
    )


def test_pipeline_command_paths_rebase_only_output_internal_files(tmp_path):
    output_dir = tmp_path / "old-output"
    script_dir = output_dir / "4.scaffolding"
    internal_path = output_dir / "3.hyperpartition" / "mono-reference.paf"
    external_path = tmp_path / "reference.fa"

    portable = pipeline_module._portable_script_arguments(
        [str(internal_path), str(external_path)], output_dir, script_dir
    )

    assert portable == ["../3.hyperpartition/mono-reference.paf", str(external_path)]


def test_appended_stage_command_is_portable_and_executable(tmp_path):
    output_dir = tmp_path / "old-output"
    script = output_dir / "4.scaffolding" / "scaffolding.cmd.sh"
    script.parent.mkdir(parents=True)
    internal_agp = script.parent / "groups.final.agp"

    pipeline_module._append_command_script(
        script,
        ["cphasing", "utils", "statagp", internal_agp, "-o", f"{internal_agp}.stat"],
        output_dir,
    )

    contents = script.read_text()
    assert contents.startswith("#!/bin/bash\n")
    assert command_script_preamble() in contents
    assert str(output_dir) not in contents
    assert "groups.final.agp" in contents


def test_plot_command_records_balance_option(tmp_path):
    script = tmp_path / "plot.cmd.sh"
    generate_plot_cmd(
        "../input.pairs.pqs",
        "input",
        "../assembly.contigsizes",
        "../4.scaffolding/groups.final.agp",
        2,
        10000,
        500000,
        "viridis",
        False,
        True,
        "phasing",
        output=script,
    )

    assert "--balance" in script.read_text()
    subprocess.run(["bash", "-n", str(script)], check=True)


def _make_cn_overlay_pqs(path, cn_info=None):
    (path / "q0").mkdir(parents=True)
    (path / "q1").mkdir()
    (path / "q0" / "0.parquet").write_bytes(b"parquet data")
    (path / "_contigsizes").write_text("ctg1\t1000\n")
    (path / "_metadata").write_text("{'is_pqs': True}\n")
    if cn_info is not None:
        (path / "cn.info").write_text(cn_info)


def test_pipeline_cn_info_overlay_does_not_modify_linked_input(tmp_path):
    source = tmp_path / "user-input.pairs.pqs"
    _make_cn_overlay_pqs(source, "ctg1\t2\n")
    pipeline_input = tmp_path / "input.pairs.pqs"
    pipeline_input.symlink_to(source, target_is_directory=True)

    result = pipeline_module._ensure_private_pqs_cn_info(pipeline_input)

    assert result == pipeline_input
    assert pipeline_input.is_dir()
    assert not pipeline_input.is_symlink()
    assert (pipeline_input / "q0" / "0.parquet").is_symlink()
    assert not (pipeline_input / "cn.info").is_symlink()

    (pipeline_input / "cn.info").write_text("ctg1\t3\n")
    assert (source / "cn.info").read_text() == "ctg1\t2\n"
    assert (pipeline_input / "q0" / "0.parquet").read_bytes() == b"parquet data"

    assert pipeline_module._ensure_private_pqs_cn_info(
        pipeline_input
    ) == pipeline_input


def test_pipeline_cn_info_overlay_can_create_missing_sidecar(tmp_path):
    source = tmp_path / "user-input.concat.pqs"
    _make_cn_overlay_pqs(source)
    pipeline_input = tmp_path / "input.concat.pqs"
    pipeline_input.symlink_to(source, target_is_directory=True)

    pipeline_module._ensure_private_pqs_cn_info(pipeline_input)
    (pipeline_input / "cn.info").write_text("ctg1\t2\n")

    assert not (source / "cn.info").exists()
    assert (pipeline_input / "cn.info").read_text() == "ctg1\t2\n"


def _write_memory_test_cgroup_value(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"{value}\n")


def test_pairs2cool_memory_honors_cgroup_v2_limit(tmp_path):
    root = tmp_path / "cgroup"
    group = root / "jobs" / "123"
    proc_cgroup = tmp_path / "proc-self-cgroup"
    proc_cgroup.write_text("0::/jobs/123\n")
    _write_memory_test_cgroup_value(group / "memory.max", 16 * memory.GIB)
    _write_memory_test_cgroup_value(group / "memory.high", 12 * memory.GIB)
    _write_memory_test_cgroup_value(group / "memory.current", 4 * memory.GIB)

    assert memory.cgroup_memory_headroom(root, proc_cgroup) == 8 * memory.GIB


def test_pairs2cool_memory_honors_cgroup_v1_limit(tmp_path):
    root = tmp_path / "cgroup"
    group = root / "memory" / "jobs" / "123"
    proc_cgroup = tmp_path / "proc-self-cgroup"
    proc_cgroup.write_text("7:memory:/jobs/123\n")
    _write_memory_test_cgroup_value(
        group / "memory.limit_in_bytes", 10 * memory.GIB
    )
    _write_memory_test_cgroup_value(
        group / "memory.usage_in_bytes", 3 * memory.GIB
    )

    assert memory.cgroup_memory_headroom(root, proc_cgroup) == 7 * memory.GIB


def test_pairs2cool_memory_uses_smallest_available_limit(tmp_path):
    root = tmp_path / "cgroup"
    proc_cgroup = tmp_path / "proc-self-cgroup"
    proc_cgroup.write_text("0::/\n")
    _write_memory_test_cgroup_value(root / "memory.max", 10 * memory.GIB)
    _write_memory_test_cgroup_value(root / "memory.current", 4 * memory.GIB)

    available, details = memory.effective_available_memory(
        host_available=100 * memory.GIB,
        cgroup_root=root,
        proc_cgroup=proc_cgroup,
        environ={},
    )

    assert available == 6 * memory.GIB
    assert details == {
        "host_available": 100 * memory.GIB,
        "cgroup_available": 6 * memory.GIB,
        "scheduler_limit": None,
    }


def test_pairs2cool_memory_honors_slurm_allocation(tmp_path):
    available, details = memory.effective_available_memory(
        host_available=100 * memory.GIB,
        cgroup_root=tmp_path / "missing-cgroup",
        proc_cgroup=tmp_path / "missing-proc-cgroup",
        environ={"SLURM_MEM_PER_CPU": "2048", "SLURM_CPUS_ON_NODE": "8(x2)"},
    )

    assert available == 16 * memory.GIB
    assert details["scheduler_limit"] == 16 * memory.GIB


def _write_memory_test_pqs_shard(path, rows):
    pl.DataFrame(
        {
            "chrom1": ["A"] * rows,
            "pos1": list(range(rows)),
            "chrom2": ["B"] * rows,
            "pos2": list(range(rows, rows * 2)),
            "mapq": [60] * rows,
        }
    ).write_parquet(path)


def test_pairs2cool_memory_estimate_uses_pqs_rows_and_bins(tmp_path):
    pairs = tmp_path / "sample.pairs.pqs"
    (pairs / "q0").mkdir(parents=True)
    (pairs / "q1").mkdir()
    _write_memory_test_pqs_shard(pairs / "q0" / "0.parquet", 20)
    _write_memory_test_pqs_shard(pairs / "q1" / "0.parquet", 3)
    _write_memory_test_pqs_shard(pairs / "q1" / "1.parquet", 2)
    chromsize = tmp_path / "sample.chromsizes"
    chromsize.write_text("A\t100\nB\t51\n")

    estimate, details = memory.estimate_pairs2cool_peak_memory(
        pairs, chromsize, binsize=10, min_mapq=1
    )

    assert estimate >= 1.25 * memory.GIB
    assert details["quality"] == "q1"
    assert details["rows"] == 5
    assert details["rows_exact"] is True
    assert details["metadata_shards"] == 2
    assert details["shards"] == 2
    assert details["bins"] == 16
    assert details["sampled_rows"] == 5


def test_pairs2cool_memory_uses_q0_when_q1_is_absent(tmp_path):
    pairs = tmp_path / "sample.pairs.pqs"
    (pairs / "q0").mkdir(parents=True)
    _write_memory_test_pqs_shard(pairs / "q0" / "0.parquet", 4)
    chromsize = tmp_path / "sample.chromsizes"
    chromsize.write_text("A\t100\nB\t100\n")

    _, details = memory.estimate_pairs2cool_peak_memory(
        pairs, chromsize, binsize=10, min_mapq=1
    )

    assert details["quality"] == "q0"
    assert details["rows"] == 4


def test_pairs2cool_memory_samples_large_pqs_metadata(tmp_path):
    files = []
    exact_rows = 0
    for index in range(20):
        path = tmp_path / f"{index}.parquet"
        rows = index + 1
        _write_memory_test_pqs_shard(path, rows)
        files.append(path)
        exact_rows += rows

    estimated_rows, sampled_shards, rows_exact = (
        memory._estimate_parquet_rows(files)
    )

    assert sampled_shards == 16
    assert rows_exact is False
    assert estimated_rows >= exact_rows


@pytest.mark.parametrize(
    ("estimate", "available", "expected"),
    [
        (20 * memory.GIB, 100 * memory.GIB, False),
        (80 * memory.GIB, 100 * memory.GIB, True),
    ],
)
def test_pairs2cool_auto_mode_uses_safety_budget(
        monkeypatch, estimate, available, expected):
    monkeypatch.setattr(
        memory,
        "effective_available_memory",
        lambda: (
            available,
            {
                "host_available": available,
                "cgroup_available": None,
                "scheduler_limit": None,
            },
        ),
    )
    monkeypatch.setattr(
        memory,
        "estimate_pairs2cool_peak_memory",
        lambda *args, **kwargs: (
            estimate,
            {"input_type": "pairs", "input_bytes": 1},
        ),
    )

    assert memory.select_pairs2cool_low_memory(
        "input.pairs", "input.chromsizes", 1000, 1
    ) is expected


@pytest.mark.parametrize(("requested", "expected"), [(True, True), (False, False)])
def test_pairs2cool_explicit_memory_mode_bypasses_estimation(
        monkeypatch, requested, expected):
    def unexpected_call(*args, **kwargs):
        raise AssertionError("automatic estimation should not run")

    monkeypatch.setattr(memory, "effective_available_memory", unexpected_call)
    monkeypatch.setattr(
        memory, "estimate_pairs2cool_peak_memory", unexpected_call
    )

    assert memory.select_pairs2cool_low_memory(
        "input.pairs",
        "input.chromsizes",
        1000,
        1,
        requested=requested,
    ) is expected


@pytest.mark.parametrize(
    ("option", "expected"),
    [
        ([], None),
        (["--low-memory"], True),
        (["--no-low-memory"], False),
    ],
)
def test_pairs2cool_memory_option_is_backward_compatible(
        tmp_path, option, expected):
    pairs = tmp_path / "input.pairs"
    chromsizes = tmp_path / "input.chromsizes"
    pairs.touch()
    chromsizes.touch()
    arguments = [str(pairs), str(chromsizes), "output.cool", *option]
    with cli_module.pairs2cool.make_context(
            "pairs2cool", arguments) as context:
        assert context.params["low_memory"] is expected
