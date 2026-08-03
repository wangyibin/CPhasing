from pathlib import Path
import os
from types import SimpleNamespace

from click.testing import CliRunner
import pandas as pd
import pytest

from cphasing import cli as cli_module
from cphasing.algorithms.scaffolding import (
    AllhicOptimize,
    HapHiCSort,
    RefGuidedScaffolding,
    Rename,
)
from cphasing.pipeline import pipeline as pipeline_module
from cphasing.plot import plot_reference_dotplot
from cphasing.utilities import generate_curation_cmd, generate_to_hic_cmd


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


def test_agp_rename_is_reused_and_does_not_reorient(monkeypatch, tmp_path):
    fasta, reference, _, _ = _write_inputs(tmp_path)
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    agp = workdir / "groups.dup.agp"
    agp.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")
    calls = []

    class FakeRename:
        def __init__(self, **kwargs):
            calls.append(kwargs)
            self.input = Path(kwargs["agp"])
            self.output = Path(kwargs["output"])

        def run(self):
            self.output.write_text(self.input.read_text())

    import cphasing.algorithms.scaffolding as scaffolding_module

    monkeypatch.setattr(scaffolding_module, "Rename", FakeRename)
    monkeypatch.setattr(pipeline_module.shutil, "which", lambda name: f"/fake/{name}")
    first = pipeline_module._run_mono_agp_rename(
        reference, fasta, agp, workdir, "minigraph", False, 4
    )
    second = pipeline_module._run_mono_agp_rename(
        reference, fasta, agp, workdir, "minigraph", False, 4
    )

    assert first == second
    assert len(calls) == 1
    assert calls[0]["rename_groups"] is True
    assert calls[0]["orient_groups"] is False
    assert calls[0]["order_groups"] is False
    assert Path(first).name == "groups.final.agp"
    assert Path(calls[0]["agp"]).name == "groups.unrename.agp"
    assert (workdir / "groups.unrename.agp").is_file()
    assert (workdir / "groups.mono.manifest.json").is_file()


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


def test_resume_agp_resolution_uses_latest_enabled_stage(tmp_path):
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
    ) == "groups.dup.agp"
    (workdir / "groups.dup.agp").unlink()
    assert pipeline_module._resolve_resume_agp(
        workdir, corrected=True, reassembled=True, duplicated=True
    ) == "groups.reassemble.agp"
    (workdir / "groups.reassemble.agp").unlink()
    assert pipeline_module._resolve_resume_agp(
        workdir, corrected=True, reassembled=True, duplicated=True
    ) == "groups.corrected.agp"


def test_resume_agp_resolution_rejects_stale_final(tmp_path):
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
    ) == "groups.dup.agp"

    os.utime(final, ns=(3, 3))
    assert pipeline_module._resolve_resume_agp(
        workdir, duplicated=True
    ) == "groups.final.agp"


def test_rename_reuses_prepartition_paf_by_symlink(monkeypatch, tmp_path):
    fasta, reference, _, _ = _write_inputs(tmp_path)
    workdir = tmp_path / "4.scaffolding"
    workdir.mkdir()
    agp = workdir / "groups.scaffolding.agp"
    agp.write_text("group1\t1\t4\t1\tW\tctg1\t1\t4\t+\n")
    shared_paf = tmp_path / "3.hyperpartition" / "mono-reference.paf"
    shared_paf.parent.mkdir()
    shared_paf.write_text("synthetic paf\n")
    calls = []

    class FakeRename:
        def __init__(self, **kwargs):
            calls.append(kwargs)
            self.input = Path(kwargs["agp"])
            self.output = Path(kwargs["output"])

        def run(self):
            self.output.write_text(self.input.read_text())

    import cphasing.algorithms.scaffolding as scaffolding_module

    monkeypatch.setattr(scaffolding_module, "Rename", FakeRename)
    monkeypatch.setattr(pipeline_module.shutil, "which", lambda name: None)
    pipeline_module._run_mono_agp_rename(
        reference,
        fasta,
        agp,
        workdir,
        "minigraph",
        False,
        4,
        shared_paf=shared_paf,
    )

    linked = workdir / "mono_reference_workdir" / "ref.minigraph.paf"
    assert linked.is_symlink()
    assert linked.resolve() == shared_paf.resolve()
    assert calls[0]["force"] is False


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

    assert "--skip_fast_sort" in commands[0]
    assert "--skip_allhic" not in commands[0]
    assert "--resume" in commands[1]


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
    assert "skip_sort=false" in normal_script
    assert "sort-chromosomes" not in mono_script
    assert "skip_sort" not in mono_script
    assert "cp ../4.scaffolding/groups.final.agp ${active_agp}" in mono_script
    assert normal_script.count("'export LC_ALL=C'") == 2
    assert normal_script.count("chmod 755 to_hic") == 2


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
