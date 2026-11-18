import json
from dataclasses import replace

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from cphasing.collapse import ContactEvidence
from cphasing.collapse import (
    ReassignmentParameters, choose_targets, reassign_placements, window_support,
)


def synthetic_evidence(ploidy=2, weights=None, sources=("misplaced",), existing_copies=1):
    # Arbitrary family names and nonconsecutive haplotype suffixes are intentional.
    groups = {f"{f}g{2*h+2}": [f"{f}_{h}_{k}" for k in range(6)]
              for f in ("north", "south") for h in range(ploidy)}
    names = [n for nodes in groups.values() for n in nodes] + list(sources)
    idx = {n: i for i, n in enumerate(names)}
    fit = np.zeros((len(names), len(names)))
    for f in ("north", "south"):
        anchors = [n for n in names if n.startswith(f + "_")]
        for a in anchors:
            for b in anchors:
                if a != b:
                    fit[idx[a], idx[b]] = 20
    weights = weights or [15, 14] + [1] * max(0, ploidy-2)
    for source in sources:
        for h in range(ploidy):
            for n in groups[f"southg{2*h+2}"]:
                fit[idx[source], idx[n]] = fit[idx[n], idx[source]] = weights[h]
            for n in groups[f"northg{2*h+2}"]:
                fit[idx[source], idx[n]] = fit[idx[n], idx[source]] = .01
        for h in range(existing_copies):
            groups[f"northg{2*h+2}"].append(source)
    evidence = ContactEvidence(names, dict.fromkeys(names, 60000),
                               {"fit": csr_matrix(fit), "heldout": csr_matrix(fit * .2)},
                               {"fit": np.full(len(names), 100), "heldout": np.full(len(names), 20)}, {})
    return groups, evidence


def coherent_windows(source, sizes, candidates, anchors, families, window_bp):
    assert set(candidates).isdisjoint(anchors)
    result = {}
    for n in candidates:
        counts = np.zeros(((sizes[n]+window_bp-1)//window_bp, len(families)))
        counts[:, families.index("south")] = 50
        result[n] = counts
    return result


def run_correction(tmp_path, groups, evidence, cn=None, loader=coherent_windows):
    return reassign_placements(groups, evidence, cn or {}, tmp_path / "source.pqs",
                               tmp_path / "audit", window_loader=loader)


@pytest.mark.parametrize("ploidy", [2, 4, 12])
def test_best_single_is_generic_and_preserves_source_inventory(tmp_path, ploidy):
    groups, evidence = synthetic_evidence(ploidy)
    original = {g: list(ns) for g, ns in groups.items()}
    result = run_correction(tmp_path, groups, evidence)
    assert result.fixed_assignments == {"misplaced": ["southg2"]}
    assert result.summary["provisional_sources"] == 1
    assert groups == original
    assert set(n for ns in result.groups.values() for n in ns) == set(evidence.names)
    assert result.groups.keys() == groups.keys()
    result.verify_final(result.groups)
    assert json.loads((tmp_path / "audit/summary.json").read_text())["final_assignments_verified"]
    assert (tmp_path / "audit/haplotype_options.tsv").is_file()


def test_supported_two_copy_set_with_cn_cap(tmp_path):
    groups, evidence = synthetic_evidence(4)
    result = run_correction(tmp_path, groups, evidence, {"misplaced": 2})
    assert result.fixed_assignments["misplaced"] == ["southg2", "southg4"]
    assert result.summary["provisional_sources"] == 0
    assert sum("misplaced" in nodes for nodes in result.groups.values()) == 2


def test_single_high_support_placement_does_not_force_fill_cn(tmp_path):
    groups, evidence = synthetic_evidence(4, weights=[15, 1, 1, 1])
    result = run_correction(tmp_path, groups, evidence, {"misplaced": 4})
    assert result.fixed_assignments["misplaced"] == ["southg2"]


def test_multiple_existing_copies_cannot_be_lost_in_fallback(tmp_path):
    groups, evidence = synthetic_evidence(4, weights=[15, 14, 13, 1], existing_copies=2)
    result = run_correction(tmp_path, groups, evidence, {"misplaced": 2})
    assert not result.fixed_assignments
    assert result.groups == groups
    assert "unresolved_haplotype" in (tmp_path / "audit/decisions.tsv").read_text()


def test_allele_conflicts_include_previously_corrected_sources(tmp_path):
    groups, evidence = synthetic_evidence(sources=("misplaced_a", "misplaced_b"))
    evidence.conflicts = {"misplaced_a": {"misplaced_b"}, "misplaced_b": {"misplaced_a"}}
    result = run_correction(tmp_path, groups, evidence)
    assert result.fixed_assignments["misplaced_a"] == ["southg2"]
    assert result.fixed_assignments["misplaced_b"] == ["southg4"]
    for nodes in result.groups.values():
        assert not {"misplaced_a", "misplaced_b"}.issubset(nodes)


def test_allele_veto_keeps_original_if_all_groups_conflict(tmp_path):
    groups, evidence = synthetic_evidence()
    evidence.conflicts = {"misplaced": {"south_0_0", "south_1_0"}}
    result = run_correction(tmp_path, groups, evidence)
    assert result.groups == groups and not result.fixed_assignments


@pytest.mark.parametrize("failure", ["heldout", "neighbors", "windows", "self_contacts", "cross_family"])
def test_unsupported_moves_leave_sources_untouched(tmp_path, failure):
    groups, evidence = synthetic_evidence()
    i = evidence.index["misplaced"]
    loader = coherent_windows
    if failure in {"heldout", "neighbors", "self_contacts"}:
        for split in ("fit", "heldout"):
            matrix = evidence.matrices[split].tolil()
            if failure == "heldout" and split == "heldout":
                matrix[i, :] = 0
                matrix[:, i] = 0
            if failure == "neighbors":
                matrix[i, :] = 0
                matrix[:, i] = 0
                j = evidence.index["south_0_0"]
                matrix[i, j] = matrix[j, i] = 100 if split == "fit" else 20
            if failure == "self_contacts":
                matrix[i, i] = 100000
            evidence.matrices[split] = matrix.tocsr()
    if failure == "windows":
        def loader(*args, **kwargs):
            counts = coherent_windows(*args, **kwargs)
            counts["misplaced"][:2] = [50, 0]
            return counts
    if failure == "cross_family":
        groups["southg2"].append("misplaced")
    result = run_correction(tmp_path, groups, evidence, loader=loader)
    if failure == "self_contacts":
        assert result.fixed_assignments == {"misplaced": ["southg2"]}
    else:
        assert result.groups == groups and not result.fixed_assignments


def test_window_runs_do_not_cross_missing_windows():
    p = replace(ReassignmentParameters(), window_agreement=.5)
    counts = np.array([[0, 30], [30, 0], [0, 0], [30, 0], [0, 30], [0, 30]], float)
    reason, metrics, _ = window_support(counts, np.array([1, 1]), 1, p)
    assert reason == "" and metrics["informative_windows"] == 5
    counts[2] = [30, 0]
    assert window_support(counts, np.array([1, 1]), 1, p)[0] == "alternative_window_run"
    assert window_support(counts[:2], np.array([1, 1]), 1, p)[0] == "too_few_windows"


def test_zero_anchor_coverage_skips_without_contact_io(tmp_path):
    groups, evidence = synthetic_evidence()
    for split in ("fit", "heldout"):
        evidence.raw_exposure[split][:] = 0
    def fail(*a, **k):
        pytest.fail("No window read expected")
    result = run_correction(tmp_path, groups, evidence, loader=fail)
    assert result.summary["skipped_reason"] == "insufficient_family_anchors"
    assert result.groups == groups


def test_single_family_skips_without_inspecting_evidence(tmp_path):
    result = run_correction(tmp_path, {"arbitraryg7": ["a"]}, object())
    assert result.summary["skipped_reason"] == "single_chromosome_family"


def test_final_audit_rejects_lost_input_and_added_unapproved_copies(tmp_path):
    groups, evidence = synthetic_evidence()
    result = run_correction(tmp_path, groups, evidence)
    result.groups["southg4"].append("misplaced")
    with pytest.raises(RuntimeError, match="protected assignments"):
        result.verify_final(result.groups)
    result.groups["southg4"].remove("misplaced")
    result.groups["northg2"].remove("north_0_0")
    with pytest.raises(RuntimeError, match="lost input copies"):
        result.verify_final(result.groups)


def test_best_single_combines_both_splits_with_stable_ties():
    def option(group, fit, heldout):
        return dict(group=group, fit_raw=20, heldout_raw=5, fit_normalized=fit,
                    heldout_normalized=heldout, allelic_conflict=False, has_exposure=True)
    p = ReassignmentParameters()
    options = [option("targetg4", 11, 6), option("targetg2", 10, 8)]
    assert choose_targets(options, 1, 1, p) == (["targetg2"], "provisional_best_single")
    options[0]["heldout_normalized"] = 7
    assert choose_targets(options, 1, 1, p)[0] == ["targetg2"]
    options[1]["allelic_conflict"] = True
    assert choose_targets(options, 1, 1, p) == (["targetg4"], "provisional_best_single")
    options[0]["heldout_raw"] = 0
    assert choose_targets(options, 1, 1, p)[0] == []


@pytest.mark.parametrize("flags,corrected", [([], True), (["--no-rescue-reassign"], False),
                                            (["--only-rescue-unplaced"], False)])
def test_cli_corrects_before_real_rescue_and_joint_finalizer(tmp_path, monkeypatch, flags, corrected):
    from click.testing import CliRunner
    from cphasing import cli
    from cphasing.algorithms.hypergraph import HyperEdges
    from cphasing.collapse import write_clusters
    from cphasing.core import ClusterTable

    monkeypatch.chdir(tmp_path)
    groups, evidence = synthetic_evidence(4)
    source = tmp_path / "contacts.pqs"
    source.mkdir()
    sizes, clusters, collapsed = [tmp_path / n for n in ("sizes", "clusters", "collapsed")]
    sizes.write_text("".join(f"{n}\t{s}\n" for n, s in evidence.sizes.items()))
    write_clusters(clusters, groups)
    collapsed.write_text("misplaced\t100\t2\n")
    # Rescue graph strongly favors a third haplotype; protected targets must survive.
    rows, cols = [], []
    for node in evidence.names:
        if node == "misplaced":
            continue
        for _ in range(30):
            edge = len(cols) // 2
            rows.extend([evidence.index["misplaced"], evidence.index[node]])
            cols.extend([edge, edge])
    edges = HyperEdges(idx=evidence.index, row=np.array(rows), col=np.array(cols),
                       count=np.ones(len(rows), dtype=np.uint32), contigsizes=evidence.sizes, mapq=[])
    monkeypatch.setattr("cphasing.utilities.needs_cache_rebuild", lambda *a: True)
    monkeypatch.setattr("cphasing.collapse.prepare_evidence_and_hypergraph", lambda *a, **k: (evidence, edges))
    def windows(actual_source, *args, **kwargs):
        assert actual_source == str(source)  # CLI must retain PQS path after loading HG.
        assert kwargs.pop("threads") == 2
        return coherent_windows(actual_source, *args, **kwargs)
    monkeypatch.setattr("cphasing.collapse.reassignment_windows", windows)
    result = CliRunner().invoke(cli.rescue, [str(source), str(sizes), str(clusters), str(collapsed),
                                             "--pairs", "-n", "4", "-mc", "1", "-mw", "0.1",
                                             "-mcw", "0", "-t", "2", *flags])
    assert result.exit_code == 0, result.output or repr(result.exception)
    final = ClusterTable("collapsed.rescue.clusters.txt").data
    targets = {g for g, nodes in final.items() if "misplaced" in nodes}
    if corrected:
        assert targets == {"southg2", "southg4"}
        assert (tmp_path / "collapsed.rescue.contigs.list").read_text().splitlines() == ["misplaced\tmisplaced_d2"]
        audit = json.loads((tmp_path / "collapsed.rescue.reassignment/summary.json").read_text())
        assert audit["final_assignments_verified"]
        fixed = ClusterTable("collapsed.rescue.joint/original.clusters.txt").data
        assert "misplaced" not in fixed["northg2"]
    else:
        assert "northg2" in targets
        assert not (tmp_path / "collapsed.rescue.reassignment").exists()


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("with_mapq", [True, False])
def test_pair_windows_use_both_endpoints_and_original_rows(tmp_path, with_mapq, threads):
    import polars as pl
    from cphasing.collapse import reassignment_windows

    source = tmp_path / "windows.pairs.pqs"
    source.mkdir()
    sizes = dict.fromkeys("abc", 100000)
    frame = pl.DataFrame(dict(chrom1=list("abaaba"), chrom2=list("baccac"),
                              pos1=[100, 100, 100, 100, 100, 20000], pos2=[200]*6,
                              strand1=["+"]*6, strand2=["-"]*6,
                              read_idx=["duplicate"]*6, mapq=[60, 60, 0, 255, 20, 60]))
    if not with_mapq:
        frame = frame.drop("mapq")
    for quality in ("q0", "q1"):
        (source / quality).mkdir()
        if quality == "q0" or with_mapq:
            for i in range(2):
                frame.slice(i * 3, 3).write_parquet(source / quality / f"{i}.parquet")
    (source / "_metadata").write_text(repr(dict(
        is_pqs=True, format="pairs", is_with_mapq=with_mapq, columns=frame.columns, schema={})))
    (source / "_contigsizes").write_text("".join(f"{n}\t{s}\n" for n, s in sizes.items()))
    counts = reassignment_windows(source, sizes, ["a"], {"b": "first", "c": "second"},
                                  ["first", "second"], threads=threads)["a"]
    # Repeated legacy read IDs are independent pairs; MAPQ 0 and 255 are excluded.
    assert counts[0, 0] == 3
    assert counts[0, 1] == (0 if with_mapq else 2)
    assert counts[1, 1] == 1  # 1-based position 20,000 belongs to bin 1.
    assert counts.sum() == (4 if with_mapq else 6)
