"""Focused tests runnable with unittest in the project's Pixi environment."""
import io
import ast
import gzip
import json
import itertools
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from click.testing import CliRunner

from cphasing.gfa import Gfa, _GfaReassembly
from cphasing.cli import cli  # Register the CLI before its subcommand module.
from cphasing.gfa_cli import reassemble


class Output(io.StringIO):
    name = "<stdout>"


class EvidenceReassemblyTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="gfa-evidence-", dir=Path(__file__).parent)
        self.root = Path(self.temp.name)

    def tearDown(self):
        self.temp.cleanup()

    def setup_case(self, nodes, edges, groups, contacts=None):
        graph = self.root / "input.gfa"
        graph.write_text("".join(f"S\t{s}\t*\tLN:i:{n}\n" for s, n in nodes.items()) +
                         "".join(f"L\t{a}\t{sa}\t{b}\t{sb}\t{ov}\n" for a, sa, b, sb, ov in edges))
        rows = []
        for obj, members in groups:
            pos, part = 1, 1
            for j, member in enumerate(members):
                if j:
                    rows.append(f"{obj}\t{pos}\t{pos+99}\t{part}\tU\t100\tscaffold\tyes\tmap\n")
                    pos += 100
                    part += 1
                s, strand, start, end = member if len(member) == 4 else (*member, 1, nodes[member[0]])
                length = end - start + 1
                rows.append(f"{obj}\t{pos}\t{pos+length-1}\t{part}\tW\t{s}\t{start}\t{end}\t{strand}\n")
                pos += length
                part += 1
        self.agp, self.contacts, self.sizes, self.audit = [self.root / name for name in ("input.agp", "contacts.tsv", "sizes.tsv", "audit.json")]
        self.agp.write_text("".join(rows))
        self.sizes.write_text("".join(f"{s}\t{n}\n" for s, n in nodes.items()))
        contacts = contacts if contacts is not None else {(a, sa, b, sb): 20 for a, sa, b, sb, _ in edges}
        self.contacts.write_text("".join(f"{a}_{1 if sa=='+' else 0}\t{b}_{0 if sb=='+' else 1}\t{count}\n" for (a, sa, b, sb), count in contacts.items()))
        self.graph = Gfa(graph)

    def run_case(self, **kwargs):
        output = Output()
        options = dict(split_contacts=self.contacts, audit=self.audit, remove_redundant=False,
                       restore_missing=False, local_reorder=False, extend_ends=False, legacy_first=False)
        options.update(kwargs)
        self.graph.rescue_agp_with_gfa(self.agp, output, **options)
        records = [line.split("\t") for line in output.getvalue().splitlines()]
        report = json.loads(self.audit.read_text())
        return records, report

    def simple(self, cigar="15M", count=20):
        self.setup_case({"A": 100, "X": 25, "B": 100},
                        [("A", "+", "X", "+", cigar), ("X", "+", "B", "+", "15M")],
                        [("chr", [("A", "+"), ("B", "+")])],
                        {("A", "+", "X", "+"): count, ("X", "+", "B", "+"): count})

    def test_missing_overlap_redundant_node_restored_only_when_opted_in(self):
        self.simple()
        self.assertIn("X", self.graph._fully_overlapped_segments())
        rows, _ = self.run_case()
        self.assertEqual(sum(r[4] == "U" for r in rows), 1)
        rows, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual([(r[5], r[6], r[7]) for r in rows], [("A", "1", "100"), ("X", "16", "25"), ("B", "16", "100")])
        self.assertEqual(report["restored_sources"], ["X"])
        self.assertEqual(report["overlap_trim_bp"], 30)

    def test_low_contact_bridge_is_not_closed(self):
        self.simple(count=4)
        rows, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual(sum(r[4] == "U" for r in rows), 1)
        self.assertEqual(report["reason_counts"]["bridge:insufficient_contacts"], 1)

    def test_path_search_snapshots_preserve_paths_and_limits(self):
        self.setup_case(dict(A=100, X=50, Y=50, B=100),
                        [("A", "+", s, "+", "10M") for s in "XY"] +
                        [(s, "+", "B", "+", "10M") for s in "XY"],
                        [("chr", [("A", "+"), ("B", "+")])])
        for limits in ({}, {"max_paths": 1}, {"max_states": 2},
                       {"max_hops": 1}, {"max_internal_bp": 1}):
            for names in ([], ["X"], ["X", "Y"]):
                expected = self.graph.find_paths_between_handles(
                    ("A", "+"), ("B", "+"), allowed_internal=set(names), **limits)
                for collection in (list(names), iter(names), frozenset(names)):
                    with self.subTest(limits=limits, names=names, kind=type(collection)):
                        actual = self.graph.find_paths_between_handles(
                            ("A", "+"), ("B", "+"), allowed_internal=collection, **limits)
                        self.assertEqual(actual, expected)

    def test_shared_search_snapshot_preserves_bridge_output(self):
        self.simple()
        options = dict(restore_missing=True, contig_sizes=self.sizes)
        expected = self.run_case(**options)
        search = self.graph.find_paths_between_handles

        def copied_search(*args, allowed_internal=None, **kwargs):
            return search(*args, allowed_internal=set(allowed_internal), **kwargs)

        with patch.object(self.graph, "find_paths_between_handles", side_effect=copied_search):
            self.assertEqual(self.run_case(**options), expected)

    def test_path_search_rejects_revisiting_segment_in_other_orientation(self):
        self.setup_case(dict.fromkeys("AXYB", 100),
                        [("A", "+", "X", "+", "10M"), ("X", "+", "Y", "+", "10M"),
                         ("Y", "+", "X", "-", "10M"), ("X", "-", "B", "+", "10M")],
                        [("chr", [("A", "+"), ("B", "+")])])
        result = self.graph.find_paths_between_handles(
            ("A", "+"), ("B", "+"), allowed_internal={"X", "Y"}, max_hops=20)
        self.assertEqual(result.paths, ())
        self.assertFalse(result.truncated)

    def test_legacy_snapshot_updates_after_consuming_internal_source(self):
        self.setup_case(dict.fromkeys("ABCDX", 100),
                        [("A", "+", "X", "+", "10M"), ("X", "+", "B", "+", "10M"),
                         ("C", "+", "X", "+", "10M"), ("X", "+", "D", "+", "10M")],
                        [("chr1", [("A", "+"), ("B", "+")]),
                         ("chr2", [("C", "+"), ("D", "+")]), ("X", [("X", "+")])])
        rows, report = self.run_case(legacy_first=True)
        self.assertEqual(sum(r[4] == "W" and r[5] == "X" for r in rows), 1)
        self.assertEqual(report["after_legacy"]["gaps"], 1)
        self.assertTrue(report["component_accounting_passed"])

    def test_compressed_reverse_contact_records_are_aggregated(self):
        self.simple()
        self.contacts = self.root / "contacts.tsv.gz"
        with gzip.open(self.contacts, "wt") as stream:
            stream.write("A_1\tX_0\t2\nX_0\tA_1\t3\nX_1\tB_0\t5\n")
        rows, _ = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertFalse(any(r[4] == "U" for r in rows))

    def test_alternative_paths_are_not_ranked_as_unique(self):
        self.setup_case(dict(A=100, B=100, X=25, Y=25),
                        [(a, "+", b, "+", "10M") for a, b in (("A", "X"), ("X", "B"), ("A", "Y"), ("Y", "B"))],
                        [("chr", [("A", "+"), ("B", "+")])])
        _, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual(report["reason_counts"]["bridge:multiple_paths"], 1)

    def test_bridge_search_checks_both_target_strands_in_one_traversal(self):
        self.setup_case(dict(A=100, B=100),
                        [("A", "+", "B", strand, "10M") for strand in ("+", "-")],
                        [("chr", [("A", "+"), ("B", "+")])])
        with patch.object(self.graph, "find_paths_between_handles",
                          wraps=self.graph.find_paths_between_handles) as search:
            _, report = self.run_case()
        self.assertEqual(report["reason_counts"]["bridge:multiple_paths"], 1)
        search.assert_called_once()

    def test_traversable_target_preserves_paths_through_its_other_strand(self):
        self.setup_case(dict.fromkeys("AXB", 100),
                        [("A", "+", "B", "+", "10M"), ("B", "+", "X", "+", "10M"),
                         ("X", "+", "B", "-", "10M")],
                        [("chr", [("A", "+"), ("B", "-")])])
        source, target, allowed = ("A", "+"), ("B", "-"), {"B", "X"}
        for max_states in (1, 100):
            with self.subTest(max_states=max_states):
                separate = [self.graph.find_paths_between_handles(
                    source, ("B", strand), allowed, max_hops=4, max_internal_bp=500,
                    max_paths=2, max_states=max_states) for strand in ("+", "-")]
                result = self.graph.find_bridge_paths(source, target, allowed, 4, 500, max_states)
                self.assertEqual(result.paths, separate[0].paths + separate[1].paths)
                self.assertEqual(result.truncated, any(r.truncated for r in separate))
        self.assertIn((source, ("B", "+"), ("X", "+"), target),
                      [p.segments for p in result.paths])

    def test_reverse_path_spells_reverse_component_coordinates(self):
        self.setup_case(dict(A=100, B=100, X=25),
                        [("A", "+", "X", "-", "15M"), ("X", "-", "B", "-", "15M")],
                        [("chr", [("A", "+"), ("B", "-")])])
        rows, _ = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual([r[6:9] for r in rows], [["1", "100", "+"], ["1", "10", "-"], ["1", "85", "-"]])

    def test_input_redundancy_removal_is_accounted_for(self):
        self.setup_case(dict(A=100, B=100, X=25),
                        [("A", "+", "X", "+", "15M"), ("X", "+", "B", "+", "15M")],
                        [("chr", [("A", "+"), ("B", "+")]), ("X", [("X", "+")])])
        rows, report = self.run_case(remove_redundant=True)
        self.assertEqual(report["removed_sources"], {"X": 1})
        self.assertFalse(any(r[4] == "W" and r[5] == "X" for r in rows))

    def test_preexisting_multi_group_source_multiplicity_is_preserved(self):
        self.setup_case(dict(A=100, B=100, C=100), [],
                        [("chr1", [("A", "+"), ("B", "+")]), ("chr2", [("A", "+"), ("C", "+")])])
        rows, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual(sum(r[4] == "W" and r[5] == "A" for r in rows), 2)
        self.assertTrue(report["component_accounting_passed"])

    def test_nonfinite_contact_is_rejected_before_output(self):
        self.simple(count=float("nan"))
        with self.assertRaisesRegex(ValueError, "finite"):
            self.run_case(restore_missing=True, contig_sizes=self.sizes)

    def test_unknown_overlap_keeps_gap(self):
        self.simple(cigar="*")
        rows, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual(sum(r[4] == "U" for r in rows), 1)
        self.assertIn("bridge:unknown_complex_or_conflicting_overlap", report["reason_counts"])

    def test_missing_fasta_source_is_not_restored(self):
        self.simple()
        self.sizes.write_text("A\t100\nB\t100\n")
        _, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertIn("bridge:missing_or_mismatched_fasta_size", report["reason_counts"])

    def test_shared_source_tie_is_not_file_order_dependent(self):
        nodes = dict(A=100, B=100, C=100, D=100, X=25)
        edges = [(a, "+", b, "+", "15M") for a, b in (("A", "X"), ("X", "B"), ("C", "X"), ("X", "D"))]
        groups = [("chr1", [("A", "+"), ("B", "+")]), ("chr2", [("C", "+"), ("D", "+")])]
        for order in (groups, list(reversed(groups))):
            self.setup_case(nodes, edges, order)
            rows, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
            self.assertEqual(sum(r[4] == "U" for r in rows), 2)
            self.assertEqual(report["reason_counts"]["bridge:shared_source_without_margin"], 2)

    def test_stronger_demand_gets_single_source_instance(self):
        nodes = dict(A=100, B=100, C=100, D=100, X=25)
        edges = [(a, "+", b, "+", "15M") for a, b in (("A", "X"), ("X", "B"), ("C", "X"), ("X", "D"))]
        contacts = {(a, sa, b, sb): (30 if a == "A" or b == "B" else 10) for a, sa, b, sb, _ in edges}
        self.setup_case(nodes, edges, [("chr2", [("C", "+"), ("D", "+")]), ("chr1", [("A", "+"), ("B", "+")])], contacts)
        rows, _ = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual([r[0] for r in rows if r[4] == "W" and r[5] == "X"], ["chr1"])

    def test_placed_source_is_never_used_as_internal_copy(self):
        self.setup_case(dict(A=100, B=100, X=25), [("A", "+", "X", "+", "10M"), ("X", "+", "B", "+", "10M")],
                        [("chr1", [("A", "+"), ("B", "+")]), ("chr2", [("X", "+")])])
        rows, _ = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual(sum(r[4] == "U" for r in rows), 1)
        self.assertEqual(sum(r[4] == "W" and r[5] == "X" for r in rows), 1)

    def test_search_state_limit_is_conservative(self):
        self.simple()
        _, report = self.run_case(restore_missing=True, contig_sizes=self.sizes, max_search_states=1)
        self.assertIn("bridge:search_state_limit", report["reason_counts"])

    def test_existing_gapless_block_is_not_trimmed_twice(self):
        self.simple()
        self.agp.write_text("chr\t1\t100\t1\tW\tA\t1\t100\t+\nchr\t101\t110\t2\tW\tX\t16\t25\t+\nchr\t111\t210\t3\tU\t100\tscaffold\tyes\tmap\nchr\t211\t310\t4\tW\tB\t1\t100\t+\n")
        rows, report = self.run_case()
        # The exposed X component is shorter than its outgoing overlap: do not
        # silently re-extend it or trim another component a second time.
        self.assertEqual([r[6:8] for r in rows if r[4] == "W" and r[5] == "X"], [["16", "25"]])
        self.assertIn("bridge:left_overlap_exceeds_component", report["reason_counts"])

    def test_terminal_extension_uses_singleton_once(self):
        self.setup_case(dict(A=100, X=50), [("A", "+", "X", "+", "10M")],
                        [("chr", [("A", "+")]), ("X", [("X", "+")])])
        rows, report = self.run_case(extend_ends=True)
        self.assertEqual([r[0] for r in rows], ["chr", "chr"])
        self.assertEqual(rows[1][6:8], ["11", "50"])
        self.assertEqual(report["reason_counts"]["extend:accepted"], 1)

    def test_terminal_shared_singleton_is_not_duplicated(self):
        self.setup_case(dict(A=100, B=100, X=50),
                        [("A", "+", "X", "+", "10M"), ("B", "+", "X", "+", "10M")],
                        [("chr1", [("A", "+")]), ("chr2", [("B", "+")]), ("X", [("X", "+")])])
        rows, report = self.run_case(extend_ends=True)
        self.assertEqual([r[0] for r in rows if r[4] == "W" and r[5] == "X"], ["X"])
        self.assertEqual(report["reason_counts"]["extend:shared_source"], 2)

    def test_local_reorder_preserves_components(self):
        self.setup_case(dict.fromkeys("ABCD", 100), [(a, "+", b, "+", "10M") for a, b in zip("ABC", "BCD")],
                        [("chr", [(s, "+") for s in "ACBD"])])
        rows, report = self.run_case(local_reorder=True)
        self.assertEqual([r[5] for r in rows if r[4] == "W"], list("ABCD"))
        self.assertTrue(report["component_accounting_passed"])
        self.assertLess(report["after"]["gaps"], report["before"]["gaps"])

    def test_legacy_mode_keeps_missing_nodes_unavailable(self):
        self.simple()
        output = Output()
        self.graph.rescue_agp_with_gfa(self.agp, output, remove_redundant=False)
        self.assertIn("\tU\t100\t", output.getvalue())

    def test_validation_precedes_output(self):
        self.simple()
        for kwargs in ({"restore_missing": True}, {"min_contact_count": float("nan")}, {"min_score_ratio": 1}):
            with self.assertRaises(ValueError):
                self.run_case(**kwargs)
        original = self.agp.read_text()
        with self.assertRaisesRegex(ValueError, "distinct"):
            self.graph.rescue_agp_with_gfa(self.agp, self.agp, split_contacts=self.contacts)
        self.assertEqual(self.agp.read_text(), original)

    def test_cli_requires_explicit_evidence_inputs(self):
        self.simple()
        result = CliRunner().invoke(reassemble, [str(self.agp), str(self.graph.file), "--restore-missing"])
        self.assertNotEqual(result.exit_code, 0)
        self.assertIn("require --split-contacts", result.output)

    def test_cli_writes_agp_audit_and_statistics(self):
        self.simple()
        target = self.root / "result.agp"
        result = CliRunner().invoke(reassemble, [str(self.agp), str(self.graph.file),
                                   "--split-contacts", str(self.contacts), "--restore-missing",
                                   "--contig-sizes", str(self.sizes), "--disable-remove-redundant", "-o", str(target)])
        self.assertEqual(result.exit_code, 0, str(result.exception) + result.output)
        self.assertTrue(Path(str(target) + ".audit.json").is_file())
        self.assertTrue(Path(str(target) + ".stat").is_file())
        self.assertNotIn("\tU\t100\t", target.read_text())

    def test_evidence_api_defaults_and_explicit_opt_out(self):
        self.simple()
        for enabled in (True, False):
            rows, report = self.run_case(
                contig_sizes=self.sizes, restore_missing=None if enabled else False,
                local_reorder=None if enabled else False, extend_ends=None if enabled else False)
            for option in ("restore_missing", "local_reorder", "extend_ends"):
                self.assertEqual(report["parameters"][option], enabled)
            self.assertEqual(sum(r[4] == "U" for r in rows), 0 if enabled else 1)

    def test_cli_defaults_and_negative_flags(self):
        self.simple()
        for enabled in (True, False):
            target = self.root / f"defaults-{enabled}.agp"
            args = [str(self.agp), str(self.graph.file), "--split-contacts", str(self.contacts),
                    "--contig-sizes", str(self.sizes), "--disable-remove-redundant", "-o", str(target)]
            if not enabled:
                args += ["--no-restore-missing", "--no-local-reorder", "--no-extend-ends"]
            result = CliRunner().invoke(reassemble, args)
            self.assertEqual(result.exit_code, 0, str(result.exception) + result.output)
            report = json.loads(Path(str(target) + ".audit.json").read_text())
            self.assertEqual(report["parameters"]["max_path_hops"], 20)
            for option in ("restore_missing", "local_reorder", "extend_ends"):
                self.assertEqual(report["parameters"][option], enabled)
            self.assertEqual("\tU\t100\t" in target.read_text(), not enabled)

    def test_contacts_without_sizes_does_not_restore_missing(self):
        self.simple()
        _, report = self.run_case(restore_missing=None, local_reorder=None, extend_ends=None)
        self.assertFalse(report["parameters"]["restore_missing"])
        self.assertTrue(report["parameters"]["local_reorder"])
        self.assertTrue(report["parameters"]["extend_ends"])

    def test_pipeline_passes_evidence_to_real_cli(self):
        self.simple()
        # Exercise the actual argument expression without running a genome pipeline.
        source = Path(__file__).parents[1] / "cphasing/pipeline/pipeline.py"
        assignments = [node for node in ast.walk(ast.parse(source.read_text()))
                       if isinstance(node, ast.Assign) and isinstance(node.value, ast.List)
                       and any(isinstance(item, ast.Name) and item.id == "reassemble_agp"
                               for item in node.value.elts)]
        self.assertEqual(len(assignments), 1)
        target = self.root / "pipeline.agp"
        args = eval(compile(ast.Expression(assignments[0].value), str(source), "eval"), {},
                    dict(current_agp=str(self.agp), gfa=str(self.graph.file), reassemble_agp=str(target),
                         split_contacts=f"{self.root.parent.name}/{self.root.name}/contacts.tsv",
                         contigsizes=f"{self.root.parent.name}/{self.root.name}/sizes.tsv"))
        # Pipeline runs from its step-4 directory: resolve the two relative inputs for this fixture.
        self.assertIn("--split-contacts", args)
        self.assertIn("--contig-sizes", args)
        self.assertEqual(args[args.index("--split-contacts") + 1],
                         f"../{self.root.parent.name}/{self.root.name}/contacts.tsv")
        self.assertEqual(args[args.index("--contig-sizes") + 1],
                         f"../{self.root.parent.name}/{self.root.name}/sizes.tsv")
        args[args.index("--split-contacts") + 1] = str(self.contacts)
        args[args.index("--contig-sizes") + 1] = str(self.sizes)
        # Execute the pipeline's actual refinement branch and pass its bound
        # sidecar through the real CLI, including an empty protection set.
        from cphasing.algorithms.inversion.protection import write_protection
        write_protection(self.agp, str(self.agp) + ".inversion.json", [], {},
                         {"model": {"resolution_bp": 250000}})
        branches = [node for node in ast.walk(ast.parse(source.read_text()))
                    if isinstance(node, ast.If) and isinstance(node.test, ast.Name)
                    and node.test.id == "refine_inversions"
                    and any(isinstance(item, ast.Constant) and item.value == "--inversion-protection"
                            for item in ast.walk(node))]
        self.assertEqual(len(branches), 1)
        exec(compile(ast.Module(body=branches, type_ignores=[]), str(source), "exec"),
             dict(refine_inversions=True, input_args=args, current_agp=str(self.agp)))
        self.assertIn("--inversion-protection", args)
        result = CliRunner().invoke(reassemble, args)
        self.assertEqual(result.exit_code, 0, str(result.exception) + result.output)
        report = json.loads(Path(str(target) + ".audit.json").read_text())
        self.assertEqual(report["inversion_protection"]["protected_components"], [])
        self.assertTrue(all(report["parameters"][key]
                            for key in ("restore_missing", "local_reorder", "extend_ends")))

    def test_cli_without_evidence_retains_legacy_mode(self):
        self.simple()
        target = self.root / "legacy.agp"
        result = CliRunner().invoke(reassemble, [str(self.agp), str(self.graph.file),
                                   "--disable-remove-redundant", "-o", str(target)])
        self.assertEqual(result.exit_code, 0, str(result.exception) + result.output)
        self.assertIn("\tU\t100\t", target.read_text())
        self.assertFalse(Path(str(target) + ".audit.json").exists())

    def test_legacy_baseline_keeps_weak_contact_direct_connection(self):
        self.setup_case(dict(A=100, B=100), [("A", "+", "B", "+", "10M")],
                        [("chr", [("A", "+"), ("B", "+")])], {})
        rows, strict = self.run_case()
        self.assertEqual(sum(r[4] == "U" for r in rows), 1)
        rows, report = self.run_case(legacy_first=True)
        self.assertEqual(report["after_legacy"]["gaps"], 0)
        self.assertEqual(report["after"]["gaps"], 0)
        self.assertEqual(report["legacy_overlap_trim_bp"], 10)
        self.assertEqual(report["incremental_overlap_trim_bp"], 0)
        self.assertEqual(rows[-1][6:8], ["11", "100"])

    def test_legacy_then_missing_node_restoration_is_incremental(self):
        self.setup_case(dict(A=100, B=100, C=100, X=50),
                        [(a, "+", b, "+", "10M") for a, b in (("A", "B"), ("B", "X"), ("X", "C"))],
                        [("chr", [("A", "+"), ("B", "+"), ("C", "+")])])
        rows, report = self.run_case(legacy_first=True, restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual(report["before"]["gaps"], 2)
        self.assertEqual(report["after_legacy"]["gaps"], 1)
        self.assertEqual(report["after"]["gaps"], 0)
        self.assertEqual(report["legacy_overlap_trim_bp"], 10)
        self.assertEqual(report["incremental_overlap_trim_bp"], 20)
        self.assertEqual([r[5] for r in rows], ["A", "B", "X", "C"])

    def test_baseline_does_not_retrim_existing_gapless_join(self):
        self.simple()
        self.agp.write_text("chr\t1\t100\t1\tW\tA\t1\t100\t+\nchr\t101\t110\t2\tW\tX\t16\t25\t+\nchr\t111\t210\t3\tU\t100\tscaffold\tyes\tmap\nchr\t211\t310\t4\tW\tB\t1\t100\t+\n")
        rows, report = self.run_case(legacy_first=True)
        self.assertEqual(rows[1][6:8], ["16", "25"])
        self.assertEqual(report["legacy_overlap_trim_bp"], 0)
        self.assertEqual(report["after"]["gaps"], 1)

    def test_compatible_shared_anchor_both_orders_and_strands(self):
        for strand in ("+", "-"):
            for left_stronger in (True, False):
                edges = [("A", "+", "B", strand, "10M"), ("B", strand, "C", "+", "15M")]
                counts = {tuple(e[:4]): (30 if (i == 0) == left_stronger else 20)
                          for i, e in enumerate(edges)}
                self.setup_case(dict(A=100, B=50, C=100), edges,
                                [("chr", [("A", "+"), ("B", strand), ("C", "+")])], counts)
                rows, report = self.run_case()
                self.assertEqual(report["after"]["gaps"], 0)
                self.assertEqual(report["overlap_trim_bp"], 25)
                self.assertEqual(rows[1][6:8], ["11", "50"] if strand == "+" else ["1", "40"])
                self.assertEqual(report["reason_counts"]["bridge:accepted"], 2)

    def test_incompatible_shared_anchor_rejected_in_either_order(self):
        for strand in ("+", "-"):
            for left_stronger in (True, False):
                edges = [("A", "+", "B", strand, "15M"), ("B", strand, "C", "+", "15M")]
                counts = {tuple(e[:4]): (30 if (i == 0) == left_stronger else 20)
                          for i, e in enumerate(edges)}
                self.setup_case(dict(A=100, B=25, C=100), edges,
                                [("chr", [("A", "+"), ("B", strand), ("C", "+")])], counts)
                rows, report = self.run_case()
                self.assertEqual(report["after"]["gaps"], 1)
                self.assertEqual(report["overlap_trim_bp"], 15)
                self.assertEqual(report["reason_counts"]["bridge:anchor_interval_conflict"], 1)

    def test_shared_anchor_bridges_with_internal_nodes(self):
        self.setup_case(dict(A=100, X=50, B=100, Y=50, C=100),
                        [(a, "+", b, "+", "10M") for a, b in (("A", "X"), ("X", "B"), ("B", "Y"), ("Y", "C"))],
                        [("chr", [("A", "+"), ("B", "+"), ("C", "+")])])
        rows, report = self.run_case(restore_missing=True, contig_sizes=self.sizes)
        self.assertEqual([r[5] for r in rows], ["A", "X", "B", "Y", "C"])
        self.assertEqual(report["overlap_trim_bp"], 40)
        self.assertEqual(report["after"]["gaps"], 0)

    def test_cli_legacy_first_defaults_and_opt_out(self):
        self.setup_case(dict(A=100, B=100), [("A", "+", "B", "+", "10M")],
                        [("chr", [("A", "+"), ("B", "+")])], {})
        for legacy in (True, False):
            target = self.root / f"legacy-first-{legacy}.agp"
            args = [str(self.agp), str(self.graph.file), "--split-contacts", str(self.contacts),
                    "--no-local-reorder", "--no-extend-ends", "-o", str(target)]
            if not legacy:
                args.append("--no-legacy-first")
            result = CliRunner().invoke(reassemble, args)
            self.assertEqual(result.exit_code, 0, str(result.exception) + result.output)
            report = json.loads(Path(str(target) + ".audit.json").read_text())
            self.assertEqual(report["parameters"]["legacy_first"], legacy)
            self.assertEqual(report["after"]["gaps"], 0 if legacy else 1)

    def test_legacy_preserves_partial_singleton(self):
        self.setup_case(dict(A=100, B=100, X=50),
                        [("A", "+", "X", "+", "10M"), ("X", "+", "B", "+", "10M")],
                        [("chr", [("A", "+"), ("B", "+")]), ("X", [("X", "+", 5, 50)])])
        rows, report = self.run_case(legacy_first=True)
        self.assertEqual(report["after_legacy"]["gaps"], 1)
        self.assertEqual([r[6:8] for r in rows if r[4] == "W" and r[5] == "X"], [["5", "50"]])

    def test_legacy_preserves_already_placed_singleton_instance(self):
        self.setup_case(dict(A=100, X=50), [("A", "+", "X", "+", "10M")],
                        [("chr", [("A", "+"), ("X", "+")]), ("X", [("X", "+")])])
        rows, report = self.run_case(legacy_first=True)
        self.assertEqual(sum(r[4] == "W" and r[5] == "X" for r in rows), 2)
        self.assertTrue(report["component_accounting_passed"])

    def test_legacy_does_not_flip_first_component_of_gapless_block(self):
        self.setup_case(dict(A=100, B=100, C=100), [("A", "+", "B", "-", "10M")],
                        [("chr", [("A", "+"), ("B", "+"), ("C", "+")])])
        self.agp.write_text("chr\t1\t100\t1\tW\tA\t1\t100\t+\nchr\t101\t200\t2\tU\t100\tscaffold\tyes\tmap\nchr\t201\t300\t3\tW\tB\t1\t100\t+\nchr\t301\t400\t4\tW\tC\t1\t100\t+\n")
        rows, report = self.run_case(legacy_first=True)
        self.assertEqual(report["after_legacy"]["gaps"], 1)
        self.assertEqual([r[8] for r in rows if r[4] == "W"], ["+", "+", "+"])

    def contact_engine(self):
        return _GfaReassembly(self.graph, self.contacts, False, None, False, False,
                              5, 1.2, 20, 5000000, 10000, False, 100, None, False)

    def test_native_query_failure_replays_python_without_partial_counts(self):
        self.simple()
        engine = self.contact_engine()
        keys = set(engine.links)
        self.contacts.write_text("A_1\tX_0\t2\n")
        with patch("cphasing.gfa.rust_binary_candidate", return_value="old-cphasing-rs"), \
             patch("cphasing.gfa.subprocess.run") as run:
            run.return_value.returncode = 3
            run.return_value.stdout = b"partial"
            run.return_value.stderr = b""
            engine.load_contacts(keys)
            run.assert_called_once()
        self.assertEqual(dict(engine.counts), {engine.key(("A", "+"), ("X", "+")): 2.0})

    def test_polars_contacts_preserve_order_reverse_pairs_and_non_graph_pairs(self):
        self.setup_case(dict(A=100, B=100, C=100), [("A", "+", "B", "+", "10M")],
                        [("chr", [("A", "+"), ("B", "+"), ("C", "+")])])
        self.contacts.write_text("# contacts\nA_1\tB_0\t1e16\nB_0\tA_1\t1\nA_1\tB_0\t1\n"
                                 "A_1\tC_0\t0.25\nforeign_1\tB_0\t40\nA_1\tA_0\t100\n")
        engine = self.contact_engine()
        ab, ac, aa = [engine.key(("A", "+"), (s, "+")) for s in ("B", "C", "A")]
        with patch.object(engine, "_load_contact_lines", side_effect=AssertionError("unexpected slow path")):
            engine.load_contacts({ab, ac, aa})
        self.assertEqual(dict(engine.counts), {ab: (1e16 + 1) + 1, ac: 0.25})

    def test_polars_chunk_boundaries_and_no_final_newline(self):
        self.simple()
        text = "# comment\nA_1\tX_0\t1e16\nX_0\tA_1\t1\nA_1\tX_0\t1\nX_1\tB_0\t20"

        class SmallReads(io.StringIO):
            def read(self, size=-1):
                return super().read(min(size, 16))

        engine = self.contact_engine()
        with patch("cphasing.gfa.open_compressed", return_value=SmallReads(text)):
            engine._load_contacts_python(set(engine.links))
        self.assertEqual(engine.counts[engine.key(("A", "+"), ("X", "+"))], 1e16)
        self.assertEqual(engine.counts[engine.key(("X", "+"), ("B", "+"))], 20)

    def test_polars_fallback_preserves_whitespace_and_python_float_syntax(self):
        self.simple()
        self.contacts.write_text("# comment\n \nA_1 X_0 1_0\nX_0\tA_1\t2.5\nX_1   B_0   20\n")
        engine = self.contact_engine()
        engine.load_contacts(set(engine.links))
        self.assertEqual(engine.counts[engine.key(("A", "+"), ("X", "+"))], 12.5)

    def test_polars_validates_unwanted_records_and_reports_original_line(self):
        self.simple()
        for bad in ("foreign_1\tB_0\tnan", "foreign_1\tB_0\t-1", "foreign_1\tB_0\t1e400",
                    "foreign_2\tB_0\t4", "_0\tB_0\t4", "foreign_1\tB_0", "foreign_1\tB_0\t4\textra"):
            with self.subTest(bad=bad):
                self.contacts.write_text("# comment\n\n" + bad + "\n")
                engine = self.contact_engine()
                with self.assertRaisesRegex(ValueError, "Invalid split-contact line 3:"):
                    engine.load_contacts(set(engine.links))

    def test_polars_empty_input_and_empty_candidates(self):
        self.simple()
        for text in ("", "# comment\n", "A_1\tX_0\t20\n"):
            self.contacts.write_text(text)
            engine = self.contact_engine()
            engine.load_contacts(set())
            self.assertEqual(dict(engine.counts), {})

    def test_polars_preserves_bom_label_and_control_whitespace_semantics(self):
        self.simple()
        self.contacts.write_text("\ufeffA_1\tX_0\t10\nA_1\tX_0\t6\n")
        engine = self.contact_engine()
        engine.load_contacts(set(engine.links))
        self.assertEqual(engine.counts[engine.key(("A", "+"), ("X", "+"))], 6)
        self.contacts.write_text("foreign\x1c_1\tB_0\t20\n")
        with self.assertRaisesRegex(ValueError, "Invalid split-contact line 1:"):
            self.contact_engine().load_contacts(set(engine.links))

    def test_polars_error_line_offset_across_batches(self):
        self.simple()

        class SmallReads(io.StringIO):
            def read(self, size=-1):
                return super().read(min(size, 8))

        text = "# head\nA_1\tX_0\t2\n\nwrong\tB_0\t4\n"
        engine = self.contact_engine()
        with patch("cphasing.gfa.open_compressed", return_value=SmallReads(text)):
            with self.assertRaisesRegex(ValueError, "Invalid split-contact line 4:"):
                engine._load_contacts_python(set(engine.links))

    def test_polars_unicode_underscore_labels_and_gzip(self):
        self.setup_case({"甲_1": 100, "B_0": 100}, [("甲_1", "+", "B_0", "+", "10M")],
                        [("chr", [("甲_1", "+"), ("B_0", "+")])])
        self.contacts = self.root / "unicode.tsv.gz"
        with gzip.open(self.contacts, "wt") as stream:
            stream.write("甲_1_1\tB_0_0\t3\r\nB_0_0\t甲_1_1\t7\r\n")
        engine = self.contact_engine()
        with patch.object(engine, "_load_contact_lines", side_effect=AssertionError("unexpected slow path")):
            engine.load_contacts(set(engine.links))
        self.assertEqual(list(engine.counts.values()), [10])

    def test_contact_reader_handles_concatenated_gzip_members(self):
        self.simple()
        self.contacts = self.root / "contacts.tsv.gz"
        self.contacts.write_bytes(gzip.compress(b"A_1\tX_0\t2\n") +
                                  gzip.compress(b"X_0\tA_1\t3\nX_1\tB_0\t5\n"))
        engine = self.contact_engine()
        engine.load_contacts(set(engine.links))
        self.assertEqual(engine.counts[engine.key(("A", "+"), ("X", "+"))], 5)
        self.assertEqual(engine.counts[engine.key(("X", "+"), ("B", "+"))], 5)

    def test_endpoint_only_reorder_candidates_match_full_block_reference(self):
        self.setup_case(dict.fromkeys("ABCDEFG", 100),
                        [(a, "+", b, "+", "10M") for a, b in zip("ABCDEFG", "BCDEFGA")],
                        [("chr", [(s, "+") for s in "ABCDFEG"])])
        engine = self.contact_engine()
        engine.local_reorder = True
        engine.singleton_objects = set()
        rows = [line.split() for line in self.agp.read_text().splitlines()]
        # Two existing multi-component blocks, plus singleton blocks.
        objects = {"chr": [r for i, r in enumerate(rows) if i not in (1, 7)]}
        objects["chr"][1][6] = "11"
        actual = engine.reorder_options(objects)
        expected = []
        for obj, blocks in engine.blocks.items():
            for width in (2, 3):
                for start in range(len(blocks) - width + 1):
                    stop = start + width
                    old = blocks[max(0, start - 1):min(len(blocks), stop + 1)]
                    oldkeys = [engine.key(engine.handle(a[-1]), engine.handle(b[0])) for a, b in zip(old, old[1:])]
                    oldjoins = [k for k, (a, b) in zip(oldkeys, zip(old, old[1:])) if engine.join(a[-1], b[0])]
                    for perm in itertools.permutations(range(start, stop)):
                        for revs in itertools.product((False, True), repeat=width):
                            if tuple(range(start, stop)) == perm and not any(revs):
                                continue
                            variant = [engine.reverse_block(blocks[k], rev) for k, rev in zip(perm, revs)]
                            around = ([blocks[start - 1]] if start else []) + variant + ([blocks[stop]] if stop < len(blocks) else [])
                            keys = [engine.key(engine.handle(a[-1]), engine.handle(b[0])) for a, b in zip(around, around[1:])]
                            joins = [k for k, (a, b) in zip(keys, zip(around, around[1:])) if engine.join(a[-1], b[0])]
                            changed = set(keys) - set(oldkeys)
                            if len(joins) > len(oldjoins) and changed:
                                expected.append(dict(obj=obj, start=start, stop=stop, perm=perm, revs=revs,
                                                     old=oldkeys, new=keys, changed=changed, joins=joins, oldjoins=oldjoins))
        self.assertTrue(expected)
        self.assertEqual(actual, expected)


if __name__ == "__main__":
    unittest.main()
