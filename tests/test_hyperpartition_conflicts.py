import csv
import importlib
import inspect
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
from scipy import sparse

from cphasing.allelic_conflicts import (
    conflict_score, expand_pairs, internal_pairs, original_owners,
    pairs_from_file, pairs_from_frame, reliable_pairs,
)
from cphasing.hyperpartition import HyperPartition


def prune_frame(pairs):
    return pd.DataFrame([(a, b, 100, 100, 80, .99, 0) for a, b in pairs],
                        columns=['contig1', 'contig2', 'mz1', 'mz2',
                                 'mzShared', 'similarity', 'type'])


class TestReliableAllelicEvidence(unittest.TestCase):
    def test_only_strong_nonself_pairs_and_no_reciprocal_double_counting(self):
        rows = [
            ('a|0_60', 'b', 100, 80, 40, .99, 0),
            ('b', 'a|0_60', 80, 100, 40, .99, 0),
            ('a|60_100', 'b', 50, 80, 30, .99, 0),
            ('c', 'd', 100, 100, 1, .99, 0),  # Short repeat match.
            ('e', 'f', 100, 100, 80, .90, 0),
            ('g', 'h', 100, 100, 80, .99, 1),
            ('a|0_60', 'a|60_100', 100, 100, 80, .99, 0),
            ('i', 'j', 0, 100, 80, .99, 0),
            ('k', 'l', 100, 100, float('nan'), .99, 0),
        ]
        self.assertEqual(reliable_pairs(rows), {('a', 'b'): 40})
        self.assertEqual(reliable_pairs(rows, min_similarity=1.0), {})

    def test_score_uses_original_contig_ownership_not_only_slice_membership(self):
        names = ['a|0_60', 'a|60_100', 'b|0_100', 'c|0_100']
        sizes = {0: 60, 1: 40, 2: 100, 3: 100}
        pairs = {('a', 'b'): 40}
        # The observed conflicting slice a|60_100 is outside b's group, but
        # original a will be restored to b's group by its longer slice.
        clusters = [[0, 2], [1, 3]]
        self.assertEqual(conflict_score(clusters, names, sizes, pairs), (1, 40))
        self.assertEqual(expand_pairs(pairs, names), {(0, 2), (1, 2)})
        self.assertEqual(original_owners(clusters, names, sizes)['a'], 0)

    def test_file_and_frame_evidence_agree(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
            path = Path(directory) / 'prune.tsv'
            path.write_text('a\tb\t100\t100\t80\t0.99\t0\n')
            self.assertEqual(pairs_from_file(path),
                             pairs_from_frame(prune_frame([(0, 1)]), ['a', 'b']))

    def test_float32_similarity_preserves_the_reliability_boundary(self):
        frame = prune_frame([(0, 1)])
        frame['similarity'] = np.float32(.95)
        self.assertEqual(pairs_from_frame(frame, ['a', 'b']), {('a', 'b'): 80})
        frame['similarity'] = np.float32(.949)
        self.assertEqual(pairs_from_frame(frame, ['a', 'b']), {})


class TestPartitionResolution(unittest.TestCase):
    def run_partition(self, initial, candidate, table=None, target=2):
        names = list('abcdef')
        sizes = pd.DataFrame({'length': [10_000_000] * len(names)})
        matrix = sparse.csr_matrix(np.ones((6, 6), dtype=np.float32))
        calls = []
        returned = []

        def partition(*args, **kwargs):
            resolution = args[7]
            calls.append(resolution)
            clusters = initial if len(calls) == 1 else candidate
            # Distinguish matrices and assignments from accepted/rejected runs.
            edited = matrix.copy() * len(calls)
            returned.append(edited)
            return matrix.copy(), edited, len(calls), [set(ns) for ns in clusters]

        if table is None:
            table = prune_frame([(0, 1), (1, 0)])
        table = table.set_index(['contig1', 'contig2'])
        with patch('cphasing.hyperpartition.HyperGraph.clique_expansion_init',
                   side_effect=lambda *a, **kw: matrix.copy()), \
             patch('cphasing.hyperpartition.IRMM', side_effect=partition):
            result = HyperPartition._incremental_partition(
                K=list(range(6)), idx_to_vertices=dict(enumerate(names)),
                k=target, alleletable=None, prune_pair_df=table,
                H=sparse.eye(6, format='csr'), vertices_idx_sizes=sizes,
                NW=None, cis_counts=None, resolution=-1, init_resolution=1,
                min_cis_weight=0, min_scaffold_length=1, num=1,
                allelic_split_audit=False)
        return result, calls, returned

    def test_restored_resolution_search_accepts_requested_count(self):
        result, calls, matrices = self.run_partition(
            [[0, 2], [1, 3], [4, 5]], [[0, 1, 2, 3], [4, 5]])
        self.assertEqual(calls, [1, .9])
        self.assertIs(result[0], matrices[1])
        self.assertEqual(sorted(i for ns in result[2] for i in ns), list(range(6)))
        owners = {i: g for g, ns in enumerate(result[2]) for i in ns}
        self.assertEqual(owners[0], owners[1])
        self.assertEqual(len(result[2]), 2)

    def test_downward_search_accepts_requested_count_after_contig_filtering(self):
        result, calls, matrices = self.run_partition(
            [[0, 2], [1, 3], [4, 5]], [[0, 2], [4, 5]])
        self.assertEqual(calls, [1, .9])
        self.assertIs(result[0], matrices[1])
        self.assertEqual(sorted(i for ns in result[2] for i in ns), [0, 2, 4, 5])
        self.assertEqual(len(result[2]), 2)

    def test_weak_match_does_not_block_resolution_selection(self):
        table = prune_frame([(0, 1), (1, 0)])
        table['mzShared'] = 1
        result, calls, matrices = self.run_partition(
            [[0, 2], [1, 3], [4, 5]], [[0, 1, 2, 3], [4, 5]], table)
        self.assertEqual(calls, [1, .9])
        self.assertIs(result[0], matrices[1])
        self.assertTrue(any(0 in ns and 1 in ns for ns in result[2]))

    def test_restored_upward_search_reaches_requested_count(self):
        result, calls, matrices = self.run_partition(
            [[0, 2, 4], [1, 3, 5]], [[0, 1], [2, 3], [4, 5]], target=3)
        self.assertEqual(calls, [1, 1.2])
        self.assertIs(result[0], matrices[1])
        self.assertEqual(result[1], 2)
        self.assertEqual(len(result[2]), 3)

    def test_upward_search_accepts_requested_count_after_contig_filtering(self):
        result, calls, matrices = self.run_partition(
            [[0, 2, 4], [1, 3, 5]], [[0, 1], [2], [4, 5]], target=3)
        self.assertEqual(calls, [1, 1.2])
        self.assertIs(result[0], matrices[1])
        self.assertEqual(sorted(i for ns in result[2] for i in ns), [0, 1, 2, 4, 5])
        self.assertEqual(len(result[2]), 3)

    def test_zero_target_keeps_automatic_group_count(self):
        result, calls, _ = self.run_partition(
            [[0, 2], [1, 3], [4, 5]], [[0, 1, 2, 3], [4, 5]], target=0)
        self.assertEqual(calls, [-1])
        self.assertEqual(len(result[2]), 3)

    def test_undershoot_merges_previous_partition_with_last_matrix(self):
        result, calls, matrices = self.run_partition(
            [[0, 2], [1, 3], [4, 5]], [[0, 1, 2, 3, 4, 5]])
        self.assertEqual(calls, [1, .9])
        self.assertIs(result[0], matrices[1])
        self.assertEqual(result[1], 2)
        self.assertEqual(len(result[2]), 2)
        self.assertEqual(sorted(i for ns in result[2] for i in ns), list(range(6)))

    def test_original_merging_reaches_four_without_losing_members(self):
        for count in (5, 6, 7):
            with self.subTest(input_groups=count):
                matrix = sparse.csr_matrix(np.ones((count, count), dtype=np.float32))
                sizes = pd.DataFrame({'length': [100] * count})
                conflicts = {(i, j) for i in range(count) for j in range(i + 1, count)}
                with self.assertNoLogs('cphasing.hyperpartition', level='WARNING'):
                    result = HyperPartition._merge(
                        matrix, [[i] for i in range(count)], sizes, 4,
                        allelic_idx_set=conflicts, min_allelic_overlap=.3)
                self.assertEqual(len(result), 4)
                self.assertEqual(sorted(i for ns in result for i in ns), list(range(count)))

    def test_original_merging_continues_after_intermediate_merges(self):
        matrix = sparse.csr_matrix(np.ones((4, 4), dtype=np.float32))
        sizes = pd.DataFrame({'length': [100] * 4})
        result = HyperPartition._merge(matrix, [[0], [1], [2], [3]], sizes, 1,
                                      allelic_idx_set={(0, 1)})
        self.assertEqual(len(result), 1)
        self.assertEqual(sorted(i for ns in result for i in ns), list(range(4)))


class TestMisassemblyCorrection(unittest.TestCase):
    def correct(self, matrix, groups, pairs=((0, 1), (1, 0))):
        with patch('cphasing.hyperpartition.HyperGraph.clique_expansion_init',
                   return_value=sparse.csr_matrix(matrix)):
            return HyperPartition._remove_misassembly(groups, None, prune_frame(pairs))

    def test_alleles_with_opposite_anchor_preferences_are_separated(self):
        matrix = np.array([[0, 0, 1, 100], [0, 0, 80, 1],
                           [1, 80, 0, 0], [100, 1, 0, 0]], dtype=float)
        result = self.correct(matrix, [[0, 1, 2], [3]])
        self.assertEqual([set(ns) for ns in result], [{1, 2}, {0, 3}])

    def test_each_allele_can_choose_a_different_destination(self):
        matrix = np.zeros((5, 5))
        for a, b, value in [(0, 2, 1), (1, 2, 1), (0, 3, 100), (1, 4, 80)]:
            matrix[a, b] = matrix[b, a] = value
        result = self.correct(matrix, [[0, 1, 2], [3], [4]])
        self.assertEqual([set(ns) for ns in result], [{2}, {0, 3}, {1, 4}])

    def test_destination_check_does_not_move_both_alleles_together(self):
        matrix = np.zeros((4, 4))
        for a, b, value in [(0, 2, 1), (1, 2, 1), (0, 3, 100), (1, 3, 80)]:
            matrix[a, b] = matrix[b, a] = value
        result = self.correct(matrix, [[0, 1, 2], [3]])
        self.assertFalse(any(0 in ns and 1 in ns for ns in result))
        self.assertEqual(sorted(i for ns in result for i in ns), list(range(4)))

    def test_unsupported_and_tied_alleles_keep_their_placement(self):
        for matrix in (np.zeros((4, 4)), np.ones((4, 4))):
            result = self.correct(matrix, [[2], [0, 1, 3]])
            self.assertEqual(result, [[2], [0, 1, 3]])


class TestFinalConflictReport(unittest.TestCase):
    def test_parent_retains_worker_evidence_and_checks_after_relinking(self):
        from cphasing.core import ClusterTable

        hp = object.__new__(HyperPartition)
        for name, parameter in inspect.signature(HyperPartition).parameters.items():
            if parameter.default is not inspect.Parameter.empty:
                setattr(hp, name, parameter.default)
        hp.vertices = np.array(list('abcd'))
        hp.contig_sizes = {name: 100000 for name in hp.vertices}
        hp.H = sparse.eye(4, format='csr')
        hp.HG = Mock()
        hp.HG.edges.mapq = np.array([])
        hp.NW = hp.cis_counts = hp.prune_pair_df = None
        hp.K = []
        hp.threads = 1
        hp.allelic_split_audit = False
        hp.is_recluster_by_linkage = True
        matrix = sparse.csr_matrix(np.ones((4, 4), dtype=np.float32))

        def worker(*args):
            Path('kprune_workdir/1.hypergraph.prune.table').write_text(
                'a\tb\t100\t100\t80\t0.99\t0\n')
            return matrix, None, [[0, 2], [1, 3]]

        def relink(**kwargs):
            # A later global operation introduces a conflict that was absent
            # from the worker's return value and must be caught at output.
            hp.K = [[0, 1, 2], [3]]
            return 0

        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
            root = Path(directory).resolve()
            hp.alleletable = str(root / 'alleles.tsv')
            first = ClusterTable.from_dict({'Chr01': list('abcd')})
            previous = Path.cwd()
            try:
                os.chdir(root)
                with patch.object(hp, '_filter_adjacency', return_value=matrix), \
                     patch.object(hp, 'filter_cluster', side_effect=lambda: hp.K), \
                     patch.object(hp, 'recluster_by_linkage', side_effect=relink), \
                     patch('cphasing.hyperpartition.HyperGraph.clique_expansion_init',
                           return_value=matrix), \
                     patch('cphasing.hyperpartition.HyperGraph.filter_adjacency_matrix',
                           return_value=None), \
                     patch.object(HyperPartition, '_incremental_partition', side_effect=worker):
                    hp.incremental_partition([1, 2], first_cluster=first)
                self.assertEqual(hp._reliable_allelic_pairs, {('a', 'b'): 80})
                hp.to_cluster(root / 'clusters.txt')
                with (root / 'clusters.txt.allelic_conflicts.tsv').open() as stream:
                    rows = list(csv.DictReader(stream, delimiter='\t'))
                self.assertEqual(rows, [dict(group='Chr01g1', contig1='a', contig2='b',
                                            shared_minimizers='80')])
            finally:
                os.chdir(previous)

    def test_final_report_checks_restored_sources_and_clears_stale_conflicts(self):
        hp = object.__new__(HyperPartition)
        hp.vertices = np.array(['a|0_60', 'a|60_100', 'b|0_100', 'c|0_100'])
        hp.K = [[0, 2], [1, 3]]
        hp.inc_chr_idx = [0, 0]
        hp.split = True
        hp._reliable_allelic_pairs = {('a', 'b'): 80}
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory, \
             patch.object(hp, 'get_raw_contigsizes', return_value={'a':100, 'b':100, 'c':100}):
            output = Path(directory) / 'clusters.txt'
            with self.assertLogs('cphasing.hyperpartition', level='WARNING'):
                hp.to_cluster(output)
            report = Path(str(output) + '.allelic_conflicts.tsv')
            with report.open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            self.assertEqual(rows, [dict(group='Chr01g1', contig1='a', contig2='b',
                                         shared_minimizers='80')])
            hp.K = [[0, 1], [2, 3]]
            hp.to_cluster(output)
            with report.open() as stream:
                self.assertEqual(list(csv.DictReader(stream, delimiter='\t')), [])


class TestCorrectionCLI(unittest.TestCase):
    def setUp(self):
        # CLI callbacks change the process directory; restore it before the
        # next test after each temporary CLI workspace has been cleaned up.
        self.addCleanup(os.chdir, Path.cwd())

    def test_hyperpartition_flag_reaches_constructor_without_inversion(self):
        from click.testing import CliRunner
        from cphasing import cli
        signature = inspect.signature(HyperPartition)
        captured = []

        def constructor(*args, **kwargs):
            captured.append(signature.bind(*args, **kwargs).arguments['is_remove_misassembly'])
            return Mock()

        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
            root = Path(directory)
            graph, sizes = root / 'input.hg', root / 'sizes.tsv'
            graph.write_bytes(b'fixture')
            sizes.write_text('a\t1000000\nb\t1000000\n')
            with patch('msgspec.msgpack.decode', return_value=Mock()), \
                 patch('cphasing.hyperpartition.HyperPartition', side_effect=constructor):
                for flags, expected in [([], False), (['--enable-misassembly-remove'], True)]:
                    result = CliRunner().invoke(cli.hyperpartition, [str(graph), str(sizes),
                        str(root / 'out.txt'), '--mode', 'basal', '-n', '2', '-sl', '0', *flags])
                    self.assertEqual(result.exit_code, 0, result.output or repr(result.exception))
                    self.assertEqual(captured[-1], expected)

    def test_pipeline_flag_and_resume_policy(self):
        from click.testing import CliRunner
        from cphasing import cli
        from cphasing.resume import pipeline_specs, snapshot_options
        pipeline = importlib.import_module('cphasing.pipeline.pipeline')
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
            root = Path(directory)
            fasta, contacts = root / 'ref.fa', root / 'input.pairs'
            fasta.write_text('>a\nACGT\n')
            contacts.write_text('fixture\n')
            with patch.object(pipeline, 'run') as run:
                for flags, expected in [([], False), (['--enable-misassembly-remove'], True)]:
                    result = CliRunner().invoke(cli.pipeline, ['-f', str(fasta), '-prs',
                        str(contacts), '--outdir', str(root), *flags])
                    self.assertEqual(result.exit_code, 0, result.output or repr(result.exception))
                    self.assertEqual(run.call_args.kwargs['enable_misassembly_remove'], expected)
            options = {name: p.default if p.default is not inspect.Parameter.empty else None
                       for name, p in inspect.signature(pipeline.run).parameters.items()}
            options.update(mode='phasing', steps={'3', '4', '5'}, skip_steps=set())
            specs = pipeline_specs(snapshot_options(options), fasta, [], 'test')
            self.assertEqual(specs['3']['config']['allelic_conflict_policy'],
                             'legacy-target-count-with-audit-v2')


if __name__ == '__main__':
    unittest.main()
