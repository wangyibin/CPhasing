import copy
import json
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy import sparse

from cphasing.alleles import (audit_groups, read_evidence, score_group,
                                  weakest_mask, apply_partition, select_candidate)
from cphasing.hyperpartition import HyperPartition


def test_split_allele_merge_matches_pandas_for_tied_strands(tmp_path, monkeypatch):
    from cphasing import alleles as alleles_module

    source = tmp_path / "split.allele.table"
    rows = ["#B|0_2 2 1 1"]
    for i in range(80):
        for offset, strand in enumerate((-1, 1)):
            name = f"C{i}|{offset}_{offset + 1}"
            rows.append(f"1\t1\t{name}\tB|0_2\t10\t20\t{i % 7 + 1}\t0.9\t{strand}")
    rows.append("1\t1\tC0|0_1\tB|0_2\t90\t90\t90\t1.0\t1")
    source.write_text("\n".join(rows) + "\n")

    result = tmp_path / "result.table"
    reference = tmp_path / "reference.table"
    assert alleles_module.merge_split_allele_table(source, result)
    monkeypatch.setattr(alleles_module, "_try_write_split_allele_rows", lambda frame, out: False)
    assert alleles_module.merge_split_allele_table(source, reference)
    assert result.read_bytes() == reference.read_bytes()
    assert b"C0\tB\t20\t40\t2\t0.9\t" in result.read_bytes()


class TestAllelicSplit(unittest.TestCase):
    def setUp(self):
        # Keep fixtures in the checkout, including environments with unwritable HOME.
        self.directory = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(self.directory.cleanup)
        self.root = Path(self.directory.name)
        self.names = ['a', 'b', 'c', 'd']
        self.allele = self.root / 'alleles.tsv'
        self.prune = self.root / 'prune.tsv'
        self.allele.write_text('0\t0\ta\tb\t100\t100\t70\t0.99\t+\n'
                               '0\t0\tb\ta\t100\t100\t80\t0.99\t+\n'
                               '0\t0\tc\td\t100\t100\t1\t0.1\t+\n')
        self.prune.write_text('a\tb\t0.99\t0\n')
        self.matrix = sparse.csr_matrix(np.array([
            [5, 0, 8, 1], [0, 5, 1, 8], [8, 1, 5, 2], [1, 8, 2, 5]], dtype=float))
        self.sizes = {n: 10000000 for n in self.names}

    def test_reciprocal_max_and_missing_denominator(self):
        counts, shared, _ = read_evidence(self.names + ['unknown'], self.allele, self.prune)
        score = score_group({'a', 'b'}, self.names, counts, shared)
        self.assertAlmostEqual(score['score'], .8)
        score = score_group({'a', 'b', 'unknown'}, self.names + ['unknown'], counts, shared)
        self.assertAlmostEqual(score['denominator_coverage'], 2 / 3)
        self.assertIsNone(score_group({'unknown'}, ['unknown'], counts, shared)['score'])

    def test_header_lines_supply_denominators_for_unpaired_contigs(self):
        self.allele.write_text('#a 10000 100 0\n#b 10000 100 0\n#solo 10000 50 0\n'
                               '0\t0\ta\tb\t100\t100\t80\t0.99\t+\n')
        counts, shared, _ = read_evidence(['a', 'b', 'solo'], self.allele, self.prune)
        score = score_group({'a', 'b', 'solo'}, ['a', 'b', 'solo'], counts, shared)
        self.assertEqual(score['denominator'], 250)
        self.assertAlmostEqual(score['denominator_coverage'], 1.0)
        with self.allele.open('a') as handle:
            handle.write('0\t0\ta\tsolo\t101\t50\t1\t0.1\t+\n')
        with self.assertRaisesRegex(ValueError, 'Inconsistent'):
            read_evidence(['a', 'b', 'solo'], self.allele, self.prune)

    def test_inconsistent_denominator_rejected(self):
        with self.allele.open('a') as handle:
            handle.write('0 0 a c 101 100 1 0.1 +\n')
        with self.assertRaisesRegex(ValueError, 'Inconsistent'):
            read_evidence(self.names, self.allele, self.prune)

    def test_overlapping_slices_rejected(self):
        with self.assertRaisesRegex(ValueError, 'Overlapping'):
            read_evidence(['x|0_100', 'x|50_150'], self.allele, self.prune)

    def test_empty_terminal_slice_preserves_graph_but_has_no_minimizer_denominator(self):
        self.allele.write_text('0 0 a|0_100 b 100 100 80 0.99 +\n'
                               '0 0 c d 100 100 1 0.1 +\n')
        self.prune.write_text('a|0_100 b 0.99 0\n')
        names = ['a|0_100', 'b', 'c', 'd', 'a|100_100']
        matrix = sparse.block_diag([self.matrix, sparse.eye(1)], format='csr')
        report = audit_groups(names, {'mixed': {'a', 'b', 'c'}, 'fixed': {'d'}},
                              self.sizes, matrix, matrix, self.allele, self.prune,
                              self.root / 'clipped', levels=(0,), seeds=(42,))
        self.assertEqual(report['triggered_groups'], 1)
        parent = report['groups']['mixed']
        self.assertEqual(parent['denominator'], 300)
        self.assertEqual(parent['denominator_coverage'], 1)
        self.assertTrue(parent['candidates'])
        for child in parent['candidates'][0]['children']:
            self.assertEqual(child['denominator_coverage'], 1)

    def test_audit_still_rejects_malformed_and_reversed_slices(self):
        for fragment in ('a|bad', 'a|100_99', 'a|-1_-1'):
            with self.subTest(fragment=fragment), self.assertRaisesRegex(ValueError, 'Invalid slice'):
                audit_groups([fragment], {'group': {'a'}}, self.sizes, None, None,
                             self.allele, self.prune, self.root / 'invalid')

    def test_frozen_triangle_and_three_hop(self):
        names = ['a', 'b', 'c', 'd', 'e']
        matrix = np.eye(5)
        for i, j, weight in [(0, 2, 8), (1, 2, 7), (0, 3, 6), (3, 4, 1), (4, 1, 9)]:
            matrix[i, j] = matrix[j, i] = weight
        cuts = weakest_mask(sparse.csr_matrix(matrix), names, {('a', 'b')}, {('a', 'b'): 80})
        self.assertEqual(set(cuts), {('a', 'c'), ('b', 'c'), ('d', 'e')})

    def test_untriggered_group_does_not_build_graph(self):
        def forbidden():
            raise AssertionError('Untriggered groups must not build another graph')
        report = audit_groups(self.names, {'normal': {'c', 'd'}}, self.sizes,
                              forbidden, forbidden, self.allele, self.prune, self.root / 'normal')
        self.assertEqual(report['groups']['normal']['status'], 'below_threshold')

    def test_cli_defaults_to_audit_with_opt_out(self):
        from cphasing.cli import hyperpartition
        options = {p.name: p for p in hyperpartition.params}
        self.assertTrue(options['allelic_split_audit'].default)
        self.assertIn('--no-allelic-split-audit', options['allelic_split_audit'].secondary_opts)
        self.assertEqual(options['allelic_split_threshold'].default, .30)

    def test_size_limit_does_not_build_graph(self):
        def forbidden():
            raise AssertionError('Oversized candidates must not build a graph')
        report = audit_groups(self.names, {'large': {'a', 'b', 'c'}}, self.sizes,
                              forbidden, forbidden, self.allele, self.prune,
                              self.root / 'limited', max_contigs=2)
        self.assertEqual(report['groups']['large']['status'], 'size_limit')

    def test_partition_conservation_and_no_input_or_rng_mutation(self):
        groups = {'mixed': {'a', 'b', 'c'}, 'fixed': {'d'}}
        before = copy.deepcopy(groups)
        matrix = self.matrix.copy()
        rng_state = random.getstate()
        report = audit_groups(self.names, groups, self.sizes, self.matrix, self.matrix,
                              self.allele, self.prune, self.root / 'audit',
                              levels=(0, 1), seeds=(42, 7))
        self.assertEqual(before, groups)
        self.assertEqual((self.matrix != matrix).nnz, 0)
        self.assertEqual(random.getstate(), rng_state)
        self.assertFalse(report['applied'])
        for row in report['groups']['mixed']['candidates']:
            lines = (self.root / 'audit' / row['partition']).read_text().splitlines()
            parsed = {f[0]:set(f[2].split()) for f in (l.split('\t') for l in lines)}
            self.assertEqual(parsed['g2.s1'], {'d'})
            self.assertEqual(set().union(*parsed.values()), set(self.names))
            self.assertEqual(sum(map(len, parsed.values())), 4)
            # Direct full-graph modularity difference, independently of the binary formula.
            graph = matrix.toarray()
            np.fill_diagonal(graph, 0)
            degree = graph.sum(axis=1)
            total = degree.sum()
            def modularity(cs):
                value = 0.
                for ns in cs:
                    ids = [self.names.index(n) for n in ns]
                    value += graph[np.ix_(ids, ids)].sum() / total - (degree[ids].sum() / total) ** 2
                return value
            expected = modularity(parsed.values()) - modularity(groups.values())
            self.assertAlmostEqual(row['raw_modularity_gain'], expected)

    def test_worker_default_applies_split_and_disabled_retains_parent(self):
        matrix = self.matrix
        allele_path = self.allele
        prune_path = self.prune
        class Table:
            def __init__(self, *args, **kwargs):
                self.data = pd.DataFrame({1: ['a', 'c'], 2: ['b', 'd']})
            def save(self, path, **kwargs):
                Path(path).write_text(allele_path.read_text())
        def kprune(*args, **kwargs):
            (Path(kwargs['output_dir']) / '1.hypergraph.prune.table').write_text(prune_path.read_text())
            return None, None, None
        common = dict(K=list(range(4)), idx_to_vertices=dict(enumerate(self.names)),
                      k=0, alleletable=str(self.allele), prune_pair_df=None,
                      H=sparse.eye(4, format='csr'),
                      vertices_idx_sizes=pd.DataFrame({'length':[10000000]*4}),
                      NW=None, cis_counts=None, resolution=1, min_cis_weight=0,
                      num=1, original_sizes=self.sizes)
        results = []
        with patch('cphasing.hyperpartition.AlleleTable', Table), \
             patch.object(HyperPartition, 'kprune_func', side_effect=kprune), \
             patch('cphasing.hyperpartition.HyperGraph.clique_expansion_init', side_effect=lambda *a, **k: matrix.copy()), \
             patch('cphasing.hyperpartition.HyperGraph.to_contacts'), \
             patch('cphasing.hyperpartition.IRMM', side_effect=lambda *a, **k: (matrix.copy(), matrix.copy(), None, [[0,1,2],[3]])):
            for enabled in (True, False):
                out = self.root / str(enabled)
                (out / 'kprune_workdir').mkdir(parents=True)
                result = HyperPartition._incremental_partition(
                    **common, output_dir=out, **({} if enabled else {'allelic_split_audit':False}))
                results.append(result[2])
                self.assertEqual((out / 'allelic_split_audit/first_group1/report.json').exists(), enabled)
                if enabled:
                    for group, members in enumerate(result[2]):
                        for i in members:
                            self.assertEqual(result[1][i], group)
        self.assertEqual(results[0], [[0, 2], [1], [3]])
        self.assertEqual(results[1], [[0, 1, 2], [3]])

    def application_fixture(self):
        path = self.root / 'candidate.tsv'
        path.write_text('g1.s1\t2\ta c\ng1.s2\t1\tb\ng2.s1\t1\td\n')
        candidate = dict(children=[dict(bp=20000000, score=.1, denominator_coverage=1),
                                   dict(bp=10000000, score=0, denominator_coverage=1)],
                         max_child_score=.1, allele_mass_cross_fraction=1,
                         edited_modularity_gain=.01, mean_pair_agreement=1,
                         new_unplaced_bp=0, removed_weight=1, level=1, seed=42,
                         partition='candidate.tsv', applied=False)
        return dict(groups={'group1':dict(score=.8, candidates=[candidate]),
                            'group2':dict(score=0)},
                    candidate_label_map={'g1':'group1', 'g2':'group2'})

    def test_apply_writes_memberships_and_flags(self):
        report = self.application_fixture()
        clusters = [[0, 1, 2], [3]]
        result = apply_partition(self.names, clusters, {i:10000000 for i in range(4)},
                                 report, self.root)
        self.assertEqual(result, [[0, 2], [1], [3]])
        self.assertEqual(clusters, [[0, 1, 2], [3]])
        persisted = json.loads((self.root / 'report.json').read_text())
        self.assertTrue(persisted['applied'])
        self.assertEqual(persisted['applied_groups'], 1)
        self.assertTrue(persisted['groups']['group1']['candidates'][0]['applied'])

    def test_rejects_bad_candidate_and_preserves_partition(self):
        report = self.application_fixture()
        report['groups']['group1']['candidates'][0]['mean_pair_agreement'] = .8
        clusters = [[0, 1, 2], [3]]
        result = apply_partition(self.names, clusters, {i:10000000 for i in range(4)},
                                 report, self.root)
        self.assertIs(result, clusters)
        self.assertFalse(report['applied'])

    def test_candidate_cannot_steal_another_groups_contig(self):
        report = self.application_fixture()
        (self.root / 'candidate.tsv').write_text('g1.s1\t2\ta d\ng1.s2\t1\tb\ng2.s1\t1\tc\n')
        with self.assertRaisesRegex(ValueError, 'parent membership'):
            apply_partition(self.names, [[0,1,2],[3]], {i:10000000 for i in range(4)},
                            report, self.root)

    def test_split_slices_follow_original_owner_without_changing_other_contigs(self):
        report = self.application_fixture()
        names = ['a|0_60', 'a|60_100', 'b', 'c', 'd']
        result = apply_partition(names, [[0,2,3],[1,4]], {0:60,1:40,2:100,3:100,4:100},
                                 report, self.root)
        self.assertEqual(result, [[0,3,1],[2],[4]])

    def test_policy_change_invalidates_partition_and_downstream_cache(self):
        from cphasing.resume import PipelineResume, STAGE_DIRS
        specs = {stage:dict(config={'enabled':True}, deps=deps, force=False)
                 for stage, deps in [('2', []), ('3', ['2']), ('4', ['3']), ('5', ['4'])]}
        tracker = PipelineResume(self.root, specs, set(specs), set())
        for stage in specs:
            directory = self.root / STAGE_DIRS[stage]
            directory.mkdir(exist_ok=True)
            output = directory / 'result.txt'
            output.write_text('old')
            tracker.begin(stage)
            tracker.finish(stage, [output])
        updated = copy.deepcopy(specs)
        updated['3']['config']['allelic_split_policy'] = 'apply-v1'
        tracker = PipelineResume(self.root, updated, {'3','4','5'}, set())
        self.assertEqual(tracker.dirty, {'3','4','5'})
        self.assertTrue((self.root / STAGE_DIRS['2'] / 'result.txt').exists())

    def test_clipped_slice_policy_reruns_phasing_from_partition(self):
        from inspect import Parameter, signature
        from cphasing.pipeline.pipeline import run
        from cphasing.resume import pipeline_specs, PipelineResume, snapshot_options, STAGE_DIRS

        options = {name: None if param.default is Parameter.empty else param.default
                   for name, param in signature(run).parameters.items()}
        options.update(mode='phasing', split_length='auto', alleles_trim_length=25000,
                       steps={'2', '3', '4', '5'}, skip_steps=set())

        def specs():
            return pipeline_specs(snapshot_options(options), self.allele, [], 'test')

        old = specs()
        old['3']['config']['allelic_split_policy'] = 'apply-v1'
        tracker = PipelineResume(self.root, old, {'2', '3', '4', '5', '6'}, set())
        for stage, spec in old.items():
            if spec['config']['enabled']:
                directory = self.root / STAGE_DIRS.get(stage, 'filter')
                directory.mkdir(exist_ok=True)
                output = directory / 'result.txt'
                output.write_text('old')
                tracker.begin(stage)
                tracker.finish(stage, [output])
        resumed = PipelineResume(self.root, specs(), {'5'}, set())
        self.assertEqual(resumed.dirty, {'3', '4', '5', '6'})
        self.assertTrue((self.root / STAGE_DIRS['2'] / 'result.txt').exists())
        for mode, split, trim in (('basal', 'auto', 25000), ('phasing', 'none', 25000),
                                  ('phasing', 'auto', 0)):
            with self.subTest(mode=mode, split=split, trim=trim):
                options.update(mode=mode, split_length=split, alleles_trim_length=trim)
                self.assertEqual(specs()['3']['config']['allelic_split_policy'], 'apply-v1')


if __name__ == '__main__':
    unittest.main()
