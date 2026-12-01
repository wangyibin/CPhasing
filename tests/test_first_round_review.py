import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from scipy import sparse
from sklearn.metrics import adjusted_rand_score

from cphasing.algorithms.first_round import review_partition


def fixture():
    truth = np.repeat(np.arange(4), 32)
    raw = np.where(truth[:, None] == truth, 10., .02)
    i, j = np.where(np.triu(raw > 1, k=1))
    table = pd.DataFrame({1: i, 2: j, 'mz1': 500, 'mz2': 500, 'mzShared': 450})
    return truth, sparse.csr_matrix(raw), table


def run(base, target, minimum=1):
    truth, graph, table = fixture()
    groups = [np.flatnonzero(base == label).tolist() for label in np.unique(base)]
    out, why = review_partition(graph, table, groups, [str(i) for i in range(len(base))],
                                np.ones(len(base)), target, minimum, False)
    labels = np.full(len(base), -1)
    for i, members in enumerate(out):
        labels[members] = i
    assert sorted(node for members in out for node in members) == list(range(len(base)))
    return labels, why


@pytest.mark.parametrize("target", [4, 0])
def test_recovers_supported_partition_without_ground_truth(target):
    truth, _, _ = fixture()
    base = np.tile(np.arange(4 if target else 6), 32)[:len(truth)]
    labels, reason = run(base, target)
    assert 'global' in reason and adjusted_rand_score(truth, labels) == 1.


def test_keeps_correct_baseline_and_respects_minimum_length():
    truth, _, _ = fixture()
    labels, _ = run(truth, 4)
    np.testing.assert_array_equal(labels, truth)
    base = np.tile(np.arange(4), 32)
    labels, reason = run(base, 4, minimum=40)
    np.testing.assert_array_equal(labels, base)
    assert 'minimum scaffold length' in reason


def test_split_units_and_missing_evidence():
    truth, graph, table = fixture()
    base = np.tile(np.arange(4), 32)
    names = [f"contig{i}|{bin_}_{bin_+1}" for i in range(len(base)) for bin_ in range(2)]
    groups = [np.flatnonzero(np.repeat(base, 2) == i).tolist() for i in range(4)]
    matrix = sparse.kron(graph, np.ones((2,2))/4, format='csr')
    table[[1,2]] *= 2
    args = (names, np.ones(len(names)), 4, 1, True)
    out, why = review_partition(matrix, table, groups, *args)
    assert 'global' in why
    assert {tuple(sorted(g)) for g in out} == {
        tuple(np.flatnonzero(np.repeat(truth,2) == i)) for i in range(4)}
    identical, _ = review_partition(matrix, table.iloc[:0], groups, *args)
    assert identical is groups


def test_flag_is_a_switch_on_both_commands():
    from cphasing.cli import pipeline, hyperpartition
    for cmd in (pipeline, hyperpartition):
        flag = next(p for p in cmd.params if p.name == 'contact_only_first_round')
        assert flag.is_flag and flag.default is False
        response = CliRunner().invoke(cmd, ['--help'], terminal_width=150, env={'COLUMNS': '150'})
        assert response.exit_code == 0
        assert '--contact-only-first-round' in response.output


def test_pipeline_forwards_contact_only_and_invalidates_partition(tmp_path, monkeypatch):
    from importlib import import_module
    from unittest.mock import patch
    from cphasing.cli import pipeline
    from cphasing.resume import STAGE_OPTIONS

    monkeypatch.chdir(tmp_path)
    fasta = tmp_path / 'input.fa'
    pairs = tmp_path / 'input.pairs'
    fasta.write_text('>a\nACGT\n')
    pairs.write_text('fixture\n')
    module = import_module('cphasing.pipeline.pipeline')
    for flags, expected in [([], False), (['--contact-only-first-round'], True)]:
        with patch.object(module, 'run') as run_pipeline:
            result = CliRunner().invoke(pipeline, ['-f', str(fasta), '-prs', str(pairs),
                                                    '--outdir', str(tmp_path), *flags])
            assert result.exit_code == 0, result.output or repr(result.exception)
            assert run_pipeline.call_args.kwargs['contact_only_first_round'] is expected
    assert [s for s, names in STAGE_OPTIONS.items() if 'contact_only_first_round' in names.split()] == ['3']


@pytest.mark.parametrize('flag', [False, True])
def test_partition_writes_the_selected_first_round(tmp_path, monkeypatch, flag):
    """Inject a mixed initial partition and inspect the normal first-round output."""
    import inspect
    from unittest.mock import Mock
    from cphasing.hyperpartition import HyperPartition
    import cphasing.hyperpartition as module

    monkeypatch.chdir(tmp_path)
    truth, graph, table = fixture()
    n = len(truth)
    hp = object.__new__(HyperPartition)
    for name, arg in inspect.signature(HyperPartition).parameters.items():
        if arg.default is not inspect.Parameter.empty:
            setattr(hp, name, arg.default)
    hp.contact_only_first_round = flag
    hp.vertices = np.array([f'n{i}' for i in range(n)])
    hp.contig_sizes = dict.fromkeys(hp.vertices, 100000)
    hp.H = sparse.eye(n, format='csr')
    hp.NW = hp.cis_counts = hp.prune_pair_df = None
    hp.K = []
    hp.is_recluster_by_linkage = False
    hp.merge_use_allele = True
    hp.allelic_positive_factor = 1.
    hp.alleletable = 'alleles.tsv'
    hp.min_scaffold_length = 1
    table = table.copy()
    table[1] = hp.vertices[table[1]]
    table[2] = hp.vertices[table[2]]
    table['similarity'] = 1.
    monkeypatch.setattr(module, 'AlleleTable', lambda *args, **kwargs: Mock(data=table))
    monkeypatch.setattr(hp, '_filter_adjacency', lambda matrix: matrix)
    monkeypatch.setattr(module.HyperGraph, 'clique_expansion_init', lambda *args, **kw: graph)
    monkeypatch.setattr(module.HyperGraph, 'filter_adjacency_matrix', lambda *args, **kw: None)
    initial = [list(range(i,n,4)) for i in range(4)]
    monkeypatch.setattr(module, 'IRMM', lambda *args, **kw: (None, graph, None, initial))

    class FirstRoundWritten(Exception):
        pass

    def stop_after_first(path, **kwargs):
        HyperPartition.to_cluster(hp, path, **kwargs)
        raise FirstRoundWritten

    monkeypatch.setattr(hp, 'to_cluster', stop_after_first)
    with pytest.raises(FirstRoundWritten):
        hp.incremental_partition([4, 2])
    groups = [line.split()[2:] for line in (tmp_path/'first.clusters.txt').read_text().splitlines()]
    wanted = initial if flag else [np.flatnonzero(truth == i) for i in range(4)]
    assert {frozenset(g) for g in groups} == {frozenset(hp.vertices[g]) for g in wanted}


def test_large_graph_sampling_is_symmetric_deterministic_and_does_not_mutate_source():
    from cphasing.algorithms.first_round import sample_contact
    _, graph, _ = fixture()
    before = graph.copy()
    a = sample_contact(graph, 100, np.random.default_rng(193))
    b = sample_contact(graph, 100, np.random.default_rng(193))
    assert 0 < a.nnz <= 200 and (a != a.T).nnz == 0 and (a != b).nnz == 0
    assert (graph != before).nnz == 0 and not a.diagonal().any()


@pytest.mark.parametrize('flags,expected', [([], False), (['--contact-only-first-round'], True)])
def test_hyperpartition_cli_passes_switch_to_partition(tmp_path, monkeypatch, flags, expected):
    from unittest.mock import Mock, patch
    from cphasing.cli import hyperpartition

    monkeypatch.chdir(tmp_path)
    graph, sizes = tmp_path / 'fixture.hg', tmp_path / 'sizes.tsv'
    graph.write_bytes(b'fixture')
    sizes.write_text('a\t1000000\nb\t1000000\n')
    with patch('msgspec.msgpack.decode', return_value=Mock()), patch('cphasing.hyperpartition.HyperPartition') as hp:
        result = CliRunner().invoke(hyperpartition, [str(graph), str(sizes), str(tmp_path / 'out.txt'),
                                                     '--mode', 'phasing', '-n', '2:2', '-sl', '0', *flags])
        assert result.exit_code == 0, result.output or repr(result.exception)
        assert hp.call_args.kwargs['contact_only_first_round'] is expected
        hp.return_value.incremental_partition.assert_called_once()
