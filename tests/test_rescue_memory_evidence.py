import json
import os
from threading import local

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from cphasing import collapse as c
from test_joint_rescue_contacts import filtered_fixture, make_pqs
from test_joint_rescue_pairs import make_pairs


def edge_records(edges):
    quality = np.asarray(edges.mapq).tolist()
    if not quality:
        quality = [None] * len(edges.row)
    return sorted(zip(edges.col.tolist(), edges.row.tolist(), edges.count.tolist(), quality))


def assert_evidence_equal(actual, expected):
    assert actual.names == expected.names and actual.sizes == expected.sizes
    assert actual.conflicts == expected.conflicts
    for split in ('fit', 'heldout'):
        for field in ('data', 'indices', 'indptr'):
            np.testing.assert_array_equal(getattr(actual.matrices[split], field),
                                          getattr(expected.matrices[split], field))
        np.testing.assert_array_equal(actual.raw_exposure[split], expected.raw_exposure[split])
        np.testing.assert_array_equal(actual.exposure[split], expected.exposure[split])


def forbid_matrix_io(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('In-memory rescue must not save or load NPZ evidence')
    monkeypatch.setattr(c, 'save_npz', forbidden)
    monkeypatch.setattr(c, 'load_npz', forbidden)


@pytest.mark.parametrize('kind', ['concat', 'pairs'])
@pytest.mark.parametrize('threads', [1, 2])
def test_shared_rescue_limits_mkl_in_parallel_workers(tmp_path, monkeypatch, kind, threads):
    source = tmp_path / 'source.pqs'
    sizes = filtered_fixture(source) if kind == 'concat' else make_pairs(source)[0]
    state = local()
    changes = []
    observed = []
    project = c.project_molecules

    def set_limit(limit):
        previous = getattr(state, 'limit', 3)
        state.limit = limit
        changes.append(limit)
        return previous

    def check_projection(*args):
        observed.append(getattr(state, 'limit', 3))
        return project(*args)

    monkeypatch.setattr(c, 'mkl_set_num_threads_local', set_limit)
    monkeypatch.setattr(c, 'project_molecules', check_projection)
    c.prepare_evidence_and_hypergraph(source, sizes, None, tmp_path / 'joint',
                                      {name: i for i, name in enumerate(sizes)},
                                      threads=threads, persist=False)
    assert set(observed) == ({1} if threads > 1 else {3})
    assert sorted(changes) == ([1, 1, 3, 3] if threads > 1 else [])


def test_shard_error_restores_inherited_mkl_setting(tmp_path, monkeypatch):
    source = tmp_path / 'source.pqs'
    sizes = filtered_fixture(source)
    builder = c.ContactCacheBuilder(tmp_path, source, sizes, c.validate_source(source, sizes))
    changes = []

    def set_limit(limit):
        changes.append(limit)
        return 0  # No previous thread-local override.

    def fail(*args, **kwargs):
        raise ValueError('invalid shard')

    monkeypatch.setattr(c, 'mkl_set_num_threads_local', set_limit)
    monkeypatch.setattr(builder, 'read_shard', fail)
    with pytest.raises(ValueError, match='invalid shard'):
        builder.shard_reader(2)(source, columns=[])
    assert changes == [1, 0]
    monkeypatch.setattr(c, 'mkl_set_num_threads_local', None)
    assert builder.shard_reader(2) is fail


@pytest.mark.parametrize('shared', [False, True])
@pytest.mark.parametrize('kind', ['concat', 'pairs', 'pairs_no_mapq', 'empty_pairs'])
def test_memory_matches_cache_without_matrix_io(tmp_path, monkeypatch, shared, kind):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv('CPHASING_RESCUE_TIMING', '1')
    source = tmp_path / 'source.pqs'
    sizes = (filtered_fixture(source) if kind == 'concat' else
             make_pairs(source, with_mapq=kind != 'pairs_no_mapq', empty=kind == 'empty_pairs')[0])
    sizes['unobserved'] = 1000
    idx = dict(zip(sizes, range(len(sizes))))
    alleles = tmp_path / 'alleles'
    alleles.write_text('0 0 a b 10 10 6 .9\n0 0 a c 10 10 1 .9\n')
    expected, edges = c.prepare_evidence_and_hypergraph(
        source, sizes, alleles, tmp_path / 'cached', idx, min_quality=0, threads=2)
    forbid_matrix_io(monkeypatch)
    destination = tmp_path / 'memory'
    if shared:
        actual, actual_edges = c.prepare_evidence_and_hypergraph(
            source, sizes, alleles, destination, idx, min_quality=0, threads=2, persist=False)
        assert edge_records(actual_edges) == edge_records(edges)
    else:
        actual = c.prepare_evidence(source, sizes, alleles, destination, persist=False)
    assert_evidence_equal(actual, expected)
    assert not (destination / 'evidence').exists()
    audit = json.loads((destination / 'evidence_source.json').read_text())
    assert audit['storage'] == 'memory' and audit['cache'] is None
    assert audit['source_metadata_sha256'] == c.sha(source / '_metadata')
    assert audit['allele_table_sha256'] == c.sha(alleles)
    assert audit['pqs_shards'] and audit['statistics']
    assert (destination / 'rescue_timing.json').is_file()


@pytest.mark.parametrize('shared', [False, True])
def test_memory_ignores_implicit_cache_but_validates_explicit_cache(tmp_path, monkeypatch, shared):
    monkeypatch.chdir(tmp_path)
    source = tmp_path / 'source.pqs'
    sizes = make_pqs(source)
    idx = dict(zip(sizes, range(len(sizes))))
    expected = c.prepare_evidence(source, sizes, None, tmp_path / 'cached')
    cache = tmp_path / 'cached/evidence'
    destination = tmp_path / 'memory'
    (destination / 'evidence').mkdir(parents=True)
    sentinel = destination / 'evidence/manifest.json'
    sentinel.write_text('stale cache, must not be used or overwritten')
    if shared:
        actual, _ = c.prepare_evidence_and_hypergraph(
            source, sizes, None, destination, idx, persist=False)
        cached, _ = c.prepare_evidence_and_hypergraph(
            source, sizes, None, tmp_path / 'explicit', idx, cache=cache, persist=False)
    else:
        actual = c.prepare_evidence(source, sizes, None, destination, persist=False)
        cached = c.prepare_evidence(source, sizes, None, tmp_path / 'explicit', cache=cache, persist=False)
    assert_evidence_equal(actual, expected)
    assert_evidence_equal(cached, expected)
    assert sentinel.read_text() == 'stale cache, must not be used or overwritten'
    assert list((destination / 'evidence').iterdir()) == [sentinel]
    with (cache / 'metadata.json').open('a') as handle:
        handle.write(' ')
    with pytest.raises(ValueError, match='checksum'):
        if shared:
            c.prepare_evidence_and_hypergraph(source, sizes, None, tmp_path / 'bad', idx,
                                             cache=cache, persist=False)
        else:
            c.prepare_evidence(source, sizes, None, tmp_path / 'bad', cache=cache, persist=False)


@pytest.mark.parametrize('change', ['metadata', 'shard', 'missing_shard', 'incomplete'])
def test_memory_builder_validates_source(tmp_path, change):
    source = tmp_path / 'source.pqs'
    sizes = make_pqs(source)
    builder = c.ContactCacheBuilder(tmp_path / 'unused', source, sizes,
                                    c.validate_source(source, sizes), persist=False)
    if change != 'incomplete':
        builder.finish()
    if change == 'metadata':
        with (source / '_metadata').open('a') as handle:
            handle.write(' ')
    elif change == 'shard':
        shard = builder.shards[0]
        stat = shard.stat()
        os.utime(shard, ns=(stat.st_atime_ns, stat.st_mtime_ns + 1000000000))
    elif change == 'missing_shard':
        builder.shards[0].unlink()
    with pytest.raises(ValueError):
        c._evidence_from_builder(builder, None, tmp_path / 'audit')
    assert not (tmp_path / 'unused').exists()


@pytest.mark.parametrize('kind', ['lower', 'diagonal', 'negative', 'nan'])
def test_memory_rejects_invalid_matrices(tmp_path, kind):
    source = tmp_path / 'source.pqs'
    sizes = make_pqs(source)
    builder = c.ContactCacheBuilder(tmp_path / 'unused', source, sizes,
                                    c.validate_source(source, sizes), persist=False)
    builder.finish()
    row, col, value = {'lower': (2, 0, 1.), 'diagonal': (0, 0, 1.),
                       'negative': (0, 1, -1.), 'nan': (0, 1, np.nan)}[kind]
    builder.matrices['fit'] = csr_matrix(([value], ([row], [col])), shape=(3, 3))
    with pytest.raises(ValueError):
        c._evidence_from_builder(builder, None, tmp_path / 'audit')
