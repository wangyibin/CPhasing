"""Sparse local evidence retains the full molecule population and decisions."""
import numpy as np
import pytest

from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.contact_model import cluster_stat
from cphasing.algorithms.inversion.joint_search import search
from cphasing.algorithms.inversion.regional_model import RegionalModel, sparse_cluster_stat
from .test_prototype import simulated, MODEL, SEARCH, DECISION


@pytest.mark.parametrize('dtype', [np.int64, np.float32, np.float64])
def test_distance_penalty_exactly_matches_broadcast_reference(dtype):
    rng = np.random.default_rng(197)
    distance = np.r_[0, rng.uniform(0, 1e9, 10001)].astype(dtype)
    expected = np.log1p(distance[:, None] / base.SCALES).mean(axis=1)
    np.testing.assert_array_equal(base.penalty(distance), expected)
    assert base.penalty(distance[:0]).shape == (0,)


class DenseRegionalModel(RegionalModel):
    def selection(self, view, cells):
        pairs, records, inside, _ = super().selection(view, cells)
        return pairs, records, inside, None


def assert_audit_close(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            if key != 'elapsed_seconds':
                assert_audit_close(actual[key], expected[key])
    elif isinstance(expected, list):
        assert len(actual) == len(expected)
        for a, b in zip(actual, expected):
            assert_audit_close(a, b)
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, rel=5e-12, abs=1e-9)
    else:
        assert actual == expected


@pytest.mark.parametrize('size', [0, 1, 500])
@pytest.mark.parametrize('weighted', [False, True])
@pytest.mark.parametrize('model_variance', [0., 1e6])
def test_sparse_stat_matches_dense_with_unselected_and_repeated_molecules(size, weighted, model_variance):
    rng = np.random.default_rng(821)
    mass = rng.uniform(.01, 1., 4001) if weighted else np.ones(4001)
    inverse = rng.choice([0, 39, 98, 999, 3500, 4000], size=size)
    values = rng.normal(size=size)
    molecules, compact = np.unique(inverse, return_inverse=True)
    selected = mass[molecules]
    outside = float(np.dot(mass, mass) - np.dot(selected, selected))
    expected = cluster_stat(values, inverse, mass, 0., model_variance)
    actual = sparse_cluster_stat(values, compact, selected, float(mass.sum()), outside,
                                 len(mass), model_variance)
    assert_audit_close(actual, expected)


def test_unselected_molecules_still_contribute_uncertainty():
    mass = np.ones(100)
    actual = sparse_cluster_stat(np.array([10.]), np.array([0]), mass[:1], 100., 99., 100, 0.)
    assert actual['gain'] == 10.
    assert actual['standard_error'] == pytest.approx(10.)
    assert_audit_close(actual, cluster_stat(np.array([10.]), np.array([0]), mass, 0.))


def test_unique_molecules_need_no_bincount_in_sparse_stat():
    rng = np.random.default_rng(411)
    mass = rng.uniform(.01, 1., 10000)
    inverse = rng.choice(len(mass), size=400, replace=False)
    values = rng.normal(size=len(inverse))
    selected = mass[inverse]
    outside = float(np.dot(mass, mass) - np.dot(selected, selected))
    actual = sparse_cluster_stat(values, None, selected, float(mass.sum()), outside, len(mass), 0.)
    assert_audit_close(actual, cluster_stat(values, inverse, mass, 0.))


def test_extremely_unequal_mass_falls_back_to_dense_reduction():
    data, lengths = simulated(seed=104, n=16, depth=40)
    model = RegionalModel(data, lengths, MODEL)
    pool = {k: v.copy() for k, v in data.items()}
    row = np.flatnonzero(pool['u'] != pool['v'])[0]
    pool['weight'].fill(1e-14)
    pool['weight'][row] = 1.
    view = model.view(pool)
    cells = np.array([view['_cell_id'][row]])
    _, records, _, cluster = model.selection(view, cells)
    assert len(records) < len(view['mass']) // 4
    assert row in records
    assert cluster is None


@pytest.mark.parametrize('repeated', [False, True])
def test_regional_audits_match_dense_with_cache_eviction_and_distinct_views(repeated):
    data, lengths = simulated(seed=613, n=16, depth=40)
    if repeated:
        data['read_id'] //= 3
        data['weight'] = np.random.default_rng(82).uniform(.01, .3, len(data['u']))
    dense = DenseRegionalModel(data, lengths, MODEL)
    sparse = RegionalModel(data, lengths, MODEL)
    before = np.arange(16, dtype=np.int32), np.ones(16, dtype=np.int8)
    for pool in (data, {k: v[::3] for k, v in data.items()}):
        dv, sv = dense.view(pool), sparse.view(pool)
        sv['_cache']['region'].capacity = 1
        for a, b in [(0, 2), (7, 8), (2, 12), (0, 2)]:
            after = base.reverse(*before, a, b)
            assert_audit_close(sparse.compare(sv, before, after), dense.compare(dv, before, after))
        assert len(sv['_cache']['region'].items) <= 1
    assert sparse.counters['regional_sparse_statistics'] > 0
    assert sparse.counters['regional_molecules_scored'] < sparse.counters['regional_molecules_if_dense']


@pytest.mark.parametrize('corrupt', [False, True])
def test_complete_search_keeps_accepted_and_rejected_decisions(corrupt):
    pools = [simulated(seed=716+i, n=12, depth=80)[0] for i in range(3)]
    lengths = np.full(12, 1000000, dtype=np.int64)
    initial = np.arange(12, dtype=np.int32), np.ones(12, dtype=np.int8)
    if corrupt:
        initial = base.reverse(*initial, 2, 5)
    results = []
    for kind in (DenseRegionalModel, RegionalModel):
        model = kind(pools[0], lengths, MODEL)
        views = [model.view(p) for p in pools]
        result, audit = search(model, views[0], views[1], initial,
                               dict(SEARCH, full_reversal_scan=True), DECISION, confirmation=views[2])
        results.append((result, audit))
    for a, b in zip(results[0][0], results[1][0]):
        np.testing.assert_array_equal(a, b)
    assert_audit_close(results[1][1], results[0][1])
