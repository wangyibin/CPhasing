"""Full-audit equivalence, exact coordinate counts and guarded fallback coverage."""
import numpy as np
import pytest

from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.acceptance import acceptance_reasons
from cphasing.algorithms.inversion.config import settings_for
from cphasing.algorithms.inversion.contact_model import cluster_stat
from cphasing.algorithms.inversion.joint_search import search
from cphasing.algorithms.inversion.regional_model import RegionalModel
from .histogram_fixtures import simulate, conflicted, fingerprint
from cphasing.algorithms.inversion.moment_model import MomentModel, moment_stat
from cphasing.algorithms.inversion.range_index import RangeIndex
from cphasing.algorithms.inversion.histogram_model import HistogramModel


CONFIG = settings_for(48)


def close(actual, expected, path='root'):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys(), path
        for key in expected:
            if key != 'elapsed_seconds':
                close(actual[key], expected[key], path+'.'+key)
    elif isinstance(expected, list):
        assert len(actual) == len(expected), path
        for i, (a, b) in enumerate(zip(actual, expected)):
            close(a, b, path+f'[{i}]')
    elif isinstance(expected, float):
        assert actual == pytest.approx(expected, rel=2e-10, abs=2e-8), (path, actual, expected)
    else:
        assert actual == expected, path


@pytest.mark.parametrize('seed', [1, 2, 3])
def test_range_queries_and_reflections_match_raw_contacts(seed):
    rng = np.random.default_rng(seed)
    n, count = 7, 12000
    lengths = rng.integers(50, 1000, n)
    u, v = rng.integers(0, n, (2, count), dtype=np.int32)
    x = rng.integers(0, lengths[u]+1).astype(float)
    y = rng.integers(0, lengths[v]+1).astype(float)
    data = dict(u=u, v=v, x=x, y=y)
    mask = rng.random(count) > .2
    valid = mask & (u != v)
    index = RangeIndex(data, lengths, mask)
    for _ in range(20):
        layout = rng.permutation(n).astype(np.int32), rng.choice([-1, 1], n).astype(np.int8)
        a = base.positions(*layout, lengths, u, x)
        b = base.positions(*layout, lengths, v, y)
        lo, cut, hi = sorted(rng.uniform(-500, lengths.sum()+100*n, 3))
        # Also exercise exact endpoints, not just interior half-base positions.
        if rng.random() < .5:
            lo, cut, hi = sorted(rng.choice(a, 3))
        for lc, hc in [(True, True), (True, False), (False, True), (False, False)]:
            region = index.bounds(layout, lo, hi, (lc, hc))
            aa = ((a >= lo) if lc else (a > lo)) & ((a <= hi) if hc else (a < hi))
            bb = ((b >= lo) if lc else (b > lo)) & ((b <= hi) if hc else (b < hi))
            assert index.support(region) == np.count_nonzero(valid & (aa | bb))
        left = index.bounds(layout, lo, cut, (True, False))
        right = index.bounds(layout, cut, hi)
        la, lb = (a >= lo) & (a < cut), (b >= lo) & (b < cut)
        ra, rb = (a >= cut) & (a <= hi), (b >= cut) & (b <= hi)
        assert index.bridge(left, right) == np.count_nonzero(valid & ((la & rb) | (lb & ra)))
    for node in range(n):
        for side in (0, 1):
            width = lengths[node]/3
            dx, dy = (x, y) if side == 0 else (lengths[node]-x, lengths[node]-y)
            expected = np.count_nonzero(valid & (((u == node) & (dx <= width)) | ((v == node) & (dy <= width))))
            assert index.endpoint(node, side, width) == expected


@pytest.mark.parametrize('expected', [0., 18.5, -21.])
@pytest.mark.parametrize('weighted', [False, True])
def test_moments_retain_empirical_and_model_uncertainty(expected, weighted):
    rng = np.random.default_rng(521)
    n = 10001
    group = rng.integers(0, 73, n)
    coefficient = rng.normal(size=73)
    coefficient[::7] = 0.
    weights = rng.uniform(.001, 1., n) if weighted else np.ones(n)
    w = np.bincount(group, weights=weights, minlength=73)
    w2 = np.bincount(group, weights=weights**2, minlength=73)
    for model_variance in (0., 1e6):
        reference = cluster_stat(weights*coefficient[group], np.arange(n), weights, expected, model_variance)
        actual = moment_stat(w, w2, coefficient, float(weights.sum()), float(np.sum(weights**2)), n,
                             expected, model_variance)
        close(actual, reference)


@pytest.mark.parametrize('case', ['ordinary', 'weighted', 'missing', 'unequal', 'repeated'])
def test_full_audits_and_support_counts_match(case):
    data, lengths = simulate(seed=73, n=12, depth=100, dropout=(3,) if case == 'missing' else (),
                             unequal=case == 'unequal')
    if case == 'weighted':
        data['weight'] = np.random.default_rng(55).uniform(.01, 1., len(data['u']))
    if case == 'repeated':
        data['read_id'] //= 4
        data['weight'] *= .25
    reference = RegionalModel(data, lengths, CONFIG['model'])
    trial = MomentModel(data, lengths, CONFIG['model'])
    before = np.arange(12, dtype=np.int32), np.ones(12, dtype=np.int8)
    pools = [data, {k: v[::4] for k, v in data.items()}]
    for pool in pools:
        a, b = reference.view(pool), trial.view(pool)
        if case == 'repeated' and pool is data:
            assert not b['_compressed']
        for lo, hi in [(0, 2), (3, 3), (2, 7), (7, 11), (0, 11)]:
            after = base.reverse(*before, lo, hi)
            expected = reference.compare(a, before, after)
            actual = trial.compare(b, before, after)
            close(actual, expected)
            assert acceptance_reasons(actual, CONFIG['decision']) == acceptance_reasons(expected, CONFIG['decision'])


@pytest.mark.parametrize('model_type', [MomentModel, HistogramModel])
def test_validation_contacts_in_unobserved_training_bins_are_retained_globally(model_type):
    training, lengths = simulate(seed=101, n=12, depth=60, dropout=(3, 8))
    validation, _ = simulate(seed=103, n=12, depth=60)
    before = np.arange(12, dtype=np.int32), np.ones(12, dtype=np.int8)
    after = base.reverse(*before, 2, 8)
    reference = RegionalModel(training, lengths, CONFIG['model'])
    trial = model_type(training, lengths, CONFIG['model'])
    close(trial.compare(trial.view(validation), before, after),
          reference.compare(reference.view(validation), before, after))


@pytest.mark.parametrize('seed', [61, 83, 109])
@pytest.mark.parametrize('corrupt', [False, True])
def test_complete_search_preserves_order_signs_and_candidate_decisions(seed, corrupt):
    pools = [simulate(seed=seed+i, n=12, depth=320, jitter=False)[0] for i in range(3)]
    lengths = np.full(12, 1000000, dtype=np.int64)
    initial = np.arange(12, dtype=np.int32), np.ones(12, dtype=np.int8)
    if corrupt:
        initial = base.reverse(*initial, 2, 5)
    results = []
    for model_type in (RegionalModel, MomentModel, HistogramModel):
        model = model_type(pools[0], lengths, CONFIG['model'])
        views = [model.view(p) for p in pools]
        result, audit = search(model, views[0], views[1], initial, CONFIG['search'], CONFIG['decision'], confirmation=views[2])
        results.append((result, audit))
    for result, audit in results[1:]:
        np.testing.assert_array_equal(result[0], results[0][0][0])
        np.testing.assert_array_equal(result[1], results[0][0][1])
        assert fingerprint(audit) == fingerprint(results[0][1])
    for _, audit in results[1:]:
        close(audit, results[0][1])


@pytest.mark.parametrize('case', ['ordinary', 'missing', 'unequal', 'weighted', 'repeated'])
def test_histogram_fit_and_raw_endpoint_windows_match(case):
    data, lengths = simulate(seed=313, n=16, depth=200, dropout=(3, 7) if case == 'missing' else (),
                             unequal=case == 'unequal')
    if case == 'weighted':
        data['weight'] = np.random.default_rng(413).uniform(.01, 1., len(data['u']))
    if case == 'repeated':
        data['read_id'] //= 3
    reference = RegionalModel(data, lengths, CONFIG['model'])
    trial = HistogramModel(data, lengths, CONFIG['model'])
    assert trial.histogram_fit == (case not in ('weighted', 'repeated'))
    for key in ('f', 'logf', 'counts', 'ca', 'cb', 'bias', 'exposure', 'windows', 'graph', 'endpoint_training_counts'):
        np.testing.assert_array_equal(getattr(trial, key), getattr(reference, key), err_msg=key)
    np.testing.assert_array_equal(trial.shape.source_windows, reference.shape.source_windows)
    for key in ('training_molecules', 'training_mass', 'mean_pair_weight', 'unobservable'):
        assert getattr(trial, key) == getattr(reference, key)
    before = np.arange(16, dtype=np.int32), np.ones(16, dtype=np.int8)
    after = base.reverse(*before, 3, 9)
    assert trial.score(after) == reference.score(after)
    close(trial.compare(trial.view(data), before, after), reference.compare(reference.view(data), before, after))


@pytest.mark.parametrize('short_units', [False, True])
def test_empty_validation_and_neutral_single_bin_shapes(short_units):
    data, lengths = simulate(seed=997, n=12, depth=80)
    if short_units:
        lengths[:] = 100000
        data['x'] = np.floor(data['x']/10)+.5
        data['y'] = np.floor(data['y']/10)+.5
    reference = RegionalModel(data, lengths, CONFIG['model'])
    trial = HistogramModel(data, lengths, CONFIG['model'])
    before = np.arange(12, dtype=np.int32), np.ones(12, dtype=np.int8)
    for pool in (data, {k: v[:0] for k, v in data.items()}):
        rv, tv = reference.view(pool), trial.view(pool)
        for lo, hi in [(0, 0), (2, 7), (0, 11)]:
            after = base.reverse(*before, lo, hi)
            expected = reference.compare(rv, before, after)
            actual = trial.compare(tv, before, after)
            close(actual, expected)
            assert acceptance_reasons(actual, CONFIG['decision']) == acceptance_reasons(expected, CONFIG['decision'])


@pytest.mark.parametrize('training_repeated', [False, True])
@pytest.mark.parametrize('validation_repeated', [False, True])
def test_mixed_multiplicity_pools_preserve_full_diagnostics(training_repeated, validation_repeated):
    pools = [simulate(seed=701+i, n=8, depth=80)[0] for i in range(3)]
    lengths = np.full(8, 1000000, dtype=np.int64)
    for pool, repeated in zip(pools, (training_repeated, validation_repeated, False)):
        if repeated:
            pool['read_id'] //= 4
            pool['weight'] *= .25
    pools[2]['weight'] = np.random.default_rng(733).uniform(.01, 1., len(pools[2]['u']))
    reference = RegionalModel(pools[0], lengths, CONFIG['model'])
    trial = HistogramModel(pools[0], lengths, CONFIG['model'])
    assert trial.histogram_fit == (not training_repeated)
    before = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    after = base.reverse(*before, 2, 5)
    for pool, repeated in zip(pools, (training_repeated, validation_repeated, False)):
        view = trial.view(pool)
        assert view['_compressed'] == (not repeated)
        actual = trial.compare(view, before, after)
        expected = reference.compare(reference.view(pool), before, after)
        close(actual, expected)
        assert acceptance_reasons(actual, CONFIG['decision']) == acceptance_reasons(expected, CONFIG['decision'])


def test_large_grid_uses_reference_fit_and_molecule_statistics():
    data, _ = simulate(seed=839, n=2, depth=20)
    lengths = np.array([128000000, 128250000], dtype=np.int64)  # 1025 bins
    for node, point in (('u', 'x'), ('v', 'y')):
        data[point] = np.floor(data[point]*lengths[data[node]]/1000000)+.5
    reference = RegionalModel(data, lengths, CONFIG['model'])
    trial = HistogramModel(data, lengths, CONFIG['model'])
    view = trial.view(data)
    assert not trial.histogram_fit and not view['_compressed']
    before = np.arange(2, dtype=np.int32), np.ones(2, dtype=np.int8)
    after = base.reverse(*before, 0, 0)
    close(trial.compare(view, before, after), reference.compare(reference.view(data), before, after))


@pytest.mark.parametrize('local', [False, True])
def test_failed_global_gate_still_has_complete_distance_diagnostic(local):
    data, lengths = simulate(seed=911, n=12, depth=100)
    model = HistogramModel(data, lengths, CONFIG['model'])
    reference = RegionalModel(data, lengths, CONFIG['model'])
    before = np.arange(12, dtype=np.int32), np.ones(12, dtype=np.int8)
    after = base.reverse(*before, 2, 5)
    actual = model.compare(model.view(data), before, after, local=local)
    assert min(actual['z'], actual['conditional_shape']['z']) < CONFIG['decision']['minimum_global_z']
    assert 'broad_distance' in actual and 'broad_distance_not_run' not in actual
    close(actual, reference.compare(reference.view(data), before, after, local=local))


def test_scaffolding_adapter_uses_histograms_and_preserves_full_search():
    from cphasing.algorithms.inversion.acceptance import JOINT_BRIDGE_POLICY
    from cphasing.algorithms.inversion.contacts import POOLS
    from cphasing.algorithms.inversion.runner import refine_layout

    pools = {pool: conflicted(seed=937+i, n=8, depth=80)[0] for i, pool in enumerate(POOLS)}
    lengths = np.full(8, 1000000, dtype=np.int64)
    initial = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    reference = RegionalModel(pools['training'], lengths, CONFIG['model'])
    views = {pool: reference.view(data) for pool, data in pools.items()}
    expected, audit = search(reference, views['training'], views['validation'], initial,
                             CONFIG['search'], CONFIG['decision'], confirmation=views['confirmation'])
    actual, record = refine_layout(pools, lengths, CONFIG)
    np.testing.assert_array_equal(actual[0], expected[0])
    np.testing.assert_array_equal(actual[1], expected[1])
    assert record['performance_counters']['histogram_fits'] == 1
    assert record['performance_counters']['moment_views'] == 3
    diagnostics = dict(record['model'])
    assert diagnostics.pop('local_bridge_policy') == JOINT_BRIDGE_POLICY
    close(diagnostics, reference.diagnostics)

    def original_evidence(value):
        if isinstance(value, dict):
            if 'bridge_policy' in value:
                assert value['bridge_policy'] == JOINT_BRIDGE_POLICY
            return {k: original_evidence(v) for k, v in value.items()
                    if k not in ('bridge_policy', 'source_cell_abundance', 'joint_bridge_shape')}
        if isinstance(value, list):
            return [original_evidence(v) for v in value]
        return value

    # This fixture retains its original decisions and every original score;
    # the added bridge evidence is checked independently in test_joint_bridge_model.
    close(original_evidence(record['search']), audit)
