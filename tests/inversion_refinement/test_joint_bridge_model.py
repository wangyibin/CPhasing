"""Bridge rescue retains global gates, molecule uncertainty, and damage vetoes."""
from copy import deepcopy

import numpy as np
import pytest

from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.acceptance import JOINT_BRIDGE_POLICY, acceptance_reasons
from cphasing.algorithms.inversion.config import settings_for
from cphasing.algorithms.inversion.contact_model import cluster_stat
from cphasing.algorithms.inversion.joint_bridge_model import (
    JointBridgeModel, bridge_cells, joint_bridge_stats,
)
from cphasing.algorithms.inversion.joint_search import key, search
from cphasing.algorithms.inversion.runner import refine_layout
from .histogram_fixtures import simulate


CONFIG = settings_for(32)


def supported_rescue():
    return dict(bridge_policy=JOINT_BRIDGE_POLICY, z=20., conditional_shape={'z':10.},
        broad_distance={'gain':10.}, joint_bridge_shape={'z':1.},
        block_contexts=[dict(endpoints=[0, 2],
            sides=[dict(z=0., supporting_molecules=100) for _ in range(2)],
            bridge=dict(z=-4., supporting_molecules=100),
            source_cell_abundance=dict(z=10., supporting_molecules=100))],
        endpoints=[], junctions=[])


def test_supported_rescue_keeps_original_diagnostics_and_thresholds():
    result = supported_rescue()
    result['conditional_shape']['z'] = 3.772484
    before = deepcopy(result)
    assert acceptance_reasons(result, CONFIG['decision']) == []
    assert result == before
    assert CONFIG['decision']['minimum_global_z'] == 3.9500802337461303
    assert CONFIG['decision']['minimum_shape_z'] == 1.
    del result['bridge_policy']
    assert 'block_context_unresolved_or_damaged' in acceptance_reasons(result, CONFIG['decision'])


@pytest.mark.parametrize('groups', [1, 20, 32, 64])
def test_shape_default_is_independent_of_abundance_comparison_budget(groups):
    decision = settings_for(groups)['decision']
    assert decision['minimum_shape_z'] == 1.
    assert decision['minimum_global_z'] >= 3.9500802337461303
    if groups == 64:
        assert decision['minimum_global_z'] > CONFIG['decision']['minimum_global_z']


@pytest.mark.parametrize('z,accepted', [(-1., False), (.999999, False), (1., True), (2., True), (3.772484, True)])
def test_shape_threshold_boundary_preserves_diagnostics(z, accepted):
    result = supported_rescue()
    result['conditional_shape']['z'] = z
    before = deepcopy(result)
    expected = [] if accepted else ['direction_shape_uncertain']
    assert acceptance_reasons(result, CONFIG['decision']) == expected
    assert result == before


def test_explicit_shape_threshold_and_historical_configs_are_respected():
    result = supported_rescue()
    result['conditional_shape']['z'] = 2.
    strict = dict(CONFIG['decision'], minimum_shape_z=3.9500802337461303)
    legacy = dict(CONFIG['decision'])
    del legacy['minimum_shape_z']
    for decision in (strict, legacy):
        assert acceptance_reasons(result, decision) == ['direction_shape_uncertain']
    assert acceptance_reasons(result, CONFIG['decision']) == []


@pytest.mark.parametrize('abundance', ['global', 'bridge'])
def test_shape_one_does_not_relax_abundance_thresholds(abundance):
    result = supported_rescue()
    result['conditional_shape']['z'] = 1.
    if abundance == 'global':
        result['z'] = 2.
        reason = 'global_gain_uncertain'
    else:
        result['block_contexts'][0]['source_cell_abundance']['z'] = 2.
        reason = 'block_context_unresolved_or_damaged'
    assert acceptance_reasons(result, CONFIG['decision']) == [reason]


@pytest.mark.parametrize('z', [None, -1., 0., float('-inf'), float('inf'), float('nan')])
def test_historical_joint_shape_gate_is_preserved(z):
    result = supported_rescue()
    if z is None:
        del result['joint_bridge_shape']
    else:
        result['joint_bridge_shape']['z'] = z
    decision = dict(CONFIG['decision'])
    del decision['joint_bridge_shape_policy']
    assert 'joint_bridge_shape_not_positive' in acceptance_reasons(result, decision)


@pytest.mark.parametrize('z,accepted', [(None, False), (float('nan'), False),
    (float('-inf'), False), (float('inf'), False), (-3.000001, False),
    (-3., True), (-1.4592, True), (0., True), (.8544, True)])
def test_joint_damage_veto_boundary_keeps_diagnostics(z, accepted):
    result = supported_rescue()
    if z is None:
        del result['joint_bridge_shape']
    else:
        result['joint_bridge_shape']['z'] = z
    before = deepcopy(result)
    assert CONFIG['decision']['joint_bridge_shape_policy'] == 'damage_veto'
    assert acceptance_reasons(result, CONFIG['decision']) == (
        [] if accepted else ['joint_bridge_shape_damaged_or_unresolved'])
    assert result == before


def test_joint_damage_veto_uses_configured_local_threshold():
    result = supported_rescue()
    result['joint_bridge_shape']['z'] = -2.
    decision = dict(CONFIG['decision'], local_damage_z=1.)
    assert acceptance_reasons(result, decision) == ['joint_bridge_shape_damaged_or_unresolved']


@pytest.mark.parametrize('z', [None, -1., 3.9, float('-inf'), float('inf'), float('nan')])
def test_missing_weak_or_nonfinite_abundance_cannot_replace_bridge(z):
    result = supported_rescue()
    if z is None:
        del result['block_contexts'][0]['source_cell_abundance']
    else:
        result['block_contexts'][0]['source_cell_abundance']['z'] = z
    assert 'block_context_unresolved_or_damaged' in acceptance_reasons(result, CONFIG['decision'])


@pytest.mark.parametrize('failure,reason', [
    ('global', 'global_gain_uncertain'), ('shape', 'direction_shape_uncertain'),
    ('distance', 'broad_contact_distance_worse'), ('unobservable', 'unobservable_orientation'),
    ('flank_damage', 'block_context_unresolved_or_damaged'),
    ('flank_support', 'block_context_unresolved_or_damaged'),
    ('bridge_support', 'block_context_unresolved_or_damaged'),
    ('abundance_support', 'block_context_unresolved_or_damaged'),
    ('endpoint_damage', 'source_endpoint_net_damage'),
    ('junction_damage', 'local_net_damage'), ('junction_support', 'new_join_unresolved'),
])
def test_rescue_never_waives_other_checks(failure, reason):
    result = supported_rescue()
    result['joint_bridge_shape']['z'] = -1.4592
    context = result['block_contexts'][0]
    if failure == 'global':
        result['z'] = 3.
    elif failure == 'shape':
        result['conditional_shape']['z'] = .9
    elif failure == 'distance':
        result['broad_distance']['gain'] = -1.
    elif failure == 'unobservable':
        result['uninformed_orientation_changes'] = [1]
    elif failure == 'flank_damage':
        context['sides'][0]['z'] = -4.
    elif failure == 'flank_support':
        context['sides'][0]['supporting_molecules'] = 2
    elif failure == 'bridge_support':
        context['bridge']['supporting_molecules'] = 2
    elif failure == 'abundance_support':
        context['source_cell_abundance']['supporting_molecules'] = 2
    elif failure == 'endpoint_damage':
        result['endpoints'] = [dict(kind='added', endpoint=0, z=-4., supporting_molecules=100)]
    else:
        result['junctions'] = [dict(kind='added', z=-4. if failure == 'junction_damage' else 0.,
                                   supporting_molecules=2 if failure == 'junction_support' else 100)]
    assert reason in acceptance_reasons(result, CONFIG['decision'])


def test_ordinary_positive_bridge_needs_no_abundance_or_joint_override():
    result = supported_rescue()
    result['block_contexts'][0]['bridge']['z'] = .2
    del result['block_contexts'][0]['source_cell_abundance']
    del result['joint_bridge_shape']
    assert acceptance_reasons(result, CONFIG['decision']) == []


def test_all_new_bridges_must_resolve_and_joint_threshold_is_respected():
    result = supported_rescue()
    other = deepcopy(result['block_contexts'][0])
    other['source_cell_abundance']['z'] = 2.
    result['block_contexts'].append(other)
    assert 'block_context_unresolved_or_damaged' in acceptance_reasons(result, CONFIG['decision'])
    result['block_contexts'].pop()
    decision = dict(CONFIG['decision'], minimum_context_bridge_z=1., joint_bridge_shape_policy='positive')
    assert 'joint_bridge_shape_not_positive' in acceptance_reasons(result, decision)


def evidence_case(mode):
    training, lengths = simulate(seed=42781, n=8, depth=80., jitter=False)
    data, _ = simulate(seed=42782, n=8, depth=10., jitter=False)
    if mode != 'ordinary':
        rng = np.random.default_rng(617)
        for pool in (training, data):
            pool['weight'] = rng.uniform(.02, .5, len(pool['u']))
            if mode == 'repeated':
                pool['read_id'] //= 3
    model = JointBridgeModel(training, lengths, CONFIG['model'])
    truth = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    corrupt = base.reverse(*truth, 2, 5)
    # Deliberately leave one observable source cell empty at each new bridge.
    # Training still defines the same context and gives those cells exposure.
    empty = [bridge_cells(model, truth, d)[0] for d in model.contexts(corrupt, truth)]
    a, b = model.bins(data)
    keep = ~np.isin(model.cell_lookup[a, b], empty)
    data = {name: values[keep] for name, values in data.items()}
    view = model.view(data)
    assert view['_compressed'] == (mode != 'repeated')
    return model, view, corrupt, truth


def raw_molecules(model, data):
    a, b = model.bins(data)
    cells = model.cell_lookup[a, b]
    _, inverse = np.unique(data['read_id'], return_inverse=True)
    mass = np.bincount(inverse, weights=data['weight'])
    return cells, inverse, mass


@pytest.mark.parametrize('mode', ['ordinary', 'weighted', 'repeated'])
def test_source_abundance_matches_direct_molecules_including_empty_cells(mode):
    model, view, before, after = evidence_case(mode)
    result = model.compare(view, before, after)
    old, new = model.profile(before), model.profile(after)
    data = view['data']
    records, inverse, mass = raw_molecules(model, data)
    for definition in result['block_contexts']:
        cells = bridge_cells(model, after, definition)
        selected = np.isin(records, cells)
        assert len(np.unique(records[selected])) < len(cells)
        delta = new[2] - old[2]
        values = np.zeros(len(records))
        values[selected] = data['weight'][selected] * delta[records[selected]]
        expected = float(np.sum(model.exposure[cells] * (new[1][cells] - old[1][cells]) * view['scale']))
        variance = float(np.sum(model.exposure[cells] * np.maximum(old[1][cells], new[1][cells])
                                * delta[cells]**2 * view['scale'] * model.mean_pair_weight))
        direct = cluster_stat(values, inverse, mass, expected, variance)
        actual = definition['source_cell_abundance']
        for name, value in direct.items():
            assert actual[name] == pytest.approx(value, rel=1e-11, abs=1e-9)
        assert actual['expected_difference'] == expected
        assert actual['supporting_molecules'] == definition['bridge']['supporting_molecules']


@pytest.mark.parametrize('mode', ['ordinary', 'weighted', 'repeated'])
def test_joint_union_matches_direct_partition_and_deduplicates_cells(mode):
    model, view, before, after = evidence_case(mode)
    contexts = model.compare(view, before, after)['block_contexts']
    assert len(contexts) == 2
    cells = np.unique(np.concatenate([bridge_cells(model, after, d) for d in contexts]))
    old, new = model.profile(before), model.profile(after)
    pair_ids = model.shape.pair_ids
    pairs = np.unique(pair_ids[cells])
    size = model.n**2
    q0 = np.maximum(1. - np.bincount(pair_ids[cells], weights=old[5][cells], minlength=size), 0.)
    q1 = np.maximum(1. - np.bincount(pair_ids[cells], weights=new[5][cells], minlength=size), 0.)
    full = np.bincount(pair_ids[cells], minlength=size) == model.pair_cell_counts
    q0[full], q1[full] = 0., 0.
    outside = np.log(np.maximum(q1, 1e-300)) - np.log(np.maximum(q0, 1e-300))
    coefficients = np.zeros(len(model.ca))
    selected_pairs = np.isin(pair_ids, pairs)
    coefficients[selected_pairs] = outside[pair_ids[selected_pairs]]
    coefficients[cells] = (new[4] - old[4])[cells]
    data = view['data']
    records, inverse, mass = raw_molecules(model, data)
    values = np.zeros(len(records))
    inter = records >= 0
    values[inter] = data['weight'][inter] * coefficients[records[inter]]
    variance = view['pair_counts'][pair_ids[cells]] * np.maximum(old[5][cells], new[5][cells])
    variance *= (new[4][cells] - old[4][cells])**2 * model.mean_pair_weight
    outside_variance = (view['pair_counts'][pairs] * np.maximum(q0[pairs], q1[pairs])
                        * outside[pairs]**2 * model.mean_pair_weight)
    direct = cluster_stat(values, inverse, mass, 0., float(variance.sum() + outside_variance.sum()))
    actual = joint_bridge_stats(model, view, before, after, contexts)
    duplicated = joint_bridge_stats(model, view, before, after, contexts * 2)
    single = joint_bridge_stats(model, view, before, after, contexts[:1])
    for name, value in direct.items():
        assert actual[name] == pytest.approx(value, rel=1e-11, abs=1e-9)
        assert duplicated[name] == actual[name]
        assert single[name] == contexts[0]['bridge'][name]
    assert actual['cells'] == duplicated['cells'] == len(cells)


def test_global_screen_and_unchanged_layout_do_not_require_bridge_rescue():
    model, view, before, after = evidence_case('ordinary')
    screen = model.compare(view, before, after, local=False)
    assert 'joint_bridge_shape' not in screen
    assert 'block_contexts' not in screen
    unchanged = model.compare(view, after, after)
    assert unchanged['block_contexts'] == []
    assert unchanged['joint_bridge_shape']['cells'] == 0
    assert unchanged['joint_bridge_shape']['gain'] == 0.


@pytest.mark.parametrize('corrupt', [False, True])
def test_three_pool_search_preserves_truth_and_recovers_injected_inversion(corrupt):
    pools = [simulate(seed=61+i, n=8, depth=320., jitter=False)[0] for i in range(3)]
    lengths = np.full(8, 1000000, dtype=np.int64)
    truth = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    initial = base.reverse(*truth, 2, 5) if corrupt else truth
    model = JointBridgeModel(pools[0], lengths, CONFIG['model'])
    views = [model.view(p) for p in pools]
    final, audit = search(model, views[0], views[1], initial, CONFIG['search'],
                          CONFIG['decision'], confirmation=views[2])
    assert key(final) == key(truth)
    if corrupt:
        assert audit['accepted']
        for candidate in audit['accepted']:
            for pool in ('training', 'validation', 'confirmation'):
                evidence = candidate[pool]
                assert evidence['bridge_policy'] == JOINT_BRIDGE_POLICY
                assert 'joint_bridge_shape' in evidence
                assert all('source_cell_abundance' in d for d in evidence['block_contexts'])
                assert acceptance_reasons(evidence, CONFIG['decision']) == []
    else:
        assert not audit['accepted']


def test_production_adapter_uses_joint_bridge_policy():
    pools = {pool: simulate(seed=83+i, n=8, depth=80., jitter=False)[0]
             for i, pool in enumerate(('training', 'validation', 'confirmation'))}
    final, record = refine_layout(pools, np.full(8, 1000000, dtype=np.int64), CONFIG)
    assert record['model']['local_bridge_policy'] == JOINT_BRIDGE_POLICY
    assert record['status'] == 'unchanged'
    np.testing.assert_array_equal(final[0], np.arange(8))
    np.testing.assert_array_equal(final[1], np.ones(8))
