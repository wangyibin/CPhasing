"""Bitwise scores and decision equivalence for the optional native path."""
from types import SimpleNamespace
import subprocess
import sys

import numpy as np
import pytest

from cphasing.algorithms.inversion import fast_model, joint_search, kernels, native, runner
from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.config import settings_for
from .test_prototype import MODEL, simulated


native_only = pytest.mark.skipif(native._native is None, reason='Optional C extension is not built')


def normalized(value):
    if isinstance(value, dict):
        return {k: normalized(v) for k, v in value.items()
                if k not in ('seconds', 'inversion_kernel', 'performance_counters')
                and not k.endswith('_seconds')}
    if isinstance(value, list):
        return [normalized(v) for v in value]
    return value


@native_only
@pytest.mark.parametrize('dropout', [(), (2, 5)])
def test_native_scores_match_numpy_bitwise(dropout):
    data, lengths = simulated(seed=1973, depth=15, dropout=dropout)
    rng = np.random.default_rng(42)
    data['weight'] = rng.uniform(.01, 3., len(data['weight']))
    model = fast_model.FastBlockModel(data, lengths, MODEL)
    scorer = native.NativeKernel(model)
    for _ in range(3):
        initial = rng.permutation(model.n).astype(np.int32), rng.choice([-1, 1], model.n).astype(np.int8)
        old = kernels.cell_contributions(model.positions(initial), model.ca, model.cb,
            model.counts, model.exposure, model.f, model.logf, model.step)
        preserved = old.copy()
        for a in range(model.n):
            for b in range(a, model.n):
                newp = model.positions(base.reverse(*initial, a, b))
                expected = kernels.inversion_score(old, newp, model.ca, model.cb, model.owners,
                    model.counts, model.exposure, model.f, model.logf, model.step,
                    initial[0], a, b, model.incident_offsets, model.incident)
                actual = scorer.score(old, newp, initial[0], a, b)
                assert np.float64(actual[0]).tobytes() == np.float64(expected[0]).tobytes()
                assert actual[1] == expected[1]
        np.testing.assert_array_equal(old, preserved)


@native_only
@pytest.mark.parametrize('order', ['triangular', 'missing_cell', 'shuffled'])
def test_large_cell_tables_preserve_numpy_sum_order(order):
    rng = np.random.default_rng(71)
    units = np.arange(20, dtype=np.int32)
    owners = np.repeat(units, 3)
    ca, cb = np.triu_indices(len(owners), 1)
    cells = np.flatnonzero(owners[ca] != owners[cb])
    if order == 'missing_cell':
        cells = np.delete(cells, len(cells) // 2)
    elif order == 'shuffled':
        cells = rng.permutation(cells)
    ca, cb = ca[cells].astype(np.int32), cb[cells].astype(np.int32)
    left, right = owners[ca], owners[cb]
    counts, exposure = rng.random(len(cells)), rng.random(len(cells))
    positions = rng.integers(0, 1200, len(owners)).astype(float) + .5
    f = np.linspace(3., .01, 127)
    logf = np.log(f)
    old = rng.normal(size=len(cells)) * np.exp2(rng.integers(-30, 31, len(cells)))
    updated = kernels.cell_contributions(positions, ca, cb, counts, exposure, f, logf, 7.)
    context = native._native.prepare(ca, cb, left, right, counts, exposure, f, logf,
                                     7., len(units), len(owners))
    for mask in (units < 9, units % 2, np.isin(units, [0, 8, 19])):
        inside = mask.astype(np.uint8)
        crossing = inside[left] != inside[right]
        expected = np.cumsum(np.where(crossing, updated, old))[-1]
        score, changed = native._native.score(context, inside, old, positions)
        assert np.float64(score).tobytes() == expected.tobytes()
        assert changed == np.count_nonzero(crossing)
    old.fill(-0.)
    score, changed = native._native.score(context, np.zeros(len(units), np.uint8), old, positions)
    assert changed == 0 and score == 0. and np.signbit(score)


@native_only
def test_empty_native_model_and_buffer_validation():
    i = np.empty(0, dtype=np.int32)
    f = np.empty(0)
    model = SimpleNamespace(n=2, ca=i, cb=i, owners=i, counts=f, exposure=f,
                            f=np.ones(2), logf=np.zeros(2), step=5000.)
    scorer = native.NativeKernel(model)
    assert scorer.score(f, f, np.arange(2, dtype=np.int32), 0, 0) == (0., 0)
    for invalid in (np.ones(1), np.empty(0, dtype=np.int32), np.empty((0, 1))):
        with pytest.raises(ValueError, match='buffers'):
            native._native.score(scorer.context, scorer.inside, invalid, f)
    with pytest.raises(ValueError, match='out of bounds'):
        native._native.prepare(*([np.array([2], dtype=np.int32)] * 4),
                               *([np.ones(1)] * 4), 1., 2, 2)


def test_compact_identity_preserves_canonical_key():
    rng = np.random.default_rng(91)
    for n in (0, 1, 2, 8, 39, 348):
        for _ in range(100):
            layout = rng.permutation(n).astype(np.int32), rng.choice([-1, 1], n).astype(np.int8)
            compact = joint_search.compact_key(layout)
            assert tuple(np.frombuffer(compact, dtype=np.int32)) == joint_search.key(layout)
            if n:
                assert compact == joint_search.compact_key(base.reverse(*layout, 0, n-1))


def reference_graph_scores(layout, graph):
    n = len(layout[0])
    intervals = [(a, b) for a in range(n) for b in range(a, n) if (a, b) != (0, n-1)]
    a, b = np.array(intervals, dtype=np.int64).reshape(-1, 2).T
    scores = [joint_search.graph_score(base.reverse(*layout, int(x), int(y)), graph) for x, y in intervals]
    return a, b, np.array(scores)


@pytest.mark.parametrize('n', [0, 1, 2, 8, 39, 128])
def test_batched_graph_scores_preserve_reduction_order(n):
    rng = np.random.default_rng(n)
    layout = rng.permutation(n).astype(np.int32), rng.choice([-1, 1], n).astype(np.int8)
    graph = rng.normal(size=(2*n, 2*n)) * 10.**rng.integers(-9, 10, size=(2*n, 2*n))
    for actual, expected in zip(joint_search.reversal_graph_scores(layout, graph, batch=7),
                                reference_graph_scores(layout, graph)):
        np.testing.assert_array_equal(actual, expected)


@pytest.mark.parametrize('tied', [False, True])
def test_proposals_and_feasibility_visits_match_reference(monkeypatch, tied):
    rng = np.random.default_rng(81)
    n = 13
    layout = rng.permutation(n).astype(np.int32), rng.choice([-1, 1], n).astype(np.int8)
    graph = np.zeros((2*n, 2*n)) if tied else rng.normal(size=(2*n, 2*n))
    def run():
        seen = []
        def feasible(candidate):
            seen.append(joint_search.key(candidate))
            return bool(candidate[1][3] > 0)
        value, count = joint_search.proposals(layout, graph, 48, feasible, complete_scan=True)
        return [(joint_search.key(l), step) for l, step in value], count, seen
    actual = run()
    monkeypatch.setattr(joint_search, 'compact_key', joint_search.key)
    monkeypatch.setattr(joint_search, 'reversal_graph_scores', reference_graph_scores)
    assert actual == run()


@native_only
def test_native_and_fallback_full_audits_match(monkeypatch):
    pools = {name: simulated(seed=83+i, depth=1280)[0]
             for i, name in enumerate(('training', 'validation', 'confirmation'))}
    lengths = np.full(8, 1000000, dtype=np.int64)
    config = settings_for(32)
    initial = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    corrupt = base.reverse(*initial, 2, 4)
    ranks = np.argsort(corrupt[0])
    changed = {}
    for pool, data in pools.items():
        changed[pool] = {k: v.copy() for k, v in data.items()}
        for node, point in (('u', 'x'), ('v', 'y')):
            ids = data[node]
            changed[pool][node] = ranks[ids].astype(np.int32)
            changed[pool][point] = np.where(corrupt[1][ids] > 0, data[point], lengths[ids]-data[point])
    actual = [runner.refine_layout(p, lengths, config) for p in (pools, changed)]
    monkeypatch.setattr(native, '_native', None)
    monkeypatch.setattr(joint_search, 'compact_key', joint_search.key)
    monkeypatch.setattr(joint_search, 'reversal_graph_scores', reference_graph_scores)
    expected = [runner.refine_layout(p, lengths, config) for p in (pools, changed)]
    assert expected[0][1]['status'] == 'unchanged' and expected[1][1]['status'] == 'changed'
    for (old_layout, old), (new_layout, new) in zip(expected, actual):
        np.testing.assert_array_equal(old_layout[0], new_layout[0])
        np.testing.assert_array_equal(old_layout[1], new_layout[1])
        assert normalized(old) == normalized(new)
        assert old['inversion_kernel'] == kernels.BACKEND
        expected_kernel = 'native' if native.BACKEND == 'numpy' else native.BACKEND
        assert new['inversion_kernel'] == expected_kernel


def test_missing_extension_import_uses_fallback():
    script = '''
import sys
from importlib.abc import MetaPathFinder
class MissingNative(MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == 'cphasing.algorithms.inversion._native':
            raise ImportError('Simulated missing optional extension')
sys.meta_path.insert(0, MissingNative())
from cphasing.algorithms.inversion.native import _native, inversion_backend, BACKEND
assert _native is None
assert inversion_backend() == BACKEND
'''
    subprocess.run([sys.executable, '-c', script], check=True, capture_output=True, text=True)


def test_numba_selection_is_preserved(monkeypatch):
    monkeypatch.setattr(native, 'BACKEND', 'numba')
    assert native.inversion_backend() == 'numba'
