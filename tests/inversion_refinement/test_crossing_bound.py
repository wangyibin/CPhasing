"""Check the screening bound against independent ordered scores and stable ranks."""
import numpy as np
import pytest

from cphasing.algorithms.inversion import kernels, layout, native
from cphasing.algorithms.inversion.config import settings_for
from cphasing.algorithms.inversion.histogram_model import HistogramModel
from cphasing.algorithms.inversion.joint_search import align, initial_join_table
from cphasing.algorithms.inversion.scan_bounds import ScanBounds, ranked_candidates
from inversion_refinement.histogram_fixtures import simulate


pytestmark = pytest.mark.skipif(not native.scan_available() or not hasattr(native._native, 'crossing_bound'),
                                reason='Optional crossing-bound extension is unavailable')


def make_model(seed, weighted=False, resolution=500000):
    data, lengths = simulate(seed=seed, n=25, depth=28., unequal=True, jitter=True, dropout=(4, 13))
    if weighted:
        data['weight'] = np.random.default_rng(seed).uniform(.01, 4., len(data['weight']))
    settings = settings_for(121)['model']
    settings['resolution_bp'] = resolution
    return HistogramModel(data, lengths, settings)


@pytest.mark.parametrize('seed,weighted,tied', [(23, False, False), (51, True, False), (73, False, True)])
def test_crossing_bounds_dominate_every_score_and_preserve_ranks(seed, weighted, tied):
    model = make_model(seed, weighted)
    if tied:
        model.f.fill(1.)
        model.logf.fill(0.)
    rng = np.random.default_rng(seed)
    initial = np.arange(model.n, dtype=np.int32), np.ones(model.n, np.int8)
    state = rng.permutation(model.n).astype(np.int32), rng.choice([-1, 1], model.n).astype(np.int8)
    bounds = ScanBounds(model, state, initial_join_table(initial), 0. if tied else 3.75)
    assert bounds.valid and bounds.crossing_bound is not None
    rows, expected = [], []
    for a, b in zip(bounds.aa.tolist(), bounds.bb.tolist()):
        candidate = align(layout.reverse(*state, a, b), initial, model.lengths)
        exact = kernels.score_positions(model.positions(candidate), model.ca, model.cb,
                                        model.counts, model.exposure, model.f, model.logf, model.step)
        upper = bounds.crossing_bound(bounds.context, a, b)
        assert exact <= upper <= exact + 4*bounds.margin
        ticket = bounds.ticket(candidate, a, b)
        rows.append((candidate, (a, b), ticket))
        expected.append(((a, b), exact-ticket.cost))
    expected.sort(key=lambda item: -item[1])
    threshold = np.nextafter(expected[len(expected)//2][1], -np.inf)
    assert [(interval, value) for _, interval, value in ranked_candidates(rows, threshold)] == [
        item for item in expected if item[1] > threshold]
    assert [(interval, value) for _, interval, value in ranked_candidates(rows)] == expected


def test_a_candidate_can_be_ruled_out_without_an_exact_score():
    model = make_model(23)
    state = np.arange(model.n, dtype=np.int32), np.ones(model.n, np.int8)
    bounds = ScanBounds(model, state, initial_join_table(state), 0.)
    assert bounds.valid and bounds.crossing_bound is not None
    for a, b in zip(bounds.aa.tolist(), bounds.bb.tolist()):
        tight = bounds.crossing_bound(bounds.context, a, b)
        cutoff = (tight + bounds.upper[a,b]) / 2
        if tight < cutoff < bounds.upper[a,b]:
            candidate = layout.reverse(*state, a, b)
            ticket = bounds.ticket(candidate, a, b)
            assert list(ranked_candidates([(candidate, (a, b), ticket)], cutoff)) == []
            assert ticket.value is None and model.counters['bounded_exact_evaluations'] == 0
            return
    pytest.fail('Fixture did not distinguish the coarse and crossing bounds')


def test_unordered_tables_and_legacy_extension_keep_the_existing_refinement(monkeypatch):
    model = make_model(27)
    state = np.arange(model.n, dtype=np.int32), np.ones(model.n, np.int8)
    joins = initial_join_table(state)
    for key in ('ca', 'cb', 'counts', 'exposure'):
        setattr(model, key, getattr(model, key)[::-1].copy())
    bounds = ScanBounds(model, state, joins, 0.)
    assert bounds.valid and bounds.crossing_bound is None
    dense = ScanBounds(make_model(27, resolution=250000), state, joins, 0.)
    assert dense.valid and dense.crossing_bound is None
    monkeypatch.delattr(native._native, 'prepare_crossings')
    fresh = ScanBounds(make_model(27), state, joins, 0.)
    assert fresh.valid and fresh.crossing_bound is None


def test_grid_validation_and_nonfinite_bound_abstention():
    model = make_model(31)
    state = np.arange(model.n, dtype=np.int32), np.ones(model.n, np.int8)
    bounds = ScanBounds(model, state, initial_join_table(state), 0.)
    assert bounds.crossing_bound is not None
    for a, b in ((-1, 1), (4, 3), (0, model.n)):
        with pytest.raises(ValueError, match='out of bounds'):
            bounds.crossing_bound(bounds.context, a, b)
    grid = [np.arange(model.n+1, dtype=np.int32), np.arange(model.n, dtype=float),
            np.zeros(model.n**2), np.ones(model.n**2)]
    args = (bounds.count, bounds.old, bounds.moment, bounds.bias, bounds.bias_pos,
            bounds.low, bounds.high, bounds.starts, bounds.ends, model.f, model.logf,
            model.step, model.n, 1.e308, 1.e308, bounds.gamma_cell, bounds.gamma_bias)
    ctx = native._native.prepare_bounds(*args)
    with pytest.raises(ValueError, match='Unprepared'):
        native._native.crossing_bound(ctx, 0, model.n-1)
    for column, value in ((0, grid[0][1:]), (0, grid[0][::-1].copy()),
                          (1, np.full(model.n, np.nan)), (2, grid[2][:-1]),
                          (3, np.full(model.n**2, -1.))):
        wrong = grid.copy()
        wrong[column] = value
        with pytest.raises(ValueError):
            native._native.prepare_crossings(ctx, *wrong)
    native._native.prepare_crossings(ctx, *grid)
    assert native._native.crossing_bound(ctx, 0, model.n-1) == np.inf
    with pytest.raises(ValueError, match='already'):
        native._native.prepare_crossings(ctx, *grid)
