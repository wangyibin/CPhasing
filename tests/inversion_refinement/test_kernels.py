"""Exercise the NumPy fallback even on hosts that have optional Numba."""
import numpy as np

from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion import kernels
from cphasing.algorithms.inversion.contact_model import ContactModel, endpoint_graph
from cphasing.algorithms.inversion.conditional_model import ConditionalModel, conditional_graph
from cphasing.algorithms.inversion.config import settings_for
from cphasing.algorithms.inversion.fast_model import FastBlockModel
from cphasing.algorithms.inversion.runner import refine_layout
from .test_prototype import simulated, MODEL


def test_numpy_full_and_incremental_scores_match_accelerated_reference():
    data, lengths = simulated(seed=731, depth=20)
    model = FastBlockModel(data, lengths, MODEL)
    initial = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    old = kernels.cell_contributions(model.positions(initial), model.ca, model.cb,
                                     model.counts, model.exposure, model.f, model.logf, model.step)
    preserved = old.copy()
    scratch = np.full(len(old), np.nan)
    cell_owners = model.owners[model.ca], model.owners[model.cb]
    for a in range(8):
        for b in range(a, 8):
            after = base.reverse(*initial, a, b)
            p = model.positions(after)
            expected = model.score(after)
            actual = kernels.score_positions(p, model.ca, model.cb, model.counts,
                                             model.exposure, model.f, model.logf, model.step)
            assert actual == expected
            score, expected_updated = kernels.inversion_score(old, p, model.ca, model.cb, model.owners,
                model.counts, model.exposure, model.f, model.logf, model.step,
                initial[0], a, b, model.incident_offsets, model.incident)
            assert score == expected
            reused, updated = kernels.inversion_score(old, p, model.ca, model.cb, model.owners,
                model.counts, model.exposure, model.f, model.logf, model.step,
                initial[0], a, b, model.incident_offsets, model.incident,
                cell_owners=cell_owners, scratch=scratch)
            assert reused == expected
            assert updated == expected_updated
            np.testing.assert_array_equal(old, preserved)


def test_numpy_endpoint_graphs_match_reference():
    data, lengths = simulated(seed=739, depth=20, dropout=(3,))
    model = ContactModel(data, lengths, MODEL)
    args = (model.n, model.owners, model.centers, model.lengths, model.ca, model.cb,
            model.counts, model.exposure, model.windows, model.f, model.logf, model.step, model.background)
    np.testing.assert_allclose(kernels.endpoint_graph(*args), endpoint_graph(*args), rtol=1e-12, atol=1e-10)
    args = (model.n, model.owners, model.centers, model.lengths, model.ca, model.cb,
            model.counts, model.exposure, model.f, model.logf, model.step)
    np.testing.assert_allclose(kernels.conditional_graph(*args), conditional_graph(*args), rtol=1e-12, atol=1e-10)


def test_numpy_conditional_score_matches_reference():
    data, lengths = simulated(seed=743, depth=20)
    model = ConditionalModel(data, lengths, MODEL)
    initial = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    for a, b in [(0, 2), (2, 5), (5, 7)]:
        after = base.reverse(*initial, a, b)
        result = kernels.conditional_score(model.positions(after), model.ca, model.cb,
            model.counts, model.exposure, model.pair_ids, model.pair_counts, model.f, model.logf, model.step)
        np.testing.assert_allclose(result, model.score(after), rtol=1e-12, atol=1e-10)


def test_production_adapter_retains_normal_and_repairs_injected_layout():
    # Independent pools; the adapter sees coordinates in the corrupted tour's
    # local signed units, exactly as the raw-contact reader supplies them.
    pools = {name: simulated(seed=83 + i, depth=1280)[0]
             for i, name in enumerate(("training", "validation", "confirmation"))}
    lengths = np.full(8, 1000000, dtype=np.int64)
    config = settings_for(32)
    initial = np.arange(8, dtype=np.int32), np.ones(8, dtype=np.int8)
    normal, audit = refine_layout(pools, lengths, config)
    assert audit["status"] == "unchanged"
    np.testing.assert_array_equal(normal[0], initial[0])
    np.testing.assert_array_equal(normal[1], initial[1])
    corrupt = base.reverse(*initial, 2, 4)
    ranks = np.argsort(corrupt[0])
    changed = {}
    for pool, data in pools.items():
        changed[pool] = {key: value.copy() for key, value in data.items()}
        for node, point in (("u", "x"), ("v", "y")):
            ids = data[node]
            changed[pool][node] = ranks[ids].astype(np.int32)
            changed[pool][point] = np.where(corrupt[1][ids] > 0, data[point], lengths[ids] - data[point])
    result, audit = refine_layout(changed, lengths, config)
    assert audit["status"] == "changed"
    np.testing.assert_array_equal(corrupt[0][result[0]], initial[0])
    np.testing.assert_array_equal(corrupt[1][corrupt[0]] * result[1], initial[1])
