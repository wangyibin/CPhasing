"""Complement local bridge shape with abundance on fixed source cells.

Keep each original conditional bridge diagnostic. A weak bridge may borrow
abundance evidence only with positive conditional shape on the union of all new
bridges. Both statistics include observable zero-count cells; the conditional
statistic also retains each contig pair's outside category. Regions are selected
in the proposed layout, then held fixed under both hypotheses and across pools.
"""
import numpy as np

from .acceptance import JOINT_BRIDGE_POLICY
from .contact_model import cluster_stat
from .histogram_model import HistogramModel


def bridge_cells(model, after, definition):
    cut, lo, hi = (definition[k] for k in ('cut_bp', 'left_bp', 'right_bp'))
    positions = model.positions(after)
    a, b = positions[model.ca], positions[model.cb]
    la, lb = (a >= lo) & (a < cut), (b >= lo) & (b < cut)
    ra, rb = (a >= cut) & (a <= hi), (b >= cut) & (b <= hi)
    return np.flatnonzero((la & rb) | (lb & ra))


def source_cell_abundance(model, view, before, after, definition):
    """Complete abundance likelihood on identical cells, including its penalty."""
    cells = bridge_cells(model, after, definition)
    old, new = model.profile(before), model.profile(after)
    delta = new[2][cells] - old[2][cells]
    expected = model.exposure[cells] * (new[1][cells] - old[1][cells]) * view['scale']
    variance = (model.exposure[cells] * np.maximum(old[1][cells], new[1][cells])
                * delta**2 * view['scale'] * model.mean_pair_weight)
    if view.get('_compressed'):
        result = model.summarize(view, view['_w'][cells], view['_w2'][cells], delta,
                                 float(expected.sum()), float(variance.sum()))
    else:
        selected = np.isin(view['_cell_id'], cells)
        values = np.zeros(len(view['data']['weight']))
        positions = np.searchsorted(cells, view['_cell_id'][selected])
        values[selected] = view['data']['weight'][selected] * delta[positions]
        result = cluster_stat(values, view['inverse'], view['mass'],
                              float(expected.sum()), float(variance.sum()))
    result.update(supporting_molecules=definition['bridge']['supporting_molecules'],
                  cells=int(len(cells)), expected_difference=float(expected.sum()),
                  objective='fixed_source_cell_abundance_including_observable_zeros')
    return result


def joint_bridge_stats(model, view, before, after, definitions):
    """One molecule statistic on the cell union, never a sum of correlated Zs."""
    selected = np.zeros(len(model.ca), dtype=bool)
    for definition in definitions:
        selected[bridge_cells(model, after, definition)] = True
    cells = np.flatnonzero(selected)
    _, values, variance = model.prepare(view, before, after)
    indexes = None if view.get('_compressed') else np.flatnonzero(np.isin(view['_cell_id'], cells))
    result = model.stat(view, values, variance, indexes, cells, before, after)
    result.update(cells=int(len(cells)), bridges=len(definitions),
                  objective='complete_conditional_partition_union_of_new_bridges')
    return result


class JointBridgeModel(HistogramModel):
    def __init__(self, data, lengths, settings):
        super().__init__(data, lengths, settings)
        self.diagnostics['local_bridge_policy'] = JOINT_BRIDGE_POLICY

    def compare(self, view, before, after, local=True):
        result = super().compare(view, before, after, local)
        result['bridge_policy'] = JOINT_BRIDGE_POLICY
        if local:
            contexts = result.get('block_contexts', [])
            for definition in contexts:
                definition['source_cell_abundance'] = source_cell_abundance(
                    self, view, before, after, definition)
            result['joint_bridge_shape'] = joint_bridge_stats(self, view, before, after, contexts)
        return result
