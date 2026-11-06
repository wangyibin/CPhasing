"""Complete molecule diagnostics from sufficient statistics and range counts.

One contact per molecule within a pool is checked, never assumed. Repeated
molecules and very large bin grids use RegionalModel for that pool.
Search proposals, scores, thresholds, and resolution remain unchanged.
"""
from copy import deepcopy
import numpy as np

from . import layout as base
from .block_model import context_bounds
from .fast_model import LRU, layout_key
from .regional_model import RegionalModel, sparse_cluster_stat
from .range_index import RangeIndex


# Bound the dense temporary histograms; larger models retain RegionalModel.
MAX_MOMENT_BINS = 1024


def moment_stat(weights, squares, coefficient, total_mass, total_squared_mass, molecules,
                expected=0., model_variance=0.):
    """The molecule statistic for disjoint cells with constant coefficients.

    For a cell, weights=sum(w) and squares=sum(w*w). With one contact per
    molecule, sum(w*d) and sum(w*w*(d-mean)**2) exactly specify its gain and
    centered variance. Omitted molecules have coefficient zero and still enter
    the variance and sample-size correction. Preserve the model variance floor.
    """
    observed = float(np.sum(weights * coefficient))
    mean = observed / max(total_mass, 1e-12)
    missing = max(0., total_squared_mass-float(squares.sum()))
    variance = float(np.sum(squares * (coefficient-mean)**2)) + missing * mean**2
    se = float(np.sqrt(max(variance*molecules/max(molecules-1, 1), model_variance)))
    gain = observed-expected
    return dict(gain=gain, standard_error=se, z=gain/max(se, 1e-12),
                lower=gain-1.96*se, upper=gain+1.96*se)


class MomentModel(RegionalModel):
    def __init__(self, data, lengths, settings):
        super().__init__(data, lengths, settings)
        self._training_view = None

    def view(self, data):
        n = len(data['read_id'])
        if len(self.owners) > MAX_MOMENT_BINS or len(np.unique(data['read_id'])) != n:
            view = super().view(data)
            view['_compressed'] = False
            self.counters['moment_view_fallbacks'] += 1
        else:
            a, b = self.bins(data)
            nb = len(self.owners)
            keys = np.minimum(a, b).astype(np.int64)*nb + np.maximum(a, b)
            counts = np.bincount(keys, minlength=nb*nb)
            w = np.bincount(keys, weights=data['weight'], minlength=nb*nb)
            w2 = np.bincount(keys, weights=data['weight']**2, minlength=nb*nb)
            observed = np.flatnonzero(counts)
            cells = self.ca.astype(np.int64)*nb+self.cb
            inter = (data['u'] != data['v']) & (self.bias[a] > 0) & (self.bias[b] > 0)
            all_inter = data['u'] != data['v']
            raw = RangeIndex(data, self.lengths, all_inter)
            index = raw if np.array_equal(inter, all_inter) else RangeIndex(data, self.lengths, inter)
            view = dict(data=data, molecules=n, scale=float(data['weight'].sum()/self.training_mass),
                        _compressed=True, _cache_id=self.next_view_id,
                        _mass_total=float(data['weight'].sum()), _mass_squared=float(np.sum(data['weight']**2)),
                        _raw=raw, _index=index, _oa=observed//nb, _ob=observed%nb,
                        _ow=w[observed], _ow2=w2[observed], _w=w[cells], _w2=w2[cells], _counts=counts[cells])
            view['pair_counts'] = np.bincount(self.shape.pair_ids, weights=view['_w'], minlength=self.n*self.n)
            view['_pair_squared'] = np.bincount(self.shape.pair_ids, weights=view['_w2'], minlength=self.n*self.n)
            view['_cache'] = {name: LRU(capacity) for name, capacity in (
                ('moments', 2), ('raw_distance', 4), ('partition', 64), ('endpoint_count', 2*self.n))}
            self.next_view_id += 1
            self.counters['moment_views'] += 1
        if data is self.training_data:
            self._training_view = view
        return view

    def training_view(self):
        if self._training_view is None:
            self._training_view = self.view(self.training_data)
        return self._training_view

    def summarize(self, view, weights, squares, coefficient, expected=0., model_variance=0.):
        return moment_stat(weights, squares, coefficient, view['_mass_total'], view['_mass_squared'],
                           view['molecules'], expected, model_variance)

    def raw_distance(self, view, before, after):
        def calculate():
            data = view['data']
            records = view['_raw'].changed_records(before, after)
            weights = data['weight'][records]
            def distance(layout):
                a = base.positions(*layout, self.lengths, data['u'][records], data['x'][records])
                b = base.positions(*layout, self.lengths, data['v'][records], data['y'][records])
                return np.abs(a-b)
            values = weights*(base.penalty(distance(before))-base.penalty(distance(after)))
            self.counters['raw_distance_records'] += len(records)
            self.counters['raw_distance_records_if_full'] += len(data['u'])
            return sparse_cluster_stat(values, None, weights, view['_mass_total'],
                max(0., view['_mass_squared']-float(np.dot(weights, weights))), view['molecules'], 0.)
        return self.view_cached(view, 'raw_distance', (layout_key(before), layout_key(after)), calculate)

    def prepare(self, view, before, after):
        if not view.get('_compressed'):
            return super().prepare(view, before, after)
        def calculate():
            oldp, oldf, oldlogf, oldz, oldlog, oldprob = self.profile(before)
            newp, newf, newlogf, newz, newlog, newprob = self.profile(after)
            def observed_log(p):
                ix = np.minimum((np.abs(p[view['_oa']]-p[view['_ob']])/self.step).astype(int), len(self.f)-1)
                return self.logf[ix]
            delta = observed_log(newp)-observed_log(oldp)
            conditional = (newlogf-oldlogf)-(newz-oldz)[self.shape.pair_ids]
            variance = view['pair_counts'][self.shape.pair_ids]*np.maximum(oldprob, newprob)*(newlog-oldlog)**2*self.mean_pair_weight
            shape = self.summarize(view, view['_w'], view['_w2'], conditional, model_variance=float(variance.sum()))
            expected = float(np.sum(self.exposure*(newf-oldf)*view['scale']))
            broad_var = float(np.sum(self.exposure*np.maximum(oldf, newf)*(newlogf-oldlogf)**2*view['scale']*self.mean_pair_weight))
            result = self.summarize(view, view['_ow'], view['_ow2'], delta, expected, broad_var)
            result.update(molecules=view['molecules'], expected_difference=expected, conditional_shape=shape,
                          objective='concordant_abundance_and_shape')
            result['broad_distance'] = self.raw_distance(view, before, after)
            self.counters['moment_preparations'] += 1
            return result, conditional, variance
        return self.view_cached(view, 'moments', (layout_key(before), layout_key(after)), calculate)

    def stat(self, view, values, variance, indexes, cells, before=None, after=None):
        if not view.get('_compressed'):
            return super().stat(view, values, variance, indexes, cells, before, after)
        def partition():
            p = self.shape.pair_ids[cells]
            pairs = np.unique(p)
            inside = np.bincount(p, minlength=self.n*self.n)
            full = inside[pairs] == self.pair_cell_counts[pairs]
            w = view['pair_counts'][pairs]-np.bincount(p, weights=view['_w'][cells], minlength=self.n*self.n)[pairs]
            w2 = view['_pair_squared'][pairs]-np.bincount(p, weights=view['_w2'][cells], minlength=self.n*self.n)[pairs]
            w[full], w2[full] = 0., 0.
            return pairs, full, np.maximum(w, 0.), np.maximum(w2, 0.)
        pairs, full, w, w2 = self.view_cached(view, 'partition', np.asarray(cells, dtype=np.int64).tobytes(), partition)
        p = self.shape.pair_ids[cells]
        oldprob, newprob = self.profile(before)[5], self.profile(after)[5]
        q0 = np.maximum(1.-np.bincount(p, weights=oldprob[cells], minlength=self.n*self.n)[pairs], 0.)
        q1 = np.maximum(1.-np.bincount(p, weights=newprob[cells], minlength=self.n*self.n)[pairs], 0.)
        q0[full], q1[full] = 0., 0.
        outside = np.log(np.maximum(q1, 1e-300))-np.log(np.maximum(q0, 1e-300))
        outside_variance = view['pair_counts'][pairs]*np.maximum(q0, q1)*outside**2*self.mean_pair_weight
        result = self.summarize(view, np.r_[view['_w'][cells], w], np.r_[view['_w2'][cells], w2],
                                np.r_[values[cells], outside], model_variance=float(variance[cells].sum()+outside_variance.sum()))
        self.counters['moment_regional_statistics'] += 1
        return result

    def cut_window(self, layout, cut):
        view = self.training_view()
        if not view.get('_compressed'):
            return super().cut_window(layout, cut)
        def calculate():
            p = self.positions(layout)
            a, b = p[self.ca], p[self.cb]
            cross = (a < cut) != (b < cut)
            width = float(2*self.resolution)
            while True:
                keep = cross & (np.abs(a-cut) <= width) & (np.abs(b-cut) <= width)
                if view['_counts'][keep].sum() >= self.endpoint_target_molecules or width >= self.maximum_window:
                    return width
                width = min(width*2, self.maximum_window)
        return self.cached('cut_window', (layout_key(layout), cut), calculate)

    def endpoint(self, view, endpoint):
        if not view.get('_compressed'):
            return super().endpoint(view, endpoint)
        node, side = divmod(endpoint, 2)
        width = self.shape.source_windows[endpoint]
        def cells():
            x = self.centers[self.ca] if side == 0 else self.lengths[node]-self.centers[self.ca]
            y = self.centers[self.cb] if side == 0 else self.lengths[node]-self.centers[self.cb]
            return np.flatnonzero(((self.owners[self.ca] == node) & (x <= width)) |
                                  ((self.owners[self.cb] == node) & (y <= width)))
        selected = self.cached('endpoint_cells', endpoint, cells)
        count = self.view_cached(view, 'endpoint_count', endpoint, lambda: view['_index'].endpoint(node, side, width))
        return None, selected, count, float(width)

    def contexts(self, before, after):
        view = self.training_view()
        if not view.get('_compressed'):
            return super().contexts(before, after)
        key = (tuple(before[0]), tuple(before[1]), tuple(after[0]), tuple(after[1]))
        if key in self.context_cache:
            return self.context_cache[key]
        order, signs = after
        new = base.adjacency(*after)-base.adjacency(*before)
        rows = []
        index = view['_index']
        for rank, (a, b) in enumerate(zip(order[:-1], order[1:])):
            edge = base.edge(a, signs[a], b, signs[b])
            if edge not in new:
                continue
            cut, lo, hi = context_bounds(before, after, self.lengths, rank, self.maximum_window)
            width = float(2*self.resolution)
            while True:
                low, high = max(lo, cut-width), min(hi, cut+width)
                left = index.bounds(after, low, cut, (True, False))
                right = index.bounds(after, cut, high)
                if index.bridge(left, right) >= self.endpoint_target_molecules or width >= self.maximum_window:
                    break
                width = min(width*2, self.maximum_window)
            rows.append(dict(edge=list(edge), endpoints=[int(2*a+(signs[a] > 0)), int(2*b+(signs[b] < 0))],
                             cut_bp=cut, left_bp=low, right_bp=high, window_bp=width))
        self.context_cache[key] = rows
        return rows

    def compare(self, view, before, after, local=True):
        if not view.get('_compressed'):
            return super().compare(view, before, after, local)
        key = (view['_cache_id'], layout_key(before), layout_key(after), local)
        def calculate():
            summary, values, variance = self.prepare(view, before, after)
            result = deepcopy(summary)
            if not local:
                return result
            oldedges, newedges = base.adjacency(*before), base.adjacency(*after)
            junctions, endpoints = [], []
            for label, layout, edges in (('removed', before, oldedges-newedges), ('added', after, newedges-oldedges)):
                order, signs = layout
                starts, _ = base.layout(*layout, self.lengths)
                p = self.positions(layout)
                a, b = p[self.ca], p[self.cb]
                for left, right in zip(order[:-1], order[1:]):
                    edge = base.edge(left, signs[left], right, signs[right])
                    if edge not in edges:
                        continue
                    cut = starts[right]-50
                    width = self.cut_window(layout, cut)
                    cells = np.flatnonzero(((a < cut) != (b < cut)) & (np.abs(a-cut) <= width) & (np.abs(b-cut) <= width))
                    record = self.stat(view, values, variance, None, cells, before, after)
                    record.update(kind=label, edge=list(edge), position_mb=float(cut/1e6), window_bp=width,
                                  supporting_molecules=int(view['_counts'][cells].sum()), weight=float(view['_w'][cells].sum()))
                    selected = []
                    for endpoint in (2*left+int(signs[left] > 0), 2*right+int(signs[right] < 0)):
                        _, ec, count, ew = self.endpoint(view, int(endpoint))
                        stat = self.stat(view, values, variance, None, ec, before, after)
                        stat.update(kind=label, endpoint=int(endpoint), window_bp=ew, supporting_molecules=count)
                        endpoints.append(stat)
                        selected.append(ec)
                    fixed = self.stat(view, values, variance, None, np.union1d(*selected), before, after)
                    record['near_cut_only_diagnostic'] = dict(record)
                    record.update(fixed)
                    junctions.append(record)
            result['junctions'], result['endpoints'] = junctions, endpoints
            carried, unsupported = self.carried_missing(before, after)
            result['rigidly_carried_missing_atoms'] = carried
            result['uninformed_orientation_changes'] = unsupported
            result['unresolved_boundary_endpoints'] = [e['endpoint'] for e in endpoints if e['kind'] == 'added' and e['supporting_molecules'] < 10]
            result['block_contexts'] = []
            if newedges-oldedges:
                p = self.positions(after)
                a, b = p[self.ca], p[self.cb]
                index = view['_index']
                for definition in self.contexts(before, after):
                    cut, lo, hi = definition['cut_bp'], definition['left_bp'], definition['right_bp']
                    la, lb = (a >= lo) & (a < cut), (b >= lo) & (b < cut)
                    ra, rb = (a >= cut) & (a <= hi), (b >= cut) & (b <= hi)
                    left = index.bounds(after, lo, cut, (True, False))
                    right = index.bounds(after, cut, hi)
                    counts = [index.support(left), index.support(right), index.bridge(left, right)]
                    stats = []
                    for mask, count in zip((la | lb, ra | rb, (la & rb) | (lb & ra)), counts):
                        stat = self.stat(view, values, variance, None, np.flatnonzero(mask), before, after)
                        stat['supporting_molecules'] = count
                        stats.append(stat)
                    q = dict(definition)
                    q['sides'], q['bridge'] = stats[:2], stats[2]
                    result['block_contexts'].append(q)
            return result
        return deepcopy(self.cached('comparison', key, calculate))
