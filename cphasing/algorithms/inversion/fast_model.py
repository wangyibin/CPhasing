"""Bounded, per-chromosome caches; exactly the v2 scoring and audit policy.

Only crossing cells change under a contiguous inversion. Recompute those cells,
then sum in the reference order to avoid changing ties through floating-point
reassociation. The final reduction is still linear in the number of model cells.
"""
from collections import Counter, OrderedDict
from copy import deepcopy
import numpy as np
from .kernels import BACKEND, njit
from .native import NativeKernel, inversion_backend
from .block_model import BlockModel
from .contact_model import cluster_stat
from . import layout as base


def layout_key(layout):
    return (np.asarray(layout[0], dtype=np.int32).tobytes(),
            np.asarray(layout[1], dtype=np.int8).tobytes())


class LRU:
    def __init__(self, capacity):
        self.capacity = capacity
        self.items = OrderedDict()

    def get(self, key, factory):
        if key in self.items:
            value = self.items.pop(key)
            self.items[key] = value
            return value, True
        value = factory()
        self.items[key] = value
        if len(self.items) > self.capacity:
            self.items.popitem(last=False)
        return value, False


@njit
def cell_contributions(p, ca, cb, counts, exposure, f, logf, step):
    values = np.empty(len(ca))
    for k in range(len(ca)):
        ix = min(int(abs(p[ca[k]]-p[cb[k]])/step), len(f)-1)
        values[k] = counts[k]*logf[ix] - exposure[k]*f[ix]
    return values


@njit
def inversion_score(old_values, newp, ca, cb, owners, counts, exposure, f,
                    logf, step, order, a, b, offsets, incident):
    inside = np.zeros(len(order), dtype=np.bool_)
    inside[order[a:b+1]] = True
    # Traverse the smaller side of the cut. Each crossing cell is visited once.
    selected = order[a:b+1] if b-a+1 <= len(order)//2 else np.concatenate((order[:a], order[b+1:]))
    values = old_values.copy()
    updated = 0
    for node in selected:
        for t in range(offsets[node], offsets[node+1]):
            k = incident[t]
            if inside[owners[ca[k]]] == inside[owners[cb[k]]]:
                continue
            ix = min(int(abs(newp[ca[k]]-newp[cb[k]])/step), len(f)-1)
            values[k] = counts[k]*logf[ix] - exposure[k]*f[ix]
            updated += 1
    total = 0.
    for k in range(len(values)):
        total += values[k]
    return total, updated


class FastBlockModel(BlockModel):
    def __init__(self, data, lengths, settings):
        super().__init__(data, lengths, settings)
        self.next_view_id = 0
        self.counters = Counter()
        self.caches = {name: LRU(capacity) for name, capacity in (
            ('score', 16384), ('positions', 32), ('profile', 12),
            ('contributions', 4), ('prepared', 2), ('comparison', 128),
            ('cut_window', 512), ('endpoint_cells', 2*self.n),
            ('feasible', 16384), ('missing_neighbors', 32))}
        nodes = np.r_[self.owners[self.ca], self.owners[self.cb]]
        self.incident = np.argsort(nodes, kind='stable') % len(self.ca) if len(self.ca) else np.array([], dtype=np.int64)
        self.incident_offsets = np.r_[0, np.cumsum(np.bincount(nodes, minlength=self.n))]
        self.numpy_score_buffers = ({'cell_owners': (self.owners[self.ca], self.owners[self.cb]),
                                     'scratch': np.empty(len(self.ca), dtype=float)}
                                    if BACKEND == 'numpy' else {})
        self.native_score = NativeKernel(self) if inversion_backend() == 'native' else None
        # Both legacy models fit the same decay; retain that invariant explicitly.
        np.testing.assert_array_equal(self.f, self.shape.f)
        np.testing.assert_array_equal(self.ca, self.shape.ca)
        np.testing.assert_array_equal(self.cb, self.shape.cb)

    def cached(self, name, key, factory):
        value, hit = self.caches[name].get(key, factory)
        self.counters[name + ('_hits' if hit else '_misses')] += 1
        return value

    def positions(self, layout):
        if not hasattr(self, 'caches'):
            return super().positions(layout)
        return self.cached('positions', layout_key(layout),
                           lambda: base.positions(*layout, self.lengths, self.owners, self.centers))

    def score(self, layout):
        return self.cached('score', layout_key(layout), lambda: super(FastBlockModel, self).score(layout))

    def score_reversal(self, before, after, a, b):
        def calculate():
            old = self.cached('contributions', layout_key(before), lambda: cell_contributions(
                self.positions(before), self.ca, self.cb, self.counts, self.exposure, self.f, self.logf, self.step))
            if self.native_score is not None:
                score, updated = self.native_score.score(old, self.positions(after), before[0], a, b)
            else:
                score, updated = inversion_score(old, self.positions(after), self.ca, self.cb, self.owners,
                    self.counts, self.exposure, self.f, self.logf, self.step,
                    before[0], a, b, self.incident_offsets, self.incident, **self.numpy_score_buffers)
            self.counters['incremental_layouts'] += 1
            self.counters['incremental_cells_recomputed'] += updated
            self.counters['incremental_cells_if_full'] += len(self.ca)
            return float(score)
        return self.cached('score', layout_key(after), calculate)

    def feasible(self, before, after, minimum):
        return self.cached('feasible', (layout_key(before), layout_key(after)),
                           lambda: super(FastBlockModel, self).feasible(before, after, minimum))

    def missing_neighbors(self, layout):
        def calculate():
            order,signs=layout
            rank=np.empty(len(order),dtype=np.int32)
            rank[order]=np.arange(len(order))
            neighbors={}
            for node in self.unobservable:
                i=rank[node]
                neighbors[node]=frozenset(base.edge(order[j],signs[order[j]],order[j+1],signs[order[j+1]])
                    for j in (i-1,i) if 0<=j<len(order)-1)
            return neighbors
        return self.cached('missing_neighbors',layout_key(layout),calculate)

    def carried_missing(self, before, after):
        changed=[node for node in self.unobservable if before[1][node]!=after[1][node]]
        if not changed:
            return [],[]
        old,new=self.missing_neighbors(before),self.missing_neighbors(after)
        carried=[];unsupported=[]
        for node in changed:
            (carried if old[node]==new[node] else unsupported).append(int(node))
        return carried,unsupported

    def view(self, data):
        view = super().view(data)
        view['_cache_id'] = self.next_view_id
        self.next_view_id += 1
        view['_cache'] = {name: LRU(capacity) for name, capacity in (
            ('points', 4), ('penalty', 4), ('endpoint', 2*self.n))}
        return view

    def view_cached(self, view, name, key, factory):
        value, hit = view['_cache'][name].get(key, factory)
        self.counters[name + ('_hits' if hit else '_misses')] += 1
        return value

    def points(self, view, layout):
        data = view['data']
        return self.view_cached(view, 'points', layout_key(layout), lambda: (
            base.positions(*layout, self.lengths, data['u'], data['x']),
            base.positions(*layout, self.lengths, data['v'], data['y'])))

    def penalty(self, view, layout):
        def calculate():
            a, b = self.points(view, layout)
            return base.penalty(np.abs(a-b))
        return self.view_cached(view, 'penalty', layout_key(layout), calculate)

    def profile(self, layout):
        def calculate():
            p = self.positions(layout)
            ix = np.minimum((np.abs(p[self.ca]-p[self.cb])/self.step).astype(int), len(self.f)-1)
            f, logf = self.f[ix], self.logf[ix]
            z = np.bincount(self.shape.pair_ids, weights=self.exposure*f, minlength=self.n*self.n)
            logz = np.log(np.maximum(z, 1e-300))
            return p, f, logf, logz, logf-logz[self.shape.pair_ids], self.exposure*f/np.maximum(z[self.shape.pair_ids], 1e-300)
        return self.cached('profile', layout_key(layout), calculate)

    def prepare(self, view, before, after):
        def calculate():
            data = view['data']
            oldp, oldf, oldlogf, oldz, oldlog, oldprob = self.profile(before)
            newp, newf, newlogf, newz, newlog, newprob = self.profile(after)
            oldix = np.minimum((np.abs(oldp[view['a']]-oldp[view['b']])/self.step).astype(int), len(self.f)-1)
            newix = np.minimum((np.abs(newp[view['a']]-newp[view['b']])/self.step).astype(int), len(self.f)-1)
            delta = self.logf[newix]-self.logf[oldix]
            values = np.where(view['inter'], data['weight']*(delta-(newz-oldz)[view['pair_id']]), 0.)
            variance = view['pair_counts'][self.shape.pair_ids]*np.maximum(oldprob, newprob)*(newlog-oldlog)**2*self.mean_pair_weight
            shape = cluster_stat(values, view['inverse'], view['mass'], 0., float(variance.sum()))
            expected = self.exposure*(newf-oldf)*view['scale']
            broad_var = self.exposure*np.maximum(oldf,newf)*(newlogf-oldlogf)**2*view['scale']*self.mean_pair_weight
            result = cluster_stat(data['weight']*delta, view['inverse'], view['mass'], float(expected.sum()), float(broad_var.sum()))
            result.update(molecules=view['molecules'], expected_difference=float(expected.sum()),
                          conditional_shape={k:shape[k] for k in ('gain','standard_error','z','lower','upper')})
            distance_values = data['weight']*(self.penalty(view,before)-self.penalty(view,after))
            result['broad_distance'] = cluster_stat(distance_values, view['inverse'], view['mass'], 0.)
            result['objective'] = 'concordant_abundance_and_shape'
            return result, values, variance
        return self.cached('prepared', (view['_cache_id'], layout_key(before), layout_key(after)), calculate)

    def stat(self, view, values, variance, indexes, cells, before=None, after=None):
        # Sorted indexes preserve reference bincount addition order, including
        # molecules outside the subset in mass and the uncertainty denominator.
        return cluster_stat(values[indexes], view['inverse'][indexes], view['mass'],
                            0., float(variance[cells].sum()))

    def endpoint(self, view, endpoint):
        node, side = divmod(endpoint, 2)
        width = self.shape.source_windows[endpoint]
        def select_cells():
            cx = self.centers[self.ca] if side == 0 else self.lengths[node]-self.centers[self.ca]
            cy = self.centers[self.cb] if side == 0 else self.lengths[node]-self.centers[self.cb]
            return np.flatnonzero(((self.owners[self.ca]==node)&(cx<=width)) |
                                 ((self.owners[self.cb]==node)&(cy<=width)))
        cells = self.cached('endpoint_cells', endpoint, select_cells)
        def select_records():
            data = view['data']
            dx = data['x'] if side == 0 else self.lengths[node]-data['x']
            dy = data['y'] if side == 0 else self.lengths[node]-data['y']
            ix = np.flatnonzero((((data['u']==node)&(dx<=width)) |
                                 ((data['v']==node)&(dy<=width))) & view['inter'])
            return ix, len(np.unique(view['inverse'][ix]))
        indexes, count = self.view_cached(view, 'endpoint', endpoint, select_records)
        return indexes, cells, int(count), float(width)

    def cut_window(self, layout, cut):
        def calculate():
            positions = self.positions(layout)
            a, b = positions[self.training_bin_a], positions[self.training_bin_b]
            cross = (a<cut)!=(b<cut)
            width = float(2*self.resolution)
            while True:
                mask = cross & (np.abs(a-cut)<=width) & (np.abs(b-cut)<=width)
                if len(np.unique(self.training_read_ids[mask])) >= self.endpoint_target_molecules or width >= self.maximum_window:
                    return width
                width = min(width*2, self.maximum_window)
        return self.cached('cut_window', (layout_key(layout), cut), calculate)

    def compare(self, view, before, after, local=True):
        cache_key = (view['_cache_id'], layout_key(before), layout_key(after), local)
        def calculate():
            summary, values, variance = self.prepare(view, before, after)
            result = deepcopy(summary)
            if not local:
                return result
            oldedges, newedges = base.adjacency(*before), base.adjacency(*after)
            junctions, endpoints = [], []
            data = view['data']
            for label, layout, edges in (('removed', before, oldedges-newedges), ('added', after, newedges-oldedges)):
                if not edges:
                    continue
                order, signs = layout
                starts, _ = base.layout(*layout, self.lengths)
                positions = self.positions(layout)
                record_a, record_b = positions[view['a']], positions[view['b']]
                cell_a, cell_b = positions[self.ca], positions[self.cb]
                for left, right in zip(order[:-1], order[1:]):
                    edge = base.edge(left, signs[left], right, signs[right])
                    if edge not in edges:
                        continue
                    cut = starts[right]-50
                    width = self.cut_window(layout, cut)
                    ix = np.flatnonzero(((record_a<cut)!=(record_b<cut)) & (np.abs(record_a-cut)<=width) & (np.abs(record_b-cut)<=width) & view['inter'])
                    cells = np.flatnonzero(((cell_a<cut)!=(cell_b<cut)) & (np.abs(cell_a-cut)<=width) & (np.abs(cell_b-cut)<=width))
                    record = self.stat(view, values, variance, ix, cells, before, after)
                    record.update(kind=label, edge=list(edge), position_mb=float(cut/1e6), window_bp=width,
                                  supporting_molecules=int(len(np.unique(view['inverse'][ix]))), weight=float(data['weight'][ix].sum()))
                    indexes, cell_indexes = [], []
                    for endpoint in (2*left+int(signs[left]>0), 2*right+int(signs[right]<0)):
                        ei, ec, count, ew = self.endpoint(view, int(endpoint))
                        es = self.stat(view, values, variance, ei, ec, before, after)
                        es.update(kind=label, endpoint=int(endpoint), window_bp=ew, supporting_molecules=count)
                        endpoints.append(es)
                        indexes.append(ei); cell_indexes.append(ec)
                    fixed = self.stat(view, values, variance, np.union1d(*indexes), np.union1d(*cell_indexes), before, after)
                    record['near_cut_only_diagnostic'] = dict(record)
                    record.update(fixed)
                    junctions.append(record)
            result['junctions'], result['endpoints'] = junctions, endpoints
            carried, unsupported = self.carried_missing(before, after)
            result['rigidly_carried_missing_atoms'] = carried
            result['uninformed_orientation_changes'] = unsupported
            result['unresolved_boundary_endpoints'] = [e['endpoint'] for e in endpoints if e['kind']=='added' and e['supporting_molecules']<10]
            result['block_contexts'] = []
            if newedges-oldedges:
                pa, pb = self.points(view, after)
                newp = self.positions(after)
                ca, cb = newp[self.ca], newp[self.cb]
                def context_stat(mask, cells):
                    ix = np.flatnonzero(mask & view['inter'])
                    q = self.stat(view, values, variance, ix, np.flatnonzero(cells), before, after)
                    q['supporting_molecules'] = int(len(np.unique(view['inverse'][ix])))
                    return q
                for definition in self.contexts(before, after):
                    cut, lo, hi = definition['cut_bp'], definition['left_bp'], definition['right_bp']
                    la, lb = (pa>=lo)&(pa<cut), (pb>=lo)&(pb<cut)
                    ra, rb = (pa>=cut)&(pa<=hi), (pb>=cut)&(pb<=hi)
                    cl, dl = (ca>=lo)&(ca<cut), (cb>=lo)&(cb<cut)
                    cr, dr = (ca>=cut)&(ca<=hi), (cb>=cut)&(cb<=hi)
                    q = dict(definition)
                    q['sides'] = [context_stat(la|lb,cl|dl), context_stat(ra|rb,cr|dr)]
                    q['bridge'] = context_stat((la&rb)|(lb&ra), (cl&dr)|(dl&cr))
                    result['block_contexts'].append(q)
            return result
        # Search annotates results, so it must never mutate a cached result.
        return deepcopy(self.cached('comparison', cache_key, calculate))
