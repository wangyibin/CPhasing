"""Histogram initialization for unit-weight, single-contact molecules.

Integer histogram counts reproduce the production coverage/decay fit exactly.
Raw coordinates still choose every endpoint window; they are never rounded to
bin centers for endpoint evidence. All unsupported cases use the ordinary fit.
"""
from collections import Counter
import numpy as np

from .contact_model import ContactModel, endpoint_graph
from .conditional_model import ConditionalModel, conditional_graph
from .fast_model import LRU
from .kernels import BACKEND
from .native import NativeKernel, inversion_backend
from .moment_model import MAX_MOMENT_BINS, MomentModel


def endpoint_windows(data, lengths, settings):
    n = len(lengths)
    u, v, x, y = (data[k] for k in ('u', 'v', 'x', 'y'))
    inter = u != v
    # For a self pair, the same molecule's nearer endpoint is the only one
    # counted at a particular contig end. Inter pairs contribute once per node.
    nodes = np.r_[u, v[inter]]
    left = np.r_[np.where(inter, x, np.minimum(x, y)), y[inter]]
    right = np.r_[np.where(inter, lengths[u]-x, lengths[u]-np.maximum(x, y)), lengths[v[inter]]-y[inter]]
    inter_endpoints = np.r_[inter, np.ones(np.count_nonzero(inter), dtype=bool)]
    order = np.argsort(nodes, kind='stable')
    left, right, inter_endpoints = left[order], right[order], inter_endpoints[order]
    offsets = np.r_[0, np.cumsum(np.bincount(nodes, minlength=n))]
    broad, shape, counts = np.zeros(2*n), np.zeros(2*n), np.zeros(2*n, dtype=np.int64)
    target, maximum = settings['endpoint_target_molecules'], settings['maximum_endpoint_window_bp']
    for node in range(n):
        begin, end = offsets[node:node+2]
        for side, points in enumerate((left[begin:end], right[begin:end])):
            rank = min(len(points)-1, target-1)
            raw = np.partition(points, rank)[rank] if len(points) else maximum
            broad[2*node+side] = min(lengths[node], np.clip(raw, settings['minimum_endpoint_window_bp'], maximum))
            selected = points[inter_endpoints[begin:end]]
            rank = min(len(selected)-1, target-1)
            raw = np.partition(selected, rank)[rank] if len(selected) else maximum
            shape[2*node+side] = min(lengths[node], np.clip(raw, 2*settings['resolution_bp'], maximum))
            counts[2*node+side] = np.count_nonzero(selected <= shape[2*node+side])
    return broad, shape, counts


class HistogramModel(MomentModel):
    def __init__(self, data, lengths, settings):
        resolution = settings['resolution_bp']
        offsets = np.r_[0, np.cumsum((lengths+resolution-1)//resolution)]
        if (offsets[-1] > MAX_MOMENT_BINS or not np.all(data['weight'] == 1.) or
                len(np.unique(data['read_id'])) != len(data['read_id'])):
            super().__init__(data, lengths, settings)
            self.histogram_fit = False
            self.counters['histogram_fit_fallbacks'] += 1
            return
        owners = np.repeat(np.arange(len(lengths), dtype=np.int32), np.diff(offsets))
        local = np.arange(offsets[-1])-offsets[owners]
        centers = (local*resolution+np.minimum((local+1)*resolution, lengths[owners]))/2.
        a, b = ((offsets[data[node]] + np.minimum(data[point]//resolution,
                 np.diff(offsets)[data[node]]-1)).astype(np.int32)
                for node, point in (('u', 'x'), ('v', 'y')))
        nb = len(owners)
        keys = np.minimum(a, b).astype(np.int64)*nb+np.maximum(a, b)
        counts = np.bincount(keys, minlength=nb*nb)
        occupied = np.flatnonzero(counts)
        ca, cb = occupied//nb, occupied%nb
        histogram = dict(u=owners[ca], v=owners[cb], x=centers[ca], y=centers[cb],
                         weight=counts[occupied].astype(float), read_id=np.arange(len(occupied), dtype=np.uint64))
        ContactModel.__init__(self, histogram, lengths, settings)
        self.training_molecules = len(data['read_id'])
        self.training_bin_a, self.training_bin_b = a, b
        self.training_read_ids = data['read_id']
        self.mean_pair_weight = 1.
        self.windows, source_windows, endpoint_counts = endpoint_windows(data, lengths, settings)
        self.graph = endpoint_graph(self.n, self.owners, self.centers, self.lengths, self.ca, self.cb,
                                    self.counts, self.exposure, self.windows, self.f, self.logf, self.step, self.background)
        self.diagnostics.update(training_molecules=self.training_molecules,
                                endpoint_window_range_bp=[float(self.windows.min()), float(self.windows.max())])
        # Share the identical fitted arrays without fitting raw contacts twice.
        # Copy before assigning self.shape, so the shape model has no self-cycle.
        shape = ConditionalModel.__new__(ConditionalModel)
        shape.__dict__.update(self.__dict__)
        self.shape = shape
        self.shape.diagnostics = dict(self.diagnostics)
        self.shape.pair_ids = self.owners[self.ca]*self.n+self.owners[self.cb]
        self.shape.pair_counts = np.bincount(self.shape.pair_ids, weights=self.counts, minlength=self.n*self.n)
        self.shape.graph = conditional_graph(self.n, self.owners, self.centers, self.lengths,
            self.ca, self.cb, self.counts, self.exposure, self.f, self.logf, self.step)
        self.shape.source_windows = source_windows
        self.shape.endpoint_training_counts = endpoint_counts
        self.endpoint_training_counts = endpoint_counts
        self.training_data = data
        self.context_cache = {}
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
                                     'scratch': np.empty(len(self.ca), dtype=float)} if BACKEND == 'numpy' else {})
        self.native_score = NativeKernel(self) if inversion_backend() == 'native' else None
        self.cell_lookup = np.full((len(self.owners), len(self.owners)), -1, dtype=np.int32)
        self.cell_lookup[self.ca, self.cb] = np.arange(len(self.ca), dtype=np.int32)
        self.cell_lookup[self.cb, self.ca] = np.arange(len(self.ca), dtype=np.int32)
        self.pair_cell_counts = np.bincount(self.shape.pair_ids, minlength=self.n*self.n)
        self.diagnostics.update(
            objective='Complete abundance score; shape and distance confirmation; retained-chain endpoint contexts',
            local_likelihood='conditional_cells_with_outside_category_v1')
        self._training_view = None
        self.histogram_fit = True
        self.counters['histogram_fits'] += 1
