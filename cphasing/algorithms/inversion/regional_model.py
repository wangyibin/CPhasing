"""A complete conditional likelihood for each local evidence region.

For each atom pair, retain individual model cells inside the region and collapse
all other cells into one outside category. Both hypotheses now sum to one on the
same partition. Simply truncating global log likelihood ratios omits the outside
category and can turn probability redistribution into a spurious local veto.

Region membership for this likelihood uses model cells (250 kb by default), so
counts and probability masses refer to the same partition. Original raw-contact
molecule counts remain separate observability checks in FastBlockModel.
"""
import numpy as np
from .fast_model import FastBlockModel, LRU
from .contact_model import cluster_stat


class RegionalModel(FastBlockModel):
    def __init__(self, data, lengths, settings):
        super().__init__(data, lengths, settings)
        self.cell_lookup = np.full((len(self.owners),len(self.owners)), -1, dtype=np.int32)
        self.cell_lookup[self.ca,self.cb] = np.arange(len(self.ca),dtype=np.int32)
        self.cell_lookup[self.cb,self.ca] = np.arange(len(self.ca),dtype=np.int32)
        self.pair_cell_counts = np.bincount(self.shape.pair_ids,minlength=self.n*self.n)
        self.diagnostics['local_likelihood'] = 'conditional_cells_with_outside_category_v1'

    def view(self, data):
        view = super().view(data)
        view['_cell_id'] = self.cell_lookup[view['a'],view['b']]
        selected = np.flatnonzero(view['inter'])
        assert np.all(view['_cell_id'][selected]>=0), 'Observed inter-atom contact lacks a model cell'
        view['_pair_order'] = selected[np.argsort(view['pair_id'][selected],kind='stable')]
        view['_pair_offsets'] = np.r_[0,np.cumsum(np.bincount(view['pair_id'][selected],minlength=self.n*self.n))]
        view['_cache']['region'] = LRU(64)
        return view

    def selection(self, view, cells):
        def calculate():
            pairs = np.unique(self.shape.pair_ids[cells])
            offsets = view['_pair_offsets']
            chunks = [view['_pair_order'][offsets[p]:offsets[p+1]] for p in pairs]
            indexes = np.sort(np.concatenate(chunks)) if chunks else np.array([],dtype=np.int64)
            inside = np.zeros(len(self.ca),dtype=bool)
            inside[cells] = True
            return pairs,indexes,inside[view['_cell_id'][indexes]]
        return self.view_cached(view,'region',np.asarray(cells,dtype=np.int64).tobytes(),calculate)

    def stat(self, view, values, variance, indexes, cells, before=None, after=None):
        assert before is not None and after is not None
        old = self.profile(before)
        new = self.profile(after)
        oldprob,newprob = old[5],new[5]
        pairs,records,inside = self.selection(view,cells)
        pair_ids = self.shape.pair_ids
        mass0 = np.bincount(pair_ids[cells],weights=oldprob[cells],minlength=self.n*self.n)
        mass1 = np.bincount(pair_ids[cells],weights=newprob[cells],minlength=self.n*self.n)
        q0,q1 = np.maximum(1.-mass0,0.),np.maximum(1.-mass1,0.)
        # Fully retained pairs have no outside category; make that exact instead
        # of letting floating-point summation create tiny artificial tails.
        full = np.bincount(pair_ids[cells],minlength=self.n*self.n)==self.pair_cell_counts
        q0[full]=0.;q1[full]=0.
        outside = np.log(np.maximum(q1,1e-300))-np.log(np.maximum(q0,1e-300))
        contributions = np.where(inside,values[records],view['data']['weight'][records]*outside[view['pair_id'][records]])
        outside_variance = view['pair_counts'][pairs]*np.maximum(q0[pairs],q1[pairs])*outside[pairs]**2*self.mean_pair_weight
        model_variance = float(variance[cells].sum()+outside_variance.sum())
        result = cluster_stat(contributions,view['inverse'][records],view['mass'],0.,model_variance)
        self.counters['regional_statistics'] += 1
        self.counters['regional_records_scored'] += len(records)
        self.counters['regional_records_if_full_scan'] += len(values)
        return result
