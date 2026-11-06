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


def sparse_cluster_stat(values, inverse, mass, total_mass, outside_mass_squared,
                        molecules, model_variance):
    """The zero-expectation cluster statistic, including unselected molecules.

    Only selected molecules have nonzero gains. The others still contribute
    their centered residuals and the original sample-size correction. Sum their
    squared residuals analytically instead of allocating whole-pool vectors.
    """
    gains = values if inverse is None else np.bincount(inverse, weights=values, minlength=len(mass))
    total = float(gains.sum())
    denominator = max(total_mass, 1e-12)
    residual = gains - total * mass / denominator
    squares = float(np.dot(residual, residual)) + (total / denominator)**2 * outside_mass_squared
    se = float(np.sqrt(max(squares * molecules / max(molecules-1, 1), model_variance)))
    return {"gain": total, "standard_error": se, "z": total / max(se, 1e-12),
            "lower": total - 1.96*se, "upper": total + 1.96*se}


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
        view['_mass_total'] = float(view['mass'].sum())
        view['_mass_squared'] = float(np.dot(view['mass'],view['mass']))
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
            cluster = None
            # Dense regions retain the reference reduction. Cache the compact
            # molecule mapping only when it saves at least fourfold work.
            if len(indexes) < len(view['mass']) // 4:
                molecules = view['inverse'][indexes]
                if len(view['mass']) == len(view['inverse']):
                    # One contact per molecule needs neither sorting nor a
                    # bincount. This is common for paired-end Hi-C inputs.
                    inverse = None
                else:
                    molecules,inverse = np.unique(molecules,return_inverse=True)
                mass = view['mass'][molecules]
                outside = view['_mass_squared'] - float(np.dot(mass,mass))
                # Avoid subtractive cancellation for very unequal weights.
                if outside > view['_mass_squared'] * 1e-12:
                    cluster = inverse,mass,outside
            return pairs,indexes,inside[view['_cell_id'][indexes]],cluster
        return self.view_cached(view,'region',np.asarray(cells,dtype=np.int64).tobytes(),calculate)

    def stat(self, view, values, variance, indexes, cells, before=None, after=None):
        assert before is not None and after is not None
        old = self.profile(before)
        new = self.profile(after)
        oldprob,newprob = old[5],new[5]
        pairs,records,inside,cluster = self.selection(view,cells)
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
        if cluster is None:
            result = cluster_stat(contributions,view['inverse'][records],view['mass'],0.,model_variance)
            scored_molecules = len(view['mass'])
        else:
            inverse,mass,outside_mass_squared = cluster
            result = sparse_cluster_stat(contributions,inverse,mass,view['_mass_total'],outside_mass_squared,
                                         len(view['mass']),model_variance)
            scored_molecules = len(mass)
            self.counters['regional_sparse_statistics'] += 1
        self.counters['regional_statistics'] += 1
        self.counters['regional_records_scored'] += len(records)
        self.counters['regional_records_if_full_scan'] += len(values)
        self.counters['regional_molecules_scored'] += scored_molecules
        self.counters['regional_molecules_if_dense'] += len(view['mass'])
        return result
