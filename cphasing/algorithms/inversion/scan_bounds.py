"""Exact lazy ranking using conservative geometric likelihood upper bounds.

Every interval is retained. Convex secants bound observed log-likelihood above;
Jensen's inequality bounds the factorized expected contacts below. Both use the
original distance table with explicit floating-point error allowances. The
curve, exposure and exact half-base geometry are checked before enabling bounds.
Candidates that can affect ranking use the original ordered scorer. Only this
exact score reaches the unchanged diagnostic and acceptance functions.
"""
import heapq
import time
import numpy as np

from . import layout as base, native
from .fast_model import cell_contributions



def prefix(matrix):
    return np.pad(matrix.cumsum(axis=0).cumsum(axis=1), ((1,0),(1,0))).ravel()


class ScanBounds:
    def __init__(self, model, state, initial_joins, penalty):
        started=time.perf_counter()
        self.model, self.state, self.penalty = model, state, penalty
        self.valid=False
        if not native.scan_available() or not hasattr(model,'score_reversal'):
            return
        n=model.n
        self.n=n
        o,s=state
        p=model.positions(state)
        self.valid=(n>0 and np.all(model.lengths>0)
                    and np.all(np.bincount(model.owners,minlength=n)>0)
                    and np.isfinite(model.step) and model.step>0
                    and model.lengths.sum()+n*base.GAP < (len(model.f)-1)*model.step
                    and all(np.all(np.isfinite(x)) for x in
                            (model.counts,model.exposure,model.bias,model.f,model.logf))
                    and np.all(model.bias>=0) and np.all(model.counts>=0) and np.all(model.exposure>=0)
                    and np.array_equal(model.exposure,model.bias[model.ca]*model.bias[model.cb])
                    and np.all(model.f>0) and np.all(np.diff(model.f)<=0)
                    and np.all(np.diff(model.logf)<=0)
                    and np.all(np.diff(model.f,n=2)>=0)
                    and np.all(np.diff(model.logf,n=2)>=0) and np.all(np.isfinite(p))
                    and np.min(p,initial=0)>=0 and np.max(np.abs(p),initial=0)<2**50)
        # Geometry uses exact integer/half-integer base coordinates.
        self.valid = self.valid and np.all(p*2 == np.rint(p*2))
        if not self.valid:
            model.counters['bound_state_fallbacks']+=1
            return
        rank=np.empty(n,dtype=np.int32); rank[o]=np.arange(n)
        r,t=rank[model.owners[model.ca]],rank[model.owners[model.cb]]
        old=cell_contributions(p,model.ca,model.cb,model.counts,model.exposure,
                               model.f,model.logf,model.step)
        self.baseline=float(np.cumsum(old)[-1]) if len(old) else 0.
        count=np.zeros((n,n)); values=np.zeros((n,n)); moment=np.zeros((n,n))
        np.add.at(count,(r,t),model.counts); np.add.at(values,(r,t),old)
        np.add.at(moment,(r,t),model.counts*(p[model.ca]+p[model.cb]))
        self.count=prefix(count+count.T)
        self.old=prefix(values+values.T)
        self.moment=prefix(moment+moment.T)
        unit_bias=np.bincount(model.owners,weights=model.bias,minlength=n)
        self.bias=np.r_[0.,np.cumsum(unit_bias[o])]
        unit_bias_pos=np.bincount(model.owners,weights=model.bias*p,minlength=n)
        self.bias_pos=np.r_[0.,np.cumsum(unit_bias_pos[o])]
        low=np.full(n,np.inf); high=np.full(n,-np.inf)
        np.minimum.at(low,model.owners,p); np.maximum.at(high,model.owners,p)
        self.low,self.high=np.ascontiguousarray(low[o]),np.ascontiguousarray(high[o])
        starts,_=base.layout(*state,model.lengths)
        self.starts=np.ascontiguousarray(starts[o])
        self.ends=np.ascontiguousarray(starts[o]+model.lengths[o])
        # Conservative roundoff allowance covers sequential reference reduction,
        # prefix sums, coefficient products and both rectangle subtractions.
        # Each absolute cell value is <= c*max|logf| + e*max(f).
        scale=float(model.counts.sum()*np.max(np.abs(model.logf))+
                    model.exposure.sum()*np.max(model.f)+1.)
        self.margin=64*np.finfo(float).eps*(len(old)+4*n+1024)*scale
        bins_per_unit=int(np.bincount(model.owners,minlength=n).max(initial=0))
        eps=np.finfo(float).eps
        steps=2*n+2*bins_per_unit**2+32
        self.gamma_cell=4*steps*eps/(1-steps*eps)
        steps=n+bins_per_unit+32
        self.gamma_bias=4*steps*eps/(1-steps*eps)
        self.valid = bool(np.isfinite(self.margin) and 0<=self.gamma_cell<1
                          and 0<=self.gamma_bias<1)
        if not self.valid:
            model.counters['bound_state_fallbacks']+=1
            return
        # Retain read-only model buffers once; refinements validate only the
        # small interval arrays. No runtime compilation or NumPy C API.
        try:
            self.context=native._native.prepare_bounds(self.count,self.old,self.moment,
                self.bias,self.bias_pos,self.low,self.high,self.starts,self.ends,
                model.f,model.logf,float(model.step),n,self.baseline,self.margin,
                self.gamma_cell,self.gamma_bias)
        except ValueError:
            # Includes overflowing prefix moments on unsupported extreme data.
            self.valid=False
            model.counters['bound_state_fallbacks']+=1
            return
        aa,bb=np.triu_indices(n)
        self.single_bound = getattr(native._native, 'fine_bound', None)
        self.crossing_bound = self._prepare_crossings(rank, p)
        self.aa,self.bb=aa.astype(np.int32),bb.astype(np.int32)
        self.upper=np.zeros((n,n))
        self.upper[aa,bb]=self.bounds(self.aa,self.bb,8)
        right=2*o+(s[o]>0); left=2*o+(s[o]<0)
        edge=~initial_joins[right[:-1],left[1:]]
        joins=np.full(len(aa),int(edge.sum()),dtype=np.int64)
        k=aa>0
        joins[k] += (~initial_joins[right[aa[k]-1],right[bb[k]]]).astype(int)-edge[aa[k]-1]
        k=bb<n-1
        joins[k] += (~initial_joins[left[aa[k]],left[bb[k]+1]]).astype(int)-edge[bb[k]]
        self.joins=np.zeros((n,n),dtype=np.int64);self.joins[aa,bb]=joins
        model.counters['bound_states']+=1
        model.counters['bound_intervals']+=len(aa)-1
        model.counters['bound_setup_seconds']+=time.perf_counter()-started

    def _prepare_crossings(self, rank, positions):
        model = self.model
        bind = getattr(native._native, 'prepare_crossings', None)
        evaluate = getattr(native._native, 'crossing_bound', None)
        bins = len(positions)
        # Each block-2 rectangle covers up to four unit pairs. Keep the
        # geometric bound on bin-dense scaffolds and cap both tables at 16 MiB.
        # Integer endpoints below 2**50 preserve half-base reflections exactly.
        if (bind is None or evaluate is None or self.single_bound is None or
                bins > min(1024, 3*self.n) or len(model.ca) < 1024 or self.ends[-1] >= 2**50 or
                not np.issubdtype(model.lengths.dtype, np.integer)):
            return None
        # The ordinary model lists each unordered bin pair once. Keep the
        # existing scorer for custom tables with repeated or unordered cells.
        keys = model.ca.astype(np.int64) * bins + model.cb
        if np.any(model.ca >= model.cb) or np.any(keys[1:] <= keys[:-1]):
            return None
        unit = rank[model.owners]
        order = np.argsort(unit, kind='stable')
        row = np.empty(bins, dtype=np.int32)
        row[order] = np.arange(bins, dtype=np.int32)
        x, y = row[model.ca], row[model.cb]
        i, j = np.minimum(x, y), np.maximum(x, y)
        offsets = np.r_[0, np.cumsum(np.bincount(unit, minlength=self.n))].astype(np.int32)
        try:
            counts = np.zeros((bins, bins))
            exposure = np.zeros_like(counts)
            counts[i, j] = model.counts
            exposure[i, j] = model.exposure
            bind(self.context, offsets, positions[order], counts.ravel(), exposure.ravel())
        except MemoryError:
            return None
        return evaluate

    def bounds(self, aa, bb, block):
        result=np.empty(len(aa))
        native._native.reversal_bounds(self.context,aa,bb,block,result)
        # Extreme inputs may overflow intermediate products despite finite
        # prefixes. Such a bound must never prune a candidate.
        result[~np.isfinite(result)]=np.inf
        return result

    def ticket(self, candidate, a, b):
        self.model.counters['bounded_score_requests']+=1
        return ScoreTicket(self,candidate,a,b)


class ScoreTicket:
    def __init__(self, bounds, candidate, a, b):
        self.bounds,self.candidate,self.a,self.b=bounds,candidate,a,b
        self.cost=bounds.penalty*int(bounds.joins[a,b])
        self.upper=float(bounds.upper[a,b]-self.cost)
        self.value=None
        self.level=0

    def refine(self):
        started=time.perf_counter()
        context=self.bounds
        if self.level==0:
            if context.crossing_bound is not None:
                bound=context.crossing_bound(context.context,self.a,self.b)
                context.model.counters['crossing_bound_evaluations']+=1
            elif context.single_bound is None:
                bound=context.bounds(np.array([self.a],np.int32),np.array([self.b],np.int32),2)[0]
            else:
                bound=context.single_bound(context.context,self.a,self.b)
            self.upper=min(self.upper,float(bound)-self.cost)
            context.model.counters['bound_refinements']+=1
            context.model.counters['bound_refine_seconds']+=time.perf_counter()-started
            self.level=1
        else:
            value=float(context.model.score_reversal(context.state,self.candidate,self.a,self.b)-self.cost)
            if value>self.upper:
                raise AssertionError(f'Unsafe score upper bound: {value} > {self.upper}')
            self.value=self.upper=value
            context.model.counters['bounded_exact_evaluations']+=1
            context.model.counters['bounded_exact_seconds']+=time.perf_counter()-started
            self.level=2


def ranked_candidates(rows, threshold=-np.inf):
    """Yield exactly the stable descending reference order, evaluated lazily."""
    heap=[]
    for i,row in enumerate(rows):
        score=row[2]
        upper=score.upper if isinstance(score,ScoreTicket) else score
        if upper>threshold:
            heap.append((-upper,i,row))
    heapq.heapify(heap)
    while heap:
        negative,i,row=heapq.heappop(heap)
        if -negative<=threshold:
            return
        score=row[2]
        if isinstance(score,ScoreTicket) and score.value is None:
            score.refine()
            if score.upper>threshold:
                heapq.heappush(heap,(-score.upper,i,row))
        else:
            value=score.value if isinstance(score,ScoreTicket) else score
            yield row[0],row[1],value
