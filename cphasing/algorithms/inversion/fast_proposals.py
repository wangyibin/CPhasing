"""Same proposal set/precedence; materialize only the layouts actually consumed."""
from itertools import chain,combinations,islice,permutations,product
import numpy as np
from . import layout as base, native
from .joint_search import compact_key,graph_score,reversal_graph_scores as original_scores

def sum_kernel_compatible():
    if not native.scan_available():
        return False
    rng=np.random.default_rng(8675309)
    for n in (0,1,2,7,8,9,16,31,32,63,64,65,127,128,129,255,256,257,347,511,512):
        x=np.ascontiguousarray(rng.normal(size=(9,n))*10.**rng.integers(-8,8,size=(9,n)))
        expected=x.sum(axis=1);actual=np.empty(9)
        native._native.ordered_sums(x.ravel(),9,n,actual)
        if not np.array_equal(actual,expected): return False
    return True


COMPATIBLE=sum_kernel_compatible()


class ReversalFamily:
    def __init__(self,state):
        self.state=state
        o,s=state
        self.tokens=np.asarray(s[o]*(o+1),dtype=np.int32)
        self.seed=None
        self.counters=None

    def flip_for_alignment(self,a,b,seed,lengths):
        if self.seed is not seed:
            o,s=self.state
            mismatch=lengths[o]*(s[o]!=seed[1][o])
            self.length_prefix=np.r_[0,np.cumsum(lengths[o])]
            self.mismatch_prefix=np.r_[0,np.cumsum(mismatch)]
            self.seed=seed
        changed=(self.mismatch_prefix[-1]+self.length_prefix[b+1]-self.length_prefix[a]
                 -2*(self.mismatch_prefix[b+1]-self.mismatch_prefix[a]))
        return changed>self.length_prefix[-1]-changed


class LazyReversal:
    """A complete-scan interval; arrays are built only when actually consumed."""
    __slots__=('family','a','b','flip','seed','arrays','identity')

    def __init__(self,family,a,b):
        self.family,self.a,self.b=family,a,b
        self.flip=False;self.seed=None;self.arrays=None;self.identity=None

    def aligned(self,seed,lengths,counters=None):
        if self.seed is seed: return self
        result=LazyReversal(self.family,self.a,self.b)
        result.flip=self.family.flip_for_alignment(self.a,self.b,seed,lengths)
        result.seed=seed
        result.identity=self.identity
        if counters is not None:
            self.family.counters=counters
            counters['lazy_layouts']+=1
        return result

    def canonical_key(self):
        if self.identity is None:
            values=self.family.tokens.copy()
            values[self.a:self.b+1]=-values[self.a:self.b+1][::-1]
            if len(values) and values[0]>-values[-1]: values=-values[::-1]
            self.identity=values.tobytes()
        return self.identity

    def materialize(self):
        if self.arrays is None:
            o,s=base.reverse(*self.family.state,self.a,self.b)
            if self.flip: o,s=o[::-1].copy(),-s
            self.arrays=o,s
            if self.family.counters is not None:
                self.family.counters['lazy_layouts_materialized']+=1
        return self.arrays

    def __iter__(self): return iter(self.materialize())
    def __getitem__(self,index): return self.materialize()[index]


def reversal_graph_scores(layout,graph):
    if not COMPATIBLE or not native.scan_available(): return original_scores(layout,graph)
    o,s=layout;n=len(o)
    a,b=np.triu_indices(n);keep=~((a==0)&(b==n-1))
    a,b=a[keep].astype(np.int32),b[keep].astype(np.int32)
    right=np.ascontiguousarray(2*o+(s[o]>0),dtype=np.int32)
    left=np.ascontiguousarray(2*o+(s[o]<0),dtype=np.int32)
    scores=np.empty(len(a))
    native._native.graph_reversals(right,left,np.ascontiguousarray(graph,dtype=np.float64).ravel(),a,b,scores)
    return a,b,scores


class Reversals:
    def __init__(self,layout,graph):
        self.layout=layout
        self.a,self.b,self.scores=reversal_graph_scores(layout,graph)
        self.ranked=np.argsort(-self.scores,kind='stable')
        n=len(layout[0])
        self.rank=np.full((n,n),-1,dtype=np.int32)
        self.rank[self.a[self.ranked],self.b[self.ranked]]=np.arange(len(self.a))

    def __getitem__(self,item):
        indices=self.ranked[item]
        return [(float(self.scores[i]),int(self.a[i]),int(self.b[i]),
                 base.reverse(*self.layout,int(self.a[i]),int(self.b[i]))) for i in indices]

    def complete(self):
        family=ReversalFamily(self.layout)
        for a,b in zip(self.a.tolist(),self.b.tolist()):
            yield LazyReversal(family,a,b),{'kind':'reversal','a':a,'b':b,'complete_scan':True}


class ProposalPool:
    def __init__(self,layout,reversals):
        self.layout,self.reversals=layout,reversals
        self.identity=compact_key(layout)
        o,s=layout
        self.tokens=s[o]*(o+1)
        self.special={}
        self.overrides=set()
        self.size=1+len(reversals.a)

    def reversal_rank(self,candidate):
        o,s=candidate;tokens=s[o]*(o+1)
        for values in (tokens,-tokens[::-1]):
            changed=np.flatnonzero(values!=self.tokens)
            if not len(changed): return 0
            a,b=int(changed[0]),int(changed[-1])
            if a==0 and b==len(o)-1: continue
            if np.array_equal(values[a:b+1],-self.tokens[a:b+1][::-1]):
                return int(self.reversals.rank[a,b])+1
        return None

    def __setitem__(self,key,value):
        if key in self.special:
            index=self.special[key][0]
        elif key==self.identity:
            index=0
        else:
            index=self.reversal_rank(value[0])
            if index is None:
                index=self.size;self.size+=1
            elif index:
                self.overrides.add(index-1)
        self.special[key]=(index,value)

    def __len__(self): return self.size

    def ranked(self):
        special=iter(sorted(self.special.values(),key=lambda x:(-x[1][2],x[0])))
        current=next(special,None)
        r=self.reversals
        for rank,i in enumerate(r.ranked):
            if rank in self.overrides: continue
            score=float(r.scores[i])
            while current is not None and (-current[1][2],current[0])<=(-score,rank+1):
                yield current[1][0],current[1][1]
                current=next(special,None)
            a,b=int(r.a[i]),int(r.b[i])
            yield base.reverse(*self.layout,a,b),{'kind':'reversal','a':a,'b':b}
        while current is not None:
            yield current[1][0],current[1][1]
            current=next(special,None)


def proposals(layout,graph,shortlist,feasible=None,complete_scan=False):
    o,s=layout;n=len(o)
    reversals=Reversals(layout,graph)
    pool=ProposalPool(layout,reversals)
    pool[compact_key(layout)]=(layout,{"kind":"identity"},graph_score(layout,graph))
    cuts=sorted({0,n} | {v for _,a,b,_ in reversals[:4] for v in (a,b+1)})
    for a,b,c in combinations(cuts,3):
        for flip_a,flip_b in product((False,True),repeat=2):
            aa,bb=o[a:b].copy(),o[b:c].copy()
            ns=s.copy()
            if flip_a:
                aa=aa[::-1];ns[aa]*=-1
            if flip_b:
                bb=bb[::-1];ns[bb]*=-1
            no=np.r_[o[:a],bb,aa,o[c:]].astype(np.int32)
            candidate=no,ns
            pool[compact_key(candidate)]=(candidate,{"kind":"signed_relocation","cuts":[a,b,c],"flips":[flip_a,flip_b]},graph_score(candidate,graph))
    for first,second in combinations(reversals[:4],2):
        boundaries=sorted({first[1],first[2]+1,second[1],second[2]+1})
        if len(boundaries)<3:
            continue
        pieces=[o[a:b] for a,b in zip(boundaries[:-1],boundaries[1:])]
        for perm in permutations(range(len(pieces))):
            for flips in product((False,True),repeat=len(pieces)):
                ns=s.copy();middle=[]
                for p in perm:
                    part=pieces[p]
                    if flips[p]:
                        part=part[::-1];ns[part]*=-1
                    middle.extend(part)
                no=np.r_[o[:boundaries[0]],middle,o[boundaries[-1]:]].astype(np.int32)
                candidate=no,ns
                pool[compact_key(candidate)]=(candidate,{"kind":"joint_permutation","cuts":boundaries,"permutation":list(perm),"flips":list(flips)},graph_score(candidate,graph))
    selected=list(islice(pool.ranked(),shortlist//2 if feasible is not None else shortlist))
    if feasible is not None:
        selected.extend(islice((x for x in pool.ranked() if feasible(x[0])),max(0,shortlist-len(selected))))
    selected.extend((candidate,{"kind":"reversal","a":a,"b":b})
                    for _,a,b,candidate in reversals[:max(4,shortlist//4)])
    unique={compact_key(x[0]):x for x in selected}
    return chain(unique.values(),reversals.complete() if complete_scan else ()),len(pool)
