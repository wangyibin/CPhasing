"""Equivalent candidate identities, edge penalties, and missing-unit evidence."""
from itertools import permutations, product
import numpy as np

from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.block_model import BlockModel
from cphasing.algorithms.inversion.fast_model import FastBlockModel
from cphasing.algorithms.inversion.joint_search import (
    initial_join_table, key, new_join_count, proposals,
)
from .test_prototype import MODEL, simulated


def test_signed_permutations_keep_identity_and_exact_edge_penalty():
    seed=(np.array([2,0,3,1],dtype=np.int32),np.array([-1,1,1,-1],dtype=np.int8))
    initial_edges=base.adjacency(*seed)
    table=initial_join_table(seed)
    for order in permutations(range(4)):
        for signs in product((-1,1),repeat=4):
            layout=np.array(order,dtype=np.int32),np.array(signs,dtype=np.int8)
            forward=tuple(signs[n]*(n+1) for n in order)
            expected=min(forward,tuple(-x for x in forward[::-1]))
            assert key(layout)==expected
            assert new_join_count(layout,table)==len(base.adjacency(*layout)-initial_edges)


def test_complete_scan_reuses_shortlist_arrays_and_retains_interval_order():
    n=7
    initial=np.arange(n,dtype=np.int32),np.ones(n,dtype=np.int8)
    graph=np.zeros((2*n,2*n))  # Every tie must retain insertion order.
    calls=[]
    def feasible(candidate):
        calls.append(key(candidate))
        return True
    selected,count=proposals(initial,graph,12,feasible)
    # Only the first six feasible entries can enter this twelve-entry shortlist.
    assert len(calls)==6
    complete,complete_count=proposals(initial,graph,12,lambda _:True,complete_scan=True)
    assert count==complete_count
    assert [(key(l),s) for l,s in selected]==[(key(l),s) for l,s in complete[:len(selected)]]
    expected=[(a,b) for a in range(n) for b in range(a,n) if (a,b)!=(0,n-1)]
    scan=complete[len(selected):]
    assert [(step['a'],step['b']) for _,step in scan]==expected
    for actual,step in scan:
        wanted=base.reverse(*initial,step['a'],step['b'])
        assert step['complete_scan']
        np.testing.assert_array_equal(actual[0],wanted[0])
        np.testing.assert_array_equal(actual[1],wanted[1])
    # Reversal proposals retain their original arrays through the full scan.
    for layout,step in complete[:len(selected)]:
        if step['kind']=='reversal':
            assert any(layout is other and meta['a']==step['a'] and meta['b']==step['b']
                       for other,meta in scan)


def test_missing_neighbor_reuse_matches_full_adjacency_with_cache_eviction():
    data,lengths=simulated(seed=937,depth=20,dropout=(0,3,7))
    model=FastBlockModel(data,lengths,MODEL)
    model.caches['missing_neighbors'].capacity=1
    rng=np.random.default_rng(42)
    initial=np.arange(8,dtype=np.int32),np.ones(8,dtype=np.int8)
    layouts=[initial,base.reverse(*initial,0,7)]
    layouts.extend((rng.permutation(8).astype(np.int32),rng.choice([-1,1],8).astype(np.int8)) for _ in range(60))
    for before,after in zip(layouts,layouts[1:]+layouts[:1]):
        assert model.carried_missing(before,after)==BlockModel.carried_missing(model,before,after)
    assert len(model.caches['missing_neighbors'].items)==1
