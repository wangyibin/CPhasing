"""Compare optimization against the frozen formulas, including full audit fields."""
import unittest
import numpy as np
from .test_prototype import simulated, MODEL, SEARCH, DECISION
from cphasing.algorithms.inversion.block_model import BlockModel
from cphasing.algorithms.inversion.fast_model import FastBlockModel
from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.joint_search import search, align


def without_elapsed(record):
    return {k:v for k,v in record.items() if k!='elapsed_seconds'}


class FastModelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.lengths = simulated(seed=149, depth=80, dropout=(3,), hotspot=True)
        cls.initial = np.arange(8,dtype=np.int32), np.ones(8,dtype=np.int8)
        cls.old = BlockModel(cls.data,cls.lengths,MODEL)
        cls.fast = FastBlockModel(cls.data,cls.lengths,MODEL)

    def test_all_inversions_equal_full_score_including_global_alignment(self):
        states = [self.initial, base.reverse(*self.initial,2,5)]
        states.append((np.array([5,2,7,1,3,6,0,4],dtype=np.int32),
                       np.array([-1,1,-1,-1,1,1,-1,1],dtype=np.int8)))
        for state in states:
            for a in range(8):
                for b in range(a,8):
                    after=align(base.reverse(*state,a,b),self.initial,self.lengths)
                    with self.subTest(a=a,b=b,state=state[0].tolist()):
                        self.assertEqual(self.fast.score_reversal(state,after,a,b),self.old.score(after))
        self.assertGreater(self.fast.counters['incremental_layouts'],0)
        self.assertLess(self.fast.counters['incremental_cells_recomputed'],self.fast.counters['incremental_cells_if_full'])

    def test_nonuniform_lengths_and_partial_bins(self):
        data={k:v.copy() for k,v in self.data.items()}
        lengths=np.array([1000131,1350033,2010001,1100909,1820129,1250051,1700733,1999999])
        for node,point in [('u','x'),('v','y')]:
            data[point]=(data[point]*lengths[data[node]]/1000000).astype(np.int64)
        old=BlockModel(data,lengths,MODEL);fast=FastBlockModel(data,lengths,MODEL)
        before=base.reverse(*self.initial,1,6)
        for a in range(8):
            for b in range(a,8):
                after=align(base.reverse(*before,a,b),self.initial,lengths)
                self.assertEqual(fast.score_reversal(before,after,a,b),old.score(after))

    def test_all_audit_fields_match_for_independent_pools(self):
        data,_=simulated(seed=157,depth=32,dropout=(3,),hotspot=True)
        pools=[self.data,data,{k:v[::5] for k,v in data.items()}]
        layouts=[self.initial,base.reverse(*self.initial,0,4),base.reverse(*self.initial,2,5),
                 base.reverse(*self.initial,4,7),base.reverse(*self.initial,3,3),
                 base.reverse(*self.initial,0,7)]
        layouts.append(base.reverse(*layouts[2],0,3))
        for pool in pools:
            ov,fv=self.old.view(pool),self.fast.view(pool)
            for after in layouts:
                for local in (False,True):
                    with self.subTest(pool=len(pool['u']),after=after[0].tolist(),local=local):
                        self.assertEqual(self.old.compare(ov,self.initial,after,local),
                                         self.fast.compare(fv,self.initial,after,local))

    def test_cache_does_not_mix_distinct_views(self):
        after=base.reverse(*self.initial,2,5)
        full=self.fast.view(self.data)
        small_data={k:v[::11] for k,v in self.data.items()}
        small=self.fast.view(small_data)
        self.fast.compare(full,self.initial,after)
        self.assertEqual(self.old.compare(self.old.view(small_data),self.initial,after),
                         self.fast.compare(small,self.initial,after))
        self.assertNotEqual(full['_cache_id'],small['_cache_id'])

    def test_caller_annotations_do_not_modify_cache(self):
        view=self.fast.view(self.data);after=base.reverse(*self.initial,2,5)
        a=self.fast.compare(view,self.initial,after)
        a['z']=999.;a['endpoints'].clear();a['local_audit_not_run']='test'
        self.assertEqual(self.old.compare(self.old.view(self.data),self.initial,after),
                         self.fast.compare(view,self.initial,after))

    def test_eviction_does_not_change_scores_or_audits(self):
        fast=FastBlockModel(self.data,self.lengths,MODEL)
        for cache in fast.caches.values():cache.capacity=1
        fv=fast.view(self.data);ov=self.old.view(self.data)
        for interval in [(0,4),(2,5),(4,7),(0,4)]:
            after=base.reverse(*self.initial,*interval)
            self.assertEqual(fast.score_reversal(self.initial,after,*interval),self.old.score(after))
            self.assertEqual(fast.compare(fv,self.initial,after),self.old.compare(ov,self.initial,after))
        self.assertTrue(all(len(c.items)<=c.capacity for c in fast.caches.values()))

    def test_multi_pair_molecule_uncertainty_matches(self):
        data={k:v.copy() for k,v in self.data.items()}
        data['read_id']//=4;data['weight']*=.25
        old=BlockModel(data,self.lengths,MODEL);fast=FastBlockModel(data,self.lengths,MODEL)
        after=base.reverse(*self.initial,2,5)
        self.assertEqual(old.compare(old.view(data),self.initial,after),
                         fast.compare(fast.view(data),self.initial,after))

    def test_complete_search_trace_matches_reference(self):
        settings=dict(SEARCH,full_reversal_scan=True,training_finalists=128)
        for dropout in [(),(3,)]:
            pools=[simulated(seed=71+i,depth=80,dropout=dropout)[0] for i in range(3)]
            old=BlockModel(pools[0],self.lengths,MODEL);fast=FastBlockModel(pools[0],self.lengths,MODEL)
            for initial in [self.initial,base.reverse(*self.initial,2,5)]:
                ov=[old.view(p) for p in pools];fv=[fast.view(p) for p in pools]
                got,a=search(old,ov[0],ov[1],initial,settings,DECISION,confirmation=ov[2])
                actual,b=search(fast,fv[0],fv[1],initial,settings,DECISION,confirmation=fv[2])
                np.testing.assert_array_equal(got[0],actual[0]);np.testing.assert_array_equal(got[1],actual[1])
                self.assertEqual(without_elapsed(a),without_elapsed(b))


if __name__=='__main__':unittest.main()
