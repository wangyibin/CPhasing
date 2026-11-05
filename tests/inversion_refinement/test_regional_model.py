"""Probability-partition, damage-protection and missing-evidence regressions."""
import unittest
import numpy as np
from .test_prototype import simulated,MODEL,DECISION
from cphasing.algorithms.inversion.fast_model import FastBlockModel
from cphasing.algorithms.inversion.regional_model import RegionalModel
from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.acceptance import acceptance_reasons


class RegionalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data,cls.lengths=simulated(seed=83,depth=320)
        cls.model=RegionalModel(cls.data,cls.lengths,MODEL)
        cls.initial=np.arange(8,dtype=np.int32),np.ones(8,dtype=np.int8)
        cls.corrupt=base.reverse(*cls.initial,0,2)

    def predictive_view(self,layout):
        model=self.model
        probability=model.profile(layout)[5]
        data={'u':model.owners[model.ca], 'v':model.owners[model.cb],
              'x':model.centers[model.ca], 'y':model.centers[model.cb],
              'read_id':np.arange(len(probability),dtype=np.uint64),'weight':probability*100.}
        return model.view(data)

    def local(self,view,before,after,cells):
        summary,values,variance=self.model.prepare(view,before,after)
        selected=np.flatnonzero(np.isin(view['_cell_id'],cells)&view['inter'])
        return self.model.stat(view,values,variance,selected,cells,before,after)

    def test_truth_expected_local_gain_is_nonnegative(self):
        view=self.predictive_view(self.initial)
        for endpoint in range(16):
            _,cells,_,_=self.model.endpoint(view,endpoint)
            q=self.local(view,self.corrupt,self.initial,cells)
            self.assertGreaterEqual(q['gain'],-1e-8)

    def test_wrong_flip_expected_local_gain_is_nonpositive(self):
        view=self.predictive_view(self.initial)
        for endpoint in range(16):
            _,cells,_,_=self.model.endpoint(view,endpoint)
            q=self.local(view,self.initial,self.corrupt,cells)
            self.assertLessEqual(q['gain'],1e-8)

    def test_truncated_global_evidence_can_have_wrong_sign(self):
        view=self.predictive_view(self.initial)
        _,values,variance=self.model.prepare(view,self.corrupt,self.initial)
        examples=0
        for endpoint in range(16):
            _,cells,_,_=self.model.endpoint(view,endpoint)
            selected=np.flatnonzero(np.isin(view['_cell_id'],cells)&view['inter'])
            raw=float(values[selected].sum())
            complete=self.local(view,self.corrupt,self.initial,cells)['gain']
            if raw < -1e-6 and complete>0:examples+=1
        self.assertGreater(examples,0)

    def test_full_partition_recovers_global_conditional_likelihood(self):
        view=self.model.view(self.data)
        result=self.local(view,self.corrupt,self.initial,np.arange(len(self.model.ca)))
        expected=self.model.prepare(view,self.corrupt,self.initial)[0]['conditional_shape']
        for key,value in expected.items():self.assertAlmostEqual(result[key],value,places=9)

    def test_empty_and_unchanged_partitions_are_neutral(self):
        view=self.model.view(self.data)
        for before,after,cells in [(self.corrupt,self.initial,np.array([],dtype=np.int64)),
                                   (self.initial,self.initial,np.arange(len(self.model.ca))//2)]:
            cells=np.unique(cells)
            q=self.local(view,before,after,cells)
            self.assertEqual(q['gain'],0.)
            self.assertEqual(q['z'],0.)

    def test_primary_scores_and_global_gates_are_unchanged(self):
        old=FastBlockModel(self.data,self.lengths,MODEL)
        a=old.compare(old.view(self.data),self.corrupt,self.initial,local=False)
        b=self.model.compare(self.model.view(self.data),self.corrupt,self.initial,local=False)
        self.assertEqual(a,b)
        for start,end in [(0,2),(2,5),(5,7)]:
            after=base.reverse(*self.initial,start,end)
            self.assertEqual(old.score(after),self.model.score_reversal(self.initial,after,start,end))

    def test_known_true_head_inversion_is_no_longer_vetoed(self):
        data,lengths=simulated(seed=20261105+400000+12*19,n=8,depth=1280)
        old=FastBlockModel(data,lengths,MODEL);new=RegionalModel(data,lengths,MODEL)
        a=old.compare(old.view(data),self.corrupt,self.initial)
        b=new.compare(new.view(data),self.corrupt,self.initial)
        self.assertIn('source_endpoint_net_damage',acceptance_reasons(a,DECISION))
        self.assertEqual(acceptance_reasons(b,DECISION),[])
        reverse=new.compare(new.view(data),self.initial,self.corrupt)
        self.assertTrue(acceptance_reasons(reverse,DECISION))

    def test_missing_atom_orientation_is_still_unresolved(self):
        data,lengths=simulated(seed=97,depth=320,dropout=(3,))
        model=RegionalModel(data,lengths,MODEL)
        after=base.reverse(*self.initial,3,3)
        result=model.compare(model.view(data),self.initial,after)
        self.assertIn('unobservable_orientation',acceptance_reasons(result,DECISION))

    def test_neutral_retained_flank_is_not_required_to_improve(self):
        neutral={'supporting_molecules':100,'z':0.}
        bridge={'supporting_molecules':100,'z':3.}
        result={'z':10.,'conditional_shape':{'z':8.},'broad_distance':{'gain':20.},
                'block_contexts':[{'endpoints':[0,2],'sides':[neutral,neutral],'bridge':bridge}],
                'endpoints':[],'junctions':[]}
        self.assertEqual(acceptance_reasons(result,dict(DECISION,context_side_policy='damage_veto')),[])

    def test_damaged_retained_flank_and_missing_bridge_still_block(self):
        strong={'supporting_molecules':100,'z':20.}
        bad={'supporting_molecules':100,'z':-5.}
        missing={'supporting_molecules':1,'z':3.}
        for sides,bridge in [([strong,bad],strong),([strong,strong],missing)]:
            result={'z':10.,'block_contexts':[{'endpoints':[0,2],'sides':sides,'bridge':bridge}],
                    'endpoints':[],'junctions':[]}
            reasons=acceptance_reasons(result,dict(DECISION,context_side_policy='damage_veto'))
            self.assertIn('block_context_unresolved_or_damaged',reasons)


if __name__=='__main__':unittest.main()
