"""Tests for missed candidates and missing-data behavior, not chromosome labels."""
import unittest
import numpy as np
from .test_prototype import simulated,MODEL,SEARCH,DECISION
from cphasing.algorithms.inversion.block_model import BlockModel,context_bounds
from cphasing.algorithms.inversion.contact_model import ContactModel
from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.joint_search import search,key
from cphasing.algorithms.inversion.acceptance import acceptance_reasons


class BlockContextTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data,cls.lengths=simulated(seed=83,depth=320,dropout=(3,))
        cls.model=BlockModel(cls.data,cls.lengths,MODEL)
        cls.initial=np.arange(8,dtype=np.int32),np.ones(8,dtype=np.int8)

    def test_missing_atom_can_follow_rigid_block(self):
        after=base.reverse(*self.initial,1,5)
        self.assertEqual(self.model.carried_missing(self.initial,after),([3],[]))

    def test_missing_atom_cannot_be_independently_flipped(self):
        after=base.reverse(*self.initial,3,3)
        self.assertEqual(self.model.carried_missing(self.initial,after),([],[3]))

    def test_missing_atom_at_changed_boundary_stays_unresolved(self):
        after=base.reverse(*self.initial,3,5)
        self.assertEqual(self.model.carried_missing(self.initial,after),([],[3]))

    def test_context_stops_at_other_changed_join(self):
        after=base.reverse(*self.initial,3,3)
        cut,lo,hi=context_bounds(self.initial,after,self.lengths,2,5000000)
        self.assertAlmostEqual(hi-cut,1000050.)

    def test_training_defines_same_context_for_downsampled_validation(self):
        after=base.reverse(*self.initial,0,5)
        a=self.model.contexts(self.initial,after)
        self.model.compare(self.model.view({k:v[:50] for k,v in self.data.items()}),self.initial,after)
        self.assertEqual(a,self.model.contexts(self.initial,after))

    def test_global_reverse_equivalence_with_missing_data(self):
        after=base.reverse(*self.initial,0,7)
        r=self.model.compare(self.model.view(self.data),self.initial,after)
        self.assertAlmostEqual(r['gain'],0.,places=6)
        self.assertEqual(r['uninformed_orientation_changes'],[])
        self.assertEqual(r['block_contexts'],[])

    def test_complete_scan_survives_misleading_endpoint_ranking(self):
        a,lengths=simulated(seed=91,depth=320)
        b,_=simulated(seed=92,depth=320)
        model=ContactModel(a,lengths,MODEL)
        model.graph[:]=np.random.default_rng(113).normal(size=model.graph.shape)*10000
        corrupt=base.reverse(*self.initial,0,4)
        settings=dict(SEARCH,full_reversal_scan=True,graph_shortlist=2,beam_width=1,joint_depth=1)
        got,audit=search(model,model.view(a),model.view(b),corrupt,settings,DECISION)
        self.assertEqual(key(got),key(self.initial))
        self.assertGreaterEqual(audit['full_layouts_scored'],len(lengths)*(len(lengths)+1)//2-1)

    def test_damage_is_not_waived_by_context_support(self):
        strong={'supporting_molecules':100,'z':5.}
        r={'z':10.,'conditional_shape':{'z':8.},'broad_distance':{'gain':4.},
           'block_contexts':[{'endpoints':[0,2],'sides':[strong,strong],'bridge':strong}],
           'endpoints':[{'kind':'added','endpoint':0,'supporting_molecules':100,'z':-5.}], 'junctions':[]}
        self.assertIn('source_endpoint_net_damage',acceptance_reasons(r,DECISION))

    def test_context_cannot_replace_absent_bridging_evidence(self):
        strong={'supporting_molecules':100,'z':5.};weak={'supporting_molecules':2,'z':0.}
        r={'z':10.,'block_contexts':[{'endpoints':[0,2],'sides':[strong,strong],'bridge':weak}],
           'endpoints':[{'kind':'added','endpoint':0,'supporting_molecules':0,'z':0.}], 'junctions':[]}
        self.assertIn('block_context_unresolved_or_damaged',acceptance_reasons(r,DECISION))
        self.assertIn('source_endpoint_unresolved',acceptance_reasons(r,DECISION))

    def test_one_good_flank_cannot_hide_other_flank_damage(self):
        strong={'supporting_molecules':100,'z':5.};weak={'supporting_molecules':100,'z':-1.}
        r={'z':10.,'block_contexts':[{'endpoints':[0,2],'sides':[strong,weak],'bridge':strong}],
           'endpoints':[], 'junctions':[]}
        self.assertIn('block_context_unresolved_or_damaged',acceptance_reasons(r,DECISION))

    def test_well_covered_new_junctions_also_get_both_contexts(self):
        data,lengths=simulated(seed=321,depth=320)
        model=BlockModel(data,lengths,MODEL)
        altered=base.reverse(*self.initial,2,5)
        q=model.compare(model.view(data),self.initial,altered)
        self.assertEqual(len(q['block_contexts']),2)
        self.assertTrue(all(e['supporting_molecules']>=10 for e in q['endpoints']))


if __name__=='__main__':unittest.main()
