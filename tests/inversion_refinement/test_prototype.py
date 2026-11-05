"""Focused invariants; no biological truth is inferred from these tests."""
import unittest
import numpy as np
from cphasing.algorithms.inversion import layout as base
from cphasing.algorithms.inversion.layout import atomize, expand, remap
from cphasing.algorithms.inversion.contact_model import ContactModel, cluster_stat
from cphasing.algorithms.inversion.joint_search import search, key

MODEL={"resolution_bp":250000,"distance_table_step_bp":5000,"minimum_endpoint_window_bp":250000,
       "maximum_endpoint_window_bp":5000000,"endpoint_target_molecules":100}
SEARCH={"graph_shortlist":32,"beam_width":3,"joint_depth":2,"maximum_rounds":3,"validation_finalists":8}
DECISION={"complexity_penalty_multiplier":.5,"minimum_relative_gain":.0001,"minimum_global_z":3,
          "local_damage_z":3,"minimum_new_join_molecules":10}


def simulated(seed=1, n=8, depth=80., dropout=(), hotspot=False):
    rng=np.random.default_rng(seed)
    lengths=np.full(n,1000000,dtype=np.int64)
    nb=n*4
    cells=[]
    for a in range(nb):
        for b in range(a,nb):
            if a//4 in dropout or b//4 in dropout:
                continue
            rate=depth/(1+abs(a-b))**1.2+.02
            if hotspot and a//4==1 and b//4==n-2:
                rate+=depth*.05
            count=rng.poisson(rate)
            cells.extend([(a//4,b//4,(a%4+.5)*250000,(b%4+.5)*250000)]*count)
    a=np.asarray(cells)
    return {"u":a[:,0].astype(np.int32),"v":a[:,1].astype(np.int32),"x":a[:,2].astype(np.int64),
            "y":a[:,3].astype(np.int64),"weight":np.ones(len(a)),"read_id":np.arange(len(a),dtype=np.uint64)},lengths


class PrototypeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data,cls.lengths=simulated()
        cls.model=ContactModel(cls.data,cls.lengths,MODEL)
        cls.initial=np.arange(len(cls.lengths),dtype=np.int32),np.ones(len(cls.lengths),dtype=np.int8)

    def test_global_reverse_equivalent(self):
        rev=base.reverse(*self.initial,0,len(self.lengths)-1)
        self.assertEqual(key(rev),key(self.initial))
        self.assertAlmostEqual(self.model.score(rev),self.model.score(self.initial),places=7)

    def test_molecule_score_equals_full_likelihood_difference(self):
        candidate=base.reverse(*self.initial,2,5)
        result=self.model.compare(self.model.view(self.data),self.initial,candidate)
        self.assertAlmostEqual(result["gain"],self.model.score(candidate)-self.model.score(self.initial),places=6)
        self.assertLess(result["gain"],0)

    def test_zero_contact_expectation_is_present(self):
        self.assertGreater(np.sum(self.model.counts==0),0)
        self.assertGreater(np.sum(self.model.exposure[self.model.counts==0]),0)

    def test_contract_expand_preserves_source_orientation(self):
        cs=[{"length":1000} for _ in range(4)]
        seed=np.array([2,0,3,1],dtype=np.int32),np.array([-1,1,1,-1],dtype=np.int8)
        protected={base.edge(2,1,0,-1)}
        atoms=atomize(cs,seed,protected)
        initial=np.arange(len(atoms["chunks"]),dtype=np.int32),np.ones(len(atoms["chunks"]),dtype=np.int8)
        got=expand(initial,atoms)
        np.testing.assert_array_equal(got[0],seed[0]);np.testing.assert_array_equal(got[1],seed[1])
        self.assertTrue(protected<=base.adjacency(*expand(base.reverse(*initial,0,1),atoms)))

    def test_cluster_unit_is_molecule(self):
        a=cluster_stat(np.array([1.,1.,-1.,-1.]),np.array([0,0,1,1]),np.array([2.,2.]),0)
        b=cluster_stat(np.array([2.,-2.]),np.array([0,1]),np.array([2.,2.]),0)
        self.assertEqual(a,b)

    def test_zero_observations_do_not_imply_zero_uncertainty(self):
        r=cluster_stat(np.zeros(4),np.arange(4),np.ones(4),2.,model_variance=4.)
        self.assertEqual(r["standard_error"],2.)
        self.assertEqual(r["z"],-1.)

    def test_adaptive_windows_do_not_use_validation_coverage(self):
        altered={k:v[:100] for k,v in self.data.items()}
        candidate=base.reverse(*self.initial,2,5)
        a=self.model.compare(self.model.view(self.data),self.initial,candidate)["junctions"]
        b=self.model.compare(self.model.view(altered),self.initial,candidate)["junctions"]
        self.assertEqual([r["window_bp"] for r in a],[r["window_bp"] for r in b])

    def test_missing_is_not_zero_evidence(self):
        data,lengths=simulated(dropout=(3,))
        model=ContactModel(data,lengths,MODEL)
        self.assertIn(3,model.unobservable)
        self.assertTrue(np.all(model.exposure>0))
        self.assertFalse(np.any(model.owners[model.ca]==3))

    def test_recover_injected_inversion(self):
        validation,_=simulated(seed=2)
        corrupt=base.reverse(*self.initial,2,5)
        result,audit=search(self.model,self.model.view(self.data),self.model.view(validation),corrupt,SEARCH,DECISION)
        self.assertEqual(key(result),key(self.initial))
        self.assertTrue(audit["accepted"])

    def test_normal_layout_is_preserved(self):
        validation,_=simulated(seed=2)
        result,audit=search(self.model,self.model.view(self.data),self.model.view(validation),self.initial,SEARCH,DECISION)
        self.assertEqual(key(result),key(self.initial))


class ConditionalPrototypeTests(PrototypeTests):
    @classmethod
    def setUpClass(cls):
        from cphasing.algorithms.inversion.conditional_model import ConditionalModel
        cls.data,cls.lengths=simulated()
        cls.model=getattr(cls,"model_type",ConditionalModel)(cls.data,cls.lengths,MODEL)
        cls.initial=np.arange(len(cls.lengths),dtype=np.int32),np.ones(len(cls.lengths),dtype=np.int8)

    def test_recover_injected_inversion(self):
        # The conditional model deliberately discards pair-abundance evidence.
        # Verify recovery when independent spatial evidence meets its threshold.
        from cphasing.algorithms.inversion.conditional_model import ConditionalModel
        a,lengths=simulated(seed=11,depth=1280.)
        b,_=simulated(seed=12,depth=1280.)
        model=self.model.__class__(a,lengths,MODEL)
        corrupt=base.reverse(*self.initial,2,5)
        self.assertGreater(model.compare(model.view(b),corrupt,self.initial)["z"],DECISION["minimum_global_z"])
        result,audit=search(model,model.view(a),model.view(b),corrupt,SEARCH,DECISION)
        self.assertEqual(key(result),key(self.initial))

    def test_low_information_case_is_abstention_not_wrong_repair(self):
        validation,_=simulated(seed=2)
        corrupt=base.reverse(*self.initial,2,5)
        result,audit=search(self.model,self.model.view(self.data),self.model.view(validation),corrupt,SEARCH,DECISION)
        self.assertEqual(key(result),key(corrupt))
        self.assertTrue(any("validation:global_gain_uncertain" in r["reasons"] for r in audit["residual"]))


class ConcordancePrototypeTests(ConditionalPrototypeTests):
    from cphasing.algorithms.inversion.concordance_model import ConcordanceModel
    model_type=ConcordanceModel

    def test_low_information_case_is_abstention_not_wrong_repair(self):
        validation,_=simulated(seed=2)
        corrupt=base.reverse(*self.initial,2,5)
        result,audit=search(self.model,self.model.view(self.data),self.model.view(validation),corrupt,SEARCH,DECISION)
        self.assertEqual(key(result),key(corrupt))
        self.assertTrue(any("validation:direction_shape_uncertain" in r["reasons"] for r in audit["residual"]))


if __name__=="__main__":
    unittest.main()
