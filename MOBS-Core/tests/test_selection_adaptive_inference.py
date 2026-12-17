import unittest,copy,json
from fractions import Fraction as Q
from itertools import product
from mobs.selection_adaptive_inference import (adaptive_acquisition,verify_adaptive_acquisition,population_profile,verify_population_profile,_radius,_population_inputs)
from mobs.selection_obstruction import selection_job,verify_selection_job
from mobs.protocol import canonical

class AdaptiveInference(unittest.TestCase):
    def test_zero_budget(self):
        r=adaptive_acquisition([[0],[1]],[1],[[0,1],[1,0]],budget=0)
        self.assertEqual(r['certificate']['lower'],Q(1,2));self.assertEqual(r['adaptivity_gain'],[0,0])
    def test_free_query(self):
        r=adaptive_acquisition([[0],[1]],[0],[[0,1],[1,0]],budget=0)
        self.assertEqual(r['certificate']['upper'],0)
    def test_constant_query(self):
        r=adaptive_acquisition([[0],[0]],[0],[[0,1],[1,0]],budget=0)
        self.assertEqual(r['tree_count'],2)
    def test_adaptive_gain(self):
        X=list(product(range(2),repeat=3)); L=[[0,100] if (b if g else a)==0 else [100,0] for g,a,b in X]
        p=adaptive_acquisition(X,[1]*3,L,budget=2,max_trees=100000)
        self.assertLessEqual(p['certificate']['upper'],2);self.assertGreaterEqual(p['static_certificate']['lower'],Q(100,8));self.assertGreater(p['adaptivity_gain'][0],0)
        self.assertEqual(p,verify_adaptive_acquisition(X,[1]*3,L,p,budget=2,max_trees=100000))
    def test_invalid_budget(self):
        with self.assertRaises(ValueError):adaptive_acquisition([[0]],[1],[[1]],budget=-1)
    def test_cap(self):
        with self.assertRaises(ValueError):adaptive_acquisition([[0],[1]],[1],[[0,1],[1,0]],budget=1,max_trees=1)
    def test_tamper_tree(self):
        r=adaptive_acquisition([[0],[1]],[0],[[0,1],[1,0]],budget=0);r['support'][0]['tree']=['stop',0]
        with self.assertRaises(ValueError):verify_adaptive_acquisition([[0],[1]],[0],[[0,1],[1,0]],r,budget=0)
    def test_tamper_static(self):
        r=adaptive_acquisition([[0],[1]],[0],[[0,1],[1,0]],budget=0);r['static_certificate']['lower']=1
        with self.assertRaises(ValueError):verify_adaptive_acquisition([[0],[1]],[0],[[0,1],[1,0]],r,budget=0)
    def test_radius(self):
        for n in (1,10,100,1000):
            r=_radius(n,8,10000);self.assertTrue(r==1 or 2*n*r*r>=8)
    def test_one_sample_inconclusive(self):
        K=[[1],[1]];s=[[[[0],[1]]],[[[1],[0]]]];r=population_profile(K,s,bound=1)
        self.assertEqual(r['profile'][-1]['lower'],0);self.assertGreaterEqual(r['profile'][-1]['upper'],Q(1,2))
    def test_positive_pair(self):
        K=[[1],[1]];s=[[[[0]*100,[1]*100]],[[[1]*100,[0]*100]]];r=population_profile(K,s,bound=1)
        self.assertGreater(r['profile'][-1]['lower'],0);self.assertLessEqual(r['profile'][-1]['lower'],Q(1,2));self.assertEqual(r['critical_order_lower'],2);self.assertEqual(r,verify_population_profile(K,s,r,bound=1))
    def test_positive_collective(self):
        K=[[1]]*3;s=[[[[int(i==a)]*1000 for a in range(3)]] for i in range(3)];r=population_profile(K,s,bound=1)
        self.assertGreater(r['collective_excess'][0],0);self.assertEqual(r['critical_order_lower'],3)
    def test_one_action(self):
        p=population_profile([[1]],[[[[1]*10]]],bound=1);self.assertEqual(p['profile'],[dict(k=1,lower=0,upper=0)])
    def test_absolute(self):
        p=population_profile([[1]],[[[[1]*1000]]],bound=1,regret=False);self.assertGreater(p['profile'][0]['lower'],0)
    def test_stochastic(self):
        K=[['3/4','1/4'],['1/4','3/4']];s=[[[[int(i!=a)]*100 for a in range(2)] for _ in range(2)] for i in range(2)];p=population_profile(K,s,bound=1);self.assertLessEqual(p['profile'][-1]['lower'],Q(1,4));self.assertGreaterEqual(p['profile'][-1]['upper'],Q(1,4))
    def test_invalid_sample(self):
        for s in ([[[[2]]]],[[[[]]]],[[[[.2]]]]):
            with self.assertRaises(ValueError):population_profile([[1]],s,bound=1)
    def test_tamper_population(self):
        K=[[1],[1]];s=[[[[0],[1]]],[[[1],[0]]]];r=population_profile(K,s,bound=1);r['confidence']=1
        with self.assertRaises(ValueError):verify_population_profile(K,s,r,bound=1)
    def test_missing_population(self):
        K=[[1],[1]];s=[[[[0],[1]]],[[[1],[0]]]];r=population_profile(K,s,bound=1);r['upper_game']['records'].pop()
        with self.assertRaises(ValueError):verify_population_profile(K,s,r,bound=1)
    def test_roundtrip(self):
        for kind,params in [('selection_obstruction_adaptive',dict(features=[[0],[1]],costs=[1],losses=[[0,1],[1,0]],budget=1)),('selection_obstruction_population',dict(K=[[1],[1]],samples=[[[[0],[1]]],[[[1],[0]]]],bound=1))]:
            o=selection_job(kind,**params);self.assertEqual(canonical(verify_selection_job(o)),canonical(verify_selection_job(json.loads(canonical(o)))))
