import copy
import json
import unittest
from fractions import Fraction as Q
from itertools import combinations
from mobs.selection_obstruction import (solve_game,verify_game,partition_profile,verify_partition,stochastic_profile,verify_stochastic,feature_catalog,verify_feature_catalog,selection_job,verify_selection_job,perturbation_bounds)
from mobs.protocol import canonical

class SelectionObstruction(unittest.TestCase):
    def setUp(self):
        self.K=[[1],[1]]; self.L=[[[0,1]],[[1,0]]]
    def test_two(self):
        s=solve_game(self.K,self.L); self.assertTrue(s['exact']); self.assertEqual(s['lower'],Q(1,2));self.assertEqual(s['policy'],[[Q(1,2),Q(1,2)]])
    def test_collective(self):
        L=[[1,0,0],[0,1,0],[0,0,1]]; p=partition_profile(['x']*3,L);self.assertEqual([r['lower'] for r in p['profile']],[0,0,Q(1,3)]);self.assertEqual(p['critical_order'],3);self.assertEqual(verify_partition(['x']*3,L,p['records']),p)
    def test_distinct(self):
        p=partition_profile(['x','y'],[[0,1],[1,0]]); self.assertEqual(p['profile'][-1]['upper'],0);self.assertEqual(p['critical_order'],1)
    def test_noisy(self):
        s=solve_game([[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]],[[[0,1],[0,1]],[[1,0],[1,0]]]);self.assertEqual((s['lower'],s['upper']),(Q(1,4),Q(1,4)))
    def test_raw(self):
        L=[[[100,101]],[[1,0]]];self.assertEqual(solve_game(self.K,L,regret=False)['upper'],100);self.assertEqual(solve_game(self.K,L)['lower'],Q(1,2))
    def test_bad_policy(self):
        with self.assertRaises(ValueError):verify_game([[1]],[[[0,1]]],[[2,-1]],[1])
    def test_bad_prior(self):
        with self.assertRaises(ValueError):verify_game(self.K,self.L,[[Q(1,2)]*2],[1,1])
    def test_missing(self):
        p=partition_profile(['x']*2,[[0,1],[1,0]])
        with self.assertRaises(ValueError):verify_partition(['x']*2,[[0,1],[1,0]],p['records'][:-1])
    def test_tamper(self):
        p=partition_profile(['x']*2,[[0,1],[1,0]]);p['records'][-1]['lower']=0
        with self.assertRaises(ValueError):verify_partition(['x']*2,[[0,1],[1,0]],p['records'])
    def test_stochastic_profile(self):
        K=[['3/4','1/4'],['1/4','3/4'],['1/2','1/2']];L=[[[0,1]]*2,[[1,0]]*2,[[0,0]]*2];p=stochastic_profile(K,L); self.assertEqual(p,verify_stochastic(K,L,p['records']));self.assertEqual(p['profile'][-1]['lower'],Q(1,4));self.assertEqual(p['critical_order'],2)
    def test_helly(self):
        K=[[1,0]]*5;L=[[[i%2,1-i%2],[0,0]] for i in range(5)];p=stochastic_profile(K,L);self.assertEqual(p['helly_limit'],2);self.assertEqual(len(p['records']),15);self.assertEqual(p['profile'][-1]['upper'],Q(1,2));self.assertEqual(p,verify_stochastic(K,L,p['records']))
    def test_exhaustive_crosscheck(self):
        K=[[1,0],[0,1],['1/2','1/2'],['1/3','2/3']];L=[[[0,1],[1,0]],[[1,0],[0,1]],[[0,3],[2,0]],[[2,0],[0,2]]];p=stochastic_profile(K,L)
        for k,r in enumerate(p['profile'],1):
            expected=max(solve_game([K[i] for i in J],[L[i] for i in J])['lower'] for J in combinations(range(4),k));self.assertEqual(r['lower'],expected);self.assertTrue(r['exact'])
    def test_partition_vs_stochastic(self):
        K=[[1,0],[1,0],[0,1],[0,1]];L=[[0,1],[1,0],[0,2],[2,0]];a=partition_profile([0,0,1,1],L);b=stochastic_profile(K,[[r,r] for r in L]);self.assertEqual([r['lower'] for r in a['profile']],[r['lower'] for r in b['profile']])
    def test_missing_stochastic(self):
        p=stochastic_profile(self.K,self.L)
        with self.assertRaises(ValueError):verify_stochastic(self.K,self.L,p['records'][:-1])
    def test_duplicate_stochastic(self):
        p=stochastic_profile(self.K,self.L)
        with self.assertRaises(ValueError):verify_stochastic(self.K,self.L,p['records']+[p['records'][0]])
    def test_budget(self):
        with self.assertRaises(ValueError):stochastic_profile(self.K,self.L,max_subsets=2)
    def test_bad_kernel(self):
        with self.assertRaises(ValueError):solve_game([[2],[1]],self.L)
    def test_no_float(self):
        with self.assertRaises(ValueError):solve_game([[1.0],[1]],self.L)
    def test_catalog(self):
        X=[[0,0],[0,1]];c=[1,2];L=[[0,1],[1,0]];p=feature_catalog(X,c,L,eta='1/10');self.assertEqual(p['selected'],[1]);self.assertEqual(p['objective_lower'],Q(1,5));self.assertEqual(p['tolerance_cost_upper'],2);self.assertEqual(p,verify_feature_catalog(X,c,L,p['rows'],eta='1/10'))
    def test_catalog_missing(self):
        X=[[0],[1]];L=[[0,1],[1,0]];p=feature_catalog(X,[1],L)
        with self.assertRaises(ValueError):verify_feature_catalog(X,[1],L,p['rows'][:-1])
    def test_catalog_impossible(self):
        p=feature_catalog([[0],[0]],[1],[[0,1],[1,0]]);self.assertTrue(p['tolerance_infeasible']);self.assertIsNone(p['tolerance_cost_upper'])
    def test_roundtrip(self):
        o=selection_job('selection_obstruction_partition',contexts=[['x'],['x']],losses=[[0,1],[1,0]]);self.assertEqual(canonical(verify_selection_job(o)),canonical(verify_selection_job(json.loads(canonical(o)))))
    def test_job_summary_tamper(self):
        o=selection_job('selection_obstruction_stochastic',K=self.K,L=self.L);o['result']['critical_order']=1
        with self.assertRaises(ValueError):verify_selection_job(o)
    def test_radii(self):self.assertEqual(perturbation_bounds(self.K,self.L,['1/4','1/3']),[Q(1,2),Q(2,3)])
    def test_zero_action_dimension(self):
        p=stochastic_profile([[1],[1]],[[[1]],[[2]]],regret=False);self.assertEqual(p['helly_limit'],1);self.assertEqual(p['profile'][-1]['upper'],2)
