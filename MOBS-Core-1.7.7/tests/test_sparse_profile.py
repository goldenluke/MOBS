import unittest,copy
from fractions import Fraction as Q
from itertools import combinations
from random import Random
from mobs.sparse_profile import sparse_profile
from mobs.cover_profile import density_profile
from mobs.verify import verify_job
from mobs.adaptive_profile import adaptive_profile
from mobs.cardinal_benchmark import models
from mobs.sparse_benchmark import mixtures,cover_graph
from mobs.dynamic_benchmark import leaf
from mobs.vector import hypergraph
from mobs.protocol import canonical
import json

class SparseTests(unittest.TestCase):
    def test_rank2_30(self):
        r=verify_job(sparse_profile(mixtures(30)));self.assertEqual(r['solves'],31);self.assertEqual(r['critical_order'],[2,2]);self.assertEqual(r['levels'][0]['bounds'],[Q(14,29)]*2);self.assertEqual(r['levels'][-1]['bounds'],[Q(1,2)]*2)
    def test_rank1_30(self):
        r=verify_job(sparse_profile(mixtures(30)|{'initial':[[Q(1,3),Q(2,3)]]*30}));self.assertEqual(r['solves'],1);self.assertEqual(r['critical_order'],[1,1])
    def test_exact_full_controls(self):
        for name in ('star-5','collision-4','collision-6','collision-5-odd','menu-6','context','moving-context','aging','rank-one','rank-one-menu','budget-conflict','expected'):
            with self.subTest(name=name):
                m=models()[name];a=verify_job(sparse_profile(m));b=verify_job(adaptive_profile(m));self.assertEqual([x['bounds'] for x in a['levels']],[x['bounds'] for x in b['levels']]);self.assertEqual(a['critical_order'],b['critical_order']);self.assertEqual(a['infeasibility_order'],b['infeasibility_order'])
    def test_infinite_intervals(self):
        for name in ('infinite','infinite-mixtures'):
            a=verify_job(sparse_profile(models()[name]));self.assertEqual(a['critical_order'],[2,2]);self.assertEqual(a['levels'][-1]['status'],'interval')
    def test_interrupted(self):
        a=verify_job(sparse_profile(models()['collision-6'],max_solves=3));self.assertLessEqual(a['solves'],3);self.assertTrue(any(x['status']=='interval' for x in a['levels']));self.assertEqual(a['levels'][-1]['bounds'],[Q(1,6)]*2)
    def test_no_scan(self):
        r=verify_job(sparse_profile(models()['collision-6'],max_candidates=3));self.assertEqual(r['solves'],1);self.assertEqual(r['examined_candidates'],0);self.assertEqual(r['levels'][0]['bounds'],[0,Q(1,6)])
    def test_deleted_candidate(self):
        o=sparse_profile(mixtures(6));o['subproblems'].pop('2');self.assertRaises(ValueError,verify_job,o)
    def test_wrong_saturation(self):
        o=sparse_profile(mixtures(6));o['summary']['saturation_cap']=1;self.assertRaises(ValueError,verify_job,o)
    def test_wrong_model(self):
        o=sparse_profile(mixtures(6));o['subproblems']['0']['initial']=[[1,0]];self.assertRaises(ValueError,verify_job,o)
    def test_serialized(self):
        o=sparse_profile(mixtures(8));self.assertEqual(canonical(verify_job(o)),canonical(verify_job(json.loads(canonical(o)))))
    def test_structural_infeasibility(self):
        from mobs.dynamic_benchmark import node
        m=dict(kind='dynamic',tree=node('pay',[[[1,0],[0,1]]],cost=1),g=[0,1],budget=0)
        r=verify_job(sparse_profile(m));self.assertEqual(r['solves'],1);self.assertEqual(r['infeasibility_order'],[1,1])
    def test_discounted_expected(self):
        from mobs.infinite_benchmark import blind
        m=dict(kind='expected_discounted_cost',actions=blind([[Q(1,2)]*2]*2,1),g=[0,1],discount=Q(1,2),horizon=2,expected_budget=2)
        a=verify_job(sparse_profile(m));b=verify_job(adaptive_profile(m));self.assertEqual([x['bounds'] for x in a['levels']],[x['bounds'] for x in b['levels']])
    def test_random_mixtures(self):
        rng=Random(170)
        for _ in range(5):
            I=[]
            for i in range(6):
                x=[rng.randint(0,8) for _ in range(3)];I.append([Q(v,sum(x) or 1) for v in (x if sum(x) else [1,0,0])])
            m=dict(kind='dynamic',tree=leaf(),g=[0,1,3],initial=I,budget=0)
            a=verify_job(sparse_profile(m));b=verify_job(adaptive_profile(m));self.assertEqual([x['bounds'] for x in a['levels']],[x['bounds'] for x in b['levels']])

class CoverTests(unittest.TestCase):
    def test_exhaustive(self):
        rng=Random(123)
        for n in range(2,9):
            for rep in range(4):
                C=list(range(min(2,n)));E=[(T,rng.randint(0,5)) for T in combinations(range(n),2) if set(T)&set(C)];W=[rng.randint(1,4) for _ in range(n)] if rep%2 else [1]*n
                a=verify_job(density_profile(n,E,C,W))['levels'];b=[]
                for k in range(1,n+1):b.append(max(Q(sum(w for T,w in E if set(T)<=set(J)),sum(W[i] for i in J)) for j in range(1,k+1) for J in combinations(range(n),j)))
                self.assertEqual(a,b)
    def test_hypergraph_realization(self):
        E=[((0,1,2),2),((0,1,3),3),((0,2,4),1)];W=[1,2,1,3,2];r=verify_job(density_profile(5,E,[0,1,2],W));h=verify_job(hypergraph(5,2,E,W));self.assertEqual(r['levels'],[Q(x) for x in h['density']])
    def test_invalid_cover(self):
        self.assertRaises(ValueError,density_profile,4,[((1,2),1)],[0])
    def test_no_edges(self):
        r=verify_job(density_profile(10,[],[]));self.assertEqual(r['levels'],[0]*10)
    def test_fractional(self):
        r=verify_job(density_profile(3,[((0,1),Q(3,7)),((0,2),Q(4,9))],[0],[Q(2,3),Q(3,5),Q(4,7)]));self.assertEqual(r['levels'][-1],max(Q(3,7)/(Q(2,3)+Q(3,5)),Q(4,9)/(Q(2,3)+Q(4,7)),(Q(3,7)+Q(4,9))/(Q(2,3)+Q(3,5)+Q(4,7))))
    def test_tampered_value(self):
        o=density_profile(**cover_graph(10,2));o['levels'][1]['value']=0;self.assertRaises(ValueError,verify_job,o)
    def test_tampered_upper(self):
        o=density_profile(4,[((0,1),1),((0,2),3)],[0]);o['levels'][1].update(value=Q(1,2),witness=[0,1]);self.assertRaises(ValueError,verify_job,o)
    def test_large(self):
        r=verify_job(density_profile(**cover_graph(120,5)));self.assertEqual(r['cover_configurations'],32);self.assertEqual(len(r['levels']),120)
    def test_roundtrip(self):
        o=density_profile(**cover_graph(9,2),vertex_weights=[1,2,3]*3);self.assertEqual(canonical(verify_job(o)),canonical(verify_job(json.loads(canonical(o)))))
