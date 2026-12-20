import unittest,copy
from fractions import Fraction as Q
from itertools import combinations
from mobs.topology import topology,persistence
from mobs.topology_benchmark import boundary
from mobs.verify_topology import rank_bars
from mobs.verify import verify_job
from mobs.topology_contract import faces,closure

class Topology(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        P,g,s=boundary(2);cls.o=topology(P,g,s,thresholds=[0,Q(1,6)])
    def test_triangle(self):
        r=verify_job(self.o);self.assertEqual(r['exact_diagram'],[[0,0,None],[1,0,Q(1,6)]]);self.assertEqual(r['exact_births'],7)
    def test_tetrahedron(self):
        P,g,s=boundary(3);r=verify_job(topology(P,g,s));self.assertEqual(r['exact_diagram'],[[0,0,None],[2,0,Q(1,6)]])
    def test_boundary_four(self):
        P,g,s=boundary(4);r=verify_job(topology(P,g,s));self.assertEqual(r['exact_diagram'],[[0,0,None]]+[[2,0,Q(1,22)]]*3+[[3,Q(1,22),Q(1,6)]])
    def test_analytic_births(self):
        for p in (2,3,4):
            P,g,s=boundary(p);o=topology(P,g,s)
            for J in faces(p+1):
                k=len(J)-1;expected=max(Q(0),(Q(3,4)*k-Q(p,2))/(p+Q(k,2))) if p in J else Q(0)
                self.assertEqual(o['base']['births'][','.join(map(str,J))],[expected,expected])
    def test_interval_not_exact(self):
        o=copy.deepcopy(self.o);base=o['base'];c=base['certs']['0,1,2']['low'];c['p']=[Q(1)]+[Q(0)]*11;c['D']=Q(-1,2)
        base['births']['0,1,2']=[Q(0),Q(1,6)];base['lower_bars']=[[0,Q(0),None]]
        from mobs.topology_contract import filtration_summary
        B={tuple(map(int,k.split(','))):v for k,v in base['births'].items()};base['thresholds']=filtration_summary(3,B,o['thresholds'])
        r=verify_job(o);self.assertIsNone(r['exact_diagram']);self.assertEqual(r['max_birth_width'],Q(1,6));self.assertEqual(r['threshold_ranks'][0]['betti_lower'],[1,0,0]);self.assertFalse(r['threshold_ranks'][0]['exact'])
    def test_single_phase(self):
        r=verify_job(topology([[[1],[1]]],[0,1]));self.assertEqual(r['exact_diagram'],[[0,0,None]])
    def test_components(self):
        P=[[[1,0],[0,1]],[[0,1],[1,0]],[[1,0],[0,1]]];r=verify_job(topology(P,[0,1]));self.assertEqual(r['exact_diagram'],[[0,0,Q(1,2)],[0,0,None]])
    def test_ties(self):
        W={j:Q(0) for j in faces(5)};self.assertEqual(persistence(W),[[0,0,None]]);self.assertEqual(rank_bars(W),persistence(W))
    def test_rank_random(self):
        from random import Random
        r=Random(15)
        for n in range(2,7):
            W={}
            for j in faces(n):W[j]=max([Q(r.randrange(5),5)]+[W[j[:i]+j[i+1:]] for i in range(len(j)) if len(j)>1])
            self.assertEqual(rank_bars(W),persistence(W))
    def test_threshold(self):
        r=verify_job(self.o);self.assertEqual(r['thresholds'][0]['minimal_excluded_outer'],['0,1,2']);self.assertEqual(len(r['thresholds'][1]['inner']),7);self.assertEqual(r['threshold_ranks'][0]['betti_lower'],[1,1,0]);self.assertEqual(r['threshold_ranks'][1]['betti_lower'],[1,0,0])
    def test_closure(self):
        B={(0,):(0,0),(1,):(0,0),(2,):(0,0),(0,1):(Q(1,4),Q(3,4)),(0,2):(0,1),(1,2):(0,1),(0,1,2):(0,Q(1,2))};C=closure(3,B);self.assertEqual(C[(0,1)],(Q(1,4),Q(1,2)));self.assertEqual(C[(0,1,2)],(Q(1,4),Q(1,2)))
    def test_perturbation(self):
        P,g,s=boundary(2);R=copy.deepcopy(P);R[0][2]=[0,Q(3,4),0,Q(1,4),0];r=verify_job(topology(P,g,s,comparison=R));self.assertLessEqual(r['stability']['observed_birth_distance'],r['stability']['uniform_birth_bound'])
    def test_identity_comparison(self):
        P,g,s=boundary(2);r=verify_job(topology(P,g,s,comparison=P));self.assertEqual(r['stability']['uniform_birth_bound'],0)
    def test_bad_comparison(self):
        P,g,s=boundary(2)
        with self.assertRaises(ValueError):topology(P,g,s,comparison=P[:1])
    def test_bad_threshold(self):
        P,g,s=boundary(2)
        with self.assertRaises(ValueError):topology(P,g,s,thresholds=[-1])
    def test_missing_face(self):
        o=copy.deepcopy(self.o);del o['base']['certs']['0,1']
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_birth(self):
        o=copy.deepcopy(self.o);o['base']['births']['0,1,2']=[0,0]
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_bar(self):
        o=copy.deepcopy(self.o);o['base']['lower_bars'].pop()
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_threshold(self):
        o=copy.deepcopy(self.o);o['base']['thresholds'][0]['inner'].pop()
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_dual(self):
        o=copy.deepcopy(self.o);o['base']['certs']['0,1,2']['low']['p'][0]=-1
        with self.assertRaises(ValueError):verify_job(o)
