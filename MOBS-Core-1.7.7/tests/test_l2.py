import unittest,json,random
from fractions import Fraction as Q
from copy import deepcopy
from mobs.l2 import l2_robust,anchor
from mobs.l2_contract import sqrt_bounds,prepare_l2,support_lower,sq,loss_bounds
from mobs.l2_benchmark import models
from mobs.verify import verify_job
from mobs.protocol import canonical

class L2Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs={k:l2_robust(**v) for k,v in models().items()};cls.r={k:verify_job(v) for k,v in cls.jobs.items()}
    def b(self,k):return self.r[k]['bounds']
    def test_square_enclosures(self):
        rng=random.Random(42)
        for _ in range(200):
            x=Q(rng.randrange(0,10000),rng.randrange(1,1000));l,h=sqrt_bounds(x,12);self.assertLessEqual(l*l,x);self.assertGreaterEqual(h*h,x);self.assertLessEqual(h-l,Q(1,10**12))
        self.assertEqual(sqrt_bounds(Q(49,81)),(Q(7,9),Q(7,9)))
    def test_pythagorean(self):self.assertEqual(self.b('pythagorean'),[Q(5,2)]*2)
    def test_irrational_pair(self):
        r=self.r['irrational-pair'];self.assertEqual(r['exact_squared_value'],Q(1,2));l,u=r['bounds'];self.assertLess(l*l,Q(1,2));self.assertGreater(u*u,Q(1,2));self.assertTrue(r['algebraic_exact']);self.assertEqual(r['status'],'interval')
    def test_weighted_pair(self):self.assertEqual(self.r['weighted-pair']['exact_squared_value'],Q(2,9))
    def test_acute_triangle(self):
        r=self.r['acute-triangle'];self.assertEqual(r['profile']['exact_squared_levels'],[0,4,Q(169,36)]);self.assertEqual(r['profile']['algebraic_critical_order'],3)
    def test_right_triangle(self):self.assertEqual(self.b('right-triangle'),[Q(5,2)]*2)
    def test_obtuse_triangle(self):self.assertEqual(self.b('obtuse-triangle'),[Q(2)]*2)
    def test_tetrahedron(self):
        r=self.r['tetrahedron'];self.assertEqual(r['exact_squared_value'],3);self.assertEqual(r['profile']['algebraic_critical_order'],4)
    def test_box_boundary(self):self.assertEqual(self.r['box-boundary']['exact_squared_value'],8)
    def test_hidden_mixture(self):
        l,u=self.b('hidden-mixture');self.assertLessEqual(l*l,Q(1,2));self.assertGreaterEqual(u*u,Q(1,2));self.assertLess(u-l,Q(1,10**8));self.assertFalse(self.r['hidden-mixture']['algebraic_exact'])
    def test_hidden_triple(self):
        l,u=self.b('hidden-triple');self.assertLess(u-l,Q(1,100));self.assertLessEqual(l,u)
    def test_reveal(self):self.assertEqual(self.b('nominal-reveal'),[0,0]);self.assertEqual(self.b('noisy-reveal'),[Q(1,4)]*2)
    def test_tv(self):
        l,u=self.b('tv-vector');self.assertLessEqual(l*l,Q(1,8));self.assertGreaterEqual(u*u,Q(1,8));self.assertLess(u-l,Q(1,10**8))
    def test_wasserstein(self):self.assertEqual(self.b('wasserstein'),[Q(1,4)]*2)
    def test_kl(self):
        self.assertEqual(self.b('kl-forward'),[0,0]);l,u=self.b('kl-reverse');self.assertLess(u-l,Q(1,10**6));self.assertTrue(Q(221199,10**6)<l<u<Q(2212,10000))
    def test_persistent(self):self.assertEqual(self.b('persistent'),[0,0]);self.assertEqual(self.b('rectangular'),[Q(1,2)]*2)
    def test_segment(self):self.assertEqual(self.b('segment'),[Q(1,4)]*2)
    def test_budget(self):self.assertEqual(self.b('expected-budget'),[Q(1,4)]*2)
    def test_infeasible(self):
        for k in ('budget-infeasible','collective-budget','structural-infeasible'):self.assertEqual(self.r[k]['status'],'infeasible')
    def test_roundtrip(self):
        for k in ('tetrahedron','tv-vector','kl-reverse'):self.assertEqual(canonical(verify_job(json.loads(canonical(self.jobs[k])))),canonical(self.r[k]))
    def test_unit_ball_tamper(self):
        z=deepcopy(self.jobs['noisy-reveal']);p=z['subproblems']['0,1']['passes'][0]['dual'];next(x for x in p if x is not None)['directions'][0]=[2]
        with self.assertRaises(ValueError):verify_job(z)
    def test_radius_tamper(self):
        z=deepcopy(self.jobs['acute-triangle']);z['subproblems']['0,1,2']['algebraic']['squared']=4
        with self.assertRaises(ValueError):verify_job(z)
    def test_center_tamper(self):
        z=deepcopy(self.jobs['irrational-pair']);z['subproblems']['0,1']['algebraic']['center']=[0,0]
        with self.assertRaises(ValueError):verify_job(z)
    def test_weights_tamper(self):
        z=deepcopy(self.jobs['acute-triangle']);z['subproblems']['0,1,2']['algebraic']['weights']=[1,0,0]
        with self.assertRaises(ValueError):verify_job(z)
    def test_summary_tamper(self):
        z=deepcopy(self.jobs['irrational-pair']);z['summary']['exact_squared_value']=0
        with self.assertRaises(ValueError):verify_job(z)
    def test_support_random(self):
        spec,_,_,grid,_=prepare_l2(**models()['hidden-triple']);w=[Q(1,3)]*3;z=anchor(spec,w,grid);d=support_lower(spec,w,z['directions']);rng=random.Random(15)
        for _ in range(60):
            a=[Q(rng.randrange(401),100),Q(rng.randrange(301),100)];l=sum(w[x]*loss_bounds(spec,x,a)[0] for x in range(3));self.assertLessEqual(d,l)
    def test_l2_not_squared(self):
        # In a binary mixture with unequal masses, L2 selects the majority target.
        r=l2_robust([{'stop':True}],[[0],[1]],initial=[['3/4','1/4']],profile=False,resolution=2)['summary'];self.assertEqual(r['bounds'],[Q(1,4)]*2)
    def test_cardinal_pair_law(self):
        r=self.r['tetrahedron'];self.assertEqual(r['metric_pair_support_limit'],2);self.assertGreater(next(t['metric_pair_lower'] for t in r['laws'] if t['source']=='0,1,2,3' and t['order']==2),0)
    def test_bad_inputs(self):
        for kw in ({'digits':0},{'resolution':10000},{'box':[[0,0],[0,1]]}):
            with self.assertRaises(ValueError):l2_robust(**(models()['irrational-pair']|kw))
