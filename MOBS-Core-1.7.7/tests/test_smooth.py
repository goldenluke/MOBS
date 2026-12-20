import copy,unittest
from fractions import Fraction as Q
from random import Random
from mobs.smooth import smooth_robust
from mobs.smooth_contract import prepare_smooth,loss_grad,weighted,tangent,curvature,enriched_menu
from mobs.smooth_benchmark import models,sharp
from mobs.dynamic_benchmark import leaf
from mobs.conditional_benchmark import reveal
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads

class SmoothTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs={k:smooth_robust(**v) for k,v in models().items()}
        cls.r={k:verify_job(v) for k,v in cls.jobs.items()}
    def bounds(self,k):return self.r[k]['bounds']
    def test_coarse_barycenter(self):
        self.assertEqual(self.bounds('quadratic-coarse'),[Q(1,4)]*2)
        p=self.r['quadratic-coarse']['subfamily_reports']['0,1']['passes'][0];self.assertEqual(p['grid_bounds'],[Q(1,2)]*2);self.assertEqual(p['mean_decoders'],[[Q(1,2)]])
    def test_quadratic(self):self.assertEqual(self.bounds('quadratic-fine'),[Q(1,4)]*2)
    def test_quartic(self):self.assertEqual(self.bounds('quartic'),[Q(1,16)]*2)
    def test_huber(self):self.assertEqual(self.bounds('huber'),[Q(3,32)]*2)
    def test_positive_power(self):self.assertEqual(self.bounds('one-sided'),[Q(1,8)]*2)
    def test_boundary(self):self.assertEqual(self.bounds('box-boundary'),[Q(4)]*2)
    def test_coupled(self):self.assertEqual(self.bounds('correlated-quadratic'),[Q(1)]*2)
    def test_separable(self):
        self.assertEqual(self.bounds('separable-vector'),[Q(1,2)]*2);self.assertEqual(self.r['separable-vector']['support_limit'],2)
    def test_irrational(self):
        for k in ('off-grid-coarse','off-grid-fine','off-grid-enriched'):
            d,u=self.bounds(k);self.assertLessEqual(d,3);self.assertGreaterEqual((3-d)**2,8);self.assertTrue(u>=3 or (3-u)**2<=8)
        d,u=self.bounds('off-grid-enriched');D,U=self.bounds('off-grid-coarse');self.assertGreaterEqual(d,D);self.assertLessEqual(u,U);self.assertLess(u-d,(U-D)/100)
    def test_heterogeneous(self):
        d,u=self.bounds('heterogeneous-quadratic');self.assertLessEqual(d,Q(1,9));self.assertEqual(u,Q(1,9))
    def test_sharp_vector(self):
        r=self.r['sharp-vector'];self.assertEqual(r['support_limit'],3);self.assertEqual([x['bounds'] for x in r['profile']['levels']],[[Q(0)]*2,[Q(0)]*2,[Q(1,9)]*2])
    def test_sharp_adaptive(self):
        r=self.r['sharp-adaptive'];self.assertEqual(r['support_limit'],4);self.assertEqual([x['bounds'] for x in r['profile']['levels']],[[Q(0)]*2]*3+[[Q(1,8)]*2])
    def test_tv_wasserstein(self):
        for k in ('tv-quadratic','wasserstein-quadratic'):
            d,u=self.bounds(k);self.assertLessEqual(d,Q(3,16));self.assertEqual(u,Q(3,16))
    def test_kl(self):
        import math
        from scipy.optimize import brentq
        r=1-math.exp(-.25);d,u=map(float,self.bounds('kl-reverse'));self.assertLessEqual(d,r*(1-r));self.assertGreaterEqual(u,r*(1-r))
        p=.25;q=brentq(lambda z:z*math.log(z/p)+(1-z)*math.log((1-z)/(1-p))-.05,p,.5);d,u=map(float,self.bounds('kl-forward'));self.assertLessEqual(d,q*(1-q));self.assertGreaterEqual(u,q*(1-q))
    def test_persistent_rectangular(self):
        self.assertEqual(self.bounds('persistent'),[Q(0)]*2);self.assertEqual(self.bounds('rectangular'),[Q(1,4)]*2)
    def test_segment(self):self.assertEqual(self.bounds('continuous-interior'),[Q(3,16)]*2)
    def test_budget(self):
        d,u=self.bounds('expected-budget');self.assertLessEqual(d,Q(1,8));self.assertEqual(u,Q(1,8))
    def test_infeasible(self):
        for k in ('budget-infeasible','collective-budget-conflict','structural-infeasible'):self.assertEqual(self.r[k]['status'],'infeasible')
        self.assertEqual(self.r['collective-budget-conflict']['profile']['infeasibility_order'],[2,2])
    def test_serialized(self):
        for k in ('quadratic-coarse','tv-quadratic','kl-reverse','continuous-interior','structural-infeasible'):
            self.assertEqual(canonical(verify_job(json_loads(canonical(self.jobs[k])))),canonical(self.r[k]))
    def test_tamper_anchor(self):
        o=copy.deepcopy(self.jobs['quadratic-coarse']);o['subproblems']['0,1'][0]['anchors'][0]=[2]
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_summary(self):
        o=copy.deepcopy(self.jobs['quartic']);o['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_menu(self):
        o=copy.deepcopy(self.jobs['off-grid-enriched']);o['subproblems']['0,1'][1]['extra_actions'][0]=[2]
        with self.assertRaises(ValueError):verify_job(o)
    def test_invalid_convexity(self):
        for t in (dict(direction=[1],power=3),dict(direction=[1],weight=-1),dict(direction=[1],kind='huber',delta=0)):
            with self.assertRaises(ValueError):smooth_robust([leaf()],[[0]],box=[[0,1]],terms=[[t]])
    def test_bregman(self):
        r=self.r['bregman-quartic'];self.assertIsNotNone(r['bounds'][1]);m=self.jobs['bregman-quartic']['model'];self.assertEqual(loss_grad(m,0,[Q(0)]),(Q(0),[Q(0)]));self.assertEqual(loss_grad(m,1,[Q(1)]),(Q(0),[Q(0)]));self.assertNotEqual(loss_grad(m,0,[Q(1)])[0],loss_grad(m,1,[Q(0)])[0])
    def test_rounding_and_convexity(self):
        # Independent coordinate-by-coordinate interpolation on 80 rational points.
        terms=[[dict(direction=[2,-1],power=4,offset='1/3'),dict(direction=[1,2],kind='huber',delta='1/2'),dict(direction=[-1,1],kind='positive_power',power=3),dict(direction=[1,1],kind='bregman_power',power=4,offset=1)]]
        s,b,ts,g,L,e=prepare_smooth([leaf()],[[0,0]],box=[[-1,1],[-1,1]],terms=terms,resolution=[4,5]);rng=Random(18614)
        from itertools import product
        for _ in range(80):
            x=[Q(rng.randint(-100,100),100) for j in range(2)];opts=[]
            for z,(l,h),k in zip(x,s['box'],s['resolution']):
                v=(z-l)*k/(h-l);i=min(k-1,int(v));f=v-i;opts.append([(l+(h-l)*Q(i,k),1-f),(l+(h-l)*Q(i+1,k),f)])
            avg=sum(w*v*loss_grad(s,0,[a,b])[0] for (a,w),(b,v) in product(*opts));f,d=loss_grad(s,0,x);self.assertGreaterEqual(avg,f);self.assertLessEqual(avg-f,e[0]);y=[Q(rng.randint(-100,100),100) for j in range(2)];self.assertGreaterEqual(loss_grad(s,0,y)[0],f+sum(v*(b-a) for v,a,b in zip(d,x,y)))
    def test_law_consistency(self):
        for r in self.r.values():
            if 'profile' in r:
                for d,z in zip(r['cardinal_lower'],r['profile']['levels']):
                    if z['bounds'] is not None and z['bounds'][1] is not None:self.assertLessEqual(d,z['bounds'][1])
    def test_rounding_rate(self):
        self.assertEqual(self.r['quadratic-coarse']['uniform_rounding_error']/self.r['quadratic-fine']['uniform_rounding_error'],16)
    def test_refinement_nested(self):
        for k in ('off-grid-enriched','heterogeneous-quadratic','expected-budget'):
            p=self.jobs[k]['subproblems']['0,1'];self.assertGreater(len(p),1)
            for a,b in zip(p,p[1:]):self.assertEqual(a['extra_actions'],b['extra_actions'][:len(a['extra_actions'])])

if __name__=='__main__':unittest.main()
