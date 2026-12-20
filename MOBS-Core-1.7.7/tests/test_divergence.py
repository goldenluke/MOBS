import unittest,copy,random,math
from fractions import Fraction as Q
from mobs.divergence import oracle,divergence_robust as solve
from mobs.divergence_contract import metric,upper,feasible,log_bounds,kl_bounds,calibrated_radii
from mobs.conditional_contract import max_tv
from mobs.conditional_benchmark import reveal,branch_cost
from mobs.expected_benchmark import optional
from mobs.divergence_benchmark import geometry
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads

class DivergenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base=solve([reveal()],[[0],[1]],radius='1/4')
        cls.rev=solve([reveal()],[[0],[1]],ambiguity='kl_reverse',radius='1/4',tol='1/100000')
    def test_w_discrete(self):self.assertEqual(verify_job(self.base)['bounds'],[Q(1,4)]*2)
    def test_geometry(self):self.assertEqual(solve([reveal()],[[0],[1]],radius='1/4',metrics=geometry())['summary']['bounds'],[Q(1,8)]*2)
    def test_zero(self):
        for k in ('wasserstein','kl_forward','kl_reverse'):
            self.assertEqual(solve([reveal()],[[0],[1]],ambiguity=k,radius=0)['summary']['bounds'],[0,0])
    def test_forward_support(self):self.assertEqual(solve([reveal()],[[0],[1]],ambiguity='kl_forward',radius=10)['summary']['bounds'],[0,0])
    def test_reverse_support(self):
        l,u=verify_job(self.rev)['bounds'];v=1-math.exp(-.25);self.assertLessEqual(float(l),v);self.assertGreaterEqual(float(u),v);self.assertLess(u-l,Q(1,10**6))
    def test_expected_cost(self):self.assertEqual(solve([optional()],[[0],[1]],radius='1/4',expected_budget='1/2')['summary']['bounds'],[Q(3,8)]*2)
    def test_infeasible_cost(self):self.assertEqual(solve([branch_cost()],[[0],[1]],ambiguity='kl_reverse',radius='1/4',expected_budget='1/8')['summary']['status'],'infeasible')
    def test_structural(self):self.assertEqual(solve([reveal()],[[0],[1]],radius=1,path_budget=0)['summary']['status'],'infeasible')
    def test_open(self):self.assertEqual(solve([reveal()],[[0],[1]],radius='1/4',rounds=1)['summary']['bounds'],[0,Q(1,4)])
    def test_roundtrip(self):
        for o in (self.base,self.rev):self.assertEqual(canonical(verify_job(json_loads(canonical(o)))),canonical(o['summary']))
    def test_transport_tamper(self):
        o=copy.deepcopy(self.base);o['subproblems']['0,1']['proofs'][0][0]['transport'][0][0]+=1
        with self.assertRaises(ValueError):verify_job(o)
    def test_kl_tamper(self):
        o=copy.deepcopy(self.rev);o['subproblems']['0,1']['proofs'][0][0]['q']=[Q(0),Q(1),Q(0),Q(0)]
        with self.assertRaises(ValueError):verify_job(o)
    def test_dual_tamper(self):
        o=copy.deepcopy(self.base);o['subproblems']['0,1']['proofs'][0][0]['multiplier']=-1
        with self.assertRaises(ValueError):verify_job(o)
    def test_missing_subfamily(self):
        o=copy.deepcopy(self.base);del o['subproblems']['0']
        with self.assertRaises(ValueError):verify_job(o)
    def test_bad_metric(self):
        with self.assertRaises(ValueError):metric(3,[[0,1,3],[1,0,1],[3,1,0]])
    def test_log_enclosures(self):
        from decimal import Decimal,localcontext
        with localcontext() as ctx:
            ctx.prec=65
            for x in [Q(1),Q(2),Q(1,10**9),Q(10**9),Q(3,7),Q(17,5),Q(999999,1000000)]:
                l,u=log_bounds(x);f=(Decimal(x.numerator)/Decimal(x.denominator)).ln();self.assertLessEqual(Decimal(l.numerator)/Decimal(l.denominator),f);self.assertGreaterEqual(Decimal(u.numerator)/Decimal(u.denominator),f);self.assertLessEqual(u-l,Q(2,10**15))
    def test_kl_infinity(self):self.assertIsNone(kl_bounds([Q(0),Q(1)],[Q(1),Q(0)]))
    def test_tv_equivalence(self):
        rng=random.Random(24)
        for _ in range(40):
            a=[rng.randrange(6) for _ in range(4)];a[0]+=1;p=[Q(x,sum(a)) for x in a];v=[Q(rng.randrange(-5,6)) for _ in a];r=Q(rng.randrange(9),8);C=metric(4);c=oracle('wasserstein',p,v,r,C);self.assertEqual(upper('wasserstein',p,v,r,c,C),sum(x*y for x,y in zip(max_tv(p,v,r),v)))
    def test_transport_lp(self):
        import numpy as np
        from scipy.optimize import linprog
        rng=random.Random(91);C=metric(3,[[0,1,3],[1,0,2],[3,2,0]])
        for _ in range(30):
            a=[rng.randrange(1,8) for _ in range(3)];p=[Q(x,sum(a)) for x in a];v=[Q(rng.randrange(-4,6)) for _ in a];r=Q(rng.randrange(9),4);cert=oracle('wasserstein',p,v,r,C)
            lp=linprog(-np.tile(list(map(float,v)),3),A_ub=[np.array(C,dtype=float).ravel()],b_ub=[float(r)],A_eq=np.kron(np.eye(3),np.ones((1,3))),b_eq=list(map(float,p)),bounds=(0,None),method='highs');self.assertTrue(lp.success);self.assertAlmostEqual(float(upper('wasserstein',p,v,r,cert,C)),-lp.fun,places=8)
    def test_forward_reverse_grid(self):
        p=[Q(1,4),Q(3,4)];v=[Q(1),Q(0)];r=Q(1,20)
        for k in ('kl_forward','kl_reverse'):
            c=oracle(k,p,v,r,None);U=upper(k,p,v,r,c);q=feasible(k,p,r,c)
            for j in range(101):
                z=[Q(j,100),1-Q(j,100)];b=kl_bounds(z,p) if k=='kl_forward' else kl_bounds(p,z)
                if b is not None and b[1]<=r:self.assertLessEqual(z[0],U)
            self.assertLess(U-q[0],Q(1,10**6))
    def test_calibration(self):
        c=calibrated_radii([[100,0],[10000,0],[0,0]],metrics={'2':[[0,2],[2,0]]});a,b,z=c['rows'];self.assertGreater(a['kl_reverse_radius'],b['kl_reverse_radius']);self.assertEqual(z['wasserstein_radius'],2);self.assertIsNone(z['kl_reverse_radius']);self.assertEqual(a['wasserstein_radius'],2*a['tv_radius'])
    def test_calibration_singleton(self):self.assertEqual(calibrated_radii([[0]])['rows'][0]['kl_reverse_radius'],0)
