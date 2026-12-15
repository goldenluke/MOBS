import copy,unittest
from fractions import Fraction as Q
from mobs.robust_cardinal import robust_cardinal_law,pack
from mobs.robust_cardinal_benchmark import models
from mobs.verify import verify_job
from mobs.verify_robust_cardinal import packing_summary
from mobs.protocol import canonical,json_loads

class RobustCardinalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs={k:robust_cardinal_law(v) for k,v in models().items()}
    def r(self,k):return self.jobs[k]['summary']
    def profile(self,k):return [x['lower'] for x in self.r(k)['levels']]
    def test_fixed_sharp(self):
        r=self.r('sharp-fixed-two-models');self.assertEqual(r['plan_count'],2);self.assertEqual(r['support_limit'],4);self.assertEqual(r['sources'][-1]['models'],2);self.assertEqual(self.profile('sharp-fixed-two-models'),[0,0,0,Q(1,4)])
    def test_continuum_sharp(self):self.assertEqual(self.profile('sharp-continuous'),[0,0,0,Q(1,4)])
    def test_vector_sharp(self):
        r=self.r('sharp-vector');self.assertEqual(r['support_limit'],6);self.assertEqual(self.profile('sharp-vector'),[0]*5+[Q(1,6)])
    def test_l1(self):self.assertEqual(self.r('menu-l1')['support_limit'],4)
    def test_star_positive(self):self.assertEqual(self.profile('star-fixed'),[0,Q(1,5),Q(1,3),Q(3,7),Q(1,2)])
    def test_tv(self):self.assertEqual(self.profile('star-tv'),[Q(1,20),Q(119,480),Q(219,580),Q(319,680),Q(1,2)])
    def test_global_only(self):
        r=self.r('star-global-only');self.assertFalse(r['full_profile']);self.assertEqual(len(r['sources']),1);self.assertEqual(self.profile('star-global-only'),[0,Q(1,5),Q(1,3),Q(3,7),Q(1,2)])
        self.assertTrue(all(a<=b for a,b in zip(self.profile('star-global-only'),self.profile('star-tv'))))
    def test_interior(self):self.assertEqual(self.profile('continuous-interior'),[Q(1,4)]*2)
    def test_rectangular(self):self.assertEqual(self.profile('rectangular'),[0,Q(1,2)])
    def test_budget_correction(self):
        r=self.r('budget-correction');z=r['sources'][-1];self.assertEqual(z['gross'],Q(1,2));self.assertEqual(sum(z['offset']),Q(1,8));self.assertEqual(r['bounds'],[Q(3,8)]*2);self.assertFalse(r['laws'])
    def test_budget_conflict(self):
        r=self.r('budget-conflict');self.assertFalse(r['levels'][0]['infeasible']);self.assertTrue(r['levels'][1]['infeasible'])
    def test_interior_budget(self):self.assertTrue(self.r('continuous-budget')['levels'][0]['infeasible'])
    def test_structural(self):self.assertEqual(self.r('structural')['law_status'],'structural_infeasible')
    def test_wasserstein(self):self.assertEqual(self.profile('wasserstein'),[Q(1,4)]*2)
    def test_kl_intervals(self):
        for k in ('kl-reverse','kl-forward'):
            r=self.r(k);self.assertLess(r['bounds'][0],r['bounds'][1]);self.assertLess(r['bounds'][1]-r['bounds'][0],Q(1,10**7))
    def test_pack_tamper(self):
        j=copy.deepcopy(self.jobs['star-fixed']);j['packings']['0,1,2,3,4']={'1':'1'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_pack_support(self):
        with self.assertRaises(ValueError):packing_summary({1:0,2:0,3:1},{'3':1},[Q(1,2)]*2,[0,0],1,1)
    def test_pack_coverage(self):
        j=copy.deepcopy(self.jobs['star-fixed']);j['packings'].pop('0,1,2,3,4')
        with self.assertRaises(ValueError):verify_job(j)
    def test_summary_tamper(self):
        j=copy.deepcopy(self.jobs['star-fixed']);j['summary']['support_limit']=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_nested_tamper(self):
        j=copy.deepcopy(self.jobs['sharp-fixed-two-models']);j['robust']['subproblems']['0,1,2,3']['master']['prior']=[1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_rational_roundtrip(self):
        for k in ('star-fixed','continuous-interior','budget-correction'):
            j=self.jobs[k];self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
    def test_packing_exact(self):
        cap={1:Q(1,4),2:Q(1,4),3:Q(1)};w=pack(cap,2,2);z,m=packing_summary(cap,w,[Q(1,2)]*2,[0,0],Q(1),2);self.assertEqual(m,1);self.assertEqual(z[0]['packed_gross'],Q(1,2))
    def test_budget_zero_prior_infeasibility(self):
        z,m=packing_summary({1:Q(1,2),2:Q(1,2),3:Q(1)},{'1':'1/2','2':'1/2'},[0,0],[Q(1,4)]*2,Q(1),2);self.assertTrue(z[0]['infeasibility'])
