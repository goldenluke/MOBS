import unittest, copy,json
from fractions import Fraction as Q
from unittest.mock import patch
from mobs.automatic_algebraic_benchmark import *
from mobs.automatic_algebraic_contract import RangeProblem,scalar_model,path_check
from mobs.exact_real_backend import compare_values,isolate
from mobs.verify import verify_job
from mobs.protocol import canonical

class AutomaticAlgebraicTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(v) for k,v in cls.jobs.items()}
    def val(self,k,v):
        r=self.r[k];self.assertEqual(r['status'],'optimal');self.assertEqual(compare_values(r['value'],v),0)
    def rat(self,k,v):self.val(k,{'rational':v})
    def test_collective(self):self.val('collective',{'polynomial':[1,-8,4],'root':1});self.assertEqual(self.jobs['automatic-algebraic/collective']['discovery']['method'],'resultant projection')
    def test_interior(self):self.rat('interior','1/16')
    def test_irr_pair(self):self.val('irr-pair',{'polynomial':[-2,0,0,0,1],'root':2})
    def test_open_irr(self):self.val('open-irr',{'polynomial':[-2,0,1],'root':2});self.assertEqual(self.r['open-irr']['attainment'],'not_attained')
    def test_infinity(self):self.rat('infinity',0);self.assertEqual(self.r['infinity']['attainment'],'not_attained')
    def test_circle_max(self):self.val('circle-max',{'polynomial':[-2,0,1],'root':2})
    def test_circle_min(self):self.val('circle-min',{'polynomial':[-2,0,1],'root':1})
    def test_enum(self):self.val('enum-only',{'polynomial':[-2,0,1],'root':2});self.assertEqual(self.jobs['automatic-algebraic/enum-only']['discovery']['method'],'integer polynomial enumeration')
    def test_seventh_root(self):self.val('seventh-root',{'polynomial':[-2,0,0,0,0,0,0,1],'root':1})
    def test_disconnected(self):self.val('disconnected',{'polynomial':[-2,0,1],'root':2})
    def test_unbounded(self):self.assertEqual(self.r['unbounded']['status'],'unbounded')
    def test_infeasible(self):self.assertEqual(self.r['infeasible']['status'],'infeasible')
    def test_constant(self):self.rat('constant','3/7')
    def test_interval(self):
        r=self.r['interval'];self.assertEqual(r['status'],'interval');l,u=r['bounds'];self.assertLessEqual(l*l,2);self.assertGreaterEqual(u*u,2)
    def test_unknown(self):self.assertEqual(self.r['unknown']['status'],'unknown');self.assertEqual(self.r['unknown']['exact'],0)
    def test_range(self):self.assertEqual(self.r['range']['minimum']['value']['rational'],0);self.assertEqual(self.r['range']['maximum']['value']['rational'],2)
    def test_quantified(self):self.rat('quantified',1)
    def test_dynamic(self):self.val('dynamic-audit',{'polynomial':[1,-8,4],'root':1})
    def test_profile(self):
        r=self.r['dynamic-profile'];self.assertEqual(r['critical_order'],3);self.assertEqual(compare_values(r['levels'][2],{'polynomial':[1,-8,4],'root':1}),0);self.assertEqual(compare_values(r['collective_excess'],r['levels'][2]),0)
    def test_dynamic_interior(self):self.rat('dynamic-interior','1/4')
    def test_dynamic_game(self):self.rat('dynamic-game','1/2')
    def test_isolation(self):
        l,u=self.r['collective']['isolation'];self.assertLessEqual(u-l,Q(1,2**48));self.assertGreater(4*l*l-8*l+1,0);self.assertLess(4*u*u-8*u+1,0)
    def test_roundtrip(self):
        for k,j in self.jobs.items():self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_wrong_root(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/collective']);j['certificate']['value']['root']=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_bound(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/interior']);j['certificate']['value']={'rational':'1/20'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_attainment(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/open-irr']);j['certificate']['attainment']='attained';j['certificate'].pop('path')
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_path(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/infinity']);j['certificate']['path']['powers']=[1,1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_anchor(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/open-irr']);j['certificate']['path']['anchor']=[{'rational':0},{'rational':1}]
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_interval(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/interval']);j['certificate']['bounds']=[0,1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_forged_unbounded(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/constant']);j['certificate']={'status':'unbounded'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_dynamic_model(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/dynamic-audit']);j['inner']['model']['objective']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_profile_coverage(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/dynamic-profile']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_invalid_quantifiers(self):
        with self.assertRaises(ValueError):automatic_quantified_optimum(2,{'op':'true'},[qr('forall',0)])
    def test_primitive_normalization(self):self.assertEqual(normalized([8,0,-8,0,2]),[-2,0,1])
    def test_enum_cap(self):self.assertEqual(list(enumerate_polynomials(8,8,0)),[])
    def test_enum_covers_polynomial(self):self.assertIn((-2,0,1),list(enumerate_polynomials(2,2,500)))
    def test_no_projection_trust(self):
        j=copy.deepcopy(self.jobs['automatic-algebraic/collective']);j['discovery']={'untrusted':True};self.assertEqual(verify_job(j),j['summary'])
    def test_unknown_not_infeasible(self):
        with patch('mobs.automatic_algebraic_contract.run',return_value=('unknown',None)):
            j=automatic_algebraic_optimum(1,{'op':'true'},ser(var(1,0)));self.assertEqual(j['summary']['status'],'unknown')
