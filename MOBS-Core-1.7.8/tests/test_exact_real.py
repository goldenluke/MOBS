import unittest,copy,json,random
from fractions import Fraction as Q
from unittest.mock import patch
from mobs.exact_real_benchmark import *
from mobs.exact_real_backend import sturm_count,isolate,value_term
from mobs.verify import verify_job
from mobs.protocol import canonical

class ExactRealTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(v) for k,v in cls.jobs.items()}
    def test_irrational_pair(self):
        s=self.r['irrational-pair'];self.assertTrue(s['truth']);self.assertEqual(s['witness'][0]['polynomial'],[-2,0,1]);self.assertEqual(s['witness'][1]['polynomial'],[-2,0,0,0,1])
    def test_irrational_infeasible(self):self.assertFalse(self.r['irrational-infeasible']['truth'])
    def test_strict(self):self.assertFalse(self.r['strict']['truth'])
    def test_boolean(self):self.assertTrue(self.r['boolean']['truth'])
    def test_universal_true(self):self.assertTrue(self.r['universal-true']['truth'])
    def test_universal_false(self):self.assertFalse(self.r['universal-false']['truth']);self.assertIsNotNone(self.r['universal-false']['witness'])
    def test_forall_exists_true(self):self.assertTrue(self.r['forall-exists-true']['truth'])
    def test_forall_exists_false(self):self.assertFalse(self.r['forall-exists-false']['truth'])
    def test_exists_forall_true(self):self.assertTrue(self.r['exists-forall-true']['truth'])
    def test_exists_forall_false(self):self.assertFalse(self.r['exists-forall-false']['truth'])
    def test_three_blocks(self):self.assertTrue(self.r['three-blocks']['truth'])
    def test_irrational_optimum(self):self.assertEqual(self.r['irrational-optimum']['value']['polynomial'],[-2,0,0,0,1]);self.assertEqual(self.r['irrational-optimum']['attainment'],'attained')
    def test_nonattainment(self):self.assertEqual(self.r['nonattainment']['attainment'],'not_attained');self.assertEqual(self.r['nonattainment']['value']['rational'],0)
    def test_unbounded(self):self.assertEqual(self.r['unbounded']['status'],'unbounded')
    def test_infeasible(self):self.assertEqual(self.r['infeasible']['status'],'infeasible')
    def test_interior(self):self.assertEqual(Q(self.r['interior']['value']['rational']),Q(1,16))
    def test_interval(self):
        a,b=self.r['interval-irrational']['bounds'];self.assertLessEqual(a**4,2);self.assertGreaterEqual(b**4,2);self.assertLessEqual(b-a,Q(1,4096))
    def test_collective(self):self.assertEqual(self.r['collective']['levels'],['compatible','compatible','incompatible']);self.assertEqual(self.r['collective']['critical_order'],3)
    def test_collective_exact(self):self.assertEqual(self.r['collective-exact']['value']['root'],1)
    def test_dynamic_incompatible(self):self.assertFalse(self.r['dynamic-incompatible']['truth'])
    def test_dynamic_irrational(self):self.assertEqual(self.r['dynamic-irrational']['value'],self.r['collective-exact']['value'])
    def test_dynamic_interior(self):self.assertEqual(self.r['dynamic-interior']['value']['rational'],Q(1,4))
    def test_dynamic_conditional(self):self.assertEqual(self.r['dynamic-conditional']['value']['rational'],1)
    def test_dynamic_cvar(self):self.assertEqual(self.r['dynamic-cvar']['value']['rational'],1)
    def test_dynamic_robust_true(self):self.assertTrue(self.r['dynamic-robust-true']['truth'])
    def test_dynamic_robust_false(self):self.assertFalse(self.r['dynamic-robust-false']['truth'])
    def test_isolate_fourth(self):
        l,u=self.r['isolate-fourth-root']['interval'];self.assertLess(l**4,2);self.assertGreater(u**4,2);self.assertLessEqual(u-l,Q(1,2**32))
    def test_isolate_repeated(self):
        l,u=self.r['isolate-repeated']['interval'];self.assertLess(l,0);self.assertLessEqual(u*u,2);self.assertGreaterEqual(l*l,2);self.assertEqual(self.r['isolate-repeated']['real_roots'],2)
    def test_sturm_three(self):self.assertEqual(sturm_count(list(map(Q,[0,-1,0,1]))),3)
    def test_sturm_no_roots(self):self.assertEqual(sturm_count(list(map(Q,[1,0,1]))),0)
    def test_rational_root(self):self.assertEqual(isolate({'polynomial':[-1,1],'root':1}),[1,1])
    def test_distinct_root_isolation(self):
        p=[0,-1,0,1]
        for i,v in enumerate([-1,0,1],1):
            l,u=isolate({'polynomial':p,'root':i},16);self.assertLessEqual(l,v);self.assertGreaterEqual(u,v)
    def test_invalid_root_index(self):
        with self.assertRaises(ValueError):value_term({'polynomial':[-2,0,1],'root':3})
    def test_invalid_candidate(self):
        f,p=audit_problem()
        with self.assertRaises(ValueError):exact_real_optimize(3,f,p,candidate={'rational':'1/8'})
    def test_invalid_range(self):
        with self.assertRaises(ValueError):exact_real_interval(2,irr_pair(),ser(var(2,1)),[0,1])
    def test_quantifiers_coverage(self):
        with self.assertRaises(ValueError):exact_real_decision(2,{'op':'true'},[qr('exists',0)])
    def test_invalid_atom(self):
        with self.assertRaises(ValueError):exact_real_decision(1,{'op':'atom','relation':'eq) (check-sat)','poly':[]})
    def test_invalid_power(self):
        with self.assertRaises(ValueError):exact_real_decision(1,{'op':'atom','relation':'eq','poly':[{'powers':[-1],'coefficient':1}]})
    def test_invalid_float(self):
        with self.assertRaises(ValueError):exact_real_decision(1,{'op':'atom','relation':'eq','poly':[{'powers':[0],'coefficient':0.1}]})
    def test_unknown_not_unsat(self):
        with patch('mobs.exact_real_contract.run',return_value=('unknown',None)):
            s=exact_real_decision(1,{'op':'true'})['summary'];self.assertEqual(s['status'],'unknown');self.assertIsNone(s['truth']);self.assertEqual(s['exact'],0)
    def test_tamper_witness(self):
        j=copy.deepcopy(self.jobs['exact-real/irrational-pair']);j['witness'][0]['root']=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_value(self):
        j=copy.deepcopy(self.jobs['exact-real/collective-exact']);j['candidate']={'rational':'1/8'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_truth(self):
        j=copy.deepcopy(self.jobs['exact-real/strict']);j['summary']['truth']=True
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['exact-real/collective']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_dynamic(self):
        j=copy.deepcopy(self.jobs['exact-real/dynamic-interior']);j['model']['horizon']=3
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_dynamic_game(self):
        j=copy.deepcopy(self.jobs['exact-real/dynamic-robust-true']);j['model']['threshold']='1/3'
        with self.assertRaises(ValueError):verify_job(j)
    def test_roundtrip(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_random_rational_feasibility(self):
        rng=random.Random(47)
        for _ in range(20):
            a=Q(rng.randrange(-8,9),3);b=Q(rng.randrange(-8,9),3);x,y=var(2,0),var(2,1);f=conj(atom(plus(x,const(2,-a))),atom(plus(y,const(2,-b))),atom(times(x,y),'ge'));self.assertEqual(exact_real_decision(2,f)['summary']['truth'],a*b>=0)
    def test_conditional_zero_evidence(self):
        G,W=binary();o=dict(kind='conditional',score=prob(0,'X'),evidence=ev(0,'X',1),minimum_evidence='3/4');self.assertEqual(exact_dynamic_causal(G,W,1,analysis='bounds',objective=o)['summary']['status'],'infeasible')
    def test_nonempty_game_domain(self):
        G,W=two_sources(True)
        with self.assertRaises(ValueError):exact_dynamic_game(G,W,2,[prob(0,'X')],1,constraints=constraints())

    def test_dynamic_numeric_profile(self):
        s=self.r['dynamic-profile'];self.assertEqual(s['critical_order'],3);self.assertEqual([x['rational'] for x in s['levels'][:2]],[0,0]);from mobs.exact_real_backend import compare_values;self.assertEqual(compare_values(s['levels'][2],s['collective_excess']),0)
    def test_tamper_dynamic_profile(self):
        j=copy.deepcopy(self.jobs['exact-real/dynamic-profile']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
