import copy, unittest
from fractions import Fraction as Q
from unittest.mock import patch
from mobs.adaptive_cad import *
from mobs.adaptive_cad_benchmark import cases
from mobs.adaptive_cad_contract import settings,stage_limits,features,feedback_order
from mobs.cad_contract import raw_eliminate,options
from mobs.exact_real_contract import var,atom,conj,disj,plus,ser
from mobs.partial_cad import partial_cad_eliminate
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job


def run(name,**kw):
    m=cases()[name];m.update(kw);return globals()[m.pop('kind')](**m)

class AdaptiveCAD(unittest.TestCase):
    def r(self,n,**kw):return run(n,**kw)['summary']
    def test_equational(self):self.assertEqual(self.r('square-root-qe')['selected_route'],'equational')
    def test_partial(self):self.assertEqual(self.r('inequalities')['selected_route'],'partial')
    def test_local(self):self.assertEqual(self.r('shared-parameter-five')['selected_route'],'local')
    def test_integral(self):self.assertEqual(self.r('constant-true')['selected_route'],'integral')
    def test_nul(self):
        r=self.r('nullification');self.assertEqual(r['attempts'][0]['status'],'unknown');self.assertEqual(r['selected_route'],'partial')
    def test_forced(self):
        for route in ('integral','partial','equational','local'):
            with self.subTest(route=route):self.assertEqual(self.r('forced-'+route)['selected_route'],route)
    def test_full_fallback(self):
        r=self.r('fallback-full-to-partial');self.assertTrue(r['truth']);self.assertEqual([(a['route'],a['status']) for a in r['attempts']],[('integral','unknown'),('partial','decided')])
    def test_no_eq(self):
        r=self.r('fallback-no-equation');self.assertTrue(r['truth']);self.assertEqual(r['selected_route'],'partial');self.assertIn('EC',r['attempts'][0]['reason'])
    def test_local_fallback(self):
        r=self.r('fallback-local-cap');self.assertEqual(r['selected_route'],'partial');self.assertEqual(r['attempts'][0]['status'],'unknown')
    def test_escalation(self):
        r=self.r('budget-escalation');self.assertTrue(r['truth']);self.assertEqual([a['divisor'] for a in r['attempts']],[16,1])
    def test_attempt_cap(self):
        r=self.r('attempt-cap');self.assertEqual(r['status'],'unknown');self.assertIsNone(r['truth']);self.assertEqual(len(r['attempts']),1)
    def test_all_unknown(self):
        r=self.r('budget');self.assertIsNone(r['selected_route']);self.assertEqual(r['exact'],0);self.assertIsNone(r['formula'])
    def test_collective(self):self.assertEqual(self.r('collective')['value'],{'polynomial':[1,-8,4],'root':1})
    def test_tower(self):self.assertEqual(self.r('irrational-optimum')['value'],{'polynomial':[-2,0,0,0,1],'root':2})
    def test_circle(self):self.assertEqual(self.r('circle-maximum')['value'],{'polynomial':[-2,0,1],'root':2})
    def test_open(self):self.assertEqual(self.r('open-irrational')['attainment'],'not_attained')
    def test_infinity(self):
        r=self.r('infinity-path');self.assertEqual(r['value'],{'rational':Q(0)});self.assertEqual(r['attainment'],'not_attained')
    def test_empty(self):self.assertEqual(self.r('empty')['status'],'infeasible')
    def test_unbounded(self):self.assertEqual(self.r('unbounded')['status'],'unbounded')
    def test_quantified_optimum(self):self.assertEqual(self.r('quantified-optimum')['value'],{'rational':Q(1)})
    def test_profile(self):
        r=self.r('profile');self.assertEqual(r['levels'],['compatible','compatible','incompatible']);self.assertEqual(r['critical_order'],3);self.assertEqual(sum(r['selected_routes'].values()),7)
    def test_universal_false(self):self.assertFalse(self.r('forall-exists-false')['truth'])
    def test_universal_true(self):self.assertTrue(self.r('forall-exists-true')['truth'])
    def test_exists_forall_false(self):self.assertFalse(self.r('exists-forall-false')['truth'])
    def test_three_blocks(self):self.assertTrue(self.r('three-blocks')['truth'])
    def test_sparse(self):self.assertTrue(self.r('sparse-order')['truth'])
    def test_lazy(self):self.assertTrue(self.r('lazy-seven')['truth'])
    def test_guarded(self):
        r=self.r('guarded-connected');x=var(1,0);f=atom(x,'ge');g=r['formula'];xor=disj(conj(f,dict(op='not',arg=g)),conj(g,dict(op='not',arg=f)));self.assertFalse(partial_cad_eliminate(1,xor)['summary']['truth'])
    def test_free_order(self):
        m=cases()['reordered-free'];m.pop('kind');r=adaptive_cad_eliminate(**m)['summary'];self.assertEqual(r['free_variables'],[1,0]);self.assertEqual(r['status'],'eliminated')
    def test_budget_bounds(self):
        lim=options({'max_cells':17});b=stage_limits(lim,4);self.assertEqual(b['max_cells'],4);self.assertEqual(lim['max_cells'],17);self.assertEqual(b['max_degree'],lim['max_degree'])
    def test_feedback_projection(self):self.assertEqual(feedback_order(['integral','local','partial'],'projection count cap',settings()),['local','partial','integral'])
    def test_feedback_cells(self):self.assertEqual(feedback_order(['integral','partial','equational'],'cell cap',settings()),['equational','partial','integral'])
    def test_features(self):
        m=cases()['shared-parameter-five'];m.pop('kind');f=features(raw_eliminate(**m));self.assertEqual(len(f['components']),5);self.assertEqual(f['free'],1)
    def test_route_duplicates(self):
        with self.assertRaises(ValueError):settings(routes=['partial','partial'])
    def test_invalid_route(self):
        with self.assertRaises(ValueError):settings(routes=['z3'])
    def test_invalid_budget(self):
        with self.assertRaises(ValueError):settings(budget_divisors=[1,4])
    def test_invalid_attempt(self):
        with self.assertRaises(ValueError):settings(max_attempts=0)
    def test_invalid_fallback(self):
        with self.assertRaises(ValueError):settings(local_options={'fallback':True})
    def test_replay(self):
        j=run('fallback-full-to-partial');self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
    def test_tamper_route(self):
        j=run('square-root-qe');j['summary']['selected_route']='integral'
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_trace(self):
        j=run('fallback-full-to-partial');j['certificate']['attempts'].pop(0)
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_formula(self):
        j=run('square-root-qe');j['summary']['formula']={'op':'true'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_proof(self):
        j=run('forced-integral');j['certificate']['attempts'][0]['proof']['cells'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_model(self):
        j=run('square-root-qe');j['model']['elimination']['formula']={'op':'false'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_unknown(self):
        j=run('attempt-cap');j['summary']['truth']=False
        with self.assertRaises(ValueError):verify_job(j)
    def test_no_z3(self):
        # Prohibit construction of the external backend; SymPy remains required.
        with patch('mobs.exact_real_backend.run',side_effect=AssertionError('Z3 used')):
            self.assertTrue(verify_job(run('irrational-tower'))['truth'])

if __name__=='__main__':unittest.main()
