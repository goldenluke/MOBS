import copy,unittest
from fractions import Fraction as Q
from unittest.mock import patch
from mobs.learned_cad import (learned_cad_eliminate,learned_cad_optimize,learned_cad_quantified_optimum,learned_cad_profile,learned_cad_fit,learned_cad_update,learned_cad_rank,learned_cad_collect)
from mobs.learned_cad_contract import telemetry,validate_model,fingerprint,distance,WIDTH
from mobs.learned_cad_benchmark import synthetic_model, cases
from mobs.learned_cad_training import ROWS
from mobs.adaptive_cad_contract import settings,ROUTES
from mobs.cad_contract import raw_eliminate
from mobs.cad_benchmark import cases as base
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job


def spec(name='square-root-qe'):
    s=base()[name].copy();s.pop('kind');return s


def raw(name='square-root-qe'):return raw_eliminate(**spec(name))


def job(name='square-root-qe',**kwargs):return learned_cad_eliminate(**spec(name),**kwargs)


class TestLearning(unittest.TestCase):
    def test_canonical_training(self):self.assertEqual(learned_cad_fit(ROWS),learned_cad_fit(list(reversed(ROWS))))
    def test_empty_model(self):self.assertEqual(learned_cad_fit()['rows'],[])
    def test_frozen_hash(self):self.assertEqual(fingerprint(learned_cad_fit(ROWS)),fingerprint(learned_cad_fit(ROWS)))
    def test_duplicate(self):
        with self.assertRaises(ValueError):learned_cad_fit([ROWS[0],ROWS[0]])
    def test_inconsistent_group(self):
        r=ROWS[0];s=dict(r,route=next(a for a in ROUTES if a!=r['route']),group='other')
        with self.assertRaises(ValueError):learned_cad_fit([r,s])
    def test_negative_cost(self):
        with self.assertRaises(ValueError):learned_cad_fit([dict(ROWS[0],cost=-1)])
    def test_boolean_cost(self):
        with self.assertRaises(ValueError):learned_cad_fit([dict(ROWS[0],cost=True)])
    def test_invalid_solved(self):
        with self.assertRaises(ValueError):learned_cad_fit([dict(ROWS[0],solved=1)])
    def test_invalid_metric(self):
        with self.assertRaises(ValueError):learned_cad_fit(ROWS,metric='work_proxy')
    def test_invalid_vector(self):
        with self.assertRaises(ValueError):learned_cad_fit([dict(ROWS[0],vector=[0])])
    def test_extra_field(self):
        with self.assertRaises(ValueError):learned_cad_fit([dict(ROWS[0],untrusted=True)])
    def test_incomplete_limits(self):
        with self.assertRaises(ValueError):learned_cad_fit([dict(ROWS[0],limits={})])
    def test_wrong_schema(self):
        with self.assertRaises(ValueError):validate_model(dict(learned_cad_fit(),schema='bad'))
    def test_noncanonical(self):
        m=learned_cad_fit(ROWS);m['rows'].reverse()
        with self.assertRaises(ValueError):validate_model(m)
    def test_distance(self):self.assertEqual(distance([0]*WIDTH,[0]*WIDTH),0)
    def test_cold_start(self):
        r=verify_job(job(budget_divisors=[1]));self.assertFalse(r['rankings'][0]['learned']);self.assertEqual(r['selected_route'],'equational')
    def test_preferred_each(self):
        for a in ROUTES:
            with self.subTest(a=a):
                m=synthetic_model(raw(),preferred=a);r=verify_job(job(performance_model=m,budget_divisors=[1]));self.assertTrue(r['rankings'][0]['learned']);self.assertEqual(r['selected_route'],a)
    def test_failure_penalty(self):
        m=synthetic_model(raw(),preferred='equational',failure=True);r=learned_cad_rank(raw(),settings(),m);self.assertNotEqual(r['order'][0],'equational')
    def test_success_bounds(self):
        r=learned_cad_rank(raw(),settings(),synthetic_model(raw()));self.assertTrue(all(0<=s['predicted_success']<=1 for s in r['scores'].values()))
    def test_budget_mismatch(self):
        m=synthetic_model(raw());r=verify_job(job(performance_model=m,budget_divisors=[1],limits={'max_cells':20}));self.assertFalse(r['rankings'][0]['learned'])
    def test_configuration_mismatch(self):
        r=learned_cad_rank(raw(),settings(strategy='ordered'),synthetic_model(raw()));self.assertFalse(r['learned'])
    def test_task_mismatch(self):
        r=learned_cad_rank(raw(),settings(),synthetic_model(raw()),sense='min');self.assertFalse(r['learned'])
    def test_missing_route(self):
        m=synthetic_model(raw());m=learned_cad_fit([r for r in m['rows'] if r['route']!='local'],metric='work_proxy');r=learned_cad_rank(raw(),settings(),m);self.assertFalse(r['learned'])
    def test_ood_abstention(self):
        m=synthetic_model(raw(),max_distance=0);r=learned_cad_rank(raw('irrational-tower'),settings(),m);self.assertFalse(r['learned'])
    def test_ordered_override(self):
        m=synthetic_model(raw(),preferred='local');r=verify_job(job(performance_model=m,selection='ordered',routes=['integral','local'],budget_divisors=[1]));self.assertEqual(r['selected_route'],'integral');self.assertFalse(r['rankings'][0]['learned'])
    def test_subset_routes(self):
        m=synthetic_model(raw(),preferred='local');r=learned_cad_rank(raw(),settings(routes=['partial','local']),m);self.assertEqual(set(r['order']),{'partial','local'})
    def test_fallback(self):
        r=verify_job(job('nullification',performance_model=synthetic_model(raw('nullification'),preferred='equational'),budget_divisors=[1]));self.assertEqual(r['attempts'][0]['status'],'unknown');self.assertEqual(r['selected_route'],'partial')
    def test_unknown(self):
        r=verify_job(job('nullification',performance_model=synthetic_model(raw('nullification'),preferred='equational'),budget_divisors=[1],max_attempts=1));self.assertEqual(r['status'],'unknown');self.assertIsNone(r['truth'])
    def test_update(self):
        m=learned_cad_fit();j=job(performance_model=m,budget_divisors=[1]);n=learned_cad_update(m,j,[17],'new','group');self.assertEqual(len(n['rows']),1);self.assertEqual(n['rows'][0]['cost'],17);self.assertTrue(n['rows'][0]['solved']);self.assertEqual(m['rows'],[]);self.assertEqual(verify_job(j)['status'],'eliminated')
    def test_update_failed_attempt(self):
        m=synthetic_model(raw('nullification'),preferred='equational');j=job('nullification',performance_model=m,budget_divisors=[1]);n=learned_cad_update(m,j,[10,20],'new','group');rows=[r for r in n['rows'] if r['instance']=='new'];self.assertEqual({r['route']:r['solved'] for r in rows},{'equational':False,'partial':True})
    def test_update_wrong_snapshot(self):
        with self.assertRaises(ValueError):learned_cad_update(learned_cad_fit(ROWS),job(),[1],'new','group')
    def test_update_wrong_cost_count(self):
        with self.assertRaises(ValueError):learned_cad_update(learned_cad_fit(),job(budget_divisors=[1]),[],'new','group')
    def test_collect(self):
        r=learned_cad_collect(**spec(),instance='observed',group='roots',routes=['partial','equational']);self.assertEqual(len(r['observations']),2);self.assertTrue(all(x['solved'] for x in r['observations']));self.assertEqual(set(r['jobs']),{'partial','equational'})
    def test_serialization(self):
        j=job(performance_model=synthetic_model(raw()),budget_divisors=[1]);self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
    def test_tampered_rank(self):
        j=job(budget_divisors=[1]);j['summary']['rankings'][0]['order'].reverse()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_snapshot(self):
        j=job(performance_model=synthetic_model(raw()),budget_divisors=[1]);j['model']['performance_model']['penalty']+=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_proof(self):
        j=job(budget_divisors=[1]);j['certificate']['attempts'][0]['proof']=None
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_truth(self):
        j=job('irrational-tower',budget_divisors=[1]);j['summary']['truth']=False
        with self.assertRaises(ValueError):verify_job(j)
    def test_irrational_optimization(self):
        r=verify_job(learned_cad_optimize(**spec('irrational-optimum')));self.assertEqual(r['value'],dict(polynomial=[-2,0,0,0,1],root=2));self.assertEqual(r['attainment'],'attained')
    def test_quantified_optimization(self):
        r=verify_job(learned_cad_quantified_optimum(**spec('quantified-optimum')));self.assertEqual(r['status'],'optimal');self.assertEqual(Q(r['value']['rational']),1)
    def test_profile(self):
        r=verify_job(learned_cad_profile(**spec('profile')));self.assertEqual(r['critical_order'],3)
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.run',side_effect=AssertionError('Z3 forbidden')):
            self.assertEqual(verify_job(job())['status'],'eliminated')
    def test_historical_training(self):
        s=cases()['square-root-qe'];s.pop('kind');r=verify_job(learned_cad_eliminate(**s));self.assertTrue(r['rankings'][0]['learned'])

if __name__=='__main__':unittest.main()
