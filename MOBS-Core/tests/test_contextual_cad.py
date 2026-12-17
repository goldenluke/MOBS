import unittest,copy
from fractions import Fraction as Q
from mobs.contextual_cad import *
from mobs.contextual_cad_models import distribution,select,reward
from mobs.contextual_cad_contract import context_for
from mobs.adaptive_cad_benchmark import cases
from mobs.adaptive_cad_contract import settings,ROUTES
from mobs.cad_contract import raw_eliminate
from mobs.learned_cad_contract import telemetry
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job

def spec(n='square-root-qe'):
    s=cases()[n].copy();s.pop('kind');return s

def job(**kw):return contextual_cad_eliminate(**spec(),budget_divisors=[1],**kw)
def fixture():
    raw=raw_eliminate(**spec());opts=settings(budget_divisors=[1]);ctx=context_for(raw,opts);rows=[]
    for i in range(3):
        for a in ROUTES:rows.append(telemetry(raw,opts,a,True,1 if a=='local' else 500, str(i),'synthetic',metric='work_proxy'))
    return raw,ctx,rows

class Contextual(unittest.TestCase):
    def test_cold_fallback(self):self.assertTrue(job()['summary']['attempts'][0]['decision']['fallback'])
    def test_exploration_probability(self):
        _,ctx,rows=fixture();a=contextual_cad_fit(rows,algorithm='epsilon_greedy',metric='work_proxy',epsilon='1/5',cost_cap=1000,penalty=1000);d=distribution(a,ctx,list(ROUTES),list(ROUTES));self.assertEqual(d['greedy'],'local');self.assertEqual(Q(d['probabilities']['local']),Q(17,20));self.assertEqual(sum(map(Q,d['probabilities'].values())),1)
    def test_linucb(self):
        _,ctx,rows=fixture();a=contextual_cad_fit(rows,metric='work_proxy',epsilon=0,alpha=0,cost_cap=1000,penalty=1000);d=distribution(a,ctx,list(ROUTES),list(ROUTES));self.assertEqual(d['greedy'],'local');self.assertGreater(d['scores']['local']['uncertainty'],0)
    def test_seed_replay(self):
        _,ctx,_=fixture();a=contextual_cad_fit(cold_explore=True);args=(a,ctx,list(ROUTES),list(ROUTES),'one');self.assertEqual(select(*args),select(*args))
    def test_exploration_coverage(self):
        _,ctx,_=fixture();a=contextual_cad_fit(cold_explore=True,epsilon=1);acts={select(a,ctx,list(ROUTES),list(ROUTES),str(i))['action'] for i in range(50)};self.assertEqual(acts,set(ROUTES))
    def test_update_snapshot(self):
        a=contextual_cad_fit();j=job(agent=a);old=canonical(a);u=contextual_cad_update(a,j,[10],'new','g');self.assertEqual(canonical(a),old);self.assertEqual(len(u['agent']['baseline']['rows']),1);self.assertEqual(u['observations'][0]['selected_action'],j['summary']['selected_route']);self.assertEqual(verify_job(j)['status'],'eliminated')
    def test_wrong_snapshot(self):
        j=job();self.assertRaises(ValueError,contextual_cad_update,contextual_cad_fit(seed=1),j,[1],'i','g')
    def test_tamper_proof(self):
        j=job();j['certificate']['attempts'][0]['proof']=None;self.assertRaises(ValueError,verify_job,j)
    def test_tamper_propensity(self):
        j=job();j['summary']['attempts'][0]['decision']['selection_probability']='1/2';self.assertRaises(ValueError,verify_job,j)
    def test_tamper_truth(self):
        j=job();j['summary']['formula']=None;self.assertRaises(ValueError,verify_job,j)
    def test_serialization(self):
        j=job(agent=contextual_cad_fit(cold_explore=True));self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
    def test_ood(self):
        _,ctx,rows=fixture();a=contextual_cad_fit(rows,metric='work_proxy');ctx=dict(ctx,vector=[10000]*15);self.assertTrue(distribution(a,ctx,list(ROUTES),list(ROUTES))['fallback'])
    def test_ordered(self):self.assertEqual(job(agent=contextual_cad_fit(cold_explore=True,epsilon=1),routes=['integral','local'],selection='ordered')['summary']['selected_route'],'integral')
    def test_unknown(self):
        j=contextual_cad_eliminate(**spec('nullification'),routes=['equational'],budget_divisors=[1],max_attempts=1);self.assertEqual(verify_job(j)['status'],'unknown');self.assertIsNone(j['summary']['truth'])
    def test_fallback(self):
        j=contextual_cad_eliminate(**spec('nullification'),routes=['equational','partial'],selection='ordered',budget_divisors=[1]);self.assertEqual(verify_job(j)['selected_route'],'partial');self.assertEqual(len(j['summary']['attempts']),2)
    def test_endpoint(self):self.assertEqual(verify_job(contextual_cad_optimize(**spec('irrational-optimum')))['status'],'optimal')
    def test_quantified(self):self.assertEqual(verify_job(contextual_cad_quantified_optimum(**spec('quantified-optimum')))['status'],'optimal')
    def test_profile(self):self.assertEqual(verify_job(contextual_cad_profile(**spec('profile')))['critical_order'],3)
    def test_reward_clip(self):self.assertEqual(reward(dict(cost=10**9,solved=False),contextual_cad_fit()),0)
    def test_ips_dr(self):
        r=contextual_cad_evaluate([dict(logging={'a':'1/2','b':'1/2'},target={'a':'1','b':'0'},action='a',reward='1/2',predictions={'a':'1/2','b':'0'})]);self.assertEqual(r['ips'],1);self.assertEqual(r['doubly_robust'],Q(1,2))
    def test_support(self):self.assertRaises(ValueError,contextual_cad_evaluate,[dict(logging={'a':'1','b':'0'},target={'a':'0','b':'1'},action='a',reward=1)])
    def test_regret(self):self.assertEqual(contextual_cad_regret([{'a':0,'b':1},{'a':1,'b':0}],['a','a'])['regret_oracle'],1)
    def test_reject_bad_cost(self):
        j=job();self.assertRaises(ValueError,contextual_cad_update,j['model']['agent'],j,[0],'i','g')
    def test_duplicate(self):
        a=contextual_cad_fit();j=job(agent=a);n=contextual_cad_update(a,j,[1],'i','g')['agent'];j=job(agent=n);self.assertRaises(ValueError,contextual_cad_update,n,j,[1],'i','g')
    def test_tampered_reward(self):
        j=job();a=j['model']['agent'];u=contextual_cad_update(a,j,[1],'i','g');u['observations'][0]['reward']='0';self.assertRaises(ValueError,contextual_cad_verify_update,a,j,u)
    def test_selection_obstruction(self):
        from mobs.contextual_cad_evaluation import indistinguishable_two_route_control
        self.assertEqual(indistinguishable_two_route_control()['representation_gap'],Q(1,2))
if __name__=='__main__':unittest.main()
