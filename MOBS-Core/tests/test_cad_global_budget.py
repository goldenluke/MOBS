import unittest, tempfile
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch
from mobs import cad_global_budget as B, cad_checkpoint as J, cad_state as S
from mobs.cad_core import CAD, GLOBAL_WORK_METER
from mobs.verify import verify_job

def atom(terms,relation='eq'):
    return dict(op='atom',relation=relation,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)])
fibre=atom([((0,2),1),((1,0),-1)])
def model(route='partial',f=quad,d=1,**kw):return J.checkpoint_model(d,f,route=route,**kw)
def start(m,mode='journal',slice=1000):return dict(op='start',model=m,mode=mode,slice=slice)
def resume(n=1000):return dict(op='resume',slice=n)
def reseal(s):return B._seal({k:v for k,v in s.items() if k!='sha256'})
class GlobalBudget(unittest.TestCase):
    def check(self,s):
        r=B.verify_budget(s);self.assertLessEqual(r['spent'],r['max_work']);self.assertEqual(r['spent'],sum(e['debit'] for e in s['events']));self.assertEqual(r['remaining']+r['spent'],r['max_work']);return r
    def test_meter_precharge(self):
        m=B.Meter(3);m.charge(2)
        with self.assertRaises(B.BudgetStop):m.charge(2)
        self.assertEqual((m.spent,m.remaining,m.denied),(2,1,2))
    def test_zero(self):
        s=B.run_budget(0,[start(model())]);self.assertTrue(s['exhausted']);self.assertEqual(s['spent'],0);self.assertEqual(self.check(s)['exact'],0)
    def test_exact_boundary(self):
        c=start(model());base=B.run_budget(1000,[c]);r=self.check(base);s=B.run_budget(r['spent'],[c]);self.assertEqual(self.check(s)['exact'],1);self.assertEqual(s['spent'],s['max_work'])
    def test_all_routes(self):
        for route in ('integral','partial','equational','local'):
            with self.subTest(route=route):
                s=B.run_budget(1000,[start(model(route))]);self.assertEqual(self.check(s)['exact'],1)
    def test_all_explicit_routes(self):
        for route in ('integral','partial','equational'):
            s=B.run_budget(1000,[start(model(route),'state')]);self.assertEqual(self.check(s)['exact'],1)
    def test_shared_not_renewed(self):
        cmds=[start(model('integral')),start(model('partial'))];full=B.run_budget(1000,cmds);cap=full['events'][0]['debit']+1;s=B.run_budget(cap,cmds);self.assertEqual(len(s['events']),2);self.assertTrue(s['exhausted']);self.assertEqual(self.check(s)['exact'],0)
    def test_bank_full_charge(self):
        cmds=[start(model('integral')),start(model('partial'))];a=B.run_budget(1000,cmds);b=B.run_budget(1000,cmds,share_primitives=False);self.assertEqual(a['spent'],b['spent']);self.assertGreater(self.check(a)['bank_hits'],0);self.assertEqual(self.check(b)['bank_hits'],0)
    def test_explicit_resume_no_replay(self):
        m=model();cold=B.run_budget(1000,[start(m,'state')]);s=B.run_budget(1000,[start(m,'state',1),resume(1),resume()]);self.assertEqual(cold['spent'],s['spent']);self.assertEqual(cold['active'],s['active']);self.check(s)
    def test_journal_replay_charged(self):
        m=model();cold=B.run_budget(1000,[start(m)]);s=B.run_budget(1000,[start(m,slice=2),resume()]);self.assertGreater(s['spent'],cold['spent']);self.assertEqual(cold['active'],s['active']);self.check(s)
    def test_migrate(self):
        m=model('integral',fibre,2,free_variables=[0]);t=model('partial',fibre,2,free_variables=[0]);s=B.run_budget(10000,[start(m,'state',1),dict(op='migrate',model=t),resume()]);self.assertEqual(s['events'][1]['debit'],0);self.assertEqual(self.check(s)['exact'],1)
    def test_incompatible_migration(self):
        s=B.run_budget(100,[start(model('integral'),'state',2)])
        with self.assertRaises(ValueError):B.budget_advance(s,dict(op='migrate',model=model('partial',dict(quad,relation='gt'))))
    def test_migration_not_recompute(self):
        m=model('integral');t=model('partial');s=B.run_budget(1000,[start(m,'state',1)])
        with patch.object(CAD,'add',side_effect=AssertionError('replayed atom')):s=B.budget_advance(s,dict(op='migrate',model=t))
        self.assertEqual(s['events'][-1]['debit'],0);self.check(s)
    def test_persist(self):
        s=B.run_budget(1000,[start(model(),'state',2)])
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'state.json';B.save_budget(p,s);r=B.load_budget(p);self.assertEqual(r,s);r=B.budget_advance(r,resume(),verify_prefix=True);self.assertEqual(self.check(r)['exact'],1)
    def test_exhaustion_rollback(self):
        s=B.run_budget(4,[start(model(),'state',1)]);prev=deepcopy(s['active']);r=B.budget_advance(s,resume());self.assertTrue(r['exhausted']);self.assertEqual(r['active'],prev);self.assertGreaterEqual(r['spent'],s['spent']);self.check(r)
    def test_exhaustion_terminal(self):
        s=B.run_budget(0,[start(model())]);self.assertRaises(ValueError,B.budget_advance,s,start(model()))
    def test_action_cap(self):
        s=B.run_budget(100,[start(model(),'state',0)],max_actions=1);self.assertEqual(self.check(s)['status'],'action_cap');self.assertRaises(ValueError,B.budget_advance,s,resume())
    def test_local_limit(self):
        s=B.run_budget(100,[start(model('partial',limits={'max_work':2})),start(model('integral'))]);self.assertEqual(s['events'][0]['outcome'],'finished');self.assertGreater(s['events'][0]['debit'],0);self.assertEqual(self.check(s)['exact'],1)
    def test_equational_fallback(self):
        f=atom([((1,1),1)]);m=model('equational',f,2,free_variables=[0]);s=B.run_budget(10000,[start(m)]);self.assertEqual(self.check(s)['exact'],1);self.assertGreater(s['spent'],s['active']['checkpoint']['result']['summary']['work'])
    def test_instrumented_local(self):
        s=B.run_budget(10000,[start(model('local',acquisition={'max_queries':3}))]);self.assertEqual(self.check(s)['exact'],1)
    def test_invalid_digest(self):
        s=B.run_budget(100,[start(model())]);s['spent']+=1;self.assertRaises(ValueError,B.verify_budget,s)
    def test_resealed_debit(self):
        s=B.run_budget(100,[start(model())]);s['spent']-=1;s['events'][0]['debit']-=1;s['events'][0]['remaining']+=1;self.assertRaises(ValueError,B.verify_budget,reseal(s))
    def test_resealed_bank(self):
        s=B.run_budget(100,[start(model())]);k=next(k for k,v in s['bank'].items() if v['op']=='sign');s['bank'][k]['value']=0 if s['bank'][k]['value'] else 1;self.assertRaises(ValueError,B.verify_budget,reseal(s))
    def test_summary_tamper(self):
        job=B.budget_job(B.run_budget(100,[start(model())]));job['summary']['spent']-=1;self.assertRaises(ValueError,verify_job,job)
    def test_verify_dispatch(self):
        job=B.budget_job(B.run_budget(100,[start(model())]));self.assertEqual(verify_job(job),job['summary'])
    def test_scope_reset(self):
        B.run_budget(0,[start(model())]);self.assertIsNone(GLOBAL_WORK_METER.get());self.assertTrue(J.run(model(),[],None)['result']['summary']['exact'])
    def test_input_immutable(self):
        s=B.budget_start(100);old=deepcopy(s);B.budget_advance(s,start(model()));self.assertEqual(s,old)
    def test_invalid_inputs(self):
        for cap in (-1,True,10**10):self.assertRaises(ValueError,B.budget_start,cap)
        self.assertRaises(ValueError,B.budget_advance,B.budget_start(10),resume())
        self.assertRaises(ValueError,B.budget_advance,B.budget_start(10),start(model('local'),'state'))
    def test_zero_cost_migration_at_cap(self):
        m=model('integral');t=model('partial');s=B.run_budget(1,[start(m,'state',1),dict(op='migrate',model=t)]);self.assertEqual(s['spent'],1);self.assertEqual(s['events'][-1]['outcome'],'migrated');self.check(s)
