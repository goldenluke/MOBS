import shutil, subprocess, sys, tempfile, time, unittest
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from mobs import cad_atomic_budget as A, cad_supervisor as V, cad_adaptive_migration as M, cad_checkpoint as J, cad_global_budget as B
from mobs.verify import verify_job
MEM=256*1024**2
LIMITS=dict(memory_bytes=MEM,wall_ms=20000,cpu_seconds=8)
def formula():return dict(op='atom',relation='eq',poly=[dict(powers=[2],coefficient='1'),dict(powers=[0],coefficient='-2')])
def models(routes=('integral','partial','equational','local'),**kw):return [J.checkpoint_model(1,formula(),route=r,**kw) for r in routes]
def probe(test='sleep',amount=1):return dict(op='probe',test=test,amount=amount)
class AtomicBudget(unittest.TestCase):
    def setUp(self):self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.db=Path(self.tmp.name)/'budget.db'
    def create(self,work=10,actions=10,mem=MEM*2,workers=2,**kw):return A.create_budget(self.db,work,actions,mem,workers,**kw)
    def reserve(self,i,l=LIMITS):return A.reserve(self.db,i,J.digest(probe()),l)
    def report(self):return A.audit_snapshot(A.snapshot(self.db))
    def test_balance(self):
        self.create();self.reserve('a');A.charge(self.db,'a',7);self.assertEqual(self.report()['remaining'],3)
    def test_deny_retains_debit(self):
        self.create();self.reserve('a');A.charge(self.db,'a',7);self.assertRaises(B.BudgetStop,A.charge,self.db,'a',4);A.finish(self.db,'a','budget_exhausted');self.assertEqual(self.report()['remaining'],3)
    def test_no_charge_after_denial(self):
        self.create();self.reserve('a');self.assertRaises(B.BudgetStop,A.charge,self.db,'a',11);self.assertRaises(ValueError,A.charge,self.db,'a',1)
    def test_no_refund_on_signal(self):
        self.create();self.reserve('a');A.charge(self.db,'a',5);A.finish(self.db,'a','signal');self.assertEqual(self.report()['spent'],5)
    def test_memory_admission(self):
        self.create(mem=MEM);self.assertTrue(self.reserve('a'));self.assertFalse(self.reserve('b'));A.finish(self.db,'a','signal');self.assertTrue(self.reserve('c'));self.assertEqual(self.report()['peak_reserved_memory_bytes'],MEM)
    def test_worker_admission(self):
        self.create(workers=1);self.reserve('a');self.assertFalse(self.reserve('b'));self.assertEqual(self.report()['refusals'],1)
    def test_action_cap(self):
        self.create(actions=1);self.reserve('a');A.finish(self.db,'a','signal');self.assertFalse(self.reserve('b'))
    def test_cpu_reservation_not_refunded(self):
        self.create(max_cpu_seconds=8);self.reserve('a');A.finish(self.db,'a','signal');self.assertFalse(self.reserve('b'));self.assertEqual(self.report()['reserved_cpu_seconds_total'],8)
    def test_persistent_deadline(self):
        self.create(max_wall_ms=30);time.sleep(.08);self.assertFalse(self.reserve('a'));self.assertEqual(A.remaining_wall_seconds(self.db),0)
    def test_no_reset_existing_db(self):
        self.create();self.assertRaises(FileExistsError,self.create)
    def test_duplicate_attempt(self):
        self.create();self.reserve('a');self.assertRaises(ValueError,self.reserve,'a')
    def test_tampered_balance(self):
        self.create();self.reserve('a');A.charge(self.db,'a',1);s=A.snapshot(self.db);s['events'][-1]['body']['remaining']=10;self.assertRaises(ValueError,A.audit_snapshot,s)
    def test_false_refusal(self):
        self.create();self.reserve('a');s=A.snapshot(self.db);s['events'][0]['kind']='refuse';s['attempts']=[];self.assertRaises(ValueError,A.audit_snapshot,s)
    def test_concurrent_debits(self):
        self.create(work=21);self.reserve('a');self.reserve('b')
        def spend(a):
            for _ in range(30):
                try:A.charge(self.db,a,1)
                except B.BudgetStop:break
        with ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(spend,['a','b']))
        self.assertEqual(self.report()['spent'],21);self.assertEqual(self.report()['denials'],2)
    def test_crashed_client_keeps_reservation(self):
        self.create();self.reserve('a');code="from mobs.cad_atomic_budget import charge;import os,sys;charge(sys.argv[1],'a',3);os._exit(19)"
        p=subprocess.run([sys.executable,'-c',code,str(self.db)]);self.assertEqual(p.returncode,19);r=self.report();self.assertEqual((r['spent'],r['active']),(3,1))
    def test_bad_finish(self):
        self.create();self.reserve('a');self.assertRaises(ValueError,A.finish,self.db,'a','budget_exhausted')
@unittest.skipUnless(sys.platform.startswith('linux') and shutil.which('prlimit'),'Linux prlimit required')
class Supervisor(unittest.TestCase):
    def setUp(self):self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.db=Path(self.tmp.name)/'budget.db';A.create_budget(self.db,1000,30,MEM*2,2)
    def test_parallel_four_routes(self):
        ms=models();commands=[V.start_command(m,'journal',1000) for m in ms];rs=V.run_parallel(self.db,commands,[LIMITS]*4,2);ledger=A.snapshot(self.db)
        self.assertEqual([V.verify_receipt(r,ledger)['exact'] for r in rs],[1]*4);self.assertEqual(A.audit_snapshot(ledger)['peak_workers'],2)
    def test_wall_timeout(self):
        r=V.run_attempt(self.db,probe('sleep',5000),LIMITS|{'wall_ms':100});self.assertEqual(r['status'],'wall_timeout');self.assertEqual(A.audit_snapshot(A.snapshot(self.db))['active'],0)
    def test_memory_limit(self):
        r=V.run_attempt(self.db,probe('allocate',MEM*2),LIMITS);self.assertEqual(r['status'],'memory_limit')
    def test_cpu_limit(self):
        r=V.run_attempt(self.db,probe('spin',5000),LIMITS|{'cpu_seconds':1});self.assertIn(r['status'],('signal','cpu_limit'));self.assertNotEqual(r['status'],'returned')
    def test_global_wall(self):
        db=Path(self.tmp.name)/'wall.db';A.create_budget(db,100,4,MEM,1,max_wall_ms=500);r=V.run_attempt(db,probe('sleep',5000),LIMITS);self.assertEqual(r['status'],'wall_timeout');r2=V.run_attempt(db,probe(),LIMITS);self.assertEqual(r2['status'],'reservation_refused');V.verify_receipt(r2,A.snapshot(db))
    def test_shared_exhaustion(self):
        db=Path(self.tmp.name)/'tight.db';A.create_budget(db,10,4,MEM*2,2);c=V.start_command(models()[0],slice=1000);rs=V.run_parallel(db,[c,c],[LIMITS]*2,2);s=A.snapshot(db);self.assertTrue(all(r['status']=='budget_exhausted' for r in rs));self.assertLessEqual(A.audit_snapshot(s)['spent'],10);self.assertTrue(all(not V.verify_receipt(r,s)['mathematical'] for r in rs))
    def test_resume_migrate_and_verify(self):
        a,b=models()[:2];r=V.run_attempt(self.db,V.start_command(a,slice=1),LIMITS);self.assertEqual(r['status'],'returned');r2=V.run_attempt(self.db,V.migrate_command(r['output'],b,slice=100),LIMITS);s=A.snapshot(self.db);self.assertEqual(V.verify_receipt(r2,s)['exact'],1);self.assertEqual(A.audit_snapshot(s)['spent'],15)
    def test_tamper_receipt(self):
        r=V.run_attempt(self.db,V.start_command(models()[0],slice=100),LIMITS);s=A.snapshot(self.db);r['output']['result']['exact']=0;self.assertRaises(ValueError,V.verify_receipt,r,s)
    def test_supervised_adaptive(self):
        run=M.run_supervised(self.db,M.configuration(models()[:2],slice=2),LIMITS);r=M.verify_supervised(run);self.assertEqual(r['exact'],1);self.assertTrue(any(d['reason']=='compatible_projection_to_partial' for d in run['decisions']))
class Adaptive(unittest.TestCase):
    def test_exact_migration(self):
        job=M.run_logical(M.configuration(models(),slice=1),100);self.assertEqual(job['summary']['migrations'],1);self.assertEqual(job['summary']['spent'],15);self.assertEqual(verify_job(job),job['summary'])
    def test_no_migration_when_threshold_not_reached(self):
        job=M.run_logical(M.configuration(models()[:2],slice=1,switch_work=1000),100);self.assertEqual(job['summary']['migrations'],0);self.assertEqual(job['summary']['spent'],35)
    def test_restart_when_incompatible(self):
        ms=models(('equational','partial'));j=M.run_logical(M.configuration(ms,slice=1,restart_work=1),100);self.assertEqual(j['summary']['migrations'],0);self.assertEqual(j['summary']['restarts'],1);self.assertEqual(j['summary']['exact'],1)
    def test_action_cap(self):
        j=M.run_logical(M.configuration(models(),slice=1,max_actions=1),100);self.assertEqual(j['summary']['status'],'action_cap');self.assertEqual(j['summary']['exact'],0)
    def test_budget_cap(self):
        j=M.run_logical(M.configuration(models(),slice=2),3);self.assertLessEqual(j['summary']['spent'],3);self.assertEqual(j['summary']['exact'],0)
    def test_no_budget(self):self.assertEqual(M.run_logical(M.configuration(models()),0)['summary']['actions'],0)
    def test_local_route(self):self.assertEqual(M.run_logical(M.configuration(models(('local',)),slice=100),1000)['summary']['exact'],1)
    def test_tampered_policy(self):
        j=M.run_logical(M.configuration(models(),slice=4),100);j['history'][0]['reason']='made_up';self.assertRaises(ValueError,M.verify_adaptive_job,j)
    def test_raw_mismatch(self):
        ms=models();ms[1]=J.checkpoint_model(1,{'op':'true'},route='partial');self.assertRaises(ValueError,M.configuration,ms)
