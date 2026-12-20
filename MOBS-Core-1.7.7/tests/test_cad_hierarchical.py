import unittest, copy, tempfile, subprocess, sys, time, os, signal, shutil
from pathlib import Path
from fractions import Fraction as Q
from mobs import cad_hierarchical as H, cad_managed_workers as W, cad_atomic_budget as A, cad_supervisor as V, cad_checkpoint as J
from mobs.verify import verify_job
MEM=256*1024**2
LIMITS=dict(memory_bytes=MEM,wall_ms=10000,cpu_seconds=8)
def models(relation='eq',degree=2):
    f=dict(op='atom',relation=relation,poly=[dict(powers=[degree],coefficient='1'),dict(powers=[0],coefficient='-2')])
    return [J.checkpoint_model(1,f,route=r) for r in ('integral','partial')]
def options():return [H.option(['integral','partial']),H.option(['partial','integral'])]
def probe():return dict(op='probe',test='sleep',amount=1)

class Synthesis(unittest.TestCase):
    def test_checkpoint_cost(self):
        j=H.schedule_minimax([models()],options(),[1,10],100,cost=H.costs(1,'1/1000'));self.assertEqual(j['summary']['upper'],'921/50');self.assertEqual(j['summary']['deterministic_index'],3);self.assertEqual(verify_job(j),j['summary'])
    def test_raw_cost(self):
        j=H.schedule_minimax([models()],options(),[1,10],100);self.assertEqual(j['summary']['upper'],'15');self.assertEqual(j['rows'][0][0]['actions'],11)
    def test_regret(self):
        j=H.schedule_minimax([models(),models('gt')],options(),[1,10],100,regret=True);self.assertEqual(verify_job(j),j['summary']);self.assertEqual(j['summary']['exact'],1)
    def test_failure_cost(self):
        j=H.schedule_minimax([models()],options(),[1],0,cost=H.costs(failure=17));self.assertEqual(j['summary']['upper'],'17');self.assertTrue(all(not x['conclusive'] for x in j['rows'][0]))
    def test_matrix_tamper(self):
        j=H.schedule_minimax([models()],options(),[1],100);j['rows'][0][0]['checkpoint_bytes']+=1;self.assertRaises(ValueError,H.verify_schedule,j)
    def test_dual_tamper(self):
        j=H.schedule_minimax([models()],options(),[1],100);j['game']['upper']='0';self.assertRaises(ValueError,H.verify_schedule,j)
    def test_negative_cost(self):self.assertRaises(ValueError,H.costs,-1)
    def test_duplicate_option(self):self.assertRaises(ValueError,H.schedule_minimax,[models()],[options()[0]]*2,[1],100)
    def test_learning_frozen(self):
        j=H.learning([models(),models('gt'),models(degree=1)],options(),[1,10],100,train_count=2,seed=4);self.assertEqual(j['records'][1]['model_digest'],j['records'][2]['model_digest']);self.assertEqual(verify_job(j),j['summary']);self.assertEqual(j['summary']['exact'],0)
    def test_learning_probabilities(self):
        j=H.learning([models()],options(),[1,10],100,epsilon='1/5');r=j['records'][0];self.assertEqual(sum(map(Q,r['option_probabilities'])),1);self.assertTrue(all(sum(map(Q,d['probabilities']))==1 for d in r['decisions']))
    def test_learning_tamper(self):
        j=H.learning([models()],options(),[1,10],100);j['records'][0]['option_index']=1-j['records'][0]['option_index'];self.assertRaises(ValueError,H.verify_learning,j)
    def test_zero_budget(self):
        j=H.learning([models()],options(),[1],0);self.assertEqual(j['summary']['decisions'],0);self.assertEqual(j['records'][0]['cost']['loss'],'1000')
    def test_checkpoint_bytes_cost(self):
        j=H.schedule_minimax([models()],options(),[1,10],100,cost=H.costs(2,'1/100'));self.assertTrue(all(Q(x['loss'])==x['work']+2*x['actions']+Q(x['checkpoint_bytes'],100) for x in j['rows'][0]))

@unittest.skipUnless(sys.platform.startswith('linux') and shutil.which('prlimit'),'Linux')
class Managed(unittest.TestCase):
    def setUp(self):
        self.t=tempfile.TemporaryDirectory();self.addCleanup(self.t.cleanup);self.db=Path(self.t.name)/'b.db';A.create_budget(self.db,100,20,MEM*2,2)
    def test_managed_normal(self):
        r=W.run_managed(self.db,probe(),LIMITS);self.assertEqual(r['status'],'returned');self.assertEqual(W.recover_orphans(self.db)['recovered'],[]);self.assertTrue(V.verify_receipt(r,A.snapshot(self.db))['verified'])
    def test_unmanaged_untouched(self):
        A.reserve(self.db,'old',J.digest(probe()),LIMITS);self.assertEqual(W.recover_orphans(self.db)['unmanaged'],['old']);self.assertEqual(A.audit_snapshot(A.snapshot(self.db))['active'],1)
    def test_lease_busy_then_recover(self):
        with W.lease(self.db,'x'):
            A.reserve(self.db,'x',J.digest(probe()),LIMITS,_managed=True);A.charge(self.db,'x',7);self.assertEqual(W.recover_orphans(self.db)['busy'],['x'])
        r=W.recover_orphans(self.db);self.assertEqual(r['recovered'],['x']);self.assertEqual(r['ledger']['spent'],7);self.assertEqual(r['ledger']['active'],0);self.assertEqual(r['ledger']['reserved_cpu_seconds_total'],8);self.assertEqual(W.recover_orphans(self.db)['recovered'],[])
    def test_inherited_lease(self):
        with W.lease(self.db,'x') as fd:
            A.reserve(self.db,'x',J.digest(probe()),LIMITS,_managed=True)
            p=subprocess.Popen([sys.executable,'-c','import time;time.sleep(0.7)'],pass_fds=(fd,))
        try:self.assertEqual(W.recover_orphans(self.db)['busy'],['x'])
        finally:p.wait()
        self.assertEqual(W.recover_orphans(self.db)['recovered'],['x'])
    def test_missing_marker_fail_closed(self):
        A.reserve(self.db,'x',J.digest(probe()),LIMITS,_managed=True);self.assertEqual(W.recover_orphans(self.db)['unmanaged'],['x'])
    def test_fake_cgroup(self):
        p=Path(self.t.name)/'fake';p.mkdir();(p/'cgroup.controllers').touch();self.assertRaises(ValueError,W.create_cgroup,p,MEM)
    def test_cgroup_bad_limit(self):self.assertRaises(ValueError,W.create_cgroup,'/sys/fs/cgroup',0)
    def test_boundary_recovery(self):
        ms=models();r=W.run_managed(self.db,V.start_command(ms[0],slice=1),LIMITS);self.assertEqual(r['output']['status'],'paused')
        fail=W.run_managed(self.db,V.resume_command(r['output'],100),LIMITS|{'wall_ms':1});self.assertNotEqual(fail['status'],'returned')
        rr=W.recover_boundary(self.db,r,fail,LIMITS,ms[1]);self.assertEqual(rr['status'],'returned');self.assertEqual(V.verify_receipt(rr,A.snapshot(self.db))['exact'],1)
    def test_duplicate_legacy_marker(self):
        A.reserve(self.db,'x',J.digest(probe()),LIMITS)
        with W.lease(self.db,'x'):pass
        self.assertEqual(W.recover_orphans(self.db)['unmanaged'],['x'])
    def test_automatic_recovery_on_admission(self):
        with W.lease(self.db,'old'):
            A.reserve(self.db,'old',J.digest(probe()),LIMITS,_managed=True);A.charge(self.db,'old',3)
        r=W.run_managed(self.db,probe(),LIMITS);self.assertEqual(r['status'],'returned');self.assertEqual(A.audit_snapshot(A.snapshot(self.db))['active'],0);self.assertEqual(A.audit_snapshot(A.snapshot(self.db))['spent'],3)
    def test_managed_parallel(self):
        rs=W.run_managed_parallel(self.db,[probe(),probe()],[LIMITS,LIMITS],2);self.assertEqual([r['status'] for r in rs],['returned','returned']);self.assertEqual(A.audit_snapshot(A.snapshot(self.db))['active'],0)

class Frozen(unittest.TestCase):
    def test_deploy_on_new_formula(self):
        j=H.learning([models()],options(),[1,10],100,seed=9);m=models('gt',1);r=H.execute_frozen(j,m);self.assertEqual(H.verify_frozen(j,m,r),r['cost']);self.assertTrue(r['cost']['conclusive']);r['cost']['work']+=1;self.assertRaises(ValueError,H.verify_frozen,j,m,r)
