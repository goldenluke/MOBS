"""Physical controls. Telemetry is observed, not independently authenticated."""
from pathlib import Path
import sys, subprocess, time, tempfile, os, signal
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from mobs import cad_managed_workers as W,cad_atomic_budget as A,cad_supervisor as V,cad_checkpoint as J
from mobs.protocol import canonical
MEM=256*1024**2;L=dict(memory_bytes=MEM,wall_ms=12000,cpu_seconds=8);out={}
with tempfile.TemporaryDirectory() as tmp:
 db=Path(tmp)/'orphan.db';A.create_budget(db,100,20,MEM*2,2)
 # Kill the actual supervisor while its child still holds the inherited lease.
 code="from mobs.cad_managed_workers import run_managed;import sys;run_managed(sys.argv[1],dict(op='probe',test='sleep',amount=2500),dict(memory_bytes=268435456,wall_ms=12000,cpu_seconds=8),attempt='crashed')"
 p=subprocess.Popen([sys.executable,'-c',code,str(db)])
 try:
  deadline=time.monotonic()+8;active=False
  while time.monotonic()<deadline:
   if p.poll() is not None:raise RuntimeError('supervisor exited early')
   active=any(r['attempt']=='crashed' and r['status']=='active' for r in A.snapshot(db)['attempts'])
   if active:break
   time.sleep(.02)
  assert active,'reservation not observed'
  # Wait for Popen/exec after reservation; the positive busy check after the
  # supervisor is reaped proves a surviving holder, rather than assuming a PID.
  time.sleep(.4);assert p.poll() is None,'supervisor exited before crash'
  p.kill();p.wait()
  busy=W.recover_orphans(db);assert busy['busy']==['crashed'],busy
  deadline=time.monotonic()+13
  while time.monotonic()<deadline:
   recovered=W.recover_orphans(db)
   if recovered['recovered']:break
   time.sleep(.05)
  assert recovered['recovered']==['crashed'] and recovered['ledger']['active']==0,recovered
  receipt=W.run_managed(db,dict(op='probe',test='sleep',amount=1),L);assert receipt['status']=='returned'
  out['supervisor_crash']=dict(busy=busy,recovered=recovered,receipt=receipt,ledger=A.snapshot(db),verified=V.verify_receipt(receipt,A.snapshot(db)))
 finally:
  if p.poll() is None:p.kill();p.wait()
 db=Path(tmp)/'parallel.db';A.create_budget(db,10,20,MEM*2,2)
 formula=dict(op='atom',relation='eq',poly=[dict(powers=[2],coefficient='1'),dict(powers=[0],coefficient='-2')]);ms=[J.checkpoint_model(1,formula,route=r) for r in ('integral','partial')]
 rs=W.run_managed_parallel(db,[V.start_command(m,slice=100) for m in ms],[L,L],2);led=A.snapshot(db);assert A.audit_snapshot(led)['spent']==10
 out['parallel']=dict(receipts=rs,ledger=led,verified=[V.verify_receipt(r,led) for r in rs],audit=A.audit_snapshot(led))
 db=Path(tmp)/'boundary.db';A.create_budget(db,100,20,MEM*2,2)
 prior=W.run_managed(db,V.start_command(ms[0],slice=1),L);failed=W.run_managed(db,V.resume_command(prior['output'],100),L|{'wall_ms':1});assert failed['status']!='returned'
 rr=W.recover_boundary(db,prior,failed,L,ms[1]);led=A.snapshot(db);assert V.verify_receipt(rr,led)['exact']==1
 out['boundary_recovery']=dict(receipts=[prior,failed,rr],ledger=led,verified=[V.verify_receipt(r,led) for r in (prior,failed,rr)],audit=A.audit_snapshot(led))
try:
 group=W.create_cgroup('/sys/fs/cgroup',MEM)
except (OSError,ValueError) as e:
 out['cgroup']=dict(status='blocked',error=type(e).__name__,errno=getattr(e,'errno',None),message=str(e),real_enforcement_tested=False)
else:
 try:
  # Do not run destructive OOM on an unapproved system group. Newly created group only.
  with tempfile.TemporaryDirectory() as tmp:
   db=Path(tmp)/'cgroup.db';A.create_budget(db,100,20,MEM*2,2)
   r=W.run_managed(db,dict(op='probe',test='sleep',amount=1),L,group=group);assert r['status']=='returned'
   out['cgroup']=dict(status='delegated_launch',receipt=r,memory_max=(group/'memory.max').read_text().strip(),memory_events=(group/'memory.events').read_text(),real_enforcement_tested=False)
 finally:W.close_cgroup(group)
(Path(__file__).parent/'physical_controls.json').write_text(canonical(out)+'\n');print(canonical({k:v.get('audit',v.get('status',v.get('recovered'))) for k,v in out.items()}))
