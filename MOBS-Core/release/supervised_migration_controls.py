"""Live Linux resource controls. Timing/signal observations are not algebraic proofs."""
from pathlib import Path
from tempfile import TemporaryDirectory
from mobs import cad_atomic_budget as A,cad_supervisor as V,cad_adaptive_migration as M,cad_checkpoint as J
from mobs.protocol import canonical,json_read,need
import os,sys,platform

ROOT=Path('release/evidence/supervised_1.7.4');MEM=256*1024**2
LIMITS=dict(memory_bytes=MEM,wall_ms=30000,cpu_seconds=12)
F=dict(op='atom',relation='eq',poly=[dict(powers=[2],coefficient='1'),dict(powers=[0],coefficient='-2')])

def report(data):
    out={}
    for name,d in data['batches'].items():
        s=d['ledger'];r=A.audit_snapshot(s);v=[V.verify_receipt(x,s) for x in d['receipts']]
        out[name]=dict(ledger=r,receipts=v,statuses=[x['status'] for x in d['receipts']])
    out['adaptive']=M.verify_supervised(data['adaptive'])
    return out

if '--verify' in sys.argv:
    source=Path(sys.argv[sys.argv.index('--verify')+1]);print(canonical(report(json_read(source))));sys.exit(0)
ROOT.mkdir(parents=True,exist_ok=True);batches={}
with TemporaryDirectory() as tmp:
    tmp=Path(tmp);models=[J.checkpoint_model(1,F,route=r) for r in ('integral','partial','equational','local')]
    def init(name,work=1000,actions=30,workers=2,mem=MEM*2,**kw):
        p=tmp/(name+'.db');A.create_budget(p,work,actions,mem,workers,**kw);return p
    def capture(name,p,rs):
        s=A.snapshot(p);r=A.audit_snapshot(s);batches[name]=dict(ledger=s,receipts=rs);print(name,[x['status'] for x in rs],r,flush=True);return r
    p=init('parallel-four');rs=V.run_parallel(p,[V.start_command(m,'journal',1000) for m in models],[LIMITS]*4,2);r=capture('parallel-four',p,rs);need(all(x['status']=='returned' for x in rs) and r['peak_workers']==2,'parallel CAD control')
    p=init('tight',work=10);c=V.start_command(models[0],slice=1000);rs=V.run_parallel(p,[c,c],[LIMITS]*2,2);r=capture('tight',p,rs);need(r['spent']<=10 and all(x['status']=='budget_exhausted' for x in rs),'atomic exhaustion')
    p=init('physical',workers=1,mem=MEM);rs=[]
    for test,amount,l in [('sleep',5000,LIMITS|{'wall_ms':100}),('allocate',MEM*2,LIMITS),('spin',5000,LIMITS|{'cpu_seconds':1})]:
        rs.append(V.run_attempt(p,dict(op='probe',test=test,amount=amount),l))
    capture('physical',p,rs);need(rs[0]['status']=='wall_timeout' and rs[1]['status']=='memory_limit' and rs[2]['status'] in ('cpu_limit','signal'),'physical limits')
    p=init('global-deadline',workers=1,mem=MEM,max_wall_ms=500);c=dict(op='probe',test='sleep',amount=5000);rs=[V.run_attempt(p,c,LIMITS),V.run_attempt(p,c,LIMITS)];capture('global-deadline',p,rs);need(rs[0]['status']=='wall_timeout' and rs[1]['status']=='reservation_refused','global deadline')
    p=init('cpu-quota',workers=1,mem=MEM,max_cpu_seconds=12);c=dict(op='probe',test='sleep',amount=1);rs=[V.run_attempt(p,c,LIMITS),V.run_attempt(p,c,LIMITS)];capture('cpu-quota',p,rs);need(rs[0]['status']=='returned' and rs[1]['status']=='reservation_refused','CPU quota')
    p=init('adaptive',workers=1,mem=MEM,max_cpu_seconds=144,max_wall_ms=120000);run=M.run_supervised(p,M.configuration(models[:2],slice=2),LIMITS);r=M.verify_supervised(run);need(r['exact']==1 and any(x['reason']=='compatible_projection_to_partial' for x in run['decisions']),'supervised adaptive control');print('adaptive',r['ledger'],r['stop'],flush=True)
    data=dict(schema='mobs-supervised-cad-live-controls-1',environment=dict(platform=platform.platform(),python=sys.version,prlimit='/usr/bin/prlimit',scope='controlled local Linux processes; timing and OS signals descriptive'),batches=batches,adaptive=run)
(ROOT/'physical_controls.json').write_text(canonical(data)+'\n');(ROOT/'physical_report.json').write_text(canonical(report(data))+'\n')
