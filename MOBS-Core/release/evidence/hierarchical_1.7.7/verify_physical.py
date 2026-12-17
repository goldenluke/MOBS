"""Audit stored ledger/receipts, not OS telemetry or actual lock ownership."""
import sys,json
from pathlib import Path
from mobs import cad_atomic_budget as A,cad_supervisor as V
from mobs.protocol import canonical,need
p=json.loads(Path(sys.argv[1]).read_text());r={}
for k in ('parallel','boundary_recovery'):
 v=p[k];led=v['ledger'];a=A.audit_snapshot(led);rs=[V.verify_receipt(x,led) for x in v['receipts']];need(a==v['audit'] and rs==v['verified'],'physical receipt mismatch');r[k]=dict(audit=a,verified=rs)
v=p['supervisor_crash'];a=A.audit_snapshot(v['ledger']);vr=V.verify_receipt(v['receipt'],v['ledger']);need(vr==v['verified'] and a['active']==0,'crash accounting');need(any(x['attempt']=='crashed' and x['status']=='signal' for x in v['ledger']['attempts']),'recovery classification');need(v['busy']['busy']==['crashed'] and v['recovered']['recovered']==['crashed'],'recorded recovery observations');r['supervisor_crash']=dict(audit=a,verified=vr,lock_observation_authenticated=False)
r['cgroup']=dict(status=p['cgroup']['status'],real_enforcement_tested=False)
print(canonical(r))
