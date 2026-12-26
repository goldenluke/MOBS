"""Deterministic inter-engine migration and bank controls; append to reference."""
from pathlib import Path
from copy import deepcopy
from mobs import cad_state as S, cad_checkpoint as J, cad_transfer as T
from mobs.protocol import canonical, json_read, need
from mobs.verify import verify_job
from mobs.release_audit import check_inheritance

def atom(terms,relation='eq'):
    return dict(op='atom',relation=relation,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)]);fibre=atom([((0,2),1),((1,0),-1)]);xy=atom([((1,1),1)])
root=Path('release/evidence/transfer_1.7.2');root.mkdir(parents=True,exist_ok=True)
jobs={};reports={};rows=[]
def model(route,f=quad,d=1,**kw):return J.checkpoint_model(d,f,route=route,**kw)
def record(name,job):
    key='cad-transfer/'+name;r=verify_job(job);jobs[key]=job;reports[key]=r
    if job['kind']==T.KIND:
        source=job['bank']['source'];target=job['target'];row=dict(name=name,mode='bank',source=source['model']['route'],target=target['model']['route'],source_status=source['status'],hits=r['transfer_hits'],logical_work_reused=r['logical_work_reused'],stats=job['stats'],bank_entries=len(job['bank']['entries']),target_records=len(target['records']),exact=r['exact'],cold_equal=True)
    else:
        row=dict(name=name,mode='explicit',source=job['source']['model']['route'],target=job['target']['model']['route'],reused_transitions=r['reused_transitions'],exact=r['exact'],cold_equal=True)
    rows.append(row);print(name,r['status'],row.get('hits',row.get('reused_transitions')),flush=True)
routes=('integral','partial','equational','local')
for a in routes:
    bank=T.build_bank(model(a));T.save_bank(root/(a+'-bank.json'),bank)
    for b in routes:
        if a!=b:record(a+'-to-'+b,T.transfer_from_bank(bank,model(b)))
for name,a,b in [('free-fibre',model('integral',fibre,2,free_variables=[0]),model('local',fibre,2,free_variables=[0])),('nullification',model('equational',xy,2,free_variables=[0]),model('integral',xy,2,free_variables=[0])),('instrumented',model('partial',acquisition={'max_queries':2}),model('equational',acquisition={'max_queries':3})),('work-cap',model('integral',limits={'max_work':3}),model('partial',limits={'max_work':3}))]:
    record(name,T.transfer_from_bank(T.build_bank(a),b))
record('paused-source',T.transfer_from_bank(T.build_bank(model('integral'),2),model('partial')))
for a,b in [('integral','partial'),('partial','integral')]:
    ma=model(a,fibre,2,free_variables=[0]);mb=model(b,fibre,2,free_variables=[0]);s=S.state_start(ma,0)
    while s['state']['phase']!='lifting':s=S.state_resume(s,1)
    record('explicit-'+a+'-to-'+b,T.explicit_transfer_job(s,mb))
record('explicit-atoms-to-ec',T.explicit_transfer_job(S.state_start(model('integral'),1),model('equational')))
# Full projection fallback without guard.
f=dict(quad,relation='gt');a=model('equational',f);b=model('integral',f);s=S.state_start(a,0)
while s['state']['phase']!='lifting':s=S.state_resume(s,1)
record('explicit-ec-no-guard',T.explicit_transfer_job(s,b))
controls=dict(schema='mobs-1.0',metadata={'version':'1.7.2','scope':'inter-engine transfer'},jobs=jobs,report=reports)
(root/'controls.json').write_text(canonical(controls)+'\n');(root/'comparison.json').write_text(canonical(rows)+'\n')
import sys
if '--controls-only' not in sys.argv:
    previous=json_read(Path('reference.json'));need(not set(jobs)&set(previous['jobs']),'reference already updated');combined=deepcopy(previous);combined['jobs'].update(jobs);combined['report'].update(reports);combined['metadata']=dict(combined['metadata'],version='1.7.2');check_inheritance(previous,combined);Path('reference.json').write_text(canonical(combined)+'\n')
print('jobs',len(jobs),'exact',sum(r['exact'] for r in reports.values()),'hits',sum(r.get('hits',0) for r in rows),'logical_work_reused',sum(r.get('logical_work_reused',0) for r in rows),'reused_transitions',sum(r.get('reused_transitions',0) for r in rows),flush=True)
