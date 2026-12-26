"""Deterministic logical controls; safe to cold-replay in the reference."""
from pathlib import Path
from copy import deepcopy
from mobs import cad_adaptive_migration as M,cad_checkpoint as J
from mobs.protocol import canonical,json_read,need
from mobs.release_audit import check_inheritance
from mobs.verify import verify_job
import sys

def atom(terms,relation='eq'):return dict(op='atom',relation=relation,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
q=atom([((2,),1),((0,),-2)]);fiber=atom([((0,2),1),((1,0),-1)]);xy=atom([((1,1),1)])
root=Path('release/evidence/supervised_1.7.4');root.mkdir(parents=True,exist_ok=True);jobs={};reports={};rows=[]
def record(name,routes,formula=q,d=1,work=1000,raw_options=None,route_options=None,**cfg):
    ms=[J.checkpoint_model(d,formula,route=r,route_options=(route_options or {}).get(r),**(raw_options or {})) for r in routes]
    config=M.configuration(ms,**cfg);job=M.run_logical(config,work);r=verify_job(job);key='cad-adaptive-migration/'+name;jobs[key]=job;reports[key]=r;rows.append(dict(name=name,**r,decisions=[dict(reason=e['reason'],route=M._model(e['command'])['route'],spent=e['spent'],status=e['status']) for e in job['history']]));print(name,r['status'],r['spent'],r['migrations'],r['restarts'],r['exact'],flush=True)
record('quadratic-migrate',['integral','partial'],slice=1)
record('quadratic-no-migrate',['integral','partial'],slice=1,switch_work=1000)
record('quadratic-early-completion',['integral','partial'],slice=100)
record('equational-restart',['equational','partial'],slice=1,restart_work=1)
record('local',['local'],slice=100)
record('fiber-migrate',['integral','partial'],fiber,2,raw_options={'free_variables':[0]},slice=1)
record('nullication',['equational','partial','local'],xy,2,raw_options={'free_variables':[0]},slice=8,restart_work=10)
record('budget-denied',['integral','partial'],work=4,slice=2)
record('action-cap',['integral','partial'],slice=1,max_actions=1)
record('zero-budget',['integral','partial'],work=0)
record('local-cap',['equational','partial'],raw_options={'limits':{'max_work':2}},slice=100)
record('incompatible-order',['integral','partial'],atom([((2,0),1),((0,1),-1)]),2,route_options={'partial':{'ordering':'sparse_first'}},slice=1,restart_work=5)
controls=dict(schema='mobs-1.0',metadata={'version':'1.7.4','scope':'logical adaptive scheduling only'},jobs=jobs,report=reports);(root/'controls.json').write_text(canonical(controls)+'\n');(root/'logical_comparison.json').write_text(canonical(rows)+'\n')
if '--controls-only' not in sys.argv:
    previous=json_read(Path('reference.json'));need(not set(jobs)&set(previous['jobs']),'reference already updated');combined=deepcopy(previous);combined['jobs'].update(jobs);combined['report'].update(reports);combined['metadata']=dict(combined['metadata'],version='1.7.4');check_inheritance(previous,combined);Path('reference.json').write_text(canonical(combined)+'\n')
print('jobs',len(jobs),'exact',sum(r['exact'] for r in reports.values()),flush=True)
