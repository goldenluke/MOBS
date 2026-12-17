"""Reproducible controls of session-wide work, including discarded work and migration."""
from pathlib import Path
from copy import deepcopy
from mobs import cad_global_budget as B,cad_checkpoint as J
from mobs.protocol import canonical,json_read,need
from mobs.release_audit import check_inheritance
from mobs.verify import verify_job

def atom(terms,relation='eq'):return dict(op='atom',relation=relation,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)]);fibre=atom([((0,2),1),((1,0),-1)]);xy=atom([((1,1),1)])
def model(route,f=quad,d=1,**kw):return J.checkpoint_model(d,f,route=route,**kw)
def start(m,mode='journal',n=1000):return dict(op='start',model=m,mode=mode,slice=n)
def resume(n=1000):return dict(op='resume',slice=n)
a,b=model('integral'),model('partial');root=Path('release/evidence/global_budget_1.7.3');root.mkdir(parents=True,exist_ok=True);jobs={};reports={};rows=[]
def record(name,cap,commands,**opts):
    s=B.run_budget(cap,commands,**opts);job=B.budget_job(s);r=verify_job(job);key='cad-global-budget/'+name;jobs[key]=job;reports[key]=r;rows.append(dict(name=name,**r,events=[{k:e[k] for k in ('route','debit','remaining','denied','outcome','bank_hits','bank_work')} for e in s['events']]));print(name,r['status'],r['spent'],r['exact'],flush=True)
for route in ('integral','partial','equational','local'):record(route,1000,[start(model(route))])
record('shared-bank',50,[start(a),start(b)])
record('shared-no-bank',50,[start(a),start(b)],share_primitives=False)
record('denied-with-residual',40,[start(a),start(b)])
record('zero',0,[start(a)])
record('explicit-cold',100,[start(b,'state')]);record('explicit-resume',100,[start(b,'state',2),resume()])
record('journal-resume',100,[start(b,n=2),resume()])
record('migration',1000,[start(model('integral',fibre,2,free_variables=[0]),'state',1),dict(op='migrate',model=model('partial',fibre,2,free_variables=[0])),resume()])
record('local-cap-then-retry',100,[start(model('partial',limits={'max_work':2})),start(a)])
record('equational-fallback',1000,[start(model('equational',xy,2,free_variables=[0]))])
record('instrumented-local',1000,[start(model('local',acquisition={'max_queries':3}))])
record('action-cap',100,[start(b,'state',0)],max_actions=1)
record('rollback-on-exhaustion',4,[start(b,'state',1),resume()])
controls=dict(schema='mobs-1.0',metadata={'version':'1.7.3','scope':'global work budget'},jobs=jobs,report=reports);(root/'controls.json').write_text(canonical(controls)+'\n');(root/'comparison.json').write_text(canonical(rows)+'\n')
Path('examples/global_budget.json').write_text(canonical(dict(max_work=40,commands=[start(a),start(b)]))+'\n')
import sys
if '--controls-only' not in sys.argv:
    previous=json_read(Path('reference.json'));need(not set(jobs)&set(previous['jobs']),'reference already updated');combined=deepcopy(previous);combined['jobs'].update(jobs);combined['report'].update(reports);combined['metadata']=dict(combined['metadata'],version='1.7.3');check_inheritance(previous,combined);Path('reference.json').write_text(canonical(combined)+'\n')
print('jobs',len(jobs),'exact',sum(r['exact'] for r in reports.values()),flush=True)
