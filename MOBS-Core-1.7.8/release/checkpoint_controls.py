"""Generate reproducible checkpoints, exact final jobs and conventional comparisons."""
from collections import Counter
from pathlib import Path
from mobs.cad_checkpoint import *
from mobs.verify import verify_job
from mobs.release_audit import check_inheritance

def atom(terms,r='eq'):return dict(op='atom',relation=r,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)])
fibre=atom([((0,2),1),((1,0),-1)])
neg=atom([((2,),1),((0,),2)])
components=dict(op='and',args=[atom([((2,0),1),((0,0),-2)]),atom([((0,2),1),((0,0),-3)])])
cases={}
for route in ('integral','partial','equational','local'):
    cases[route+'-irrational']=dict(dimension=1,formula=quad,route=route)
    cases[route+'-free-fibre']=dict(dimension=2,formula=fibre,free_variables=[0],route=route)
for route in ('partial','equational','local'):
    cases[route+'-instrumented']=dict(dimension=2,formula=fibre,free_variables=[0],route=route,acquisition={'max_queries':5})
cases.update({'false':dict(dimension=1,formula=neg),'local-components':dict(dimension=2,formula=components,route='local'),'work-limit':dict(dimension=2,formula=fibre,limits={'max_work':3}),'constant':dict(dimension=1,formula={'op':'true'}),'equational-fallback':dict(dimension=1,formula=dict(quad,relation='gt'),route='equational',acquisition={'max_queries':2})})
root=Path('release/evidence/checkpoint_1.7');root.mkdir(parents=True,exist_ok=True)
(root/'specifications.json').write_text(canonical(cases)+'\n')
jobs={};report={};rows=[]
for name,spec in cases.items():
    model=checkpoint_model(**spec);cp=checkpoint_start(model,3);prefixes=[len(cp['records'])];reused=0
    if cp['status']=='paused':save_checkpoint(root/(name+'-paused.json'),cp);verify_checkpoint(cp)
    while cp['status']=='paused':
        reused+=len(cp['records']);cp=checkpoint_resume(cp,5);prefixes.append(len(cp['records']))
    cold=checkpoint_start(model,MAX_RECORDS);need(canonical(cp)==canonical(cold),'cold/sliced mismatch')
    save_checkpoint(root/(name+'-final.json'),cp)
    job=checkpoint_job(cp);key='checkpoint/'+name;jobs[key]=job;report[key]=verify_job(job)
    # Conventional baseline for result only; work counters differ intentionally.
    if model['route']=='integral':base,_,_=integral.run(model['raw'])
    elif model['route']=='partial':base,_,_=partial.run(model['raw'],**model['options'])
    elif model['route']=='equational':base,_,_=ec.run(model['raw'],**model['options'])
    else:base,_,_=local.run(model['raw'],**model['options'])
    equivalent=(canonical(base.get('formula'))==canonical(job['summary'].get('formula')) and base.get('truth')==job['summary'].get('truth')) if base['status']==job['summary']['status']=='eliminated' else None
    if equivalent is not None:need(equivalent,'conventional mismatch')
    rows.append(dict(name=name,route=model['route'],instrumented=model['acquisition'] is not None,status=job['summary']['status'],operations=len(cp['records']),by_kind=dict(Counter(r['op'] for r in cp['records'])),slices=len(prefixes),prefixes=prefixes,reused_operation_results=reused,cold_equal=True,baseline_equivalent=equivalent))
    print(name,job['summary']['status'],len(cp['records']),len(prefixes),flush=True)
new=dict(schema='mobs-1.0',metadata={'version':'1.7','scope':'checkpoint controls'},jobs=jobs,report=report)
(root/'controls.json').write_text(canonical(new)+'\n');(root/'comparison.json').write_text(canonical(rows)+'\n')
previous=json_read(Path('reference.json'));combined=deepcopy(previous);combined['jobs'].update(jobs);combined['report'].update(report);combined['metadata']=dict(combined['metadata'],version='1.7');check_inheritance(previous,combined)
Path('reference.json').write_text(canonical(combined)+'\n')
print('summary',len(jobs),sum(r['exact'] for r in report.values()),sum(r['operations'] for r in rows),sum(r['reused_operation_results'] for r in rows),flush=True)
