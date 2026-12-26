"""Reproduce explicit-state controls and append certificates to reference."""
from pathlib import Path
from copy import deepcopy
from mobs.cad_state import *
from mobs import cad_contract,partial_cad_contract,equational_cad_contract
from mobs.verify import verify_job
from mobs.release_audit import check_inheritance
from mobs.protocol import canonical,need,json_read

def atom(terms,r='eq'):return dict(op='atom',relation=r,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)]);fibre=atom([((0,2),1),((1,0),-1)]);xy=atom([((1,1),1)])
cases={}
for route in ('integral','partial','equational'):
    cases[route+'-irrational']=dict(dimension=1,formula=quad,route=route)
    cases[route+'-fibre']=dict(dimension=2,formula=fibre,route=route,free_variables=[0])
    cases[route+'-false']=dict(dimension=1,formula=atom([((2,),1),((0,),2)]),route=route)
cases.update({'ec-nullification':dict(dimension=2,formula=xy,free_variables=[0],route='equational'),'ec-no-fallback':dict(dimension=2,formula=xy,free_variables=[0],route='equational',route_options={'fallback':False}),'ec-no-guard':dict(dimension=1,formula=dict(quad,relation='gt'),route='equational'),'partial-ordered':dict(dimension=2,formula=fibre,route='partial',route_options={'strategy':'ordered','ordering':'sparse_first','pruning':False}),'constant':dict(dimension=1,formula={'op':'true'},route='partial'),'work-cap':dict(dimension=2,formula=fibre,route='integral',limits={'max_work':1}),'cell-cap':dict(dimension=2,formula=fibre,route='integral',limits={'max_cells':1}),'forall-exists':dict(dimension=2,formula=atom([((0,1),1),((1,0),-1)]),route='partial',quantifiers=[{'kind':'forall','variables':[0]},{'kind':'exists','variables':[1]}]),'universal-ec':dict(dimension=1,formula=dict(quad,relation='ne'),route='equational',quantifiers=[{'kind':'forall','variables':[0]}])})
root=Path('release/evidence/state_1.7.1');root.mkdir(parents=True,exist_ok=True);(root/'specifications.json').write_text(canonical(cases)+'\n')
jobs={};reports={};rows=[]
for name,spec in cases.items():
    m=state_model(**spec);cold=state_start(m,MAX_STEPS);cp=state_start(m,0);n=0;phases=set();max_depth=0
    while cp['state']['phase']!='finished':
        prev=cp['state']['phase'];cp=state_resume(cp,3);n+=1;phase=cp['state']['phase'];max_depth=max(max_depth,len(cp['state']['frames']));
        if phase not in phases and phase!='finished':save_state(root/(name+'-'+phase+'.json'),cp);verify_state(cp)
        phases.add(phase)
    need(canonical(cp)==canonical(cold),'segmented/cold mismatch');save_state(root/(name+'-final.json'),cp)
    j=state_job(cp);r=verify_job(j);key='cad-state/'+name;jobs[key]=j;reports[key]=r
    baseline={'integral':cad_contract.run,'partial':partial_cad_contract.run,'equational':equational_cad_contract.run}[m['route']](m['raw'],**m['options'])[0]
    eq=None
    if r['exact'] and baseline['exact']:
        eq=canonical(r['formula'])==canonical(baseline['formula']) and r['truth']==baseline['truth'];need(eq,'baseline mismatch')
    rows.append(dict(name=name,route=m['route'],steps=cp['state']['steps'],slices=n,phases=sorted(phases),max_depth=max_depth,exact=r['exact'],baseline_exact=baseline['exact'],baseline_equal=eq,cold_equal=True,work=r['work'],cells=len(cp['state']['cells'])))
    print(name,r['status'],cp['state']['steps'],n,flush=True)
controls=dict(schema='mobs-1.0',metadata={'version':'1.7.1','scope':'explicit continuation controls'},jobs=jobs,report=reports)
(root/'controls.json').write_text(canonical(controls)+'\n');(root/'comparison.json').write_text(canonical(rows)+'\n')
previous=json_read(Path('reference.json'));combined=deepcopy(previous);combined['jobs'].update(jobs);combined['report'].update(reports);combined['metadata']=dict(combined['metadata'],version='1.7.1');check_inheritance(previous,combined);Path('reference.json').write_text(canonical(combined)+'\n')
print('jobs',len(jobs),'exact',sum(r['exact'] for r in reports.values()),'baseline_equal',sum(r['baseline_equal'] is True for r in rows),'steps',sum(r['steps'] for r in rows),'slices',sum(r['slices'] for r in rows),flush=True)
