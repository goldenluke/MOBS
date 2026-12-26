"""Build the fixed control set and compare exact Boolean/formula results."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
sys.path.insert(0,str(Path.cwd()/'tests'))
from test_internal_cad_routes import args,make,baseline,equivalent
from mobs.protocol import canonical,json_read
from mobs.verify import verify_job
from mobs.release_audit import check_inheritance,reference_summary
import json
root=Path.cwd();ev=root/'release/evidence/internal_routes_1.6.70'
controls={'equational':['square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','unprotected-disjunction','nullification-required','budget','content-nullification','non-ec-degree-drop','univariate-no-real-root'], 'local':['square-root-qe','guarded-connected','guarded-connected-universal','shared-parameter-five','independent-six','lazy-seven','alternating-independent','alternating-dependent','lazy-dnf','safe-fallback','local-budget','clause-budget','partial-backend','vacuous']}
inputs={};jobs={};reports={};rows=[]
for route,names in controls.items():
 for name in names:
  key='internal-routes-'+route+'-'+name
  inputs[key]=args(route,name);j=make(route,name);r=j['summary'];b,c=baseline(j)
  need=lambda ok: None if ok else (_ for _ in ()).throw(ValueError(key))
  need(r['status']==b['status'])
  eq=None
  if r['exact'] and b['exact']:
   eq=equivalent(r['formula'],b['formula'],len(r['free_variables']));need(eq)
  jobs[key]=j;reports[key]=verify_job(j)
  def work(x):return x.get('work',x.get('statistics',{}).get('work'))
  def cells(x):return sum(x['cells_per_level']) if 'cells_per_level' in x else x.get('statistics',{}).get('cells')
  rows.append(dict(name=key,route=route,status=r['status'],equivalent=eq,queries=r['acquisition']['queries'],local_queries=r['acquisition']['local_queries'],baseline_work=work(b),instrumented_work=work(r),baseline_cells=cells(b),instrumented_cells=cells(r),mode=r.get('mode',r.get('equational',{}).get('mode'))))
  print(key,r['status'],r['acquisition']['queries'],flush=True)
(root/'examples/internal_cad_routes.json').write_text(canonical({'jobs':inputs})+'\n')
bundle=dict(schema='mobs-1.0',jobs=jobs,report=reports)
(ev/'controls.json').write_text(canonical(bundle)+'\n');(ev/'comparison.json').write_text(json.dumps(rows,indent=2)+'\n')
ref=json_read(root/'reference.json');old=json_read(Path(sys.argv[1])) if len(sys.argv)>1 else None

if old is not None:
 assert set(jobs).isdisjoint(old['jobs']);ref['jobs'].update(jobs);ref['report'].update(reports);print('inherited',check_inheritance(old,ref));(root/'reference.json').write_text(canonical(ref)+'\n')
else:
 assert all(canonical(j)==canonical(ref['jobs'][k]) for k,j in jobs.items());assert all(canonical(v)==canonical(ref['report'][k]) for k,v in reports.items())
print(reference_summary(ref))
