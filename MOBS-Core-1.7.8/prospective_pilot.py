"""Frozen synthetic pilot, not independently administered. Times are descriptive."""
import json,random,time,hashlib,platform
from pathlib import Path
from fractions import Fraction as Q
from mobs.protocol import canonical
from mobs.exact_real_contract import var,atom,plus,conj
from mobs.adaptive_cad import adaptive_cad_eliminate
from mobs.adaptive_cad_contract import verify,ROUTES
from mobs.acquisition_cad import acquisition_cad_eliminate,verify_acquisition_cad
from mobs.selection_obstruction import selection_job

ROOT=Path('release/evidence/sequential_1.6.63');ROOT.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def freeze():
    # Fresh parameter grid, no historical timing used, no optimization on outcomes.
    x,y=var(2,0),var(2,1);cases=[]
    for k in (13,17,23,29):
        cases.append(dict(name=f'equality-{k}',dimension=2,formula=conj(atom(plus(x,y,-k),'eq'),atom(x,'ge'),atom(y,'ge'))))
        cases.append(dict(name=f'inequality-{k}',dimension=2,formula=conj(atom(plus(x,y,-k),'ge'),atom(x,'ge'),atom(y,'ge'))))
    model=selection_job('selection_obstruction_noisy',outcomes=[[0],[1]],K=[[1,0],[0,1]],costs=[0],losses=[[1,0,1,1],[1,1,0,1]],budget=0)
    plan=dict(scope='Internal prospective synthetic pilot; no independent third party; no claims of generalization',cases=cases,model=model,features=['has_equality'],repetitions=3,seed=20261216,limits=dict(max_cells=12000,max_work=1000000),routes=list(ROUTES),endpoint='all route-only and acquisition runs verified; elapsed ns descriptive, includes acquisition verification overhead; separate replay time; no tuning',source_sha256=sha(__file__))
    p=ROOT/'protocol.json';p.write_text(canonical(plan)+'\n');return p

def run(p):
    plan=json.loads(p.read_text());assert plan['source_sha256']==sha(__file__);ph=sha(p);rng=random.Random(plan['seed']);rows=[];jobs={}
    schedule=[(c,r,a) for c in plan['cases'] for r in range(plan['repetitions']) for a in plan['routes']+['acquisition']];rng.shuffle(schedule)
    for case,rep,a in schedule:
        raw={k:v for k,v in case.items() if k!='name'};raw['limits']=plan['limits'];t=time.perf_counter_ns()
        if a=='acquisition':j=acquisition_cad_eliminate(**raw,model=plan['model'],feature_names=plan['features']);v=verify_acquisition_cad
        else:j=adaptive_cad_eliminate(**raw,routes=[a],selection='ordered',budget_divisors=[1],max_attempts=1);v=verify
        elapsed=time.perf_counter_ns()-t;t=time.perf_counter_ns();z=v(j);replay=time.perf_counter_ns()-t
        key=f"{case['name']}/{rep}/{a}";jobs[key]=j
        rows.append(dict(case=case['name'],repeat=rep,route=a,elapsed_ns=elapsed,replay_ns=replay,status=z['status'],truth=z.get('truth'),selected=z.get('selected_route'),certificate_sha256=hashlib.sha256(canonical(j).encode()).hexdigest()))
    groups={c['name']:{r['truth'] for r in rows if r['case']==c['name'] and r['status']!='unknown'} for c in plan['cases']};assert all(len(g)<=1 for g in groups.values())
    (ROOT/'results.json').write_text(canonical(dict(protocol_sha256=ph,platform=platform.platform(),rows=rows,conclusive=sum(r['status']!='unknown' for r in rows),runs=len(rows),divergences=0))+'\n')
    from mobs.cli import publish
    publish(ROOT/'certificates.json',jobs,dict(protocol_sha256=ph,scope=plan['scope']))
if __name__=='__main__':run(freeze())
