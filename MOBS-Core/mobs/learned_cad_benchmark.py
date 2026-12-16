"""Reproducible controls using frozen historical and explicitly synthetic telemetry."""
from .learned_cad import *
from .learned_cad_contract import telemetry
from .learned_cad_training import ROWS
from .adaptive_cad_contract import ROUTES,settings
from .adaptive_cad_benchmark import cases as previous
from .cad_contract import raw_eliminate,optimize_model
from .cad_benchmark import cases as base
from .exact_real_contract import atom,var,plus,times,const,conj

CAP=dict(max_cells=300,max_projection=80,max_work=100000)


def synthetic_model(raw,sense=None,preferred='local',failure=False,**kwargs):
    opts=settings(budget_divisors=[1]);rows=[]
    for i in range(3):
        for route in ROUTES:
            rows.append(telemetry(raw,opts,route,not(failure and route==preferred),1 if route==preferred else 200+i, f'synthetic-{i}', 'synthetic',metric='work_proxy',origin='constructed_control',sense=sense))
    return learned_cad_fit(rows,metric='work_proxy',penalty=1000,**kwargs)


def cases():
    out={};model=learned_cad_fit(ROWS);b=previous()
    for name in ('square-root-qe','quadratic-parameters','nullification','degree-drop','common-root','conjugate-filter','irrational-tower','forall-exists-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','open-irrational','infinity-path','unbounded','empty','collective','quantified-optimum','shared-parameter-five','guarded-connected','strict-guard','lazy-seven','inequalities'):
        spec=b[name].copy();spec['kind']=spec['kind'].replace('adaptive_','learned_');spec['limits']=CAP|spec.get('limits',{});spec['budget_divisors']=[1];spec['performance_model']=model;out[name]=spec
    spec=b['square-root-qe'].copy();spec['kind']='learned_cad_eliminate';raw=raw_eliminate(**{k:v for k,v in spec.items() if k!='kind'});sm=synthetic_model(raw)
    for route in ROUTES:out['synthetic-force-'+route]=dict(spec,performance_model=synthetic_model(raw,preferred=route),budget_divisors=[1])
    out['cold-start']=dict(spec,budget_divisors=[1]);out['budget-mismatch']=dict(spec,performance_model=sm,limits={'max_cells':80},budget_divisors=[1])
    out['unknown']=dict(b['budget'],kind='learned_cad_eliminate');out['profile']=dict(b['profile'],kind='learned_cad_profile')
    s=b['nullification'].copy();s['kind']='learned_cad_eliminate';raw=raw_eliminate(**{k:v for k,v in s.items() if k!='kind'});out['learned-fallback']=dict(s,performance_model=synthetic_model(raw,preferred='equational'),budget_divisors=[1]);out['learned-fallback-cap']=dict(out['learned-fallback'],max_attempts=1)
    return out


def jobs():return {'learned-cad/'+name:globals()[s['kind']](**{k:v for k,v in s.items() if k!='kind'}) for name,s in cases().items()}
