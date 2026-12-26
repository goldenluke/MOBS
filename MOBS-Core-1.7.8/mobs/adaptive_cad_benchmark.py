"""Synthetic route-selection, fallback, optimization and profile controls."""
from .adaptive_cad import *
from .cad_benchmark import cases as base_cases
from .local_cad_benchmark import cases as local_cases
from .exact_real_contract import var,plus,const,atom,conj


def cases():
    base=base_cases();loc=local_cases();out={}
    for name in ('square-root-qe','quadratic-parameters','nullification','degree-drop','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','open-irrational','infinity-path','unbounded','empty','collective','profile','quantified-optimum'):
        out[name]=dict(base[name],kind='adaptive_'+base[name]['kind'])
    for name in ('shared-parameter-five','independent-six','guarded-connected','strict-guard','lazy-seven','free-only'):
        out[name]=dict(loc[name],kind='adaptive_cad_eliminate')
    out['lazy-seven']['limits']={'max_projection':5}
    x,y=var(2,0),var(2,1)
    out['inequalities']=dict(kind='adaptive_cad_eliminate',dimension=2,formula=conj(atom(plus(x,y),'ge'),atom(plus(x,y,-1),'le')))
    out['budget']=dict(base['budget'],kind='adaptive_cad_eliminate',budget_divisors=[1])
    out['fallback-full-to-partial']=dict(out['irrational-tower'],routes=['integral','partial'],selection='ordered',budget_divisors=[1],limits={'max_cells':12})
    out['fallback-no-equation']=dict(out['inequalities'],routes=['equational','partial'],selection='ordered',budget_divisors=[1])
    out['fallback-local-cap']=dict(out['guarded-connected'],routes=['local','partial'],selection='ordered',budget_divisors=[1],local_options={'max_subproblems':1})
    out['budget-escalation']=dict(out['irrational-tower'],routes=['partial'],budget_divisors=[16,1],limits={'max_cells':12})
    out['attempt-cap']=dict(out['fallback-full-to-partial'],max_attempts=1)
    for route in ('integral','partial','equational','local'):
        out['forced-'+route]=dict(out['square-root-qe'],routes=[route],budget_divisors=[1])
    out['sparse-order']=dict(out['three-blocks'],ordering='sparse_first')
    return out


def jobs():return {'adaptive-cad/'+k:globals()[v['kind']](**{a:b for a,b in v.items() if a!='kind'}) for k,v in cases().items()}
