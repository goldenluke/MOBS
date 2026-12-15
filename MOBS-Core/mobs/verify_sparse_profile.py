"""Sparse cardinal profiles: verify only solved restrictions and certified coverage.
No numerical solver. The rank theorem applies to the common policy space, not
arbitrary scenario-dependent structural admissibility.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from .protocol import need,canonical
from .profile_contract import normalize,restrict,key
from .verify_cardinal_law import basis,compress_dual

MAX_SCENARIOS=30
MAX_CANDIDATES=100000
MAX_SOLVES=5000

def spec_model(model):
    return normalize(model,max_scenarios=MAX_SCENARIOS)

def checked(spec,J,job):
    from .verify import verify_job
    need(canonical({k:v for k,v in job.items() if k!='certificate'})==canonical(restrict(spec,J)),'sparse subproblem model mismatch')
    return verify_job(job)

def bounds(r):
    if r['status']=='infeasible':return (None,None,True)
    d,u=r['bounds'];return (Q(d),None if u is None else Q(u),False)

def structural(spec,job,r):
    n=len(spec['initial']);I=spec['initial'];rank=len(basis(I));B=spec.get('expected_budget');aug=None
    if B is None:cap=rank;reason='initial_rank'
    else:
        aug=len(basis([row+[b] for row,b in zip(I,B)]))
        if spec['kind']=='expected_cost':
            cap=aug if r['status']=='infeasible' else rank+aug;reason='finite_dual_rank'
        else:cap=2*rank+1;reason='risk_cost_helly'
    cap=min(n,cap);w=compress_dual(spec,tuple(range(n)),job)
    if job['certificate'] is None:
        need(r['status']=='infeasible','missing global certificate');cap=1;reason='structural_infeasibility'
    elif r['status'] in ('optimal','infeasible') and len(w['support'])<cap:
        cap=len(w['support']);reason='compressed_global_dual'
    return dict(initial_rank=rank,augmented_rank=aug,saturation_cap=cap,saturation_reason=reason,global_witness=w)

def policy_upper(spec,r):
    if r['status'] not in ('optimal','interval'):return None
    if spec['kind']=='dynamic':return [Q(x)+spec['gamma']*Q(y) for x,y in zip(r['risk'],r['expected_cost'])]
    if spec['kind']=='infinite':return list(map(Q,r['scenario_values']))
    return list(map(Q,r['risk']))

def min_upper(a,b):
    if a is None:return b
    if b is None:return a
    return min(a,b)

def report_row(k,d,u,inf):
    need(inf or u is None or d<=u,'inconsistent sparse bounds')
    return dict(order=k,status='infeasible' if inf else 'unresolved' if u is None else 'optimal' if d==u else 'interval',bounds=None if inf else [d,u])

def summarize(o):
    spec=spec_model(o['model']);need(canonical(spec)==canonical(o['model']),'sparse canonical model');n=len(spec['initial']);full=tuple(range(n));jobs=o['subproblems'];g=checked(spec,full,o['global']);D,U,inf=bounds(g);structure=structural(spec,o['global'],g);cap=structure['saturation_cap'];w=structure['global_witness'];pU=policy_upper(spec,g)
    need(type(o['max_solves']) is int and 1<=o['max_solves']<=MAX_SOLVES and type(o['max_candidates']) is int and 1<=o['max_candidates']<=MAX_CANDIDATES,'sparse resource limits')
    scanned=o['scanned_orders'];need(isinstance(scanned,list) and scanned==list(range(1,len(scanned)+1)) and len(scanned)<cap,'sparse order coverage')
    need(sum(comb(n,k) for k in scanned)<=o['max_candidates'] and len(jobs)+1<=o['max_solves'],'sparse resource accounting')
    rr={};count=g['certificates'];exact=g['exact'];seen=set()
    for name,job in jobs.items():
        J=tuple(map(int,name.split(',')));need(J and tuple(sorted(set(J)))==J and min(J)>=0 and max(J)<n and len(J) in scanned and key(J)==name,'invalid sparse subset')
        v=checked(spec,J,job);rr[J]=bounds(v);count+=v['certificates'];exact+=v['exact']
    levels=[];lo=Q(0);prev_inf=False;pruned=uncovered=0;examined=0;witness=[]
    for k in range(1,n+1):
        if k>=cap:
            d,u,f=D,U,inf
            if not f:d=max(d,lo)
        else:
            d=lo;f=prev_inf;u=U
            if w is not None and len(w['support'])<=k:
                if w['infeasible']:f=True
                else:d=max(d,Q(w['lower']))
            if k in scanned:
                # First accumulate lower witnesses, then verify the coverage of every candidate.
                for J in combinations(range(n),k):
                    if J in rr:
                        a,b,c=rr[J];f=f or c
                        if not c:d=max(d,a)
                upper=Q(0);unknown=False
                for J in combinations(range(n),k):
                    examined+=1;bound=max(pU[i] for i in J) if pU is not None else None
                    if J in rr:
                        seen.add(J);a,b,c=rr[J]
                        if c:continue
                        bound=min_upper(bound,b)
                    elif bound is not None and bound<=d:pruned+=1
                    else:uncovered+=1
                    if bound is None:unknown=True
                    else:upper=max(upper,bound)
                u=min_upper(U,None if unknown else upper)
            if f:d,u=None,None
        if f:need(inf,'subset infeasibility contradicts global certificate');prev_inf=True
        else:
            need(not prev_inf,'infeasible lower order');lo=d
            if U is not None:need(d<=U,'global upper contradiction')
        levels.append(report_row(k,d,u,f))
    need(seen==set(rr),'unused sparse certificate')
    # Backward propagation of upper bounds across cardinal orders.
    later=None
    for k in reversed(range(n)):
        row=levels[k]
        if row['bounds'] is not None:
            d,u=row['bounds'];later=min_upper(u,later);levels[k]=report_row(k+1,d,later,False)
    final=levels[-1];critical=None;infeasible_order=None
    if final['status']=='infeasible':
        infeasible_order=[next(k for k,r in enumerate(levels,1) if r['bounds'] is None or r['bounds'][1] is None),next(k for k,r in enumerate(levels,1) if r['status']=='infeasible')]
    elif final['bounds'][1] is not None:
        dn,un=final['bounds'];lo=next(k for k,r in enumerate(levels,1) if r['bounds'][1] is None or r['bounds'][1]>=dn);hi=min(cap,next((k for k,r in enumerate(levels,1) if r['bounds'][0]>=un),n));need(lo<=hi,'critical order contradiction');critical=[lo,hi]
    return dict(levels=levels,critical_order=critical,infeasibility_order=infeasible_order,**structure,scenario_count=n,solves=1+len(jobs),full_enumeration=2**n-1,rank_enumeration_bound=1+sum(comb(n,k) for k in range(1,cap)),examined_candidates=examined,policy_pruned=pruned,unresolved_candidates=uncovered,certificates=count,exact=exact)

def verify_sparse_profile(o):
    need(set(o)=={'kind','model','global','subproblems','scanned_orders','max_solves','max_candidates','summary'},'sparse profile fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'sparse summary mismatch');return r
