"""Rank-adaptive cardinal profile search with certified early saturation."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from .protocol import need
from .profile_contract import restrict,key
from .verify_sparse_profile import spec_model,checked,bounds,structural,policy_upper,summarize,MAX_CANDIDATES,MAX_SOLVES

def sparse_profile(model,*,max_solves=5000,max_candidates=100000):
    from .dynamic import dynamic
    from .infinite import infinite
    from .expected import expected_cost,expected_discounted_cost
    need(type(max_solves)is int and 1<=max_solves<=MAX_SOLVES and type(max_candidates)is int and 1<=max_candidates<=MAX_CANDIDATES,'sparse limits')
    spec=spec_model(model);n=len(spec['initial']);run={'dynamic':dynamic,'infinite':infinite,'expected_cost':expected_cost,'expected_discounted_cost':expected_discounted_cost}[spec['kind']]
    def solve(J):
        p=restrict(spec,J);p.pop('kind');job=run(**p);return job,checked(spec,J,job)
    global_job,g=solve(tuple(range(n)));D,U,inf=bounds(g);struct=structural(spec,global_job,g);cap=struct['saturation_cap'];w=struct['global_witness'];pU=policy_upper(spec,g);jobs={};scanned=[];lo=Q(0);examined=0
    for k in range(1,cap):
        if w is not None and len(w['support'])<=k and not w['infeasible']:lo=max(lo,Q(w['lower']))
        if U is not None and lo==U:break
        if examined+comb(n,k)>max_candidates or 1+len(jobs)>=max_solves:break
        scanned.append(k);examined+=comb(n,k)
        candidates=combinations(range(n),k)
        # Streaming enumeration avoids materializing combinations.
        stop=False
        for J in candidates:
            if pU is not None and max(pU[i] for i in J)<=lo:continue
            if len(jobs)+1>=max_solves:break
            job,r=solve(J);jobs[key(J)]=job;d,u,f=bounds(r)
            if f:stop=True;break
            lo=max(lo,d)
            if U is not None and lo==U:stop=True;break
        if stop:break
    out=dict(kind='sparse_profile',model=spec,**{'global':global_job},subproblems=jobs,scanned_orders=scanned,max_solves=max_solves,max_candidates=max_candidates)
    out['summary']=summarize(out);return out
