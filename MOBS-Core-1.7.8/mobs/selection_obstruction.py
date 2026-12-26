"""Experimental finite contextual selection audit. LP proposes; rational arithmetic verifies.
No inference on population risks and no authority over CAD certificate validity.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from collections import defaultdict


def _q(v):
    if isinstance(v, bool) or not isinstance(v,(int,str,Q)):
        raise ValueError('use rational strings, integers or Fraction')
    return Q(v)


def _require(ok,msg):
    if not ok: raise ValueError(msg)


def _data(K,L,regret):
    _require(type(regret) is bool,'regret flag')
    K=[list(map(_q,row)) for row in K]; L=[[list(map(_q,col)) for col in row] for row in L]
    n=len(K); _require(n and K[0] and len(L)==n,'nonempty aligned inputs')
    m=len(K[0]); _require(L[0] and L[0][0],'nonempty actions'); a=len(L[0][0])
    _require(n*m*a<=100000,'dense input limit')
    _require(all(len(row)==m and min(row)>=0 and sum(row)==1 for row in K),'invalid kernel')
    _require(all(len(row)==m and all(len(col)==a and min(col)>=0 for col in row) for row in L),'invalid loss tensor')
    identity=max(sum(K[i][x]*min(L[i][x]) for x in range(m)) for i in range(n))
    C=[[[K[i][x]*(L[i][x][j]-(min(L[i][x]) if regret else 0)) for j in range(a)] for x in range(m)] for i in range(n)]
    return C,identity


def verify_game(K,L,policy,prior,*,regret=True):
    C,identity=_data(K,L,regret); n,m,a=len(C),len(C[0]),len(C[0][0])
    p=[list(map(_q,row)) for row in policy]; lam=list(map(_q,prior))
    _require(len(p)==m and all(len(row)==a and min(row)>=0 and sum(row)==1 for row in p),'invalid policy')
    _require(len(lam)==n and min(lam)>=0 and sum(lam)==1,'invalid prior')
    losses=[sum(C[i][x][j]*p[x][j] for x in range(m) for j in range(a)) for i in range(n)]
    lower=sum(min(sum(lam[i]*C[i][x][j] for i in range(n)) for j in range(a)) for x in range(m))
    upper=max(losses)
    _require(lower<=upper,'inconsistent bounds')
    return dict(lower=lower,upper=upper,exact=lower==upper,policy=p,prior=lam,scenario_losses=losses,full_identity_raw=identity)


def _simplex(v):
    q=[Q(float(max(0,x))).limit_denominator(10**10) for x in v]; s=sum(q)
    _require(s>0,'empty numerical simplex'); return [x/s for x in q]


def solve_game(K,L,*,regret=True):
    """Return a certified interval, exact only when independently verified bounds coincide."""
    import numpy as np
    from scipy.optimize import linprog
    C,_=_data(K,L,regret); n,m,a=len(C),len(C[0]),len(C[0][0]); d=m*a
    scale=max((z for row in C for col in row for z in col),default=Q(0)) or Q(1)
    arr=np.array([[float(z/scale) for col in row for z in col] for row in C]); E=np.zeros((m,d+1))
    for x in range(m): E[x,x*a:(x+1)*a]=1
    res=linprog(np.r_[np.zeros(d),1.],A_ub=np.c_[arr,-np.ones(n)],b_ub=np.zeros(n),A_eq=E,b_eq=np.ones(m),bounds=[(0,None)]*d+[(None,None)],method='highs')
    _require(res.success,'numerical LP failed: '+res.message)
    p=[_simplex(res.x[x*a:(x+1)*a]) for x in range(m)]
    lam=_simplex(-res.ineqlin.marginals)
    # Try rational reconstruction with increasing denominators. Verify each candidate exactly.
    best=verify_game(K,L,p,lam,regret=regret)
    for cap in (10,100,1000,10000,100000,1000000,10000000,100000000,1000000000):
        if best['exact']: break
        def reconstruct(v):
            q=[Q(float(max(0,x))).limit_denominator(cap) for x in v]; s=sum(q)
            return [x/s for x in q] if s else None
        p2=[reconstruct(res.x[x*a:(x+1)*a]) for x in range(m)]; l2=reconstruct(-res.ineqlin.marginals)
        if not l2 or any(q is None for q in p2): continue
        z=verify_game(K,L,p2,l2,regret=regret)
        if z['upper']-z['lower'] < best['upper']-best['lower']: best=z
    return best


def _freeze(x):
    return tuple(_freeze(y) for y in x) if isinstance(x,(list,tuple)) else x

def partition_profile(contexts,losses,*,regret=True,max_subsets=10000):
    """Deterministic contexts and common actions. Exact-by-cardinality via block factorization.
    Enumerates local subsets only, up to action count (Helly in simplex dimension a-1).
    Returns intervals, not unverified exact values.
    """
    _require(len(contexts)==len(losses)>0,'aligned contexts and losses'); n=len(losses)
    a=len(losses[0]); _require(a>0 and all(len(row)==a for row in losses),'common actions')
    blocks=defaultdict(list)
    for i,x in enumerate(contexts): blocks[_freeze(x)].append(i)
    total=sum(sum(comb(len(ids),k) for k in range(1,min(a,len(ids))+1)) for ids in blocks.values())
    _require(type(max_subsets) is int and 0<max_subsets<=100000 and total<=max_subsets,'subset budget exceeded')
    records=[]
    for ids in blocks.values():
        for k in range(1,min(a,len(ids))+1):
            for J in combinations(ids,k):
                K=[[1] for _ in J]; L=[[losses[i]] for i in J]
                cert=solve_game(K,L,regret=regret)
                records.append(dict(indices=list(J),**cert))
    return _aggregate(n,records)


def _aggregate(n,records):
    profile=[]
    for k in range(1,n+1):
        candidates=[r for r in records if len(r['indices'])<=k]
        w=max(candidates,key=lambda r:r['lower']); lo=w['lower']; hi=max(r['upper'] for r in candidates)
        profile.append(dict(k=k,lower=lo,upper=hi,exact=lo==hi,witness=w['indices']))
    end=profile[-1]; critical=None
    if end['exact']:
        for r in profile:
            if r['lower']==end['lower'] and all(s['upper']<end['lower'] for s in profile[:r['k']-1]): critical=r['k']; break
    return dict(profile=profile,critical_order=critical,records=records)


def verify_partition(contexts,losses,records,*,regret=True,max_subsets=10000):
    """Validate coverage and certificates without calling any numerical optimizer."""
    _require(len(contexts)==len(losses)>0,'aligned contexts and losses'); n=len(losses); a=len(losses[0]); _require(a>0 and all(len(row)==a for row in losses),'common actions')
    blocks=defaultdict(list)
    for i,x in enumerate(contexts): blocks[_freeze(x)].append(i)
    total=sum(sum(comb(len(ids),k) for k in range(1,min(a,len(ids))+1)) for ids in blocks.values()); _require(type(max_subsets) is int and 0<max_subsets<=100000 and total<=max_subsets,'subset budget exceeded')
    expected={J for ids in blocks.values() for k in range(1,min(a,len(ids))+1) for J in combinations(ids,k)}
    found=set(); verified=[]
    for r in records:
        J=tuple(r['indices']); _require(all(type(i) is int for i in J) and J in expected and J not in found,'invalid or duplicate subset'); found.add(J)
        z=verify_game([[1] for _ in J],[[losses[i]] for i in J],r['policy'],r['prior'],regret=regret)
        _require(z['lower']==_q(r['lower']) and z['upper']==_q(r['upper']),'claimed bounds mismatch')
        verified.append(dict(indices=list(J),**z))
    _require(found==expected,'missing subset certificates')
    return _aggregate(n,verified)


def _subset_plan(n,limit,max_subsets):
    _require(type(max_subsets) is int and 0<max_subsets<=100000,'invalid subset budget')
    total=sum(comb(n,k) for k in range(1,limit+1))
    _require(type(max_subsets) is int and 0<max_subsets<=100000 and total<=max_subsets,'subset budget exceeded')
    return {J for k in range(1,limit+1) for J in combinations(range(n),k)}


def stochastic_profile(K,L,*,regret=True,max_subsets=10000):
    """Full accumulated cardinal profile; Helly bound on product of active simplices."""
    C,_=_data(K,L,regret); n,m,a=len(C),len(C[0]),len(C[0][0])
    active=sum(any(_q(row[x])>0 for row in K) for x in range(m))
    limit=min(n,1+active*(a-1))
    plan=_subset_plan(n,limit,max_subsets)
    records=[dict(indices=list(J),**solve_game([K[i] for i in J],[L[i] for i in J],regret=regret)) for J in sorted(plan,key=lambda j:(len(j),j))]
    return dict(_aggregate(n,records),helly_limit=limit)


def verify_stochastic(K,L,records,*,regret=True,max_subsets=10000):
    C,_=_data(K,L,regret); n,m,a=len(C),len(C[0]),len(C[0][0])
    active=sum(any(_q(row[x])>0 for row in K) for x in range(m))
    limit=min(n,1+active*(a-1)); expected=_subset_plan(n,limit,max_subsets)
    found=set(); verified=[]
    for r in records:
        J=tuple(r['indices']); _require(all(type(i) is int for i in J) and J in expected and J not in found,'invalid or duplicate subset'); found.add(J)
        z=verify_game([K[i] for i in J],[L[i] for i in J],r['policy'],r['prior'],regret=regret)
        _require(z['lower']==_q(r['lower']) and z['upper']==_q(r['upper']),'claimed bounds mismatch')
        verified.append(dict(indices=list(J),**z))
    _require(found==expected,'missing subset certificates')
    return dict(_aggregate(n,verified),helly_limit=limit)


def _catalog_inputs(features,costs,losses,max_candidates):
    n=len(losses); d=len(costs)
    _require(n>0 and len(features)==n and all(len(row)==d for row in features),'feature alignment')
    _require(type(max_candidates) is int and 0<max_candidates<=100000 and d<=16 and 2**d<=max_candidates,'catalog budget exceeded')
    c=list(map(_q,costs)); _require(all(x>=0 for x in c),'negative feature cost')
    for row in features:
        _require(all(type(x) in (str,int) for x in row),'feature labels must be strings or integers')
    return c,[J for k in range(d+1) for J in combinations(range(d),k)]


def _catalog_summary(rows,eta,tolerance):
    lo=min(r['lower']+eta*r['cost'] for r in rows); hi=min(r['upper']+eta*r['cost'] for r in rows)
    winner=min(rows,key=lambda r:(r['upper']+eta*r['cost'],r['cost'],r['features']))
    possible=[r for r in rows if r['lower']<=tolerance]; feasible=[r for r in rows if r['upper']<=tolerance]
    cl=min((r['cost'] for r in possible),default=None); cu=min((r['cost'] for r in feasible),default=None)
    return dict(objective_lower=lo,objective_upper=hi,objective_exact=lo==hi,selected=winner['features'],tolerance_cost_lower=cl,tolerance_cost_upper=cu,tolerance_infeasible=not possible,rows=rows)


def feature_catalog(features,costs,losses,*,eta=0,tolerance=0,max_candidates=256,max_subsets=10000):
    """Exhaustive static feature subsets; interval-safe objective and threshold selection."""
    c,plan=_catalog_inputs(features,costs,losses,max_candidates); eta,tolerance=_q(eta),_q(tolerance)
    _require(min(eta,tolerance)>=0,'negative tradeoff/tolerance')
    rows=[]
    for J in plan:
        ctx=[tuple(row[j] for j in J) for row in features]
        p=partition_profile(ctx,losses,max_subsets=max_subsets); v=p['profile'][-1]
        rows.append(dict(features=list(J),cost=sum(c[j] for j in J),lower=v['lower'],upper=v['upper'],records=p['records']))
    return _catalog_summary(rows,eta,tolerance)


def verify_feature_catalog(features,costs,losses,rows,*,eta=0,tolerance=0,max_candidates=256,max_subsets=10000):
    c,plan=_catalog_inputs(features,costs,losses,max_candidates); eta,tolerance=_q(eta),_q(tolerance)
    _require(min(eta,tolerance)>=0,'negative tradeoff/tolerance'); expected=set(plan); found=set(); out=[]
    for r in rows:
        J=tuple(r['features']); _require(all(type(i) is int for i in J) and J in expected and J not in found,'invalid or duplicate feature subset'); found.add(J)
        ctx=[tuple(row[j] for j in J) for row in features]; p=verify_partition(ctx,losses,r['records'],max_subsets=max_subsets); v=p['profile'][-1]; cost=sum(c[j] for j in J)
        _require(cost==_q(r['cost']) and v['lower']==_q(r['lower']) and v['upper']==_q(r['upper']),'feature result mismatch')
        out.append(dict(features=list(J),cost=cost,lower=v['lower'],upper=v['upper'],records=p['records']))
    _require(found==expected,'missing feature subset certificates')
    return _catalog_summary(out,eta,tolerance)


def perturbation_bounds(K,L,radii,*,regret=True):
    """Uniform sup-norm loss uncertainty (same K). No statistical coverage implied.
    Regret subtracts a row-context minimum, so its perturbation is at most 2r.
    """
    C,_=_data(K,L,regret); n=len(C); r=list(map(_q,radii))
    _require(len(r)==n and min(r)>=0,'invalid uncertainty radii')
    return [(2 if regret else 1)*z for z in r]


def verify_selection_job(o):
    """Standard-library-only verifier. All reported summaries are recomputed."""
    from .protocol import canonical
    kind=o['kind']; params=o['params']; result=o['result']
    if kind=='selection_obstruction_partition':
        # JSON contexts can be nested lists; freeze them for grouping.
        def freeze(x):return tuple(freeze(y) for y in x) if isinstance(x,list) else x
        z=verify_partition([freeze(x) for x in params['contexts']],params['losses'],result['records'],regret=params.get('regret',True),max_subsets=params.get('max_subsets',10000)); records=z['records']
    elif kind=='selection_obstruction_stochastic':
        z=verify_stochastic(params['K'],params['L'],result['records'],regret=params.get('regret',True),max_subsets=params.get('max_subsets',10000)); records=z['records']
    elif kind=='selection_obstruction_features':
        z=verify_feature_catalog(params['features'],params['costs'],params['losses'],result['rows'],eta=params.get('eta',0),tolerance=params.get('tolerance',0),max_candidates=params.get('max_candidates',256),max_subsets=params.get('max_subsets',10000)); records=[c for r in z['rows'] for c in r['records']]
    elif kind=='selection_obstruction_adaptive':
        from .selection_adaptive_inference import verify_adaptive_acquisition
        z=verify_adaptive_acquisition(result=result,**params); records=[z['certificate'],z['static_certificate']]
    elif kind=='selection_obstruction_population':
        from .selection_adaptive_inference import verify_population_profile
        z=verify_population_profile(result=result,**params); records=z['lower_game']['records']+z['upper_game']['records']
    elif kind=='selection_obstruction_noisy':
        from .selection_sequential import verify_noisy_acquisition
        z=verify_noisy_acquisition(result=result,**params); records=[z['certificate']]
    elif kind=='selection_obstruction_unknown_kernel':
        from .selection_sequential import verify_unknown_kernel_profile
        z=verify_unknown_kernel_profile(result=result,**params); records=z['lower_game']['records']+z['upper_game']['records']
    elif kind=='selection_obstruction_robust_acquisition':
        from .selection_robust_sequential import verify_robust_acquisition
        z=verify_robust_acquisition(result=result,**params); records=[z['certificate']]
    elif kind=='selection_obstruction_robust_box':
        from .selection_robust_sequential import verify_robust_box_acquisition
        z=verify_robust_box_acquisition(result=result,**params); records=[z['certificate']]
    elif kind=='selection_obstruction_anytime':
        from .selection_anytime import verify_anytime_profile
        z=verify_anytime_profile(result=result,**params); records=[c for r in z['looks'] if 'lower_game' in r for key in ('lower_game','upper_game') for c in r[key]['records']]
    elif kind=='selection_obstruction_controlled':
        from .selection_controlled_acquisition import verify_controlled_acquisition
        z=verify_controlled_acquisition(result=result,**params); records=[z['certificate']]
    elif kind=='selection_obstruction_robust_confidence':
        from .selection_robust_sequential import verify_robust_confidence_acquisition
        z=verify_robust_confidence_acquisition(result=result,**params); records=[z['robust']['certificate'],z['nominal']['certificate']]
    else:raise ValueError('unknown selection job')
    _require(canonical(z)==canonical(result),'selection result mismatch')
    return dict(certificates=len(records),exact=sum(r['exact'] for r in records),summary={k:v for k,v in z.items() if k not in ('records','rows')})


def selection_job(kind,**params):
    if kind=='selection_obstruction_partition': z=partition_profile(**params)
    elif kind=='selection_obstruction_stochastic': z=stochastic_profile(**params)
    elif kind=='selection_obstruction_features': z=feature_catalog(**params)
    elif kind=='selection_obstruction_adaptive':
        from .selection_adaptive_inference import adaptive_acquisition
        z=adaptive_acquisition(**params)
    elif kind=='selection_obstruction_population':
        from .selection_adaptive_inference import population_profile
        z=population_profile(**params)
    elif kind=='selection_obstruction_noisy':
        from .selection_sequential import noisy_acquisition
        z=noisy_acquisition(**params)
    elif kind=='selection_obstruction_unknown_kernel':
        from .selection_sequential import unknown_kernel_profile
        z=unknown_kernel_profile(**params)
    elif kind=='selection_obstruction_robust_acquisition':
        from .selection_robust_sequential import robust_acquisition
        z=robust_acquisition(**params)
    elif kind=='selection_obstruction_robust_box':
        from .selection_robust_sequential import robust_box_acquisition
        z=robust_box_acquisition(**params)
    elif kind=='selection_obstruction_anytime':
        from .selection_anytime import anytime_profile
        z=anytime_profile(**params)
    elif kind=='selection_obstruction_controlled':
        from .selection_controlled_acquisition import controlled_acquisition
        z=controlled_acquisition(**params)
    elif kind=='selection_obstruction_robust_confidence':
        from .selection_robust_sequential import robust_confidence_acquisition
        z=robust_confidence_acquisition(**params)
    else:raise ValueError('unknown selection job')
    o=dict(kind=kind,params=params,result=z); verify_selection_job(o); return o
