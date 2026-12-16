"""Column generation for finite-catalog minimax regret; verification is exact."""
from fractions import Fraction as Q
from .regret_contract import prepare,oracles,bayes,evaluate,certificate,summary,subsets,key,submodel
from .protocol import need,canonical
from .adaptive_contract import rat


def propose(s,base,open_loop=False,rounds=32,tol=Q(0)):
    import numpy as np
    from scipy.optimize import linprog
    N=len(base);pol=[];rows=[];seen=set()
    def add(t):
        k=canonical(t)
        if k in seen:return False
        seen.add(k);pol.append(t);rows.append([x-y for x,y in zip(evaluate(s,t,open_loop),base)]);return True
    for i in range(N):add(bayes(s,[int(i==j) for j in range(N)],open_loop)[1])
    def normalized(x):
        v=[Q(max(0,float(y))).limit_denominator(10**9) for y in x];return [y/sum(v) for y in v] if sum(v) else [Q(1,len(v))]*len(v)
    best=None;bestD=None;bestp=None
    for _ in range(rounds):
        m=len(pol);V=np.array(rows,dtype=float).T
        lp=linprog([0]*m+[1],A_ub=np.c_[V,-np.ones(N)],b_ub=np.zeros(N),A_eq=[[1]*m+[0]],b_eq=[1],bounds=[(0,None)]*(m+1),method='highs')
        w=normalized(lp.x[:-1]) if lp.success else [Q(1,m)]*m
        p=normalized(-lp.ineqlin.marginals) if lp.success else [Q(1,N)]*N
        D,t=bayes(s,p,open_loop);D-=sum(x*y for x,y in zip(p,base));U=max(sum(wj*r[i] for wj,r in zip(w,rows)) for i in range(N))
        if bestD is None or D>bestD:bestD,bestp=D,p
        if best is None or U<best[0]:best=(U,pol[:],w)
        if best[0]-bestD<=tol or not add(t):break
    _,P,W=best;return dict(policies=P,weights=W,prior=bestp)


def minimax_regret(models,horizon,discount=1,action_costs=None,budget=None,profile=False,compare_open_loop=False,rounds=32,tol='0'):
    s=prepare(models,horizon,discount,action_costs,budget);need(type(rounds)is int and 1<=rounds<=128,'rounds');tol=rat(tol);need(tol>=0,'tolerance');base=oracles(s);out={}
    for J in subsets(len(base),profile):
        ss=submodel(s,J);b=[base[i] for i in J];r={'adaptive':propose(ss,b,False,rounds,tol)}
        if compare_open_loop:r['open_loop']=propose(ss,b,True,rounds,tol)
        out[key(J)]=r
    job=dict(kind='minimax_regret',model=s,profile=profile,compare_open_loop=compare_open_loop,subproblems=out);job['summary']=summary(job);return job


def discounted_regret(models,horizon,discount='1/2',rounds=32,tol='0'):
    """Infinite-horizon interval, with arbitrary admissible continuation."""
    from .regret_contract import discounted_summary
    inner=minimax_regret(models,horizon,discount,rounds=rounds,tol=tol);job=dict(kind='discounted_regret',finite_job=inner);job['summary']=discounted_summary(job);return job
