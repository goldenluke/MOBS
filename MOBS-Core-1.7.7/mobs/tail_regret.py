"""Primal-dual column generation for high-probability regret."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .regret_contract import prepare,subsets,key,submodel
from .tail_regret_contract import TailGame,tail_summary,quantile_summary,discounted_summary,nonstationary_summary,concentration_summary


def propose(game,u,objective='tail',open_loop=False,rounds=32,tol=Q(0)):
    import numpy as np
    from scipy.optimize import linprog
    need(type(rounds)is int and 1<=rounds<=128,'round limit');tol=rat(tol);need(tol>=0,'tolerance')
    n=game.N;pol=[];rows=[];seen=set()
    def add(p):
        k=canonical(p)
        if k in seen:return False
        seen.add(k);pol.append(p);rows.append(game.values(p,u,objective,open_loop));return True
    def normalize(x):
        p=[Q(max(0,float(v))).limit_denominator(10**9) for v in x];return [v/sum(p) for v in p] if sum(p) else [Q(1,len(p))]*len(p)
    for i in range(n):add(game.best([int(i==j) for j in range(n)],u,objective,open_loop)[1])
    best=None;bestD=None;bestprior=None
    for _ in range(rounds):
        m=len(pol);V=np.array(rows,dtype=float).T
        lp=linprog([0]*m+[1],A_ub=np.c_[V,-np.ones(n)],b_ub=np.zeros(n),A_eq=[[1]*m+[0]],b_eq=[1],bounds=[(0,None)]*(m+1),method='highs')
        w=normalize(lp.x[:-1]) if lp.success else [Q(1,m)]*m
        prior=normalize(-lp.ineqlin.marginals) if lp.success else [Q(1,n)]*n
        D,p=game.best(prior,u,objective,open_loop);U=max(sum(wj*r[i] for wj,r in zip(w,rows)) for i in range(n))
        if bestD is None or D>bestD:bestD,bestprior=D,prior
        if best is None or U<best[0]:best=(U,pol[:],w)
        if best[0]-bestD<=tol or not add(p):break
    return dict(policies=best[1],weights=best[2],prior=bestprior)


def tail_regret(models,horizon,threshold=0,discount=1,action_costs=None,budget=None,reference='expected_oracle',objective='tail',profile=False,compare_open_loop=False,rounds=32,tol='0'):
    s=prepare(models,horizon,discount,action_costs,budget);u=rat(threshold);need(objective in ('tail','excess'),'objective');out={}
    for J in subsets(len(s['models']),profile):
        g=TailGame(submodel(s,J),reference);r={'adaptive':propose(g,u,objective,False,rounds,tol)}
        if compare_open_loop:r['open_loop']=propose(g,u,objective,True,rounds,tol)
        out[key(J)]=r
    job=dict(kind='tail_regret',model=s,threshold=u,reference=reference,objective=objective,profile=profile,compare_open_loop=compare_open_loop,subproblems=out);job['summary']=tail_summary(job);return job


def quantile_regret(models,horizon,alpha='1/20',discount=1,action_costs=None,budget=None,reference='expected_oracle',rounds=32,tol='0'):
    from .tail_regret_contract import check_certificate
    s=prepare(models,horizon,discount,action_costs,budget);a=rat(alpha);need(0<=a<1,'alpha');g=TailGame(s,reference);pts=g.breakpoints();lo=0;hi=len(pts)-1;checks=[]
    def solve(j):
        c=propose(g,pts[j],rounds=rounds,tol=tol);r=check_certificate(g,c,pts[j]);checks.append(dict(index=j,certificate=c));return r['bounds']
    solve(hi)
    while lo<hi:
        mid=(lo+hi)//2;D,U=solve(mid)
        if D>a:lo=mid+1
        elif U<=a:hi=mid
        else:break
    job=dict(kind='quantile_regret',model=s,reference=reference,alpha=a,points=len(pts),checks=checks);job['summary']=quantile_summary(job);return job


def discounted_quantile_regret(models,horizon,alpha='1/20',discount='1/2',rounds=32,tol='0'):
    inner=quantile_regret(models,horizon,alpha,discount,rounds=rounds,tol=tol);job=dict(kind='discounted_quantile_regret',finite_job=inner);job['summary']=discounted_summary(job);return job


def nonstationary_tail_regret(models,horizon,max_switches=None,variation=None,threshold=0,alpha=None,discount=1,action_costs=None,budget=None,reference='expected_oracle',profile=False,rounds=32,tol='0'):
    from .nonstationary_contract import path_contract,lift
    s,paths,_=path_contract(models,horizon,max_switches,variation);dec=dict(discount=discount,action_costs=action_costs,budget=budget);ms=[lift(s['models'],p) for p in paths]
    if alpha is None:inner=tail_regret(ms,horizon,threshold,**dec,reference=reference,profile=profile,rounds=rounds,tol=tol)
    else:
        need(not profile,'quantile profile not supported');inner=quantile_regret(ms,horizon,alpha,**dec,reference=reference,rounds=rounds,tol=tol)
    job=dict(kind='nonstationary_tail_regret',path_model=s,paths=paths,decision=dec,finite_job=inner);job['summary']=nonstationary_summary(job);return job


def regret_concentration(ranges,alpha='1/20',anytime=False):
    job=dict(kind='regret_concentration',ranges=ranges,alpha=alpha,anytime=anytime);job['summary']=concentration_summary(job);return job


def continuous_tail_regret(vertices,dimension,grid,horizon,threshold=0,discount=1,action_costs=None,budget=None,rounds=32,tol='0'):
    from itertools import product
    from .regret_continuous import family,interpolate
    from .tail_regret_contract import continuous_spec,continuous_summary
    s=family(vertices,dimension,grid,horizon,discount,action_costs,budget)
    spec=dict(vertices=s['models'],dimension=dimension,grid=grid,horizon=horizon,discount=s['discount'],action_costs=s['action_costs'],budget=s['budget']);ss,shift,eps,radii=continuous_spec(spec);u=rat(threshold)
    lower=tail_regret(**ss,threshold=u,rounds=rounds,tol=tol);upper=lower if not shift else tail_regret(**ss,threshold=u-shift,rounds=rounds,tol=tol)
    job=dict(kind='continuous_tail_regret',model=spec,threshold=u,lower_job=lower,upper_job=upper);job['summary']=continuous_summary(job);return job
