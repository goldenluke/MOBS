"""Finite endogenous stochastic game solver: row generation + exact separation."""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need,canonical
from .adaptive_contract import rat
from .endogenous_contract import prepare,Game,certificate,profile_summary,lockin_summary

def propose(s,rounds,tol):
    import numpy as np
    from scipy.optimize import linprog
    g=Game(s);N=len(g.P);trees=[];rows=[];seen=set()
    def add(t):
        k=canonical(t)
        if k in seen:return False
        seen.add(k);trees.append(t);rows.append(g.payoff(t));return True
    def norm(x):
        r=[Q(max(0,float(y))).limit_denominator(10**9) for y in x];z=sum(r);return [v/z for v in r] if z else [Q(1,len(r))]*len(r)
    _,t=g.best_response([Q(1,N)]*N);add(t)
    bestU=None;bestD=None;bestW=None;bestT=None;bestL=None
    for _ in range(rounds):
        m=len(rows);A=np.array(rows,dtype=float)
        lp=linprog([0]*N+[1],A_ub=np.c_[A,-np.ones(m)],b_ub=np.zeros(m),A_eq=[[1]*N+[0]],b_eq=[1],bounds=[(0,None)]*(N+1),method='highs')
        w=norm(lp.x[:-1]) if lp.success else [Q(1,N)]*N
        p=norm(-lp.ineqlin.marginals) if lp.success else [Q(1,m)]*m
        D=min(sum(x*r[j] for x,r in zip(p,rows)) for j in range(N));U,t=g.best_response(w)
        if bestD is None or D>bestD:bestD,bestT,bestL=D,trees[:],p
        if bestU is None or U<bestU:bestU,bestW=U,w
        if bestU-bestD<=tol or not add(t):break
    return dict(learner_weights=bestW,adversaries=bestT,adversary_weights=bestL)

def endogenous_game(models,horizon,timing='pre',state_information=False,objective='risk',max_switches=None,variation=None,discount=1,action_costs=None,budget=None,rounds=32,tol=0):
    s=prepare(models,horizon,timing,state_information,objective,max_switches,variation,discount,action_costs,budget)
    need(type(rounds)is int and 1<=rounds<=128,'rounds 1..128');tol=rat(tol);need(tol>=0,'tolerance')
    c=propose(s,rounds,tol);r=certificate(s,c);return dict(kind='endogenous_game',model=s,certificate=c,summary=r)

def endogenous_profile(models,horizon,**kwargs):
    opts={k:v for k,v in kwargs.items() if k in ('rounds','tol')};s=prepare(models,horizon,**{k:v for k,v in kwargs.items() if k not in opts});n=len(s['models']);need(n<=4,'profile up to 4 modes')
    subs={}
    for k in range(1,n+1):
        for J in combinations(range(n),k):
            key=','.join(map(str,J));subs[key]=endogenous_game(**(s|{'models':[s['models'][j] for j in J]}),**opts)
    job=dict(kind='endogenous_profile',model=s,subproblems=subs);job['summary']=profile_summary(job);return job

def endogenous_lockin(horizon,actions=2,discount=1,timing='post'):
    model=dict(horizon=horizon,actions=actions,discount=discount,timing=timing)
    return dict(kind='endogenous_lockin',model=model,summary=lockin_summary(**model))
