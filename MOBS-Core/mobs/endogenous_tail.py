"""Finite minimax probabilistic policy regret. Numerical LP proposes only."""
from fractions import Fraction as Q
from itertools import combinations
from .adaptive_contract import rat
from .protocol import need
from .endogenous_tail_contract import (CausalTailGame,spec,quantile_summary,profile_summary,lockin_summary,OBJECTIVES)


def propose_matrix(M):
    import numpy as np
    from scipy.optimize import linprog
    n=len(M[0]);m=len(M);A=np.array(M,dtype=float)
    lp=linprog([0]*n+[1],A_ub=np.c_[A,-np.ones(m)],b_ub=np.zeros(m),A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(0,None)]*n+[(None,None)],method='highs')
    def norm(xs):
        r=[Q(max(0,float(x))).limit_denominator(10**9) for x in xs];z=sum(r)
        return [x/z for x in r] if z else [Q(1,len(r))]*len(r)
    w=norm(lp.x[:-1]) if lp.success else [Q(1,n)]*n
    p=norm(-lp.ineqlin.marginals) if lp.success else [Q(1,m)]*m
    # Rational reconstruction may not close; certificates remain valid.
    # Also try the best deterministic and uniform policies on the scanned rows.
    def upper(v):return max(sum(x*y for x,y in zip(v,row)) for row in M)
    k=min(range(n),key=lambda j:max(row[j] for row in M));pure=[Q(int(j==k)) for j in range(n)]
    w=min([w,pure,[Q(1,n)]*n],key=upper)
    ids=[i for i,x in enumerate(p) if x]
    return dict(learner_weights=w,rows=ids,adversary_weights=[p[i] for i in ids])


def endogenous_tail_regret(models,horizon,threshold=0,timing='pre',state_information=False,
                            max_switches=None,variation=None,discount=1,action_costs=None,budget=None,
                            reference='expected_oracle',objective='tail',max_adversaries=1024):
    s=spec(models,horizon,timing,state_information,max_switches,variation,discount,action_costs,budget,reference,max_adversaries)
    u=rat(threshold);need(objective in OBJECTIVES,'probabilistic objective');g=CausalTailGame(s)
    c=propose_matrix(g.matrix(u,objective));r=g.certificate(c,u,objective)
    return dict(kind='endogenous_tail_regret',model=s,threshold=u,objective=objective,certificate=c,summary=r)


def endogenous_quantile_regret(models,horizon,alpha='1/20',timing='pre',state_information=False,
                                max_switches=None,variation=None,discount=1,action_costs=None,budget=None,
                                reference='expected_oracle',max_adversaries=1024):
    s=spec(models,horizon,timing,state_information,max_switches,variation,discount,action_costs,budget,reference,max_adversaries)
    a=rat(alpha);need(0<=a<1,'quantile failure probability');g=CausalTailGame(s);pts=g.points();checks=[];done={}
    def solve(j):
        if j not in done:
            c=propose_matrix(g.matrix(pts[j],'tail'));done[j]=g.certificate(c,pts[j],'tail');checks.append(dict(index=j,certificate=c))
        return done[j]
    # Search on the restricted-game support. For incomplete coverage, a
    # scanned feasible point does not establish global feasibility.
    lo=0;hi=len(pts)-1
    while lo<hi:
        j=(lo+hi)//2;r=solve(j)
        if r['bounds'][0]>a:lo=j+1
        elif r['scanned_upper']<=a:hi=j
        else:break
    solve(hi)
    if lo!=hi:solve(lo)
    job=dict(kind='endogenous_quantile_regret',model=s,alpha=a,points=len(pts),checks=checks)
    job['summary']=quantile_summary(job,g);return job


def endogenous_tail_profile(models,horizon,threshold=0,objective='tail',**kwargs):
    s=spec(models,horizon,**kwargs);n=len(s['models']);need(n<=4,'causal tail profile up to four regimes')
    u=rat(threshold);subs={}
    for k in range(1,n+1):
        for J in combinations(range(n),k):
            subs[','.join(map(str,J))]=endogenous_tail_regret(**(s|{'models':[s['models'][j] for j in J]}),threshold=u,objective=objective)
    job=dict(kind='endogenous_tail_profile',model=s,threshold=u,objective=objective,subproblems=subs);job['summary']=profile_summary(job);return job


def endogenous_tail_lockin(horizon,actions=2,discount=1,timing='post',threshold=0,alpha='1/20'):
    s=dict(horizon=horizon,actions=actions,discount=discount,timing=timing,threshold=threshold,alpha=alpha)
    return dict(kind='endogenous_tail_lockin',model=s,summary=lockin_summary(**s))


def endogenous_discounted_quantile(models,horizon,alpha='1/20',discount='1/2',**kwargs):
    from .endogenous_tail_contract import discounted_summary
    inner=endogenous_quantile_regret(models,horizon,alpha,discount=discount,**kwargs)
    job=dict(kind='endogenous_discounted_quantile',finite_job=inner);job['summary']=discounted_summary(job);return job


def endogenous_discounted_tail(models,horizon,threshold=0,discount='1/2',**kwargs):
    from .endogenous_tail_contract import discounted_summary
    b=rat(discount);need(0<b<1,'discounted extension');u=rat(threshold);tail=b**horizon/(1-b)
    low=endogenous_tail_regret(models,horizon,u+tail,discount=b,**kwargs)
    up=endogenous_tail_regret(models,horizon,u-tail,discount=b,**kwargs)
    job=dict(kind='endogenous_discounted_tail',threshold=u,lower_job=low,upper_job=up);job['summary']=discounted_summary(job);return job
