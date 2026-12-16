"""Nested conditional CVaR synthesis; numerical LP only proposes root lotteries."""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need
from .adaptive_contract import rat
from .nested_cvar_contract import (tree_summary,matrix_data,thresholds,transformed,lottery_value,finite_summary,profile_summary,nonstationary_summary,mdp_spec,bellman,mdp_summary,infinite_summary,average_summary)
from .nonstationary_contract import path_contract,lift
from .endogenous_tail import propose_matrix

def nested_cvar_tree(tree,alpha='1/2',discount=1):
    raw=dict(tree=tree,alpha=alpha,discount=discount);return dict(kind='nested_cvar_tree',model=raw,summary=tree_summary(**raw))

def _certificate(raw,open_loop=False):
    s,P,M,base=matrix_data(raw,open_loop);n=len(P);a=s['lottery_alpha'];j=min(range(n),key=lambda j:max(r[j] for r in M));w=[Q(i==j) for i in range(n)];priors=[]
    if s['mix']:
        for t in thresholds(M,a):
            p=propose_matrix(transformed(M,t,a));pr=[Q(0)]*len(M)
            for i,x in zip(p['rows'],p['adversary_weights']):pr[i]=x
            priors.append(pr);v=p['learner_weights']
            if max(lottery_value(M,v,a))<max(lottery_value(M,w,a)):w=v
    return dict(weights=w,priors=priors)

def nested_cvar(models,horizon,alpha='1/2',discount=1,latent_alpha=1,filtration='physical',objective='loss',mix=False,lottery_alpha=1,action_costs=None,budget=None,compare_open_loop=False):
    raw=dict(models=models,horizon=horizon,alpha=alpha,discount=discount,latent_alpha=latent_alpha,filtration=filtration,objective=objective,mix=mix,lottery_alpha=lottery_alpha,action_costs=action_costs,budget=budget)
    job=dict(kind='nested_cvar',model=raw,certificate=_certificate(raw),compare_open_loop=compare_open_loop)
    if compare_open_loop:job['open_loop_certificate']=_certificate(raw,True)
    job['summary']=finite_summary(job);return job

def nested_cvar_profile(models,horizon,**kwargs):
    need(1<=len(models)<=6,'profile count');need('compare_open_loop' not in kwargs,'profile open-loop unsupported');base=nested_cvar(models,horizon,**kwargs);raw=base['model'];subs={}
    for k in range(1,len(models)+1):
        for J in combinations(range(len(models)),k):subs[','.join(map(str,J))]=base if k==len(models) else nested_cvar(**(raw|{'models':[models[i] for i in J]}))
    job=dict(kind='nested_cvar_profile',model=raw,subproblems=subs);job['summary']=profile_summary(job);return job

def nested_cvar_nonstationary(models,horizon,max_switches=None,variation=None,**kwargs):
    raw=dict(models=models,horizon=horizon,max_switches=max_switches,variation=variation);s,P,_=path_contract(**raw);inner=nested_cvar([lift(s['models'],p) for p in P],horizon,**kwargs);decision={k:v for k,v in inner['model'].items() if k not in ('models','horizon')};job=dict(kind='nested_cvar_nonstationary',paths_model=raw,paths=P,decision=decision,finite_job=inner);job['summary']=nonstationary_summary(job);return job

def nested_cvar_mdp(rows,costs,horizon,alpha='1/2',discount=1,terminal=None,alpha_schedule=None,row_aggregation="finite"):
    raw=dict(rows=rows,costs=costs,horizon=horizon,alpha=alpha,discount=discount,terminal=terminal,row_aggregation=row_aggregation)
    if alpha_schedule is not None:raw['alpha_schedule']=alpha_schedule
    return dict(kind='nested_cvar_mdp',model=raw,summary=mdp_summary(raw))

def nested_cvar_infinite(rows,costs,alpha='1/2',discount='9/10',iterations=64,tol='1/1000000',value=None,row_aggregation='finite'):
    raw=dict(rows=rows,costs=costs,alpha=alpha,discount=discount,row_aggregation=row_aggregation);s=mdp_spec(raw);need(s[2]<1 and type(iterations)is int and 0<=iterations<=256 and rat(tol)>=0,'infinite iteration contract');v=[Q(0)]*len(rows) if value is None else list(map(rat,value));need(len(v)==len(rows),'value length')
    for _ in range(iterations):
        T,_,_=bellman(s,v)
        if max(abs(x-y) for x,y in zip(T,v))<=rat(tol)*(1-s[2]):v=T;break
        v=T
    _,p,_=bellman(s,v);return dict(kind='nested_cvar_infinite',model=raw,value=v,policy=p,summary=infinite_summary(raw,v,p))

def nested_cvar_average(rows,costs,alpha='1/2',iterations=64,potential=None,row_aggregation='finite'):
    raw=dict(rows=rows,costs=costs,alpha=alpha,discount=1,row_aggregation=row_aggregation);s=mdp_spec(raw);need(type(iterations)is int and 0<=iterations<=256,'average iteration contract');h=[Q(0)]*len(rows) if potential is None else list(map(rat,potential));need(len(h)==len(rows),'potential length');best=None
    for j in range(iterations+1):
        T,p,_=bellman(s,h);r=average_summary(raw,h,p)
        if best is None or (r['bounds'][1]-r['bounds'][0],r['bounds'][1],r['bias_oscillation'])<(best[0]['bounds'][1]-best[0]['bounds'][0],best[0]['bounds'][1],best[0]['bias_oscillation']):best=(r,h,p)
        if r['bounds'][0]==r['bounds'][1]:break
        h=[x-T[0] for x in T]
    r,h,p=best;return dict(kind='nested_cvar_average',model=raw,potential=h,policy=p,summary=r)
