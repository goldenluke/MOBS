"""General finite counterfactual coupling solvers."""
from itertools import combinations
from .adaptive_contract import rat
from .protocol import need
from .endogenous_tail import propose_matrix
from .counterfactual_contract import (transport,law_problem,transport_summary,process_summary,game_spec,CoupledGame,quantile_summary,profile_summary,cvar_transport_summary)

def counterfactual_transport(left,right,threshold=0,objective='tail'):
    model=dict(left=left,right=right,threshold=threshold,objective=objective);_,_,p,q,c=law_problem(**model)
    job=dict(kind='counterfactual_transport',model=model,certificate={s:transport(p,q,c,s) for s in ('min','max')});job['summary']=transport_summary(job);return job

def counterfactual_process(left,right,threshold=0,objective='tail',initial='free'):
    m=dict(left=left,right=right,threshold=threshold,objective=objective,initial=initial);return dict(kind='counterfactual_process',model=m,summary=process_summary(**m))

def counterfactual_regret(models,horizon,threshold=0,objective='tail',**kwargs):
    s=game_spec(models,horizon,**kwargs);g=CoupledGame(s);u=rat(threshold);M,_=g.matrix(u,objective);c=propose_matrix(M)
    return dict(kind='counterfactual_regret',model=s,threshold=u,objective=objective,certificate=c,summary=g.certificate(c,u,objective))

def counterfactual_quantile(models,horizon,alpha='1/20',**kwargs):
    s=game_spec(models,horizon,**kwargs);g=CoupledGame(s);a=rat(alpha);need(0<=a<1,'quantile alpha');pts=g.points();checks=[];done={}
    def solve(j):
        if j not in done:
            c=propose_matrix(g.matrix(pts[j],'tail')[0]);done[j]=g.certificate(c,pts[j],'tail');checks.append(dict(index=j,certificate=c))
        return done[j]
    lo=0;hi=len(pts)-1
    while lo<hi:
        j=(lo+hi)//2;r=solve(j)
        if r['bounds'][0]>a:lo=j+1
        elif r['bounds'][1]<=a:hi=j
        else:break
    solve(hi)
    if lo!=hi:solve(lo)
    job=dict(kind='counterfactual_quantile',model=s,alpha=a,points=len(pts),checks=checks);job['summary']=quantile_summary(job,g);return job

def counterfactual_profile(models,horizon,threshold=0,objective='tail',**kwargs):
    s=game_spec(models,horizon,**kwargs);n=len(s['models']);need(n<=4,'counterfactual profile up to four regimes');u=rat(threshold);subs={}
    for k in range(1,n+1):
        for J in combinations(range(n),k):subs[','.join(map(str,J))]=counterfactual_regret(**(s|{'models':[s['models'][i] for i in J]}),threshold=u,objective=objective)
    job=dict(kind='counterfactual_profile',model=s,threshold=u,objective=objective,subproblems=subs);job['summary']=profile_summary(job);return job


def counterfactual_cvar_transport(left,right,alpha="1/20"):
    m=dict(left=left,right=right,alpha=alpha);return dict(kind="counterfactual_cvar_transport",model=m,summary=cvar_transport_summary(**m))
