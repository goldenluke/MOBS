"""Infinite random comparator interfaces and numerical minimax proposals."""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need
from .adaptive_contract import rat
from .random_comparator_contract import Pair,limit_summary,quantile_summary,discounted_summary,uniform_summary,synthesis_data,synthesis_matrix,synthesis_summary,profile_summary,mixture_chain,controller_reward_chain
from .endogenous_tail import propose_matrix

def _cert(pair,iterations):
    need(type(iterations)is int and 0<=iterations<=128,'policy iteration limit');return {s:pair.solve(s,iterations) for s in ('min','max')}

def random_comparator_limit(left,right,threshold=0,objective='tail',initial='free',iterations=32):
    raw=dict(left=left,right=right,threshold=threshold,objective=objective,initial=initial);j=dict(kind='random_comparator_limit',model=raw,certificate=_cert(Pair(**raw),iterations));j['summary']=limit_summary(j);return j

def random_comparator_quantile(left,right,alpha='1/20',coupling='causal',initial='free',iterations=32):
    raw=dict(left=left,right=right,threshold=0,objective='tail',initial=initial);p=Pair(**raw);j=dict(kind='random_comparator_quantile',model=raw,alpha=alpha,coupling=coupling,checks=[_cert(Pair(**(raw|{'threshold':u})),iterations) for u in p.points]);j['summary']=quantile_summary(j);return j

def random_comparator_discounted(left,right,horizon,discount='1/2',threshold=0,objective='tail',initial='free',coupling='causal'):
    raw=dict(left=left,right=right,horizon=horizon,discount=discount,threshold=threshold,objective=objective,initial=initial,coupling=coupling);return dict(kind='random_comparator_discounted',model=raw,summary=discounted_summary(**raw))

def random_comparator_uniform(left,right,horizons,alpha='1/20'):
    raw=dict(left=left,right=right,horizons=horizons,alpha=alpha);return dict(kind='random_comparator_uniform',model=raw,summary=uniform_summary(**raw))

def random_comparator_synthesis(models,memory=1,denominator=1,max_controllers=4096,threshold=0,objective='tail',coupling='causal',initial='shared',reference='worst_optimal',iterations=32,reference_weights=None):
    raw=dict(models=models,memory=memory,denominator=denominator,max_controllers=max_controllers,threshold=threshold,objective=objective,coupling=coupling,initial=initial,reference=reference,reference_weights=reference_weights);cs,rows,pairs=synthesis_data(raw);certs=[_cert(Pair(**r),iterations) for _,_,_,r in pairs];_,_,L,U,_,_=synthesis_matrix(raw,certs);w=propose_matrix(U)['learner_weights'];p=propose_matrix(L);prior=[Q(0)]*len(rows)
    for i,x in zip(p['rows'],p['adversary_weights']):prior[i]=x
    j=dict(kind='random_comparator_synthesis',model=raw,pairs=certs,weights=w,prior=prior);j['summary']=synthesis_summary(j);return j

def random_comparator_profile(models,**kwargs):
    need(1<=len(models)<=4 and kwargs.get('reference')!='specified','profile dimension / reference');base=random_comparator_synthesis(models,**kwargs);raw=base['model'];subs={}
    for k in range(1,len(models)+1):
        for J in combinations(range(len(models)),k):subs[','.join(map(str,J))]=base if k==len(models) else random_comparator_synthesis(**(raw|{'models':[models[i] for i in J]}))
    j=dict(kind='random_comparator_profile',model=raw,subproblems=subs);j['summary']=profile_summary(j);return j


def random_comparator_cvar(left,right,alpha='1/20',initial='free',iterations=32,max_thresholds=16):
    from .random_comparator_contract import cvar_summary
    from .cvar_contract import alpha_value,common_risk
    a=alpha_value(alpha);need(type(max_thresholds)is int and 1<=max_thresholds<=64,'threshold limit');raw=dict(left=left,right=right,initial=initial);p=Pair(**(raw|{'objective':'excess','threshold':0}));pts=p.points;need(len(pts)<=64,'CVaR support limit');checks=[_cert(Pair(**(raw|{'objective':'excess','threshold':u})),iterations) for u in pts];items=[];laws=[];seen=set();U=None;u=pts[0]
    for _ in range(max_thresholds):
        if u in seen:break
        seen.add(u);q=Pair(**(raw|{'objective':'excess','threshold':u}));c=_cert(q,iterations);r=q.summary(c);laws.append(q.attained_law(c['max'],'max'));v=u+r['causal_maximum']['bounds'][1]/a;U=v if U is None else min(U,v);items.append(dict(threshold=u,certificate=c));L,u,_=common_risk(laws,a)
        if L==U:break
    j=dict(kind='random_comparator_cvar',model=raw,alpha=alpha,minimum_checks=checks,maximum_checks=items);j['summary']=cvar_summary(j);return j


def random_comparator_crossing(left,right,horizon,intercept=0,slope=0,coupling='causal',initial='free',iterations=32):
    from .random_comparator_contract import crossing_summary
    raw=dict(left=left,right=right,horizon=horizon,intercept=intercept,slope=slope,coupling=coupling,initial=initial);p=Pair(left,right,slope,'tail',initial);j=dict(kind='random_comparator_crossing',model=raw,gain_certificate=_cert(p,iterations));j['summary']=crossing_summary(j);return j
