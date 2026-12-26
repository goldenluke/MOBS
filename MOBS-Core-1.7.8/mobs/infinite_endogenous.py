"""Synthesis and analysis of infinite endogenous counterfactual comparators."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from .protocol import need
from .adaptive_contract import rat
from .infinite_endogenous_contract import (regimes,rule_shape,induced,pair_raw,pair_summary,game_data,matrix,game_summary,quantile_summary,profile_summary,lockin_summary,Pair,enumerate_rules,enumerated_summary)
from .endogenous_tail import propose_matrix
from . import random_comparator as rc

def deterministic_rule(models,memory,timing='pre',state_information=False,*,choose,update,initial=0):
    """Build a complete table from callables on declared information indices."""
    ms=regimes(models);d,e=rule_shape(ms,memory,timing,state_information);need(type(initial)is int and 0<=initial<memory,'initial memory')
    def onehot(i,n):
        need(type(i)is int and 0<=i<n,'deterministic table index');return [int(i==j) for j in range(n)]
    return dict(initial=onehot(initial,memory),timing=timing,state_information=state_information,mode_rows=[onehot(choose(*x),len(ms)) for x in product(*(range(k) for k in d))],update_rows=[onehot(update(*x),memory) for x in product(*(range(k) for k in e))])

def induced_endogenous_chain(models,rule,controller):return induced(regimes(models),rule,controller)[0]

def infinite_endogenous_pair(models,rule,controller,comparator,analysis='limit',initial='free',**options):
    raw=dict(models=models,rule=rule,controller=controller,comparator=comparator,initial=initial);l,r,init=pair_raw(**raw)
    need(analysis in ('limit','quantile','cvar','discounted','crossing','uniform'),'analysis');fun=getattr(rc,'random_comparator_'+analysis);inner=fun(l,r,**options) if analysis=='uniform' else fun(l,r,initial=init,**options)
    j=dict(kind='infinite_endogenous_pair',model=raw,analysis=inner['kind'],analysis_options={k:v for k,v in inner.items() if k in ('alpha','coupling')},analysis_model={k:v for k,v in inner['model'].items() if k not in ('left','right','initial')},inner=inner);j['summary']=pair_summary(j);return j

def infinite_endogenous_game(models,rules,controllers,comparators=None,reference='expected_oracle',reference_weights=None,objective='tail',threshold=0,coupling='causal',initial='free',iterations=32,discount=None,prefix=None):
    need(type(iterations)is int and 0<=iterations<=128,'iterations');raw=dict(models=models,rules=rules,controllers=controllers,comparators=comparators,reference=reference,reference_weights=reference_weights,objective=objective,threshold=rat(threshold),coupling=coupling,initial=initial,discount=discount,prefix=prefix);data=game_data(raw);certs=[None if objective=='mean' or discount is not None else rc._cert(Pair(**p),iterations) for _,_,_,p in data[1]];rows,L,U,*_=matrix(raw,certs,data);w=propose_matrix(U)['learner_weights'];v=propose_matrix(L);prior=[Q(0)]*len(rows)
    for i,p in zip(v['rows'],v['adversary_weights']):prior[i]=p
    j=dict(kind='infinite_endogenous_game',model=raw,pairs=certs,weights=w,prior=prior);j['summary']=game_summary(j);return j

def infinite_endogenous_quantile(models,rules,controllers,alpha='1/20',**kwargs):
    need('objective' not in kwargs and 'threshold' not in kwargs and kwargs.get('discount') is None,'quantile objective fixed');base=infinite_endogenous_game(models,rules,controllers,**kwargs);raw=base['model'];pts=game_data(raw)[3];need(len(pts)<=64,'quantile support limit');checks=[base if u==0 else infinite_endogenous_game(**(raw|{'threshold':u}),iterations=kwargs.get('iterations',32)) for u in pts];j=dict(kind='infinite_endogenous_quantile',model=raw,alpha=alpha,checks=checks);j['summary']=quantile_summary(j);return j

def infinite_endogenous_profile(models,rules,controllers,**kwargs):
    need(1<=len(rules)<=5 and kwargs.get('reference')!='specified','profile scope');base=infinite_endogenous_game(models,rules,controllers,**kwargs);raw=base['model'];subs={}
    for k in range(1,len(rules)+1):
        for J in combinations(range(len(rules)),k):subs[','.join(map(str,J))]=base if k==len(rules) else infinite_endogenous_game(**(raw|{'rules':[rules[i] for i in J]}),iterations=kwargs.get('iterations',32))
    j=dict(kind='infinite_endogenous_profile',model=raw,subproblems=subs);j['summary']=profile_summary(j);return j

def infinite_endogenous_lockin(actions=2,alpha='1/20',threshold=0):
    raw=dict(actions=actions,alpha=alpha,threshold=threshold);return dict(kind='infinite_endogenous_lockin',model=raw,summary=lockin_summary(**raw))


def infinite_endogenous_enumerated(models,controllers,memory=1,timing='pre',state_information=False,max_rules=64,**kwargs):
    spec=dict(memory=memory,timing=timing,state_information=state_information,max_rules=max_rules);inner=infinite_endogenous_game(models,enumerate_rules(models,**spec),controllers,**kwargs);j=dict(kind='infinite_endogenous_enumerated',enumeration=spec,inner=inner);j['summary']=enumerated_summary(j);return j
