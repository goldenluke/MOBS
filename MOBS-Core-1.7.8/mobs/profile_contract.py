"""Common scenario restriction: never remove hidden states, actions or outcomes."""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need,canonical
from .adaptive_contract import rat
from .dynamic_contract import contract as dynamic_contract
from .infinite_contract import contract as infinite_contract
from .expected_contract import finite_model,discounted_model

MAX_PROFILE_SCENARIOS=8

def normalize(model, *, max_scenarios=MAX_PROFILE_SCENARIOS):
    need(isinstance(model,dict),'profile model')
    kind=model.get('kind');g=model.get('g');s=model.get('s');I=model.get('initial')
    if kind=='dynamic':
        need(set(model)<={'kind','tree','g','s','initial','budget','gamma'},'dynamic profile fields')
        raw,_,g,s,I,b,c=dynamic_contract(model['tree'],g,s,I,model.get('budget',0),model.get('gamma',0))
        spec=dict(kind=kind,tree=raw,g=g,s=s,initial=I,budget=b,gamma=c)
    elif kind=='infinite':
        need(set(model)<={'kind','actions','g','s','initial','discount','gamma','horizon','controllers'},'infinite profile fields')
        A,g,s,I,b,c,H,custom,_=infinite_contract(model['actions'],g,s,I,model.get('discount','1/2'),model.get('gamma',0),model.get('horizon',2),model.get('controllers'))
        spec=dict(kind=kind,actions=A,g=g,s=s,initial=I,discount=b,gamma=c,horizon=H,controllers=custom)
    elif kind=='expected_cost':
        need(set(model)<={'kind','tree','g','s','initial','expected_budget','path_budget'},'expected profile fields')
        spec,_=finite_model(model['tree'],g,s,I,model['expected_budget'],model.get('path_budget'))
    elif kind=='expected_discounted_cost':
        need(set(model)<={'kind','actions','g','s','initial','discount','horizon','controllers','expected_budget'},'discounted expected profile fields')
        spec,_=discounted_model(model['actions'],g,s,I,model.get('discount','1/2'),model.get('horizon',2),model.get('controllers'),model['expected_budget'])
    else:raise ValueError('unsupported profile model kind')
    need(1<=len(spec['initial'])<=max_scenarios,'full adaptive profile scenario limit')
    return spec

def subsets(n):return [J for k in range(1,n+1) for J in combinations(range(n),k)]
def key(J):return ','.join(map(str,J))
def restrict(spec,J):
    sub=spec|{'initial':[spec['initial'][i] for i in J]}
    if 'expected_budget' in spec:sub['expected_budget']=[spec['expected_budget'][i] for i in J]
    return sub

def parameters(model,compare_open_loop,threshold,tol):
    spec=normalize(model);need(type(compare_open_loop)is bool,'comparison flag');need(not compare_open_loop or spec['kind']=='dynamic','open-loop comparison only for finite dynamic model')
    threshold=rat(threshold);tol=rat(tol);need(min(threshold,tol)>=0,'nonnegative tolerance')
    return spec,threshold,tol
