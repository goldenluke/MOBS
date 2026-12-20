"""Alternative exhaustive enumeration: first enumerate complete trees, then evaluate
individual model paths, without the production dynamic vector deduplication.
"""
from itertools import product
from fractions import Fraction as Q
from mobs.selection_controlled_controls import setup_case
from mobs.selection_controlled_acquisition import _construct
import json


def raw_trees(alphabets, costs, budget, horizon, actions):
    out=[('a',a) for a in range(actions)]
    if horizon:
        for k,c in enumerate(costs):
            if c<=budget:
                children=raw_trees(alphabets,costs,budget-c,horizon-1,actions)
                out.extend(('q',k,cs) for cs in product(children,repeat=len(alphabets[k])))
    return out


def crosscheck(p):
    models=[m for group in p['models'] for m in group]; C=list(map(Q,p['costs'])); A=p['alphabets']; eta=Q(p['eta']); q=len(models[0]['losses'])
    tables=[{(tuple(map(tuple,r['history'])),r['query']):list(map(Q,r['probabilities'])) for r in m['transitions']} for m in models]
    def value(tree,i,h=()):
        if tree[0]=='a':
            l=list(map(Q,models[i]['losses']));return l[tree[1]]-min(l)
        _,k,cs=tree
        return eta*C[k]+sum(prob*value(child,i,h+((k,label),)) for prob,child,label in zip(tables[i][h,k],cs,A[k]) if prob)
    trees=raw_trees(A,C,Q(p['budget']),p['horizon'],q)
    expected={tuple(value(t,i) for i in range(len(models))) for t in trees}
    _,L,_,_,_=_construct(**p);actual=set(zip(*(r[0] for r in L)))
    assert expected==actual
    return dict(raw_trees=len(trees),distinct_vectors=len(expected),agree=True)

if __name__=='__main__':
    results=[]
    for mode,h,b,e,u in product(['prepare','repeat','destroy','frozen'],[0,1,2],[0,1,2],[0,1],[False,True]):
        p=setup_case(mode,h,b,e,u); results.append(dict(mode=mode,horizon=h,budget=b,eta=e,uncertain=u,**crosscheck(p)))
    print(json.dumps(dict(cases=len(results),agreement=sum(r['agree'] for r in results),results=results),indent=2))
