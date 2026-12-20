"""Rational contracts for isolated, scenario-wise expected cost constraints."""
from fractions import Fraction as Q
from .protocol import need
from .adaptive_contract import rat
from .dynamic_contract import contract as finite_contract,structure
from .infinite_contract import contract as infinite_contract,tree,losses
from .verify_infinite import tail_values

def budgets(value,N):
    b=list(map(rat,value)) if isinstance(value,(list,tuple)) else [rat(value)]*N
    need(len(b)==N and min(b)>=0,'expected budget dimensions/nonnegativity');return b

def finite_model(tree,g,s,initial,expected_budget,path_budget):
    raw,t,g,s,I,_,_=finite_contract(tree,g,s,initial,0 if path_budget is None else path_budget,0)
    B=budgets(expected_budget,len(I));p=None if path_budget is None else rat(path_budget)
    spec=dict(kind='expected_cost',tree=raw,g=g,s=s,initial=I,expected_budget=B,path_budget=p)
    if p is None:t=raw
    if t is None:return spec,None
    Z=[Q(0)]*len(g);out=[]
    for node in structure(t):
        choices=[]
        if node['stop']:
            for d in sorted(set(g)):choices.append((losses(g,s,d),Z,[]))
        for c,children in node['actions'].values():choices.append((Z,[c]*len(g),children))
        out.append(choices)
    return spec,(out,I,B,Q(1),None,Q(0),Q(0))

def discounted_model(actions,g,s,initial,discount,horizon,controllers,expected_budget):
    A,g,s,I,b,_,H,custom,C=infinite_contract(actions,g,s,initial,discount,0,horizon,controllers)
    B=budgets(expected_budget,len(I));spec=dict(kind='expected_discounted_cost',actions=A,g=g,s=s,initial=I,discount=b,horizon=H,controllers=custom,expected_budget=B)
    R=tail_values(A,g,s,b,Q(0),C)
    RC=tail_values(A,g,s,b,Q(1),C);cost=[[v-u for u,v in zip(r,rc)] for r,rc in zip(R,RC)]
    out=[]
    for node in tree(A,H):
        if node['depth']==H:out.append([(r,c,[]) for r,c in zip(R,cost)]);continue
        ch=[]
        for a,z in A.items():
            children=[(M,node['children'][a][o]) for o,M in z['outcomes'].items()]
            for d in sorted(set(g)):ch.append((losses(g,s,d),[z['cost']]*len(g),children))
        out.append(ch)
    # A genie giving the preceding state cannot remove this irreducible loss.
    delta=min(sum(min(sum(M[i][j]*v for j,v in enumerate(losses(g,s,d))) for d in set(g)) for M in z['outcomes'].values()) for z in A.values() for i in range(len(g)))
    return spec,(out,I,B,b,H,b**H*delta/(1-b),b**H*min(z['cost'] for z in A.values())/(1-b))

def from_job(o):
    if o['kind']=='expected_cost':return finite_model(o['tree'],o['g'],o['s'],o['initial'],o['expected_budget'],o['path_budget'])
    need(o['kind']=='expected_discounted_cost','expected-cost kind')
    return discounted_model(o['actions'],o['g'],o['s'],o['initial'],o['discount'],o['horizon'],o['controllers'],o['expected_budget'])
