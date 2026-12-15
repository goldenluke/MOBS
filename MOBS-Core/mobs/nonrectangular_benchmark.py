"""Persistent-parameter controls with analytically known interior maxima."""
from fractions import Fraction as Q
from .nonrectangular import nonrectangular_robust as solve
from .conditional_benchmark import reveal,correlated
from .dynamic_benchmark import leaf


def chain(matrices):
    t=leaf()
    for M in reversed(matrices):t=dict(stop=False,actions={'step':dict(cost=0,outcomes=[dict(M=M,next=t)])})
    return t


def interior(b,power=1):
    # Bernoulli terminal event theta*(1-theta)**power, hidden from the decision maker.
    start=[[1-b,b],[1-b,b]];survive=[[1,0],[b,1-b]]
    return chain([start]+[survive]*power)


def interior_cost(b):
    # Two observations; costly continuation only when first success then second failure.
    I=[[1,0],[0,1]]
    def mul(p):return [[p,0],[0,p]]
    costly=dict(stop=False,actions={'pay':dict(cost=1,outcomes=[dict(M=I,next=leaf())])})
    trial=dict(stop=False,actions={'trial':dict(cost=0,outcomes=[dict(M=mul(b),next=leaf()),dict(M=mul(1-b),next=costly)])})
    return dict(stop=False,actions={'start':dict(cost=0,outcomes=[dict(M=mul(1-b),next=leaf()),dict(M=mul(b),next=trial)])})


def jobs():
    J={}
    def add(name,**kw):J['nonrectangular/'+name]=solve(**kw)
    g=[[0],[1]]
    add('interior-quadratic',trees=[interior(0),interior(1)],g=g,initial=[[1,0]])
    add('interior-cubic',trees=[interior(0,2),interior(1,2)],g=g,initial=[[1,0]],splits=12,rounds=4)
    add('interior-vector',trees=[interior(0),interior(1)],g=[[0,0],[1,1]],initial=[[1,0]])
    add('endpoints-insufficient',trees=[interior(0),interior(1)],g=g,initial=[[1,0]],rounds=1)
    add('correlated-model',trees=[correlated(0),correlated(1)],g=g,path_budget=1)
    add('affine-observation',trees=[reveal(0),reveal(Q(1,4))],g=g,path_budget=1)
    add('interior-budget-infeasible',trees=[interior_cost(0),interior_cost(1)],g=g,initial=[[1,0]],expected_budget='1/8')
    add('interior-budget-tight',trees=[interior_cost(0),interior_cost(1)],g=g,initial=[[1,0]],expected_budget='1/4')
    add('structural-infeasible',trees=[reveal(0),reveal(Q(1,4))],g=g,path_budget=0)
    return J
