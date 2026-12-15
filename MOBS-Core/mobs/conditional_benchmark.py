"""Abstract conditional-kernel ambiguity controls."""
from fractions import Fraction as Q
from .conditional import conditional_robust as solve
from .dynamic_benchmark import leaf,reveal_before,reveal_after
from .expected_benchmark import optional


def reveal(p=0):
    """No state change; binary observation has symmetric crossover p."""
    return {'stop':False,'actions':{'observe':{'cost':1,'outcomes':[{'M':[[Q(1-p),Q(0)],[Q(0),Q(p)]],'next':leaf()},{'M':[[Q(p),Q(0)],[Q(0),Q(1-p)]],'next':leaf()}]}}}


def correlated(b):
    # First symbol labels the model; the second observation is x XOR model.
    # Rectangular nature is allowed to break that correlation.
    def next_node():return reveal(Q(b))
    return {'stop':False,'actions':{'label':{'cost':0,'outcomes':[{'M':[[Q(int(o==b)),Q(0)],[Q(0),Q(int(o==b))]],'next':next_node()} for o in range(2)]}}}


def branch_cost(p=0):
    Z=[[0,0],[0,0]];I=[[1,0],[0,1]]
    costly={'stop':False,'actions':{'mandatory':{'cost':1,'outcomes':[{'M':I,'next':leaf()}]}}}
    return {'stop':False,'actions':{'route':{'cost':0,'outcomes':[{'M':[[1-p,0],[0,1-p]],'next':leaf()},{'M':[[p,0],[0,p]],'next':costly}]}}}


def jobs():
    J={}
    def add(name,**kw):J['conditional/'+name]=solve(**kw)
    g=[[0],[1]]
    add('fixed-model-correlation',trees=[correlated(0),correlated(1)],g=g,ambiguity='fixed',path_budget=1)
    add('rectangular-model-correlation',trees=[correlated(0),correlated(1)],g=g,ambiguity='rectangular',path_budget=1)
    add('tv-zero',trees=[reveal()],g=g,ambiguity='tv',radius=0,path_budget=1)
    add('tv-perfect-quarter',trees=[reveal()],g=g,ambiguity='tv',radius='1/4',path_budget=1)
    add('tv-perfect-half',trees=[reveal()],g=g,ambiguity='tv',radius='1/2',path_budget=1)
    add('tv-drift',trees=[reveal_before(Q(1,4))],g=g,ambiguity='tv',radius='1/8',path_budget=1)
    add('tv-vector',trees=[reveal()],g=[[0,0],[1,1]],ambiguity='tv',radius='1/4',path_budget=1)
    add('tv-heterogeneous',trees=[reveal()],g=g,s=[1,2],ambiguity='tv',radius=['1/8','1/4'],path_budget=1)
    add('tv-expected-budget',trees=[optional()],g=g,ambiguity='tv',radius='1/4',expected_budget='1/2')
    add('tv-budget-infeasible',trees=[branch_cost()],g=g,ambiguity='tv',radius='1/4',expected_budget='1/8')
    add('tv-budget-tight',trees=[branch_cost()],g=g,ambiguity='tv',radius='1/4',expected_budget='1/4')
    add('tv-interrupted',trees=[reveal()],g=g,ambiguity='tv',radius='1/4',path_budget=1,rounds=1)
    add('fixed-structural-infeasible',trees=[reveal()],g=g,ambiguity='fixed',path_budget=0)
    return J
