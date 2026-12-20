"""Finite combinatorial contracts, standard library only. No solver imports."""
from fractions import Fraction as Q
from .common import model
from .protocol import need, dimensions
from itertools import combinations

MAX_ITEMS=12
MAX_CANDIDATES=4096
MAX_WORK=2_000_000

def specification(K,g,s,costs,budget,operation,outcomes,objective,threshold):
    K,g,s=model(K,g,s); costs=list(map(Q,costs));budget=Q(budget)
    d=len(costs);n=len(g);m=len(K[0]);need(1<=d<=MAX_ITEMS and all(c>0 for c in costs) and budget>=0,'costs/budget')
    need(operation in ('selection','intervention'),'operation');need(objective in ('risk','cost'),'objective')
    threshold=None if threshold is None else Q(threshold)
    need((objective=='risk' and threshold is None) or (objective=='cost' and threshold is not None and threshold>=0),'objective/threshold')
    if operation=='selection':
        need(outcomes is not None and len(outcomes)==m,'joint alphabet alignment')
        need(all(len(o)==d and all(type(x) is int and x>=0 for x in o) for o in outcomes),'joint outcomes must be nonnegative integer tuples')
        outcomes=[tuple(o) for o in outcomes];need(len(set(outcomes))==m,'duplicate joint outcome')
    else:
        need(outcomes is None and d==m,'one cost per column');dimensions(n,m+n)
    C={}
    for k in range(d+1):
        for J in combinations(range(d),k):
            c=sum((costs[i] for i in J),Q(0))
            if c<=budget:C[J]=c
    need(len(C)<=MAX_CANDIDATES and n*(m+n if operation=='intervention' else m)*len(C)<=MAX_WORK,'combinatorial work limit')
    return K,g,s,costs,budget,outcomes,threshold,C
