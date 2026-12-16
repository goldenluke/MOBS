"""Exact rational positivity certificates on basic closed semialgebraic sets.
Each summand is a nonnegative weight times a square times a product of
nonnegative domain generators. This is a sufficient, not complete, checker.
"""
from fractions import Fraction as Q
from .protocol import need
from .adaptive_contract import rat
from .multidimensional_contract import const,add,mul,parse_poly,serialize,evaluate,feasible

def generators(G,d):
    A=list(G)
    for j in range(d):
        x={tuple(int(i==j) for i in range(d)):Q(1)};A.extend([x,add(const(d,1),x,Q(-1))])
    return A

def verify_nonnegative(p,G,d,terms):
    if isinstance(terms,dict):
        from .algebraic_certificate import verify_gram
        return verify_gram(p,G,d,terms)
    need(isinstance(terms,list) and len(terms)<=256,'positivity proof term count');A=generators(G,d);total={}
    for t in terms:
        need(isinstance(t,dict) and set(t)=={'weight','square','factors'},'positivity proof fields');w=rat(t['weight']);need(w>=0,'negative positivity weight');f=t['factors'];need(isinstance(f,list) and len(f)<=8 and all(type(i)is int and 0<=i<len(A) for i in f),'invalid domain factor');s=parse_poly(t['square'],d);q=mul(s,s)
        for i in f:q=mul(q,A[i])
        add(total,q,w)
    need(total==p,'positivity polynomial identity mismatch');return True

def verify_upper(p,G,seeds,upper,terms):
    d=len(seeds[0]);upper=rat(upper);need(all(feasible(x,G) for x in seeds),'invalid domain witness');target=add(const(d,upper),p,Q(-1));verify_nonnegative(target,G,d,terms)
    lower=max(evaluate(p,x) for x in seeds);need(lower<=upper,'inconsistent polynomial upper');return dict(lower=lower,upper=upper,exact=lower==upper)
