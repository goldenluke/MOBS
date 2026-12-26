"""Exact polynomial candidate generator, isolated in a resource-bounded subprocess.
This is a projection heuristic, NOT a CAD decision/certification procedure.
The verifier never depends on its coverage or on SymPy.
"""
import json,sys
from fractions import Fraction as Q
from itertools import combinations


def atoms(formula):
    op=formula['op']
    if op=='atom':yield formula['poly']
    elif op=='not':yield from atoms(formula['arg'])
    elif op in ('and','or','implies'):
        for f in formula['args']:yield from atoms(f)


def project(raw):
    import sympy as s
    d=raw['dimension'];kind=raw['kind'];cap=raw['projection_cap'];xs=s.symbols('x:'+str(d));z=s.Symbol('z') if kind=='polynomial' else xs[0];vars=list(xs) if kind=='polynomial' else list(xs[1:]);allvars=[z]+vars
    if len(allvars)>13:return dict(polynomials=[],operations=0,limited=True)
    def expression(p):return s.Add(*(s.Rational(str(t['coefficient']))*s.prod(x**e for x,e in zip(xs,t['powers'])) for t in p))
    polynomials=[expression(p) for p in atoms(raw['formula'])]
    if kind=='polynomial':polynomials.append(z-expression(raw['objective']))
    pool=set();found=set();work=0;limited=False
    def insert(e,target):
        nonlocal limited
        if not e or not e.free_symbols:return
        p=s.Poly(e,*allvars,domain=s.QQ)
        if p.total_degree()>128 or len(p.terms())>4096:limited=True;return
        # Splitting into irreducible rational factors often prevents a large projection explosion.
        for f,_ in s.factor_list(p)[1]:
            _,g=f.clear_denoms();_,g=g.primitive()
            if g.LC()<0:g=-g
            v=g.as_expr()
            if v.free_symbols=={z}:
                q=s.Poly(v,z);co=tuple(int(q.nth(i)) for i in range(q.degree()+1))
                if all(abs(c).bit_length()<=4096 for c in co):found.add(co)
            if len(target)>=cap and v not in target:limited=True
            else:target.add(v)
    for e in polynomials:insert(e,pool)
    while vars and pool:
        # Minimize number and degree of pairwise resultants. Quantifier order is
        # irrelevant to *proposals*, but not to the separate decision oracle.
        x=min(vars,key=lambda v:(sum(v in p.free_symbols for p in pool),sum(s.degree(p,v) for p in pool if v in p.free_symbols),str(v)))
        vars.remove(x);involving=sorted([p for p in pool if x in p.free_symbols],key=str);nxt={p for p in pool if x not in p.free_symbols}
        for p in involving:
            a=s.Poly(p,x)
            for c in a.all_coeffs():insert(c,nxt)
            if a.degree()>1:
                work+=1;insert(s.discriminant(p,x),nxt)
        for a,b in combinations(involving,2):
            if work>=cap*8:limited=True;break
            work+=1;insert(s.resultant(a,b,x),nxt)
        pool=nxt
        if work>=cap*8:break
    return dict(polynomials=[list(p) for p in sorted(found,key=lambda p:(len(p),max(map(abs,p)),p))],operations=work,limited=limited or bool(vars))

if __name__=='__main__':
    try:print(json.dumps(project(json.load(sys.stdin)),separators=(',',':')))
    except Exception as e:print(json.dumps(dict(polynomials=[],operations=0,limited=True,error=type(e).__name__)))
