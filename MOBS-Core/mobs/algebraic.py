"""Algebraic uncertainty: robust finite masters and polynomial envelopes."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .multidimensional_contract import prepare_multi,parse_poly,serialize,envelope,feasible,add,const
from .algebraic_certificate import verify_algebraic_upper
from .profile_contract import subsets,key
from .verify_multidimensional import summarize

def domain(constraints,equalities,d):
    G=[parse_poly(p,d) for p in (constraints or [])]
    for h in equalities or []:
        p=parse_poly(h,d);G.extend([p,{k:-v for k,v in p.items()}])
    need(len(G)<=16,'domain constraint limit');return [serialize(p) for p in G]

def algebraic_robust(trees,g,s=None,*,equalities=None,order=2,**kwargs):
    from .multidimensional import solve
    need(type(order)is int and 1<=order<=3,'Gram relaxation order');kwargs['constraints']=domain(kwargs.get('constraints'),equalities,len(kwargs['degrees']))
    spec,ts,a=prepare_multi(trees,g,s,**kwargs);n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))]
    out=dict(kind='multidimensional_robust',model=spec,decoders=a,subproblems={key(J):solve(spec,ts,a,J,order) for J in Js});out['summary']=summarize(out);return out

def polynomial_summary(o):
    need(set(o)=={'kind','model','proof','summary'},'algebraic polynomial fields');m=o['model'];need(set(m)=={'dimension','polynomial','constraints','seeds','splits','tol','order'},'algebraic polynomial model fields');d=m['dimension'];need(type(d)is int and 1<=d<=4,'parameter dimension');p=parse_poly(m['polynomial'],d,24);G=[parse_poly(g,d) for g in m['constraints']];need(len(G)<=16,'constraints');S=[tuple(map(rat,x)) for x in m['seeds']];need(1<=len(S)<=16 and all(len(x)==d and feasible(x,G) for x in S),'feasible seed required');need(type(m['splits'])is int and 0<=m['splits']<=1024 and type(m['order'])is int and 1<=m['order']<=3 and rat(m['tol'])>=0,'algebraic limits')
    e=envelope(p,G,S,m['splits'],rat(m['tol']));L,U=e['lower'],e['upper'];z=o['proof']
    if z is not None:
        need(isinstance(z,dict) and set(z)=={'upper','terms'},'algebraic proof fields');_,bound=verify_algebraic_upper(p,G,S+[tuple(e['theta'])],z['upper'],z['terms']);U=min(U,bound)
    return dict(status='optimal' if L==U else 'interval',bounds=[L,U],gap=U-L,bernstein_upper=e['upper'],theta=e['theta'],gram_proof=z is not None,certificates=1,exact=int(L==U))

def polynomial_bound(polynomial,dimension,*,constraints=None,equalities=None,seeds=None,splits=32,tol='1/1000000',order=2,proof=None):
    from .algebraic_propose import propose_upper
    d=dimension;need(type(d)is int and 1<=d<=4,'parameter dimension');need(type(splits)is int and 0<=splits<=1024 and type(order)is int and 1<=order<=3,'algebraic limits');p=parse_poly(polynomial,d,24);G0=domain(constraints,equalities,d);G=[parse_poly(g,d) for g in G0];S=[tuple(map(rat,x)) for x in (seeds or [[0]*d])];need(1<=len(S)<=16 and all(len(x)==d and feasible(x,G) for x in S) and rat(tol)>=0,'feasible seed required');e=envelope(p,G,S,splits,rat(tol))
    if proof is None and e['lower']<e['upper']:
        # Test the best known value, then search stronger upper bounds; failure gives no inference.
        L,U=e['lower'],e['upper'];proof=propose_upper(p,G,e['theta'],L,order)
        if proof is None:
            for _ in range(6):
                mid=(L+U)/2;z=propose_upper(p,G,e['theta'],mid,order)
                if z is None:L=mid
                else:proof=z;U=mid
    out=dict(kind='polynomial_bound',model=dict(dimension=d,polynomial=serialize(p),constraints=G0,seeds=[list(x) for x in S],splits=splits,tol=rat(tol),order=order),proof=proof,summary=None);out['summary']=polynomial_summary(out);return out

def verify_polynomial_bound(o):
    r=polynomial_summary(o);need(canonical(r)==canonical(o['summary']),'algebraic polynomial summary mismatch');return r
