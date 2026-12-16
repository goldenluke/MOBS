"""Small LP proposal dictionary for polynomial positivity identities."""
from fractions import Fraction as Q
from itertools import combinations
from .multidimensional_contract import add,mul,const,serialize
from .polynomial_certificate import generators,verify_nonnegative

def propose_upper(p,G,x,U):
    d=len(x);target=add(const(d,U),p,Q(-1));A=generators(G,d);one=const(d,1);xs=[{tuple(int(i==j) for i in range(d)):Q(1)} for j in range(d)];S=[one]
    for i in range(d):S.append(add(dict(xs[i]),const(d,-x[i])))
    for i,j in combinations(range(d),2):
        for sign in (-1,1):S.append(add(add(dict(xs[i]),xs[j],Q(sign)),const(d,-x[i]-sign*x[j])))
    C=[];F=[]
    # Products of two domain generators, and squared linear forms, alone or times one generator.
    for s in S:
        z=mul(s,s)
        for f in [()]+[(i,) for i in range(len(A))]+(list(combinations(range(len(A)),2)) if s==one else []):
            q=z
            for i in f:q=mul(q,A[i])
            if q:C.append(q);F.append((s,f))
    if len(C)>512:return None
    K=sorted(set(target).union(*(set(q) for q in C)));import numpy as np
    from scipy.optimize import linprog
    try:r=linprog(np.ones(len(C)),A_eq=np.array([[float(q.get(k,0)) for q in C] for k in K]),b_eq=np.array([float(target.get(k,0)) for k in K]),bounds=(0,None),method='highs')
    except (ValueError,OverflowError):return None
    if not r.success:return None
    terms=[dict(weight=w,square=serialize(s),factors=list(f)) for z,(s,f) in zip(r.x,F) if (w:=Q(float(z)).limit_denominator(10**8))>0]
    try:verify_nonnegative(target,G,d,terms)
    except ValueError:return None
    return dict(upper=U,terms=terms)
