"""Sparse LP proposer and exact rational bounds for absolute loss."""
from fractions import Fraction as Q
import json
from .protocol import dimensions

def dumps(obj):
    return json.dumps(obj, default=lambda v: str(v) if isinstance(v,Q) else v.tolist(), ensure_ascii=False, sort_keys=True)

def validate(K,g,s):
    if not g or len(K)!=len(g) or len(s)!=len(g) or not K[0]: raise ValueError('invalid dimensions')
    if any(x<=0 for x in s): raise ValueError('scales must be positive')
    if any(len(row)!=len(K[0]) or any(w<0 for w in row) or sum(row)!=1 for row in K): raise ValueError('kernel must be rectangular and row-stochastic')

def bayes(K,g,s,p):
    total=Q(0); order=sorted(range(len(g)),key=lambda i:g[i])
    for v in range(len(K[0])):
        w=[p[i]*K[i][v]/s[i] for i in range(len(g))]; mass=sum(w); acc=Q(0)
        if not mass: continue
        for i in order:
            acc+=w[i]
            if 2*acc>=mass:
                total+=sum(x*abs(y-g[i]) for x,y in zip(w,g)); break
    return total

def losses(K,g,s,a):
    return [sum(w*abs(x-y) for w,x in zip(row,a))/z for row,y,z in zip(K,g,s)]

def solve_pair(K, g, s):
    """Exact two-history minimax via the breakpoints of the concave Bayes risk."""
    if g[0] > g[1]:
        r = solve_pair(K[::-1], g[::-1], s[::-1])
        return dict(r, K=K, g=g, s=s, p=r['p'][::-1])
    span = g[1] - g[0]
    A = [w/s[0] for w in K[0]]
    B = [w/s[1] for w in K[1]]
    # On shared columns slope starts at A and drops by A+B at B/(A+B).
    breaks = sorted((b/(a+b), a+b) for a,b in zip(A,B) if a and b)
    slope = sum(a for a,b in zip(A,B) if a and b)
    p0 = Q(1,2)
    for x, drop in breaks:
        slope -= drop
        if slope <= 0:
            p0 = x
            break
    actions = []
    tied = []
    for v,(a,b) in enumerate(zip(A,B)):
        if not a and not b:
            actions.append((g[0]+g[1])/2)
        elif p0*a > (1-p0)*b:
            actions.append(g[0])
        elif p0*a < (1-p0)*b:
            actions.append(g[1])
        else:
            tied.append(v)
            actions.append(g[0])
    if tied:
        r0,r1 = losses(K,g,s,actions)
        weight = sum(A[v]+B[v] for v in tied)
        shift = (r1-r0)/weight
        if not 0 <= shift <= span:
            raise ArithmeticError('invalid exact pair balance')
        for v in tied:
            actions[v] = g[0]+shift
    p = [p0,1-p0]
    D = bayes(K,g,s,p)
    U = max(losses(K,g,s,actions))
    if D != U:
        raise ArithmeticError('exact pair certificate did not close')
    return dict(K=K,g=g,s=s,a=actions,p=p,D=D,U=U)

def solve(K,g,s=None, *, atol=None, rtol=None):
    K=[list(map(Q,row)) for row in K];g=list(map(Q,g));s=[Q(1)]*len(g) if s is None else list(map(Q,s));validate(K,g,s)
    n,m=len(g),len(K[0]); dimensions(n,m)
    if atol is not None and Q(atol)<0 or rtol is not None and Q(rtol)<0: raise ValueError("negative tolerance")
    origin=min(g);span=max(g)-origin;unit=min(s)
    if not span: best=dict(K=K,g=g,s=s,a=[origin]*m,p=[Q(1,n)]*n,D=Q(0),U=Q(0))
    elif n==2: best=solve_pair(K,g,s)
    else: best=_solve_lp(K,g,s,n,m,origin,span,unit)
    gap=best['U']-best['D']
    if (atol is not None and gap>Q(atol)) or (rtol is not None and gap>Q(rtol)*best['U']):
        raise ArithmeticError('certificate does not meet requested tolerance')
    return best

def _solve_lp(K,g,s,n,m,origin,span,unit):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    # Retain the original coordinates on well-scaled instances for reproducibility.
    normalize=not (Q(1,1000)<=span<=1000 and max(map(abs,g))<=1000 and Q(1,1000)<=unit<=max(s)<=1000)
    offset,factor=(origin,span) if normalize else (Q(0),Q(1))
    gn=[(x-offset)/factor for x in g];sn=[x/unit for x in s] if normalize else s
    edges=[(i,v) for i in range(n) for v in range(m) if K[i][v]]; E=len(edges); N=m+E+1
    rr=[];cc=[];vv=[];b=np.zeros(2*E+n)
    def add(r,c,x):rr.append(r);cc.append(c);vv.append(x)
    for j,(i,v) in enumerate(edges):
        add(2*j,v,1);add(2*j,m+j,-1);b[2*j]=float(gn[i]);add(2*j+1,v,-1);add(2*j+1,m+j,-1);b[2*j+1]=-float(gn[i]);add(2*E+i,m+j,float(K[i][v]/sn[i]))
    for i in range(n): add(2*E+i,N-1,-1)
    c=np.zeros(N);c[-1]=1
    r=linprog(c,A_ub=coo_matrix((vv,(rr,cc)),shape=(2*E+n,N)).tocsr(),b_ub=b,bounds=[(float(min(gn)),float(max(gn)))]*m+[(0,None)]*(E+1),method='highs',options={'time_limit':60.0})
    if not r.success:raise RuntimeError(r.message)
    best=None
    for den in (10000,1000000,100000000,10000000000):
        a=[offset+factor*Q(float(x)).limit_denominator(den) for x in r.x[:m]];p=[Q(max(0.,float(-x))).limit_denominator(den) for x in r.ineqlin.marginals[-n:]];p=[x/sum(p) for x in p] if sum(p) else [Q(1,n)]*n
        # Columns absent in development have no identifiable decision; fixed midpoint policy.
        for v in range(m):
            if all(not row[v] for row in K):a[v]=(min(g)+max(g))/2
        D=bayes(K,g,s,p);U=max(losses(K,g,s,a))
        if not 0<=D<=U:raise ValueError('invalid bounds')
        if best is None or U-D<best['U']-best['D']:best=dict(K=K,g=g,s=s,a=a,p=p,D=D,U=U)
        if D==U:break
    return best
