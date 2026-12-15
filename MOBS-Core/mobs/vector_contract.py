"""Rational polyhedral convex losses: max_j (u_ij . (x-g_i) + b_ij), b<=0, zero facet included."""
from fractions import Fraction as Q
from itertools import product
from .protocol import need,dimensions

def dot(a,b): return sum((x*y for x,y in zip(a,b)),Q(0))
def rank(rows,r):
    a=[list(map(Q,row)) for row in rows]; k=0
    for j in range(r):
        t=next((i for i in range(k,len(a)) if a[i][j]),None)
        if t is None: continue
        a[k],a[t]=a[t],a[k]; z=a[k][j];a[k]=[x/z for x in a[k]]
        for i in range(k+1,len(a)):
            z=a[i][j];a[i]=[x-z*y for x,y in zip(a[i],a[k])]
        k+=1
    return k

def norm_facets(r,norm,directions=None):
    if norm=='l1':
        need(r<=6,'l1 facet limit'); U=list(product([-1,1],repeat=r))
    elif norm=='linf': U=[tuple(sign*int(j==k) for j in range(r)) for k in range(r) for sign in [-1,1]]
    elif norm=='polyhedral':
        need(directions is not None,'directions required');V=[tuple(map(Q,u)) for u in directions];need(bool(V) and len(V)<=31 and all(len(u)==r for u in V) and rank(V,r)==r,'directions must span action space');U=V+[tuple(-x for x in u) for u in V]
    else: raise ValueError('unsupported norm')
    return [[list(u),0] for u in sorted(set(U))]+[[[0]*r,0]]

def model(K,g,s=None,norm='l1',directions=None,facets=None):
    K=[list(map(Q,row)) for row in K];g=[list(map(Q,row)) for row in g];n=len(g);need(n>0 and len(K)==n and bool(K[0]) and bool(g[0]),'vector dimensions');m=len(K[0]);r=len(g[0]);dimensions(n,m);need(1<=r<=8 and all(len(x)==r for x in g),'action dimension');s=[Q(1)]*n if s is None else list(map(Q,s));need(len(s)==n and min(s)>0 and all(len(row)==m and min(row)>=0 and sum(row)==1 for row in K),'kernel/scales')
    if facets is None: F=[norm_facets(r,norm,directions) for _ in g]
    else: need(len(facets)==n,'facet rows');F=facets
    F=[[(list(map(Q,u)),Q(b)) for u,b in row] for row in F];need(all(0<len(row)<=65 and all(len(u)==r and b<=0 for u,b in row) and any(not any(u) and b==0 for u,b in row) for row in F),'facets must include zero and be normalized at target');need(sum(len(F[i])*sum(bool(x) for x in K[i]) for i in range(n))<=100000,'facet incidence limit')
    return K,g,s,F

def value(x,g,F):return max(dot(u,[a-b for a,b in zip(x,g)])+b for u,b in F)
def losses(K,g,s,F,a):return [sum(K[i][v]*value(a[v],g[i],F[i])/s[i] for v in range(len(a))) for i in range(len(g))]

def nullvector(cols):
    """Nonzero rational dependence, or None. Columns of length d."""
    A=[list(row) for row in zip(*cols)];n=len(cols); piv=[];k=0
    for j in range(n):
        t=next((i for i in range(k,len(A)) if A[i][j]),None)
        if t is None:continue
        A[k],A[t]=A[t],A[k];z=A[k][j];A[k]=[x/z for x in A[k]]
        for i in range(len(A)):
            if i!=k:
                z=A[i][j];A[i]=[x-z*y for x,y in zip(A[i],A[k])]
        piv.append(j);k+=1
    free=next((j for j in range(n) if j not in piv),None)
    if free is None:return None
    z=[Q(0)]*n;z[free]=Q(1)
    for i,j in enumerate(piv):z[j]=-A[i][free]
    return z
