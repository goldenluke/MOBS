"""Bounded numerical SOS proposals followed by exact rational verification.
The LP uses rank-one monomial squares and free equality multipliers. A second
proposal searches a full Gram block by alternating affine/PSD projections.
Neither numerical failure nor a failed reconstruction proves infeasibility.
"""
from fractions import Fraction as Q
from itertools import combinations,product
from .multidimensional_contract import const,add,mul,serialize
from .polynomial_certificate import generators
from .algebraic_certificate import verify_gram,equalities,MAX_BASIS

def monomials(d,k):
    return sorted((v for v in product(range(k+1),repeat=d) if sum(v)<=k),key=lambda v:(sum(v),v))

def system(cols,target):
    K=sorted(set(target).union(*(set(p) for p in cols)));return [[p.get(k,Q(0)) for p in cols] for k in K],[target.get(k,Q(0)) for k in K]

def reconstruct(A,b,x,den):
    """Solve coefficient identities exactly with rounded free variables."""
    piv={};n=len(x)
    for row,rhs in zip(A,b):
        r={j:v for j,v in enumerate(row) if v};v=rhs
        while r:
            k=min(r);a=r[k]
            if k not in piv:piv[k]=({j:w/a for j,w in r.items()},v/a);break
            old,c=piv[k];v-=a*c
            for j,w in old.items():
                z=r.get(j,Q(0))-a*w
                if z:r[j]=z
                else:r.pop(j,None)
        else:
            if v:return None
    y=[Q(float(v)).limit_denominator(den) for v in x]
    for k,(row,v) in sorted(piv.items(),reverse=True):y[k]=v-sum(w*y[j] for j,w in row.items() if j!=k)
    return y

def propose_gram(target,G,d,order=2):
    from .protocol import need
    need(type(order)is int and 1<=order<=3,'Gram relaxation order')
    if not target:return dict(gram=[],ideal=[])
    import numpy as np
    from scipy.optimize import linprog
    A=generators(G,d);B=monomials(d,order);D=2*order
    if len(B)>MAX_BASIS:return None
    def degree(p):return max(map(sum,p),default=0)
    if degree(target)>D:return None
    fs=[()]+[(i,) for i,g in enumerate(A) if g]+[(i,j) for i,j in combinations(range(len(A)),2) if A[i] and A[j] and degree(A[i])+degree(A[j])<=D]
    # Equality terms need no positivity restriction and can have arbitrary signs.
    E=[];ec=[];seen=set()
    for i in equalities(G):
        if tuple(sorted(G[i].items())) in seen:continue
        seen.add(tuple(sorted((k,-v) for k,v in G[i].items())))
        for k in monomials(d,max(0,D-degree(G[i]))):
            if sum(k)+degree(G[i])<=D:E.append((i,k));ec.append(mul(G[i],{k:Q(1)}))
    def assemble(blocks,vals):
        ideal={}
        for (i,k),v in zip(E,vals):
            if v:add(ideal.setdefault(i,{}),{k:v})
        proof=dict(gram=blocks,ideal=[dict(equality=i,multiplier=serialize(p)) for i,p in sorted(ideal.items()) if p])
        try:verify_gram(target,G,d,proof);return proof
        except ValueError:return None
    cols=[];meta=[]
    for f in fs:
        g=const(d,1)
        for i in f:g=mul(g,A[i])
        if degree(g)>D:continue
        z=monomials(d,(D-degree(g))//2)
        # Rank-one DSOS dictionary, with pairs of monomials and both signs.
        for v in [{k:Q(1)} for k in z]+[{k:Q(1),l:Q(s)} for k,l in combinations(z,2) for s in (-1,1)]:
            cols.append(mul(mul(v,v),g));meta.append((f,v))
    if len(cols)+len(ec)<=2400:
        M,b=system(cols+ec,target);n=len(cols)
        res=linprog([1.]*n+[0.]*len(ec),A_eq=np.array(M,dtype=float),b_eq=np.array(b,dtype=float),bounds=[(0,None)]*n+[(None,None)]*len(ec),method='highs',options={'time_limit':3})
        if res.success:
            active=[i for i in range(n) if res.x[i]>1e-9]+list(range(n,n+len(ec)))
            for den in (10**4,10**7,10**10):
                y=reconstruct([[r[i] for i in active] for r in M],b,[res.x[i] for i in active],den)
                if y is None or any(v<0 for i,v in zip(active,y) if i<n):continue
                blocks={};ev=[Q(0)]*len(ec)
                for i,v in zip(active,y):
                    if i>=n:ev[i-n]=v;continue
                    if not v:continue
                    f,z=meta[i];Gm=blocks.setdefault(f,{})
                    for k,a in z.items():
                        for l,c in z.items():Gm[k,l]=Gm.get((k,l),Q(0))+v*a*c
                out=[]
                for f,g in blocks.items():
                    z=sorted({k for k,l in g});out.append(dict(basis=[list(k) for k in z],matrix=[[g.get((k,l),Q(0)) for l in z] for k in z],factors=list(f)))
                proof=assemble(out,ev)
                if proof is not None:return proof
    # Full Gram block, no positivity restriction on equality multiplier coefficients.
    # This covers non-diagonally-dominant certificates; no SDP completeness claim.
    pairs=[(i,j) for i in range(len(B)) for j in range(i,len(B))];n=len(pairs)
    if n+len(ec)>700:return None
    cols=[{tuple(a+b for a,b in zip(B[i],B[j])):Q(1 if i==j else 2)} for i,j in pairs]+ec
    M,b=system(cols,target);F=np.array(M,dtype=float);v=np.array(b,dtype=float);pinv=np.linalg.pinv(F,rcond=1e-12);x=pinv@v
    def matrix(x):
        Gm=np.zeros((len(B),len(B)))
        for (i,j),a in zip(pairs,x):Gm[i,j]=Gm[j,i]=a
        return Gm
    for it in range(101):
        if it in (0,5,20,50,100):
            for den in (10**4,10**7,10**10):
                y=reconstruct(M,b,x,den)
                if y is None:break
                Gm=[[Q(0)]*len(B) for _ in B]
                for (i,j),a in zip(pairs,y):Gm[i][j]=Gm[j][i]=a
                proof=assemble([dict(basis=[list(k) for k in B],matrix=Gm,factors=[])],y[n:])
                if proof is not None:return proof
        w,U=np.linalg.eigh(matrix(x));P=(U*np.maximum(w,0))@U.T
        for j,(a,bj) in enumerate(pairs):x[j]=P[a,bj]
        x+=pinv@(v-F@x)
    return None

def propose_upper(p,G,x,U,order=2):
    target=add(const(len(x),U),p,Q(-1));z=propose_gram(target,G,len(x),order)
    return None if z is None else dict(upper=U,terms=z)
