"""Generic acquisition experiments. No application-specific model assumptions."""
from fractions import Fraction as Q
from math import comb
from heapq import heapify,heappop,heappush
from .common import model,tv_radius,need
from .protocol import dimensions

def compositions(r,m):
    if m==1:
        yield (r,);return
    for x in range(r+1):
        for h in compositions(r-x,m-1):yield (x,)+h

def histogram(K,r):
    """Exact multinomial histogram, lexicographic order, iid conditional on row."""
    n,m=len(K),len(K[0]);need(type(r)is int and 1<=r<=100 and 1<=m<=64,'draw/category limit');dimensions(n,comb(r+m-1,m-1))
    H=list(compositions(r,m));out=[[] for _ in K]
    for h in H:
        c=1;rest=r
        for x in h:c*=comb(rest,x);rest-=x
        for row,dst in zip(K,out):
            p=Q(c)
            for v,x in zip(row,h):p*=v**x
            dst.append(p)
    return H,out

def robust(K,g,s=None,radii=None,mode='full',threshold=0,tol='1/100'):
    from .engine import audit
    K,g,s=model(K,g,s);R=list(map(Q,radii));need(len(R)==len(g) and all(0<=x<=1 for x in R),'row radii')
    return dict(kind='robust',radii=R,audit=audit(K,g,s,mode,threshold,tol=tol))

def repeated(K,g,s=None,draws=(1,2,3),mode='full',threshold=0,counts=None,alpha='1/20'):
    from .engine import audit
    K,g,s=model(K,g,s);ds=list(draws);need(ds==sorted(set(ds)) and bool(ds) and len(ds)<=12,'draw grid')
    if counts is not None:
        need(len(counts)==len(K) and all(len(c)==len(K[0]) and all(type(x)is int and x>=0 for x in c) and sum(c)>0 for c in counts),'counts')
        need(K==[[Q(x,sum(c)) for x in c] for c in counts],'empirical alignment')
        R=[tv_radius(sum(c),len(K[0]),len(K),alpha) for c in counts]
    else:R=[Q(0)]*len(K)
    jobs=[]
    for r in ds:
        H,P=histogram(K,r);jobs.append(dict(draws=r,histograms=H,report=robust(P,g,s,[1-(1-t)**r for t in R],mode,threshold)))
    return dict(kind='repeated',K=K,g=g,s=s,counts=counts,alpha=Q(alpha),draws=ds,items=jobs)

def allocation(g,s=None,m=2,budget=100,alpha='1/20'):
    """Exact minimization of max_i range_i*rounded TV radius_i(N_i).
    Unit cost per observation; fixed pre-sampling design; no adaptive coverage claim.
    """
    g=list(map(Q,g));s=[Q(1)]*len(g) if s is None else list(map(Q,s));n=len(g);need(0<n<=500 and len(s)==n and min(s)>0,'allocation dimensions');need(type(m)is int and 1<=m<=2000 and type(budget)is int and n<=budget<=100000,'allocation budget')
    w=[max(x-min(g),max(g)-x)/z for x,z in zip(g,s)];N=[1]*n
    def f(i,k):return w[i]*tv_radius(k,m,n,alpha)
    heap=[(-f(i,1),i) for i in range(n)];heapify(heap)
    for _ in range(budget-n):
        _,i=heappop(heap);N[i]+=1;heappush(heap,(-f(i,N[i]),i))
    return dict(kind='allocation',g=g,s=s,m=m,budget=budget,alpha=Q(alpha),allocation=N)
