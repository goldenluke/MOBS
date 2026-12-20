"""Solver-free mathematical primitives, shared input contract."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
from .protocol import need,dimensions

def model(K,g,s=None):
    K=[list(map(Q,r)) for r in K];g=list(map(Q,g));s=[Q(1)]*len(g) if s is None else list(map(Q,s))
    need(bool(g) and len(K)==len(g)==len(s) and bool(K[0]),'dimensions');dimensions(len(K),len(K[0]))
    need(all(x>0 for x in s) and all(len(r)==len(K[0]) and min(r)>=0 and sum(r)==1 for r in K),'invalid kernel or scales')
    return K,g,s

def encode(K,E):
    E=[list(map(Q,r)) for r in E];need(len(E)==len(K[0]) and bool(E[0]),'encoder alignment');m=len(E[0]);dimensions(len(K),m)
    need(all(len(r)==m and min(r)>=0 and sum(r)==1 for r in E),'invalid encoder')
    return [[sum(w*E[i][j] for i,w in enumerate(r)) for j in range(m)] for r in K]

def loss(K,g,s,a):return [sum(w*abs(x-y) for w,x in zip(r,a))/z for r,y,z in zip(K,g,s)]

def tv(K,L):
    need(len(K)==len(L) and len(K[0])==len(L[0]),'TV alignment');return [sum(abs(x-y) for x,y in zip(r,t))/2 for r,t in zip(K,L)]

def tv_radius(N,m,n,alpha):
    """Outward rounded Hoeffding union bound, log(2)<=1; fixed alphabet, iid rows."""
    alpha=Q(alpha);need(type(N)is int and N>0 and m>=1 and n>=1 and 0<alpha<1,'confidence parameters')
    b=0
    while Q(2)**b<Q(n)/alpha:b+=1
    den=10**9;num=(m+b)*den**2;div=2*N;z=isqrt(num//div);z+=z*z*div<num
    return min(Q(1),Q(z,den))

def classify(D,U,t):return 'above' if D>t else 'at_or_below' if U<=t else 'inconclusive'

def subset_keys(n,mode):
    need(mode in ('global','pairs','full'),'profile mode');need(mode!='full' or n<=10,'full profile limited to n<=10');need(mode!='pairs' or n<=50,'pairs limited to n<=50')
    js=[tuple(range(n))]
    if mode!='global':js+=list(combinations(range(n),2))
    if mode=='full':js += [j for k in range(1,n+1) for j in combinations(range(n),k)]
    return sorted(set(js),key=lambda j:(len(j),j))

def key(j):return ','.join(map(str,j))

def summary(n,mode,bounds,threshold=0,epsilon=0,tol=Q(1,100)):
    threshold,epsilon,tol=map(Q,(threshold,epsilon,tol));need(min(threshold,epsilon,tol)>=0,'negative tolerance')
    D,U=bounds[key(range(n))];o={'risk':[D,U],'status':classify(D,U,threshold),'robust_risk':[max(Q(0),D-epsilon),U+epsilon]}
    o['robust_status']=classify(*o['robust_risk'],threshold)
    if mode!='global' and n>=2:
        pairs=[v for k,v in bounds.items() if len(k.split(','))==2];d2=max(v[0] for v in pairs);u2=max(v[1] for v in pairs);need(d2<=U,'pair contradiction')
        o['pair']=[d2,u2];o['excess']=[max(Q(0),D-u2),U-d2];o['excess_robust']=[max(Q(0),D-u2-2*epsilon),U-d2+2*epsilon]
        o['discordance']='certified' if u2<=threshold<D else 'excluded' if d2>threshold or U<=threshold else 'inconclusive'
        o['robust_discordance']='certified' if u2+epsilon<=threshold<D-epsilon else 'excluded' if d2-epsilon>threshold or U+epsilon<=threshold else 'inconclusive'
    if mode=='full':
        P=[]
        for k in range(1,n+1):
            rows=[v for j,v in bounds.items() if len(j.split(','))<=k];P.append([max(v[0] for v in rows),max(v[1] for v in rows)])
        lo=next(k for k,(d,u) in enumerate(P,1) if u>=D-tol);hi=next((k for k,(d,u) in enumerate(P,1) if d>=U-tol),n)
        o.update(profile=P,kappa_delta=[lo,hi],delta=tol)
        if all(d==u for d,u in P):o['kappa']=next(k for k,(d,u) in enumerate(P,1) if d==P[-1][0])
        proved=unknown=0
        for k in range(2,n+1):
            for l in range(k+1,n+1):
                need((l-1)*P[k-1][1]>=(k-1)*P[l-1][0],'cardinal law contradiction')
                if (l-1)*P[k-1][0]>=(k-1)*P[l-1][1]:proved+=1
                else:unknown+=1
        o['cardinal_checks']={'proved':proved,'inconclusive':unknown}
    return o
