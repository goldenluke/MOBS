"""Exact symmetric Bernoulli two-arm regret and continuous gap certificates.
Loss is 1-reward, reward is observed. The two arms have means 1/2 +/- delta.
"""
from fractions import Fraction as Q
from math import comb
from .protocol import need,canonical
from .adaptive_contract import rat


def error(t,p):
    return sum(comb(t,j)*p**j*(1-p)**(t-j)*(Q(1,2) if 2*j==t else 1) for j in range(t//2+1))

def symmetric_summary(job):
    H=job['horizon'];d=rat(job['gap']);beta=rat(job['discount']);need(type(H)is int and 0<=H<=256 and 0<=d<=Q(1,2) and 0<beta<=1,'bandit parameters');p=Q(1,2)+d
    terms=[2*d*error(t,p) for t in range(H)];R=sum(beta**t*r for t,r in enumerate(terms));return dict(bounds=[R,R],oracle_loss=(1-p)*sum(beta**t for t in range(H)),instantaneous_regret=terms,certificates=1,exact=1)

def symmetric_bandit_regret(horizon,gap,discount=1):
    job=dict(kind='symmetric_bandit_regret',horizon=horizon,gap=rat(gap),discount=rat(discount));job['summary']=symmetric_summary(job);return job

def verify_symmetric_regret(job):
    r=symmetric_summary(job);need(canonical(r)==canonical(job['summary']),'symmetric bandit summary');return r


def bernstein_product(a,b):
    n,m=len(a)-1,len(b)-1;c=[Q(0)]*(n+m+1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y*Q(comb(n,i)*comb(m,j),comb(n+m,i+j))
    return c

def elevate(a):return bernstein_product(a,[Q(1),Q(1)])
def coeffs(H,beta):
    # u=2delta in [0,1], p=(1+u)/2. P(error at t) Bernstein degree t.
    c=[Q(0)]*(H+1)
    for t in range(H):
        # Given k successes in t Bernoulli(u) draws, force k favorable signs;
        # remaining signs are fair. This is the Bernstein coefficient.
        a=[sum(Q(comb(t-k,j),2**(t-k))*(Q(1,2) if 2*(j+k)==t else 1) for j in range(max(0,t//2-k+1))) if k<=t//2 else Q(0) for k in range(t+1)]
        a=bernstein_product(a,[Q(0),Q(1)])
        for _ in range(H-t-1):a=elevate(a)
        c=[x+beta**t*y for x,y in zip(c,a)]
    return c

def bisect(c):
    a=c[:];l=[a[0]];r=[a[-1]]
    while len(a)>1:a=[(x+y)/2 for x,y in zip(a,a[1:])];l.append(a[0]);r.append(a[-1])
    return l,r[::-1]

def continuous_bandit_summary(job):
    H=job['horizon'];beta=rat(job['discount']);splits=job['splits'];need(type(H)is int and 0<=H<=64 and 0<beta<=1 and type(splits)is int and 0<=splits<=2048,'continuous bandit settings');c=coeffs(H,beta);leaves=[(Q(0),Q(1),c)];D=max(c[0],c[-1]);w=Q(0) if c[0]>=c[-1] else Q(1)
    for _ in range(splits):
        i=max(range(len(leaves)),key=lambda j:max(leaves[j][2]));a,b,C=leaves[i];U=max(C)
        if U<=D:break
        L,R=bisect(C);mid=(a+b)/2
        if L[-1]>D:D,w=L[-1],mid
        leaves[i]=(a,mid,L);leaves.append((mid,b,R))
    U=max(max(C) for a,b,C in leaves);need(D<=U,'Bernstein certificate');return dict(bounds=[D,U],witness_gap=w/2,leaves=len(leaves),certificates=1,exact=int(D==U))

def continuous_symmetric_bandit(horizon,discount=1,splits=64):
    job=dict(kind='continuous_symmetric_bandit',horizon=horizon,discount=rat(discount),splits=splits);job['summary']=continuous_bandit_summary(job);return job

def verify_continuous_bandit(job):
    r=continuous_bandit_summary(job);need(canonical(r)==canonical(job['summary']),'continuous bandit summary');return r


def rate_summary(job):
    """Uniform sqrt(H) sandwich for the continuous symmetric family, no discount."""
    from math import isqrt
    H=job['horizon'];need(type(H)is int and 1<=H<=10**12,'rate horizon');m=isqrt(H-1)+1
    # delta=1/(4m); TV of t signs <=2delta sqrt(t)<=1/2.
    # Upper: majority error <=1/2 and Hoeffding, split delta at 1/sqrt(H).
    return dict(bounds=[Q(H,8*m),min(Q(H,2),Q(m+1))],witness_gap=Q(1,4*m),sqrt_ceiling=m,certificates=1,exact=int(Q(H,8*m)==min(Q(H,2),Q(m+1))))

def bandit_rate(horizon):
    job=dict(kind='bandit_regret_rate',horizon=horizon);job['summary']=rate_summary(job);return job

def verify_bandit_rate(job):
    r=rate_summary(job);need(canonical(r)==canonical(job['summary']),'bandit rate summary');return r
