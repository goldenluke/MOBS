"""Exact conditional permutation tests and anytime-valid alpha-spending scans.
Null: exchangeability of the observed categorical sequence (not arbitrary dependence).
The power guarantee additionally requires independent observations in two pure windows.
"""
from fractions import Fraction as Q
from math import comb
from functools import lru_cache
from .adaptive_contract import rat
from .protocol import need, canonical

@lru_cache(maxsize=32768)
def hypergeom(n,m,K):
    """Numerators for the successes in the second window, conditional on K."""
    den=comb(n+m,m)
    return tuple((u,comb(K,u)*comb(n+m-K,m-u)) for u in range(max(0,K-n),min(m,K)+1)),den

def p_value(n,m,K,x,direction='two-sided'):
    rows,den=hypergeom(n,m,K)
    need(type(x)is int and any(u==x for u,_ in rows),'inconsistent counts')
    need(direction in ('two-sided','up','down'),'direction')
    # Exact |difference of proportions|; for fixed margins this is |(n+m)x-mK|/(nm).
    if direction=='two-sided':s=sum(c for u,c in rows if abs((n+m)*u-m*K)>=abs((n+m)*x-m*K))
    elif direction=='up':s=sum(c for u,c in rows if u>=x)
    else:s=sum(c for u,c in rows if u<=x)
    return Q(s,den)

def split_summary(job):
    n,m,K,x=map(job.__getitem__,('before','after','total_successes','after_successes'))
    need(all(type(v)is int for v in (n,m,K,x)) and min(n,m)>0 and n+m<=4096 and 0<=K<=n+m,'split counts')
    alpha=rat(job['alpha']);need(0<=alpha<=1,'alpha');direction=job['direction'];need(direction in ('up','down'),'predeclared direction')
    rows,den=hypergeom(n,m,K);p=p_value(n,m,K,x,direction);remaining=alpha;probs={}
    for u,c in (reversed(rows) if direction=='up' else rows):
        mass=Q(c,den);q=min(Q(1),remaining/mass);probs[u]=q;remaining-=q*mass
    size=sum(Q(c,den)*probs[u] for u,c in rows);need(size==alpha,'conditional size')
    return dict(p_value=p,reject_probability=probs[x],conditional_size=size,rule=[[u,probs[u]] for u,c in rows],certificates=1,exact=1)

def conditional_split_test(before,after,total_successes,after_successes,alpha='1/20',direction='up'):
    """UMP conditional randomized test for independent Bernoulli segments, fixed split, direction specified."""
    j=dict(kind='conditional_split_test',before=before,after=after,total_successes=total_successes,after_successes=after_successes,alpha=alpha,direction=direction);j['summary']=split_summary(j);return j

def scan_summary(job):
    data=job['data'];K=job['alphabet_size'];alpha=rat(job['alpha']);mode=job['mode'];checks=job['checks']
    need(type(K)is int and 2<=K<=16 and isinstance(data,list) and len(data)<=256 and all(type(x)is int and 0<=x<K for x in data),'categorical data 0..K-1, length <=256')
    need(0<alpha<1 and mode in ('balanced','prefix'),'scan settings')
    need(isinstance(checks,list) and all(type(t)is int and 2<=t<=len(data) for t in checks) and checks==sorted(set(checks)),'fixed check times')
    # Union bound over all times, all candidate windows and all K categories.
    prefix=[[0]*K]
    for x in data:
        v=prefix[-1][:];v[x]+=1;prefix.append(v)
    out=[];alarm=None;spent=Q(0);tests=0
    for t in checks:
        windows=[(t-2*w,t-w,t) for w in range(1,t//2+1)] if mode=='balanced' else [(0,s,t) for s in range(1,t)]
        level=alpha/Q(t*(t-1)*len(windows)*K);spent+=alpha/Q(t*(t-1));best=None
        for lo,s,hi in windows:
            for j in range(K):
                x=prefix[hi][j]-prefix[s][j];y=prefix[s][j]-prefix[lo][j];p=p_value(s-lo,hi-s,x+y,x)
                item=(p,lo,s,j);tests+=1
                if best is None or item<best:best=item
        p,lo,s,j=best;out.append(dict(time=t,window=[lo,s,t],category=j,p_value=p,local_level=level,alarm=p<=level))
        if p<=level:alarm=t;break
    return dict(alarm_time=alarm,history=out,tests=tests,spent_alpha=spent,anytime_false_alarm_bound=alpha,certificates=1,exact=1)

def permutation_change_scan(data,alphabet_size,alpha='1/20',mode='balanced',checks=None):
    """Recompute the sequential scan on a prefix; all possible times are budgeted."""
    if checks is None:checks=list(range(2,len(data)+1))
    j=dict(kind='permutation_change_scan',data=data,alphabet_size=alphabet_size,alpha=alpha,mode=mode,checks=checks);j['summary']=scan_summary(j);return j

def power_summary(job):
    K,w,t=map(job.__getitem__,('alphabet_size','window','time'));gap=rat(job['gap']);alpha=rat(job['alpha']);beta=rat(job['beta'])
    need(type(K)is int and 2<=K<=16 and type(w)is int and 1<=w<=10**7 and type(t)is int and 2*w<=t<=10**9,'power settings');need(0<gap<=1 and 0<alpha<1 and 0<beta<1,'power probability')
    # e^{-x} <= 2^{-floor(x)}, valid without transcendental arithmetic.
    exponent=min(256,int(w*gap*gap/8));d=Q(1,2**exponent);pbound=min(Q(1),2*d);failure=min(Q(1),4*d)
    level=alpha/Q(t*(t-1)*(t//2)*K)
    return dict(p_upper_on_good_event=pbound,failure_bound=failure,local_level=level,alarm_by_time_certified=pbound<=level,power_at_least=1-failure if pbound<=level else Q(0),target_power_certified=pbound<=level and failure<=beta,certificates=1,exact=1)

def change_scan_power(alphabet_size,window,time,gap,alpha='1/20',beta='1/20'):
    """Sufficient bound for a balanced scan, two adjacent pure independent windows, one coordinate gap >= gap.
    Analytical bound for arbitrary t; actual explicit scan is capped at 256 observations.
    """
    j=dict(kind='change_scan_power',alphabet_size=alphabet_size,window=window,time=time,gap=gap,alpha=alpha,beta=beta);j['summary']=power_summary(j);return j

def verify_nonparametric_change(job):
    r={'conditional_split_test':split_summary,'permutation_change_scan':scan_summary,'change_scan_power':power_summary}[job['kind']](job);need(canonical(r)==canonical(job['summary']),'nonparametric change summary mismatch');return r
