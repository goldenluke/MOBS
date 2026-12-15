"""Solver-free certificates for generic acquisition and robustness extensions."""
from fractions import Fraction as Q
from collections import defaultdict
from math import comb
from .common import model,loss,tv_radius,key,subset_keys,classify,need
from .protocol import dimensions

def verify_robust(o):
    from .verify import verify_audit
    a=o['audit'];v=verify_audit(a);K,g,s=model(a['K'],a['g'],a['s']);n=len(g);R=list(map(Q,o['radii']));need(len(R)==n and all(0<=x<=1 for x in R),'row radii');need(Q(a['epsilon'])==0,'unexpected scalar inflation')
    G=max(g)-min(g);legacy_eta=max(G*r/z for r,z in zip(R,s));by={};old={}
    for J in subset_keys(n,a['mode']):
        j=key(J);c=a['certs'][j];gs=[g[i] for i in J];lo,hi=min(gs),max(gs);act=[min(hi,max(lo,Q(x))) for x in c['a']];p=list(map(Q,c['p']));D,U=Q(c['D']),Q(c['U']);Lj=loss([K[i] for i in J],gs,[s[i] for i in J],act)
        # Uniform over all clipped actions, then averaged by certified dual prior.
        e=[R[i]*max(g[i]-lo,hi-g[i])/s[i] for i in J]
        lower=max(Q(0),D-sum(x*y for x,y in zip(p,e)))
        # Frozen primal policy: exact range of its loss across outputs, not global target range.
        up=[]
        for h,i in enumerate(J):
            z=[abs(x-g[i])/s[i] for x in act];up.append(Lj[h]+R[i]*(max(z)-min(z)))
        # Constant policy valid for all distributions; interval intersection condition.
        constant=max(abs(g[i]-g[h])/(s[i]+s[h]) for i in J for h in J)
        upper=min(max(up),constant,U+legacy_eta);lower=max(lower,D-legacy_eta);need(lower<=upper,'robust bounds')
        by[j]=[lower,upper];old[j]=[max(Q(0),D-legacy_eta),U+legacy_eta]
    # Monotonicity by inclusion: all solved subfamilies are contained in the full family.
    full=key(range(n));by[full][0]=max(v[0] for v in by.values())
    for interval in by.values():interval[1]=min(interval[1],by[full][1]);need(interval[0]<=interval[1],'robust monotonicity')
    def aggregate(B):
        global_=B[key(range(n))];d=dict(risk=global_,status=classify(*global_,Q(a['threshold'])))
        if a['mode']!='global' and n>=2:
            pair=[max(x[k] for j,x in B.items() if len(j.split(','))==2) for k in (0,1)];d['pair']=pair;d['excess']=[max(Q(0),global_[0]-pair[1]),global_[1]-pair[0]];t=Q(a['threshold']);d['discordance']='certified' if pair[1]<=t<global_[0] else 'excluded' if pair[0]>t or global_[1]<=t else 'inconclusive'
        if a['mode']=='full':d['profile']=[[max(x[b] for j,x in B.items() if len(j.split(','))<=k) for b in (0,1)] for k in range(1,n+1)]
        return d
    return dict(certificates=v['certificates'],exact=v['exact'],empirical=v['summary'],robust=aggregate(by),uniform=aggregate(old),row_radii=R,subsets=by)

def convolution_histogram(K,r):
    """Independent multinomial reconstruction by sequential convolution, no factorials."""
    n,m=len(K),len(K[0]);need(type(r)is int and 1<=r<=100 and m<=64,'draw/category limit');dimensions(n,comb(r+m-1,m-1));rows=[];H=None
    for row in K:
        # Retain even zero-probability cells so ordering and alphabet are verified.
        D={(0,)*m:Q(1)}
        for _ in range(r):
            E=defaultdict(Q)
            for h,p in D.items():
                for v,q in enumerate(row):
                    x=list(h);x[v]+=1;E[tuple(x)]+=p*q
            D=E
        keys=sorted(D);need(H is None or H==keys,'histogram alignment');H=keys;rows.append([D[h] for h in H])
    return H,rows

def verify_repeated(o):
    from .verify import same
    K,g,s=model(o['K'],o['g'],o['s']);C=o['counts'];alpha=Q(o['alpha']);need(0<alpha<1,'confidence')
    if C is not None:
        need(len(C)==len(K) and all(len(c)==len(K[0]) and all(type(x)is int and x>=0 for x in c) and sum(c)>0 for c in C),'counts');need(K==[[Q(x,sum(c)) for x in c] for c in C],'empirical alignment');R=[tv_radius(sum(c),len(K[0]),len(K),alpha) for c in C]
    else:R=[Q(0)]*len(K)
    ds=o['draws'];need(ds==sorted(set(ds)) and bool(ds) and len(ds)<=12 and len(ds)==len(o['items']),'draw grid');items=[];prev=None;checks=0;total=exact=0
    policy=None
    for r,item in zip(ds,o['items']):
        need(r==item['draws'],'draw mismatch');H,P=convolution_histogram(K,r);need(same(H,item['histograms']),'histogram mismatch');z=item['report'];a=z['audit'];need(model(a['K'],a['g'],a['s'])==(P,g,s),'product alignment');need(same(z['radii'],[1-(1-t)**r for t in R]),'product radius');current=(a['mode'],Q(a['threshold']),Q(a['tol']));need(policy is None or current==policy,'audit policy mismatch');policy=current;v=verify_robust(z);total+=v['certificates'];exact+=v['exact'];p=v['empirical'].get('profile',[v['empirical']['risk']]);
        if prev is not None:
            need(len(p)==len(prev),'profile alignment');need(all(x[0]<=y[1] for x,y in zip(p,prev)),'monotonicity contradiction');checks+=sum(x[1]<=y[0] for x,y in zip(p,prev))
        prev=p;items.append(dict(draws=r,cells=len(H),report=v))
    return dict(certificates=total,exact=exact,confidence=None if C is None else 1-alpha,monotonicity_confirmed=checks,items=items)

def verify_allocation(o):
    g=list(map(Q,o['g']));s=list(map(Q,o['s']));m=o['m'];B=o['budget'];N=o['allocation'];n=len(g);alpha=Q(o['alpha']);need(0<n<=500 and len(s)==len(N)==n and min(s)>0 and type(m)is int and 1<=m<=2000 and type(B)is int and n<=B<=100000 and all(type(x)is int and x>=1 for x in N) and sum(N)==B,'allocation contract')
    w=[max(x-min(g),max(g)-x)/z for x,z in zip(g,s)]
    def f(i,k):return w[i]*tv_radius(k,m,n,alpha)
    T=max(f(i,k) for i,k in enumerate(N));required=[]
    # Independent optimality proof: for a strict improvement each row needs at least this many observations.
    for i in range(n):
        if f(i,B)>=T:required.append(B+1);continue
        lo,hi=1,B
        while lo<hi:
            mid=(lo+hi)//2
            if f(i,mid)<T:hi=mid
            else:lo=mid+1
        required.append(lo)
    need(sum(required)>B,'allocation not optimal');uniform=[B//n+int(i<B%n) for i in range(n)];return dict(certificates=0,exact=0,allocation=N,uniform=uniform,optimal_radius=T,uniform_radius=max(f(i,k) for i,k in enumerate(uniform)),strict_improvement_minimum=required,budget=B,confidence=1-alpha,objective='max weighted outward-rounded row TV radius; fixed design')
