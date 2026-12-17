"""Anytime-valid finite selection inference using rational alpha spending.
The verifier recomputes confidence bounds and checks every LP certificate.
Sampling assumptions are external: predictable stratum choice, bounded draws,
constant conditional means (categorical probabilities for kernel draws).
"""
from fractions import Fraction as Q
from .selection_obstruction import _q, _require, stochastic_profile, verify_stochastic
from .selection_adaptive_inference import _radius
from .protocol import canonical


def confidence_radius(n, coordinates, alpha='1/20', grid=10000):
    """Two-sided Hoeffding with alpha/(coordinates*n*(n+1)); n=0 is vacuous."""
    a=_q(alpha)
    _require(type(n) is int and n>=0 and type(coordinates) is int and coordinates>0 and 0<a<1 and type(grid) is int and 1<=grid<=10**6,'invalid confidence settings')
    if n==0:return Q(1),None
    ratio=Q(2*coordinates*n*(n+1),1)/a
    h=max(0,ratio.numerator.bit_length()-ratio.denominator.bit_length())
    while Q(2**h)<ratio:h+=1
    _require(h<=4096,'confidence exponent cap')
    return _radius(n,h,grid),h


def _spec(n,m,q,bound,alpha,grid,K,regret):
    _require(all(type(v) is int and v>0 for v in (n,m,q)) and n*m*q<=100000,'invalid dimensions')
    B=_q(bound);a=_q(alpha)
    _require(B>0 and type(regret) is bool,'invalid bound/regret')
    D=n*m*q+(n*m if K is None else 0)
    confidence_radius(0,D,a,grid)
    if K is not None:
        K=[list(map(_q,r)) for r in K];_require(len(K)==n and all(len(r)==m and min(r)>=0 and sum(r)==1 for r in K),'invalid known kernel')
    return B,a,D,K


def _envelope(lo,hi,regret):
    if not regret:return lo,hi
    q=len(lo)
    return ([max(Q(0),lo[j]-min((hi[b] for b in range(q) if b!=j),default=lo[j])) for j in range(q)],
            [max(Q(0),hi[j]-min((lo[b] for b in range(q) if b!=j),default=hi[j])) for j in range(q)])


def _prepare(n,m,q,events,looks,*,bound,alpha,grid,K,regret,max_subsets,threshold,target,precision):
    B,a,D,K=_spec(n,m,q,bound,alpha,grid,K,regret)
    _require(type(max_subsets) is int and 0<max_subsets<=100000,'invalid subset cap')
    _require(isinstance(events,(list,tuple)) and len(events)<=100000,'event cap')
    _require(isinstance(looks,(list,tuple)) and 0<len(looks)<=1000 and all(type(t) is int and 0<=t<=len(events) for t in looks) and list(looks)==sorted(set(looks)) and looks[-1]==len(events),'invalid looks: require increasing batch prefixes ending at transcript length')
    _require(target in ('risk','collective_excess'),'invalid target')
    th=None if threshold is None else _q(threshold); pr=None if precision is None else _q(precision)
    _require((th is None or th>=0) and (pr is None or pr>=0),'invalid stopping tolerance')
    parsed=[]; total=0
    # A batch is a predetermined number of successive draws from one stratum.
    # Run-length encoding is just a compact representation of actual draws.
    for e in events:
        _require(isinstance(e,dict) and e.get('kind') in ('kernel','loss'),'invalid event')
        kind=e['kind']; fields={'kind','scenario','runs'}|({'context','action'} if kind=='loss' else set())
        _require(set(e)==fields,'invalid event fields')
        i=e['scenario']; _require(type(i) is int and 0<=i<n,'invalid scenario')
        if kind=='loss':
            x=e['context'];j=e['action'];_require(type(x) is int and 0<=x<m and type(j) is int and 0<=j<q,'invalid loss stratum')
        else:
            _require(K is None,'kernel observations for known kernel');x=j=None
        _require(isinstance(e['runs'],(list,tuple)) and bool(e['runs']),'empty batch')
        runs=[]
        for v,c in e['runs']:
            _require(type(c) is int and c>0,'invalid multiplicity');total+=c;_require(total<=10**8,'draw cap')
            if kind=='kernel':_require(type(v) is int and 0<=v<m,'invalid categorical observation')
            else:v=_q(v);_require(0<=v<=B,'loss outside bound')
            runs.append((v,c))
        parsed.append((kind,i,x,j,runs))
    return B,a,D,K,th,pr,parsed


def _snapshots(n,m,q,events,looks,*,bound,alpha,grid,K,regret,max_subsets,threshold,target,precision):
    B,a,D,K,th,pr,parsed=_prepare(n,m,q,events,looks,bound=bound,alpha=alpha,grid=grid,K=K,regret=regret,max_subsets=max_subsets,threshold=threshold,target=target,precision=precision)
    kc=[[0]*m for _ in range(n)];lc=[[[0]*q for _ in range(m)] for _ in range(n)];ls=[[[Q(0)]*q for _ in range(m)] for _ in range(n)]
    kl=[[Q(0)]*m for _ in range(n)];ku=[[Q(1)]*m for _ in range(n)]
    ml=[[[Q(0)]*q for _ in range(m)] for _ in range(n)];mu=[[[B]*q for _ in range(m)] for _ in range(n)]
    if K is not None:kl=[r.copy() for r in K];ku=[r.copy() for r in K]
    def update(l,u,mean,count,scale):
        r,_=confidence_radius(count,D,a,grid);r*=scale
        return max(l,mean-r),min(u,mean+r)
    lookset=set(looks); draws=0
    for t in range(len(parsed)+1):
        if t:
            kind,i,x,j,runs=parsed[t-1];c=sum(k for _,k in runs);draws+=c
            if kind=='kernel':
                for v,k in runs:kc[i][v]+=k
                s=sum(kc[i]);
                for v in range(m):kl[i][v],ku[i][v]=update(kl[i][v],ku[i][v],Q(kc[i][v],s),s,Q(1))
            else:
                lc[i][x][j]+=c;ls[i][x][j]+=sum(v*k for v,k in runs)
                ml[i][x][j],mu[i][x][j]=update(ml[i][x][j],mu[i][x][j],ls[i][x][j]/lc[i][x][j],lc[i][x][j],B)
        bad=any(sum(l)>1 or sum(u)<1 or any(x>y for x,y in zip(l,u)) for l,u in zip(kl,ku)) or any(ml[i][x][j]>mu[i][x][j] for i in range(n) for x in range(m) for j in range(q))
        if t not in lookset and not bad:continue
        # Copy all mutable rows; later batches must not alter historical certificates.
        meta=dict(batch=t,draws=draws,coordinates=D,kernel_counts=[r.copy() for r in kc],loss_counts=[[r.copy() for r in row] for row in lc],kernel_lower=[r.copy() for r in kl],kernel_upper=[r.copy() for r in ku],mean_lower=[[r.copy() for r in row] for row in ml],mean_upper=[[r.copy() for r in row] for row in mu])
        if bad:
            yield meta,None,None,None;return
        L=[];H=[]
        for i in range(n):
            lr=[];hr=[]
            for x in range(m):
                lo,hi=_envelope(ml[i][x],mu[i][x],regret)
                lr.append([m*kl[i][x]*v for v in lo]);hr.append([m*ku[i][x]*v for v in hi])
            L.append(lr);H.append(hr)
        yield meta,[[Q(1,m)]*m for _ in range(n)],L,H


def _row(meta,l,u,B,regret,target,threshold,precision):
    if l is None:return dict(meta,decision='inconsistent_confidence_set')
    p=[dict(k=x['k'],lower=x['lower'],upper=min(B,y['upper'])) for x,y in zip(l['profile'],u['profile'])]
    if regret:p[0].update(lower=Q(0),upper=Q(0))
    end=p[-1];pair=p[min(1,len(p)-1)]
    ex=[max(Q(0),end['lower']-pair['upper']),end['upper']-pair['lower']] if len(p)>2 else [Q(0),Q(0)]
    z=[end['lower'],end['upper']] if target=='risk' else ex
    _require(all(r['lower']<=r['upper'] for r in p) and ex[0]<=ex[1],'inconsistent bounds')
    th=None if threshold is None else _q(threshold);pr=None if precision is None else _q(precision)
    decision='continue'
    if th is not None and z[0]>th:decision='above_threshold'
    elif th is not None and z[1]<=th:decision='at_or_below_threshold'
    elif pr is not None and z[1]-z[0]<=pr:decision='precision_reached'
    return dict(meta,profile=p,collective_excess=ex,target_interval=z,decision=decision,critical_order_lower=max([1]+[r['k']+1 for r in p[:-1] if r['upper']<end['lower']]),critical_order_upper=l['helly_limit'],lower_game=l,upper_game=u)


def _run(n,m,q,events,looks,*,bound,alpha='1/20',grid=10000,K=None,regret=True,max_subsets=10000,threshold=None,target='risk',precision=None,result=None):
    rows=[]; old=None if result is None else result['looks']
    for meta,k,L,H in _snapshots(n,m,q,events,looks,bound=bound,alpha=alpha,grid=grid,K=K,regret=regret,max_subsets=max_subsets,threshold=threshold,target=target,precision=precision):
        l=u=None
        if old is not None:_require(len(rows)<len(old),'missing look')
        if k is not None:
            if old is None:l=stochastic_profile(k,L,regret=False,max_subsets=max_subsets);u=stochastic_profile(k,H,regret=False,max_subsets=max_subsets)
            else:
                r=old[len(rows)];l=verify_stochastic(k,L,r['lower_game']['records'],regret=False,max_subsets=max_subsets);u=verify_stochastic(k,H,r['upper_game']['records'],regret=False,max_subsets=max_subsets)
        r=_row(meta,l,u,_q(bound),regret,target,threshold,precision);rows.append(r)
        if r['decision']!='continue':break
    _require(bool(rows),'no looks')
    last=rows[-1];z=dict(confidence=1-_q(alpha),method='dyadic-hoeffding-alpha-spending-v1',target=target,looks=rows,stop_batch=last['batch'],stop_draws=last['draws'],unused_batches=len(events)-last['batch'],status=last['decision'] if last['decision']!='continue' else 'sampling_exhausted_inconclusive',assumptions='Fixed finite scenarios, alphabet and actions; predictable sampling strata, bounded draws with constant conditional means/probabilities given past; no informative missingness, distribution shift or transfer to new scenarios. Coverage is simultaneous over all local sample counts and not conditional on a positive decision.')
    if result is not None:_require(canonical(z)==canonical(result),'anytime certificate mismatch')
    return z


def anytime_profile(n,m,q,events,looks,**kw):
    return _run(n,m,q,events,looks,**kw)


def verify_anytime_profile(n,m,q,events,looks,result,**kw):
    return _run(n,m,q,events,looks,result=result,**kw)
