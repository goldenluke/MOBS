"""Rational contracts for finite nonstationary joint-kernel inference.
Time refers to a common known clock; episodes reset the physical state.
No transition/emission factorization. All bounds are outer enclosures.
"""
from fractions import Fraction as Q
from collections import Counter, defaultdict
from itertools import combinations
from .protocol import need, canonical
from .adaptive_contract import rat
from .pomdp_contract import (shape, distribution, word, tighten, split, vm, ratio,
    reference_prefix, _product_cap, center_box, Basis)
Z=Q(0); O=Q(1)

def prepare(n_states, actions, observations, horizon, episodes, *, starts=None,
            initial=None, blocks=None, variation=None, alpha='1/20', queries=None,
            splits=64, tol='1/1000000'):
    n,A,B=shape(n_states,actions,observations)
    need(type(horizon)is int and 1<=horizon<=32,'clock horizon')
    E=[word(e,A,B) for e in episodes];need(len(E)<=128 and sum(map(len,E))<=256,'data limit')
    starts=[0]*len(E) if starts is None else starts[:]
    need(len(starts)==len(E) and all(type(t)is int and 0<=t<=horizon and t+len(e)<=horizon for t,e in zip(starts,E)),'episode clock')
    blocks=list(range(horizon)) if blocks is None else blocks[:]
    need(len(blocks)==horizon and all(type(x)is int and x>=0 for x in blocks),'block labels')
    # canonical labels, arbitrary equality sharing, not just contiguous blocks
    labels={}; blocks=[labels.setdefault(x,len(labels)) for x in blocks]
    I=None if initial is None else distribution(initial,n)
    V=None if variation is None else rat(variation);need(V is None or 0<=V<=horizon-1,'variation budget')
    alpha,tol=rat(alpha),rat(tol);need(0<alpha<1 and tol>=0 and type(splits)is int and 0<=splits<=4096,'settings')
    queries=[] if queries is None else [word(w,A,B) for w in queries]
    end=starts[-1]+len(E[-1]) if E else 0
    need(len(queries)<=32 and sum(map(len,queries))<=128 and all(end+len(w)<=horizon for w in queries),'query clock')
    need(n+len(labels)*len(A)*len(B)*n*n<=4096,'parameter size')
    need((splits+1)*(1+sum(len(e)*(len(e)+1)//2 for e in E)+sum(map(len,queries)))*n*n<=6000000,'work limit')
    return dict(n_states=n,actions=A,observations=B,horizon=horizon,episodes=E,starts=starts,initial=I,blocks=blocks,variation=V,alpha=alpha,queries=queries,splits=splits,tol=tol)

def dimensions(s):return s['n_states'],len(s['actions']),len(s['observations']),max(s['blocks'])+1

def rid(s,t,a,x):
    n,A,_,_=dimensions(s);return 1+(s['blocks'][t]*A+a)*n+x

def tv(p,q):return sum(abs(a-b) for a,b in zip(p,q))/2

def drift(s,rows):
    n,A,_,_=dimensions(s)
    return sum(max(tv(rows[rid(s,t,a,x)-1],rows[rid(s,t-1,a,x)-1]) for a in range(A) for x in range(n)) for t in range(1,s['horizon']))

def validate(s,m):
    n,A,B,K=dimensions(s);I=distribution(m['initial'],n);R=m['rows'];need(len(R)==K*A*n,'row count')
    R=[distribution(r,n*B) for r in R];need(s['initial'] is None or I==s['initial'],'initial constraint')
    need(s['variation'] is None or drift(s,R)<=s['variation'],'drift constraint')
    return dict(initial=I,rows=R)

def root(s):
    n,A,B,K=dimensions(s);I=s['initial'];return [(I[:],I[:]) if I is not None else ([Z]*n,[O]*n)]+[([Z]*(n*B),[O]*(n*B)) for _ in range(K*A*n)]

def drift_lower(s,box):
    n,A,_,_=dimensions(s)
    def dist(r,q):
        l,u=box[r];a,b=box[q]
        return max(sum(max(Z,x-y) for x,y in zip(l,b)),sum(max(Z,x-y) for x,y in zip(a,u)))
    return sum(max(dist(rid(s,t,a,x),rid(s,t-1,a,x)) for a in range(A) for x in range(n)) for t in range(1,s['horizon']))

def drift_upper(s,box):
    n,A,_,_=dimensions(s)
    def dist(r,q):
        if r==q:return Z
        l,u=box[r];a,b=box[q]
        return min(O,sum(max(abs(x-w),abs(y-z)) for x,y,z,w in zip(l,u,a,b))/2)
    U=sum(max(dist(rid(s,t,a,x),rid(s,t-1,a,x)) for a in range(A) for x in range(n)) for t in range(1,s['horizon']))
    return min(U,s['variation']) if s['variation'] is not None else U

def constrain(s,box):
    if box is None:return None
    if s['variation']==0:
        n,A,B,K=dimensions(s);box=[(l[:],u[:]) for l,u in box]
        for i in range(A*n):
            ids=[1+k*A*n+i for k in range(K)];l=[max(box[r][0][j] for r in ids) for j in range(n*B)];u=[min(box[r][1][j] for r in ids) for j in range(n*B)]
            for r in ids:box[r]=(l[:],u[:])
        box=tighten(box)
    return box if box is not None and (s['variation'] is None or drift_lower(s,box)<=s['variation']) else None

def possible(s,box):return constrain(s,box) is not None

def point(s,box):
    R=[]
    for l,u in box:
        slack=sum(b-a for a,b in zip(l,u));R.append([a+(1-sum(l))*(b-a)/slack if slack else a for a,b in zip(l,u)])
    return dict(initial=R[0],rows=R[1:])

def forward(s,m,w,t,v=None):
    n,A,B,K=dimensions(s);v=m['initial'][:] if v is None else v[:]
    for a,o in w:
        i=s['actions'].index(a);j=s['observations'].index(o);v=vm(v,[m['rows'][rid(s,t,i,x)-1][j*n:(j+1)*n] for x in range(n)]);t+=1
    return v

def likelihood(s,m):
    L=O;p=[];v=m['initial'][:]
    for t,e in zip(s['starts'],s['episodes']):
        v=m['initial'][:]
        for j,z in enumerate(e):
            v=forward(s,m,[z],t+j,v);p.append(L*sum(v))
        L*=sum(v)
    return L,p,v

def interval_forward(s,box,w,t,start=None):
    n,A,B,K=dimensions(s);lo,hi=box[0] if start is None else start
    L,U=sum(lo),min(O,sum(hi))
    for a,o in w:
        i=s['actions'].index(a);j=s['observations'].index(o);off=j*n;R=[box[rid(s,t,i,x)] for x in range(n)]
        v=[sum(lo[x]*R[x][0][off+y] for x in range(n)) for y in range(n)]
        z=[sum(hi[x]*R[x][1][off+y] for x in range(n)) for y in range(n)]
        mn=[max(sum(l[off:off+n]),1-sum(u[:off]+u[off+n:])) for l,u in R]
        mx=[min(sum(u[off:off+n]),1-sum(l[:off]+l[off+n:])) for l,u in R]
        L,U=max(sum(v),L*min(mn)),min(O,sum(z),U*max(mx));lo=v;hi=[min(x,U) for x in z];t+=1
    return (lo,hi),(L,U)

def counts(s):
    n,A,B,K=dimensions(s);C=[[0]*B for _ in range(K*A)]
    for t,e in zip(s['starts'],s['episodes']):
        for a,o in e:
            C[rid(s,t,s['actions'].index(a),0)-1][s['observations'].index(o)]+=1;t+=1
    return C

def interval_likelihood(s,box):
    L,U=O,O;p=[]
    for t,e in zip(s['starts'],s['episodes']):
        for j in range(1,len(e)+1):
            _,(a,b)=interval_forward(s,box,e[:j],t);p.append((L*a,U*b))
        if e:L,U=p[-1]
    n,A,B,K=dimensions(s)
    if n==1:
        cap=O;cc=counts(s)
        if s['variation']==0:cc=[[sum(cc[k*A+a][j] for k in range(K)) for j in range(B)] for a in range(A)]
        for r,C in enumerate(cc):
            active=[i for i,c in enumerate(C) if c];l,u=box[r+1]
            cap*=_product_cap([C[i] for i in active],[l[i] for i in active],[u[i] for i in active])
        U=min(U,cap)
    else:
        groups=defaultdict(Counter)
        for t,e in zip(s['starts'],s['episodes']):
            if e:groups[t,tuple(a for a,o in e)][tuple(o for a,o in e)]+=1
        cap=O
        for (t,a),C in groups.items():
            b=[interval_forward(s,box,list(zip(a,o)),t)[1] for o in C]
            cap*=_product_cap(list(C.values()),[x for x,y in b],[y for x,y in b])
        U=min(U,cap)
    if p:p[-1]=(p[-1][0],U)
    return U,p

def confident(s,p,refs):return all(u>=s['alpha']*r for (_,u),r in zip(p,refs))

def end_history(s):return (s['starts'][-1],s['episodes'][-1]) if s['episodes'] else (0,[])

def smoothing_box(s,box,w,t,l,u):
    """Enclose smoothed physical-state probabilities on one complete episode."""
    n,A,B,K=dimensions(s);backlo=[O]*n;backhi=[O]*n;out=[]
    for j in range(len(w),-1,-1):
        (lo,hi),_=interval_forward(s,box,w[:j],t)
        out.append([ratio(a*c,b*d,l,u) for a,b,c,d in zip(lo,hi,backlo,backhi)])
        if j:
            a,o=w[j-1];i=s['actions'].index(a);k=s['observations'].index(o)*n
            R=[box[rid(s,t+j-1,i,x)] for x in range(n)]
            backlo=[sum(r[0][k+y]*backlo[y] for y in range(n)) for r in R]
            backhi=[min(O,sum(r[1][k+y]*backhi[y] for y in range(n))) for r in R]
    return list(reversed(out))

def evaluate(s,candidate,history):
    m=validate(s,candidate);D,cp,_=likelihood(s,m);need(len(history)<=s['splits'],'split budget');refs=reference_prefix(s)
    leaves={1:tighten(root(s))};pruned=0
    for h in history:
        need(isinstance(h,list) and len(h)==3 and type(h[0])is int and h[0] in leaves,'split coverage');i,r,j=h
        for k,b in enumerate(split(leaves.pop(i),r,j)):
            b=constrain(s,b)
            if b is not None:leaves[2*i+k]=b
            else:pruned+=1
    U=Z;C=[]
    for box in leaves.values():
        u,p=interval_likelihood(s,box);U=max(U,u)
        if confident(s,p,refs):C.append(box)
    need(D<=U,'likelihood bounds');n,A,B,K=dimensions(s);t,last=end_history(s);posterior=[];pred=[];smooth=[]
    for box in C:
        (lo,hi),(l,u)=interval_forward(s,box,last,t);l=max(l,s['alpha']*refs[-1] if last else O)
        if l>u or u==0:continue
        post=[(O,O)] if n==1 else [ratio(a,b,l,u) for a,b in zip(lo,hi)]
        posterior.append(post);q=[]
        for w in s['queries']:
            a,b=ratio(*interval_forward(s,box,w,t+len(last),(lo,hi))[1],l,u)
            c,d=interval_forward(s,box,w,t+len(last),([x[0] for x in post],[x[1] for x in post]))[1]
            q.append((max(a,c),min(b,d)))
        if any(a>b for a,b in q):posterior.pop();continue
        pred.append(q);smooth.append(smoothing_box(s,box,last,t,l,u))
    def envelope(v,m):return [[min(r[j][0] for r in v),max(r[j][1] for r in v)] for j in range(m)] if v else None
    R=[[[min(b[r][0][j] for b in C),max(b[r][1][j] for b in C)] for j in range(len(C[0][r][0]))] for r in range(len(C[0]))] if C else None
    return dict(bounds=[D,U],status='optimal' if D==U else 'bounded',confidence=1-s['alpha'],candidate_in_confidence=all(p>=s['alpha']*r for p,r in zip(cp,refs)),confidence_boxes=len(C),leaves=len(leaves),drift_pruned=pruned,candidate_variation=drift(s,m['rows']),parameter_dimension=(n-1 if s['initial'] is None else 0)+K*A*n*(n*B-1),effective_dimension=(n-1 if s['initial'] is None else 0)+(1 if s['variation']==0 else K)*A*n*(n*B-1),row_bounds=R,variation_bounds=[min(drift_lower(s,b) for b in C),max(drift_upper(s,b) for b in C)] if C else None,posterior_bounds=envelope(posterior,n),smoothing_bounds=[envelope([v[j] for v in smooth],n) for j in range(len(last)+1)] if smooth else None,predictive_bounds=envelope(pred,len(s['queries'])),confidence_empty_certified=not C,certificates=1,exact=int(D==U))

def verify_fit(job):
    s=prepare(**job['spec']);need(canonical(s)==canonical(job['spec']),'spec mismatch');r=evaluate(s,job['candidate'],job['splits']);need(canonical(r)==canonical(job['summary']),'fit summary mismatch');return r

def witness_values(s,m):
    m=validate(s,m);_,p,v=likelihood(s,m);need(sum(v)>0 and all(a>=s['alpha']*b for a,b in zip(p,reference_prefix(s))),'confidence witness')
    t,last=end_history(s);v=[x/sum(v) for x in v];return v,[sum(forward(s,m,w,t+len(last),v)) for w in s['queries']],[drift(s,m['rows'])/max(1,s['horizon']-1)]

def recovery(fit,witnesses):
    r=verify_fit(fit);s=prepare(**fit['spec']);need(len(witnesses)<=128,'witness count');vals=[witness_values(s,m) for m in witnesses];out={}
    for i,(key,simplex) in enumerate([('posterior_bounds',True),('predictive_bounds',False),('variation_bounds',False)]):
        outer=r[key]
        if key=='variation_bounds' and outer is not None:outer=[[v/max(1,s['horizon']-1) for v in outer]]
        if outer is None:out[key]=None;continue
        U,a=center_box(outer,simplex);inner=[[min(v[i][j] for v in vals),max(v[i][j] for v in vals)] for j in range(len(outer))] if vals else None
        D=center_box(inner,simplex)[0] if inner is not None else Z;need(D<=U,'recovery bounds');out[key]=dict(bounds=[D,U],estimate=a,inner=inner,outer=outer,exact=bool(vals) and D==U)
    rs=[v for v in out.values() if v is not None];return dict(recovery=out,witnesses=len(vals),certificates=1+len(rs),exact=r['exact']+sum(v['exact'] for v in rs))

def partitions(H,S):
    need(type(S)is int and 0<=S<H,'switch budget');need(sum(__import__('math').comb(H-1,j) for j in range(S+1))<=64,'partition limit')
    return [[sum(t>=b for b in c) for t in range(H)] for j in range(S+1) for c in combinations(range(1,H),j)]

def union_summary(fits,S):
    need(bool(fits),'empty union');s=prepare(**fits[0]['spec']);P=partitions(s['horizon'],S);need(len(fits)==len(P),'partition coverage')
    R=[]
    for f,p in zip(fits,P):
        ss=prepare(**f['spec']);need(ss==dict(s,blocks=p),'partition alignment');R.append(verify_fit(f))
    D=max(r['bounds'][0] for r in R);U=max(r['bounds'][1] for r in R)
    return dict(bounds=[D,U],status='optimal' if D==U else 'bounded',partitions=len(P),not_excluded_partitions=[p for p,r in zip(P,R) if not r['confidence_empty_certified']],confidence=1-s['alpha'],certificates=1+sum(r['certificates'] for r in R),exact=int(D==U)+sum(r['exact'] for r in R))

def equivalence(s,m1,m2):
    """Layer-specific reachable basis; no stationary word-length shortcut."""
    m1,m2=validate(s,m1),validate(s,m2);n,A,B,K=dimensions(s);basis=[(m1['initial']+[-x for x in m2['initial']],[])];ranks=[]
    for t in range(s['horizon']):
        b=Basis();next=[]
        for v,w in basis:
            for a in s['actions']:
                for o in s['observations']:
                    z=forward(s,m1,[[a,o]],t,v[:n])+forward(s,m2,[[a,o]],t,v[n:]);word_=w+[[a,o]]
                    if sum(z):return dict(equivalent=False,word=word_,probabilities=[sum(forward(s,m1,word_,0)),sum(forward(s,m2,word_,0))],certificates=1,exact=1)
                    if b.insert(z):next.append((z,word_))
        ranks.append(len(next));basis=next
    d=[drift(s,m['rows']) for m in (m1,m2)]
    return dict(equivalent=True,layer_ranks=ranks,variation_values=d,variation_minimax_radius=abs(d[0]-d[1])/2,certificates=1,exact=1)

def order_summary(fits):
    need(1<=len(fits)<=8,'order count');s=prepare(**fits[0]['spec']);R=[];N=[]
    need(s['initial'] is None,'order scan requires unknown initial')
    for f in fits:
        ss=prepare(**f['spec']);need(ss==dict(s,n_states=ss['n_states']),'order alignment');N.append(ss['n_states']);R.append(verify_fit(f))
    need(len(set(N))==len(N),'duplicate orders');D=max(r['bounds'][0] for r in R);U=max(r['bounds'][1] for r in R)
    return dict(bounds=[D,U],status='optimal' if D==U else 'bounded',state_counts=N,not_excluded_orders=[n for n,r in zip(N,R) if not r['confidence_empty_certified']],confidence=1-s['alpha'],certificates=1+sum(r['certificates'] for r in R),exact=int(D==U)+sum(r['exact'] for r in R))

def bernoulli_rate(counts):
    """Independent coordinates p_t, fixed independent repetitions at each time.
    Exact minimax average squared risk via product least-favourable priors.
    Irrational terms enclosed using rational square-root brackets.
    """
    from math import isqrt
    need(isinstance(counts,list) and 1<=len(counts)<=10000 and all(type(k)is int and 0<=k<=10**9 for k in counts) and len(set(counts))<=64,'sample counts')
    D=10**12;levels=[]
    for n in counts:
        a=isqrt(n*D*D);lo=Q(a,D);hi=lo if a*a==n*D*D else Q(a+1,D)
        levels.append([1/(4*(1+hi)**2),1/(4*(1+lo)**2)])
    bounds=[sum(z[j] for z in levels)/len(counts) for j in (0,1)]
    return dict(bounds=bounds,per_time_bounds=levels,exact=int(bounds[0]==bounds[1]),certificates=1,status='optimal' if bounds[0]==bounds[1] else 'bounded')

def verify(job):
    k=job['kind']
    if k=='fit_temporal_pomdp':return verify_fit(job)
    if k=='temporal_pomdp_recovery':r=recovery(job['fit'],job['witnesses'])
    elif k=='temporal_pomdp_switch_scan':r=union_summary(job['fits'],job['max_switches'])
    elif k=='temporal_pomdp_order_scan':r=order_summary(job['fits'])
    elif k=='temporal_bernoulli_rate':r=bernoulli_rate(job['counts'])
    elif k=='temporal_pomdp_equivalence':r=equivalence(prepare(**job['spec']),*job['models'])
    else:raise ValueError('unknown temporal job')
    need(canonical(r)==canonical(job['summary']),'summary mismatch');return r
