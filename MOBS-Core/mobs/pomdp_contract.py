"""Exact finite controlled hidden-kernel contracts; standard library only.
All rows are joint (observation,next-state) categorical distributions.
"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter,defaultdict
from .protocol import need, canonical
from .adaptive_contract import rat

ZERO=Q(0); ONE=Q(1)

def alphabet(v):
    need(isinstance(v,list) and 1<=len(v)<=8 and all(isinstance(x,str) and x for x in v) and len(set(v))==len(v),'alphabet')
    return v[:]

def distribution(v,m):
    need(isinstance(v,list) and len(v)==m,'row length')
    v=list(map(rat,v));need(min(v)>=0 and sum(v)==1,'stochastic row');return v

def shape(n,A,O):
    need(type(n)is int and 1<=n<=12,'state count 1..12');A=alphabet(A);O=alphabet(O)
    need(n*n*len(A)*len(O)+n<=2048,'kernel size limit');return n,A,O

def model(m):
    n,A,O=shape(m['n_states'],m['actions'],m['observations']);I=distribution(m['initial'],n)
    rows=m['rows'];need(isinstance(rows,list) and len(rows)==len(A)*n,'kernel row count')
    return dict(n_states=n,actions=A,observations=O,initial=I,rows=[distribution(r,n*len(O)) for r in rows])

def word(w,A,O):
    need(isinstance(w,list) and len(w)<=128 and all(isinstance(x,(list,tuple)) and len(x)==2 and x[0] in A and x[1] in O for x in w),'invalid trace')
    return [list(x) for x in w]

def matrix(m,a,o):
    n=m['n_states'];i=m['actions'].index(a);j=m['observations'].index(o)
    return [r[j*n:(j+1)*n] for r in m['rows'][i*n:(i+1)*n]]

def vm(v,M):return [sum(v[i]*M[i][j] for i in range(len(v))) for j in range(len(M[0]))]
def mv(M,v):return [sum(x*y for x,y in zip(r,v)) for r in M]
def forward(m,w,initial=None):
    v=m['initial'][:] if initial is None else initial[:]
    for a,o in w:v=vm(v,matrix(m,a,o))
    return v

def likelihood(m,episodes):
    L=ONE;prefix=[];v=m['initial'][:]
    for ep in episodes:
        v=m['initial'][:]
        for a,o in ep:
            v=vm(v,matrix(m,a,o));prefix.append(L*sum(v))
        L*=sum(v)
    return L,prefix,v

def uniform(n,A,O,I=None):
    return dict(n_states=n,actions=A,observations=O,initial=[Q(1,n)]*n if I is None else I,rows=[[Q(1,n*len(O))]*(n*len(O)) for _ in range(n*len(A))])

def prepare(n_states,actions,observations,episodes,initial=None,alpha='1/20',queries=None,splits=128,tol='1/1000000'):
    n,A,O=shape(n_states,actions,observations);I=None if initial is None else distribution(initial,n)
    need(isinstance(episodes,list) and len(episodes)<=128,'episode count');E=[word(w,A,O) for w in episodes];need(sum(map(len,E))<=256,'total log limit')
    queries=[] if queries is None else [word(w,A,O) for w in queries];need(len(queries)<=32 and sum(map(len,queries))<=128,'query limit')
    alpha,tol=rat(alpha),rat(tol);need(0<alpha<1 and tol>=0 and type(splits)is int and 0<=splits<=4096,'inference settings')
    need((splits+1)*(1+sum(len(ep)*(len(ep)+1)//2 for ep in E)+sum(map(len,queries)))*n*n<=12000000,'fit work limit')
    return dict(n_states=n,actions=A,observations=O,episodes=E,initial=I,alpha=alpha,queries=queries,splits=splits,tol=tol)

def validate_candidate(s,m):
    m=model(m);need(all(m[k]==s[k] for k in ('n_states','actions','observations')) and (s['initial'] is None or m['initial']==s['initial']),'candidate alignment');return m

def root(s):
    n,A,O=s['n_states'],s['actions'],s['observations'];I=s['initial'];r=n*len(O)
    return [(I[:],I[:]) if I is not None else ([ZERO]*n,[ONE]*n)]+[([ZERO]*r,[ONE]*r) for _ in range(n*len(A))]

def tighten(box):
    out=[]
    for l,u in box:
        sl,su=sum(l),sum(u)
        if sl>1 or su<1 or any(a>b for a,b in zip(l,u)):return None
        ll=[max(a,1-su+b) for a,b in zip(l,u)];uu=[min(b,1-sl+a) for a,b in zip(l,u)]
        if any(a>b for a,b in zip(ll,uu)):return None
        out.append((ll,uu))
    return out

def split(box,r,j):
    need(type(r)is int and 0<=r<len(box) and type(j)is int and 0<=j<len(box[r][0]),'split index')
    l,u=box[r];need(l[j]<u[j],'degenerate split');mid=(l[j]+u[j])/2
    lo=[(a[:],b[:]) for a,b in box];hi=[(a[:],b[:]) for a,b in box];lo[r][1][j]=mid;hi[r][0][j]=mid
    return tighten(lo),tighten(hi)

def point(s,box):
    rows=[]
    for l,u in box:
        # distribute residual proportional to available slack, exactly feasible
        R=1-sum(l);W=sum(b-a for a,b in zip(l,u));rows.append([a+R*(b-a)/W if W else a for a,b in zip(l,u)])
    return dict(n_states=s['n_states'],actions=s['actions'],observations=s['observations'],initial=rows[0],rows=rows[1:])

def interval_forward(s,box,w,start=None):
    n=s['n_states'];A=s['actions'];O=s['observations'];lo,hi=box[0] if start is None else start
    lo,hi=lo[:],hi[:];Llo,Lhi=max(ZERO,sum(lo)),min(ONE,sum(hi))
    for a,o in w:
        i=A.index(a);j=O.index(o);R=box[1+i*n:1+(i+1)*n];off=j*n
        # interval products; row normalization also bounds the probability of the chosen observation
        v=[sum(lo[x]*R[x][0][off+y] for x in range(n)) for y in range(n)]
        z=[sum(hi[x]*R[x][1][off+y] for x in range(n)) for y in range(n)]
        mn=[max(sum(l[off:off+n]),1-sum(u[:off]+u[off+n:])) for l,u in R]
        mx=[min(sum(u[off:off+n]),1-sum(l[:off]+l[off+n:])) for l,u in R]
        Llo=max(sum(v),Llo*min(mn));Lhi=min(ONE,sum(z),Lhi*max(mx))
        lo=v;hi=[min(t,Lhi) for t in z]
    return (lo,hi),(Llo,Lhi)

def _product_cap(counts,lower,upper):
    """Max product of positive-count probabilities in a box with sum <= 1.
    Exact water filling; unused categories absorb residual mass.
    """
    if not counts:return ONE
    if any(u==0 for u in upper):return ZERO
    need(sum(lower)<=1 and all(0<=a<=b<=1 for a,b in zip(lower,upper)),'inconsistent probability intervals')
    if sum(upper)<=1:return _pow_product(upper,counts)
    # p_i = clip(c_i*t,L_i,U_i); locate linear segment containing sum=1.
    breaks=sorted({ZERO}|{a/c for a,c in zip(lower,counts)}|{b/c for b,c in zip(upper,counts)})
    def clip(t):return [max(a,min(b,c*t)) for a,b,c in zip(lower,upper,counts)]
    for left,right in zip(breaks,breaks[1:]):
        x,y=clip(left),clip(right);sx,sy=sum(x),sum(y)
        if sx==1:return _pow_product(x,counts)
        if sx<1<=sy:
            return _pow_product([a+(b-a)*(1-sx)/(sy-sx) for a,b in zip(x,y)],counts)
    need(sum(clip(breaks[-1]))==1,'water filling');return _pow_product(clip(breaks[-1]),counts)

def _pow_product(p,c):
    z=ONE
    for x,n in zip(p,c):z*=x**n
    return z

def group_upper(s,box):
    # Even for logged adaptive actions, these are probabilities under fixed action
    # sequences, each summing to one over observation words. No iid assumption
    # on the selection of schedules is needed for this algebraic bound.
    groups=defaultdict(Counter)
    for ep in s['episodes']:
        if ep:groups[tuple(a for a,o in ep)][tuple(o for a,o in ep)]+=1
    U=ONE
    for a,C in groups.items():
        bounds=[interval_forward(s,box,list(zip(a,o)))[1] for o in C]
        U*=_product_cap(list(C.values()),[l for l,u in bounds],[u for l,u in bounds])
    return U

def interval_likelihood(s,box):
    L,U=ONE,ONE;prefix=[]
    if s['n_states']==1:
        C={a:[0]*len(s['observations']) for a in s['actions']};current=ONE
        for ep in s['episodes']:
            for a,o in ep:
                C[a][s['observations'].index(o)]+=1
                U=ONE
                for j,x in enumerate(C.values()):
                    active=[i for i,c in enumerate(x) if c];l,u=box[j+1]
                    U*=_product_cap([x[i] for i in active],[l[i] for i in active],[u[i] for i in active])
                prefix.append((ZERO,U))
        return (ZERO,U),prefix
    for ep in s['episodes']:
        for t in range(1,len(ep)+1):
            _,(a,b)=interval_forward(s,box,ep[:t]);prefix.append((L*a,U*b))
        if ep:L,U=prefix[-1]
    U=min(U,group_upper(s,box))
    if prefix:prefix[-1]=(prefix[-1][0],U)
    return (L,U),prefix

def reference_prefix(s):
    # Fixed before data: mixture of iid uniform and KT predictor, using the
    # current action and preceding observation (or reset marker) as context.
    m=len(s['observations']);C=defaultdict(Counter);L=ONE;out=[];t=0
    for ep in s['episodes']:
        prev=None
        for a,o in ep:
            row=C[a,prev];L*=Q(2*row[o]+1,2*sum(row.values())+m);row[o]+=1;t+=1
            out.append((L+Q(1,m**t))/2);prev=o
    return out

def confidence(s,prefix):return all(u>=s['alpha']*r for (_,u),r in zip(prefix,reference_prefix(s)))

def ratio(a,b,l,u):
    return (max(ZERO,a/u) if u else ZERO,min(ONE,b/l) if l else ONE)

def evaluate_fit(s,candidate,history):
    m=validate_candidate(s,candidate);D,cp,v=likelihood(m,s['episodes']);need(len(history)<=s['splits'],'split budget')
    leaves={1:tighten(root(s))}
    for h in history:
        need(isinstance(h,list) and len(h)==3 and type(h[0])is int and h[0] in leaves,'invalid split coverage')
        i,r,j=h;box=leaves.pop(i)
        for k,b in enumerate(split(box,r,j)):
            if b is not None:leaves[2*i+k]=b
    U=ZERO;C=[];confident=all(p>=s['alpha']*r for p,r in zip(cp,reference_prefix(s)))
    for b in leaves.values():
        (l,u),p=interval_likelihood(s,b);U=max(U,u)
        if confidence(s,p):C.append(b)
    if s['n_states']==1:
        counts={a:{o:0 for o in s['observations']} for a in s['actions']}
        for ep in s['episodes']:
            for a,o in ep:counts[a][o]+=1
        U=ONE
        for row in counts.values():
            N=sum(row.values())
            for c in row.values():
                if c:U*=Q(c,N)**c
    need(D<=U,'invalid likelihood enclosure')
    n=s['n_states'];last=s['episodes'][-1] if s['episodes'] else [];posterior=[];pred=[];row_bounds=[]
    if C:
        for r in range(len(C[0])):
            row_bounds.append([[min(b[r][0][j] for b in C),max(b[r][1][j] for b in C)] for j in range(len(C[0][r][0]))])
        for b in C:
            (lo,hi),(Llo,Lhi)=interval_forward(s,b,last)
            if not Lhi:continue
            # tighten likelihood denominator using confidence on last prefix: global prefix <= last-episode likelihood
            floor=s['alpha']*reference_prefix(s)[-1] if last else ONE
            Llo=max(Llo,floor)
            posterior.append([(ONE,ONE)] if n==1 else [ratio(a,z,Llo,Lhi) for a,z in zip(lo,hi)])
            post=posterior[-1]
            pbox=([x[0] for x in post],[x[1] for x in post])
            pp=[]
            for w in s['queries']:
                a,z=ratio(*interval_forward(s,b,w,(lo,hi))[1],Llo,Lhi)
                c,d=interval_forward(s,b,w,pbox)[1]
                pp.append((max(a,c),min(z,d)))
            pred.append(pp)
    def envelope(v,m):return [[min(row[j][0] for row in v),max(row[j][1] for row in v)] for j in range(m)] if v else None
    return dict(bounds=[D,U],status='optimal' if D==U else 'bounded',candidate_in_confidence=confident,confidence=1-s['alpha'],confidence_boxes=len(C),leaves=len(leaves),row_bounds=row_bounds if C else None,posterior_bounds=envelope(posterior,n),predictive_bounds=envelope(pred,len(s['queries'])),confidence_empty_certified=not C,certificates=1,exact=int(D==U))

def verify_pomdp_fit(job):
    s=prepare(**job['spec']);need(canonical(s)==canonical(job['spec']),'fit spec');r=evaluate_fit(s,job['candidate'],job['splits']);need(canonical(r)==canonical(job['summary']),'fit summary mismatch');return r

class Basis:
    def __init__(self):self.rows={}
    def insert(self,v):
        v=list(v)
        for i,w in sorted(self.rows.items()):
            if v[i]:v=[a-v[i]*b for a,b in zip(v,w)]
        j=next((i for i,x in enumerate(v) if x),None)
        if j is None:return False
        c=v[j];self.rows[j]=[a/c for a in v];return True

def equivalence(m1,m2):
    a,b=model(m1),model(m2);need(a['actions']==b['actions'] and a['observations']==b['observations'],'common alphabets');n=a['n_states'];m=b['n_states'];B=Basis();v=a['initial']+[-x for x in b['initial']];queue=[(v,[])];B.insert(v);i=0;symbols=list(product(a['actions'],a['observations']))
    while i<len(queue):
        v,w=queue[i];i+=1
        if sum(v):return dict(equivalent=False,witness=w,probabilities=[sum(v[:n]),-sum(v[n:])],reachable_rank=len(B.rows),length_bound=n+m-1)
        for x,y in symbols:
            z=vm(v[:n],matrix(a,x,y))+vm(v[n:],matrix(b,x,y))
            if B.insert(z):queue.append((z,w+[[x,y]]))
    return dict(equivalent=True,witness=None,probabilities=None,reachable_rank=len(B.rows),length_bound=n+m-1)

def predictive_rank(m):
    m=model(m);n=m['n_states'];symbols=list(product(m['actions'],m['observations']));B=Basis();B.insert(m['initial']);R=[m['initial']];i=0
    while i<len(R):
        v=R[i];i+=1
        for a,o in symbols:
            z=vm(v,matrix(m,a,o))
            if B.insert(z):R.append(z)
    C=Basis();C.insert([ONE]*n);S=[[ONE]*n];i=0
    while i<len(S):
        v=S[i];i+=1
        for a,o in symbols:
            z=mv(matrix(m,a,o),v)
            if C.insert(z):S.append(z)
    H=Basis()
    for v in R:H.insert([sum(a*b for a,b in zip(v,w)) for w in S])
    return dict(reachable_rank=len(R),observable_rank=len(S),predictive_rank=len(H.rows),states=n)

def functional(m,target):
    m=model(m);need(isinstance(target,dict),'target');kind=target['kind'];n=m['n_states']
    if kind=='mean_self_transition':
        a=m['actions'].index(target['action']);return sum(m['rows'][a*n+x][o*n+x] for x in range(n) for o in range(len(m['observations'])))/n
    if kind=='entry':
        need(type(target['state']) is int and type(target['next_state']) is int and 0<=target['state']<n and 0<=target['next_state']<n,'target indices');return m['rows'][m['actions'].index(target['action'])*n+target['state']][m['observations'].index(target['observation'])*n+target['next_state']]
    if kind=='initial':
        need(type(target['state']) is int and 0<=target['state']<n,'target index');return m['initial'][target['state']]
    raise ValueError('unknown target')

def analyze_models(models,target=None):
    need(isinstance(models,list) and 1<=len(models)<=16,'model count');M=[model(m) for m in models];E=[];groups=[]
    for i,m in enumerate(M):
        for j in range(i):E.append(dict(pair=[j,i],**equivalence(M[j],m)))
        for g in groups:
            if next(z for z in E if z['pair']==[g[0],i])['equivalent']:g.append(i);break
        else:groups.append([i])
    values=None;profile=None;lower=None
    if target is not None:
        values=[functional(m,target) for m in M];lower=max((max(values[i] for i in g)-min(values[i] for i in g))/2 for g in groups);profile=[ZERO]+[lower]*(len(M)-1)
    return dict(pairs=E,classes=groups,ranks=[predictive_rank(m) for m in M],target_values=values,indistinguishability_lower=lower,cardinal_lower=profile,certificates=1,exact=1)

def verify_pomdp_models(job):
    r=analyze_models(job['models'],job['target']);need(canonical(r)==canonical(job['summary']),'model analysis summary');return r


def evaluate_orders(jobs):
    need(isinstance(jobs,list) and 1<=len(jobs)<=8,'order catalog');reports=[verify_pomdp_fit(j) for j in jobs];specs=[j['spec'] for j in jobs];s=specs[0]
    need(len({x['n_states'] for x in specs})==len(specs) and all(x['initial'] is None and all(x[k]==s[k] for k in ('actions','observations','episodes','alpha','queries')) for x in specs),'order alignment')
    keep=[i for i,r in enumerate(reports) if not r['confidence_empty_certified']];pred=[reports[i]['predictive_bounds'] for i in keep if reports[i]['predictive_bounds'] is not None]
    D=max(r['bounds'][0] for r in reports);U=max(r['bounds'][1] for r in reports)
    return dict(bounds=[D,U],status='optimal' if D==U else 'bounded',possible_orders=[specs[i]['n_states'] for i in keep],excluded_orders=[specs[i]['n_states'] for i in range(len(specs)) if i not in keep],predictive_bounds=[[min(v[j][0] for v in pred),max(v[j][1] for v in pred)] for j in range(len(s['queries']))] if pred else None,confidence=1-rat(s['alpha']),certificates=1+sum(r['certificates'] for r in reports),exact=int(D==U)+sum(r['exact'] for r in reports))


def verify_pomdp_orders(job):
    r=evaluate_orders(job['fits']);need(canonical(r)==canonical(job['summary']),'order summary mismatch');return r


def center_box(bounds,simplex=False):
    """Exact Chebyshev radius in L-infinity for coordinate envelopes.
    For simplex actions, also impose nonnegative coordinates summing to one.
    """
    if not bounds:return ZERO,[]
    lo=[rat(x[0]) for x in bounds];hi=[rat(x[1]) for x in bounds];n=len(lo)
    need(all(0<=a<=b<=1 for a,b in zip(lo,hi)),'coordinate enclosure')
    R=max((b-a)/2 for a,b in zip(lo,hi))
    if not simplex:return R,[(a+b)/2 for a,b in zip(lo,hi)]
    H=sorted(hi,reverse=True);K=sorted([1-a for a in lo],reverse=True)
    R=max([R]+[(sum(H[:j])-1)/j for j in range(1,n+1)]+[(sum(K[:j])-(n-1))/j for j in range(1,n+1)])
    l=[max(ZERO,b-R) for b in hi];u=[min(ONE,a+R) for a in lo];need(sum(l)<=1<=sum(u) and all(a<=b for a,b in zip(l,u)),'simplex center')
    W=sum(b-a for a,b in zip(l,u));S=1-sum(l)
    return R,[a+S*(b-a)/W if W else a for a,b in zip(l,u)]


def witness_values(s,m):
    m=validate_candidate(s,m);L,p,v=likelihood(m,s['episodes'])
    need(all(x>=s['alpha']*r for x,r in zip(p,reference_prefix(s))) and sum(v)>0,'witness not in confidence set')
    v=[x/sum(v) for x in v];return v,[sum(forward(m,w,v)) for w in s['queries']]


def evaluate_recovery(fit,witnesses):
    r=verify_pomdp_fit(fit);s=prepare(**fit['spec']);need(isinstance(witnesses,list) and len(witnesses)<=128,'recovery witness count')
    vals=[witness_values(s,m) for m in witnesses];out={}
    for i,(key,simplex) in enumerate([('posterior_bounds',True),('predictive_bounds',False)]):
        outer=r[key]
        if outer is None:out[key]=None;continue
        U,a=center_box(outer,simplex);inner=[[min(v[i][j] for v in vals),max(v[i][j] for v in vals)] for j in range(len(outer))] if vals else None
        D=center_box(inner,simplex)[0] if inner is not None else ZERO;need(D<=U,'recovery interval inconsistency')
        out[key]=dict(bounds=[D,U],estimate=a,exact=bool(vals) and D==U,inner_envelope=inner,outer_envelope=outer)
    rs=[v for v in out.values() if v is not None]
    return dict(recovery=out,nonempty_witnessed=bool(vals),witnesses=len(vals),confidence=r['confidence'],certificates=r['certificates']+len(rs),exact=r['exact']+sum(v['exact'] for v in rs))


def verify_pomdp_recovery(job):
    r=evaluate_recovery(job['fit'],job['witnesses']);need(canonical(r)==canonical(job['summary']),'recovery summary mismatch');return r
