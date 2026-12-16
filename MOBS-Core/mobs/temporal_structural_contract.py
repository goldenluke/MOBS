"""Temporal response-law couplings. Rational certificates, no numerical dependencies."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from math import prod
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .structural_multiworld_contract import dyn_spec, payoff, dot, lpcheck
from .asymptotic_contract import recurrent, markov_gain_bias
from .controller_synthesis_contract import hit
from .verify_infinite import linear_solve
from .nested_cvar_contract import rho
Z=Q(0); ONE=Q(1)
KINDS={'temporal_structural_prefix','temporal_structural_discounted','temporal_structural_average','temporal_structural_source','temporal_structural_cvar','temporal_structural_endogenous','temporal_structural_audit','temporal_structural_profile','temporal_structural_discounted_cvar','temporal_structural_crossing'}
MODES=('marginal','stationary','conditional')

def model_data(raw):
    T,A,b,S,mu,J,R=dyn_spec(raw);need(len(T)<=16,'temporal type cap 16');return T,A,b,S,mu,J,R

def options(raw,objective,threshold):
    d=model_data(raw);u=rat(threshold);need(-1<=u<=1,'threshold');stage=[payoff(r,objective,u) for r in d[-1]];return d,u,stage

def event_rows(events,H,K,words):
    out=[];rhs=[];need(isinstance(events,list) and len(events)<=16,'temporal event count')
    for e in events:
        need(set(e)=={'length','words','target'},'temporal event fields');h=e['length'];need(type(h)is int and 1<=h<=H,'event length');vs=e['words'];need(isinstance(vs,list) and all(isinstance(v,list) and len(v)==h and all(type(i)is int and 0<=i<K for i in v) for v in vs),'event words');V=set(map(tuple,vs));need(len(V)==len(vs),'duplicate temporal words');q=rat(e['target']);need(0<=q<=1,'event target');out.append([Q(w[:h] in V) for w in words]);rhs.append(q)
    return out,rhs

def block_lp(data,H,mode,events):
    T,A,b,S,mu,J,R=data;K=len(T);need(type(H)is int and 1<=H<=16 and K**H<=4096,'temporal word coverage cap');need(mode in MODES,'temporal mode');need(not events or mode=='stationary','lag constraints require stationary mode');words=list(product(range(K),repeat=H));N=len(words);rows=[[ONE]*N];rhs=[ONE]
    # Estimate dense work before allocation. Conditional constraints concern every source-history prefix.
    count=1+(H if mode=='marginal' else 1)*len(A)+(K**(H-1) if mode=='stationary' else 0)+(sum(K**t for t in range(H))*len(A) if mode=='conditional' else 0)+len(events)
    need(count*N<=1600000,'temporal LP matrix cap')
    if mode=='conditional':
        for t in range(H):
            for h in product(range(K),repeat=t):
                for a,v in zip(A,b):
                    row=[a[w[t]]-v if w[:t]==h else Z for w in words]
                    if any(row):rows.append(row);rhs.append(Z)
    else:
        for t in range(H if mode=='marginal' else 1):
            for a,v in zip(A,b):rows.append([a[w[t]] for w in words]);rhs.append(v)
        if mode=='stationary' and H>1:
            for h in product(range(K),repeat=H-1):
                row=[Q(w[:-1]==h)-Q(w[1:]==h) for w in words]
                if any(row):rows.append(row);rhs.append(Z)
    e,r=event_rows(events,H,K,words);return words,rows+e,rhs+r

def word_law(data,word,objective,u,criterion,discount,intercept=0,slope=0):
    T,A,b,S,mu,J,R=data;H=len(word);stage=[payoff(r,objective,u) for r in R];law=defaultdict(Q)
    for x,p in enumerate(mu):
        if not p:continue
        s=x;v=Z;tot=[Z]*len(R[0]);cross=False
        for t,f in enumerate(word):
            if criterion=='discounted_stage':v+=(1-discount)*discount**t*stage[s]
            else:v+=stage[s]
            for j,z in enumerate(R[s]):tot[j]+=z
            if criterion=='crossing':cross=cross or v>intercept+slope*(t+1)
            s=J[s][f]
        if criterion=='average_stage':z=v/H
        elif criterion=='gain_risk':z=payoff([x/H for x in tot],objective,u)
        elif criterion=='terminal':z=stage[s]
        elif criterion=='crossing':z=Q(cross)
        else:z=v
        law[z]+=p
    return sorted(law.items())

def prefix_data(job):
    raw=job['model'];d,u,stage=options(raw,job['objective'],job['threshold']);c=job['criterion'];need(c in ('average_stage','gain_risk','terminal','crossing','discounted_stage'),'prefix criterion');beta=rat(job['discount']);need(0<beta<1,'discount');h=job['horizon'];words,A,b=block_lp(d,h,job['mode'],job['events']);laws=[word_law(d,w,job['objective'],u,c,beta,rat(job['intercept']),rat(job['slope'])) for w in words];need(sum(map(len,laws))<=32768,'word outcome cap');values=[sum(z*p for z,p in L) for L in laws];return d,words,A,b,laws,values,stage

def lp_pair(c,A,b,checks):
    l=lpcheck((c,A,b,[],[]),checks['minimum']);r=lpcheck(([-x for x in c],A,b,[],[]),checks['maximum']);return l,[-r[1],-r[0]]

def prefix_summary(job):
    d,W,A,b,L,c,stage=prefix_data(job);l,h=lp_pair(c,A,b,job['checks']);out=dict(minimum=l,maximum=h,words=len(W),mode=job['mode'],criterion=job['criterion'],certificates=2,exact=int(l[0]==l[1])+int(h[0]==h[1]))
    if job['kind']=='temporal_structural_crossing':
        need(job['criterion']=='crossing','crossing criterion');c=rat(job['slope']);b=rat(job['intercept']);H=job['horizon'];cap=max(stage);
        # When the boundary increments at least as fast as any stage cost, no new crossing is possible after a noncrossing prefix.
        exact_tail=c>=cap;out.update(prefix_minimum=l,prefix_maximum=h,minimum=l if exact_tail else [l[0],ONE],maximum=h if exact_tail else [h[0],ONE],no_late_crossing=exact_tail);out['exact']=int(out['minimum'][0]==out['minimum'][1])+int(out['maximum'][0]==out['maximum'][1])
    if job['kind']=='temporal_structural_discounted':
        need(job['criterion']=='discounted_stage','discounted criterion');e=rat(job['discount'])**job['horizon'];a=min(stage);z=max(stage);out.update(prefix_minimum=l,prefix_maximum=h,minimum=[l[0]+e*a,l[1]+e*z],maximum=[h[0]+e*a,h[1]+e*z],tail_mass=e);out['exact']=int(out['minimum'][0]==out['minimum'][1])+int(out['maximum'][0]==out['maximum'][1])
    return out

def cvar_data(job):
    d,W,A,b,L,c,stage=prefix_data(job);a=rat(job['alpha']);need(0<a<=1,'tail mass');pts=sorted({z for row in L for z,p in row if p});need(len(pts)<=64,'CVaR threshold cap');mins=[([u+sum(p*max(Z,z-u) for z,p in row)/a for row in L],A,b,[],[]) for u in pts];atoms=[(i,z,p) for i,row in enumerate(L) for z,p in row if p];n=len(W);m=len(atoms);need((n+m)*(len(A)+m+1)<=1800000,'CVaR LP cap');eq=[r+[Z]*m for r in A]+[[Z]*n+[ONE]*m];B=[]
    for j,(i,z,p) in enumerate(atoms):
        row=[Z]*(n+m);row[i]=-p;row[n+j]=a;B.append(row)
    P=([Z]*n+[-z for i,z,p in atoms],eq,b+[ONE],B,[Z]*m);return pts,mins,P

def cvar_summary(job):
    pts,mins,P=cvar_data(job);need(len(job['minimum_checks'])==len(pts),'CVaR threshold coverage');r=[lpcheck(p,c) for p,c in zip(mins,job['minimum_checks'])];l=[min(v[0] for v in r),min(v[1] for v in r)];h=lpcheck(P,job['maximum_check']);h=[-h[1],-h[0]];out=dict(minimum=l,maximum=h,thresholds=len(pts),certificates=len(r)+1,exact=sum(a==b for a,b in r)+int(h[0]==h[1]));
    if job['kind']=='temporal_structural_discounted_cvar':
        need(job['criterion']=='discounted_stage','discounted CVaR criterion');_,_,stage=options(job['model'],job['objective'],job['threshold']);e=rat(job['discount'])**job['horizon'];a=min(stage);z=max(stage);out.update(prefix_minimum=l,prefix_maximum=h,minimum=[l[0]+e*a,l[1]+e*z],maximum=[h[0]+e*a,h[1]+e*z],tail_mass=e);out['certificates']+=2;out['exact']+=int(out['minimum'][0]==out['minimum'][1])+int(out['maximum'][0]==out['maximum'][1])
    return out

def reachable_map(data):
    # Track the deterministic image of every initially possible state. This
    # prevents the source from being implicitly informed of the random initial state.
    T,A,b,S,mu,J,R=data;ids=[i for i,p in enumerate(mu) if p];start=tuple(ids);states=[start];ix={start:0};edges=[]
    for s in states:
        row=[]
        for f in range(len(T)):
            v=tuple(J[x][f] for x in s)
            if v not in ix:ix[v]=len(states);states.append(v);need(len(states)<=64,'reachable map cap')
            row.append(ix[v])
        edges.append(row)
    return states,edges,[mu[i] for i in ids]

def occupation_data(data,stage,mode):
    states,J,p=reachable_map(data);T,A,b,*_=data;n=len(states);K=len(T);N=n*K;cost=[sum(w*stage[x] for x,w in zip(s,p)) for s in states];c=[v for v in cost for _ in T];eq=[[ONE]*N];rhs=[ONE]
    for j in range(n):eq.append([Q(i==j)-Q(J[i][f]==j) for i in range(n) for f in range(K)]);rhs.append(Z)
    if mode=='conditional':
        for i in range(n):
            for a,v in zip(A,b):eq.append([a[f]-v if k==i else Z for k in range(n) for f in range(K)]);rhs.append(Z)
    else:
        for a,v in zip(A,b):eq.append(a*n);rhs.append(v)
    return states,J,p,c,eq,rhs

def source_eval(data,stage,source,mode,objective,u,criterion,alpha,events=None):
    T,A,b,S,mu,J,R=data;K=len(T);need(set(source)=={'initial','emissions','next'},'source fields');rows=source['emissions'];n=len(rows);need(1<=n<=64 and len(S)*n<=128,'source product cap');q=simplex(source['initial'],n);need(len(source['next'])==n and all(len(r)==K for r in source['next']),'source next shape');E=[simplex(r,K) for r in rows];D=[[simplex(v,n) for v in row] for row in source['next']];P=[[sum(E[i][f]*D[i][f][j] for f in range(K)) for j in range(n)] for i in range(n)]
    if mode=='stationary':need(all(dot(q,[P[i][j] for i in range(n)])==q[j] for j in range(n)),'source stationarity')
    # Marginal moment invariance for every t: Cayley-Hamilton, n tests suffice.
    v=q
    for _ in range(n):
        law=[sum(v[i]*E[i][f] for i in range(n)) for f in range(K)];need(all(dot(a,law)==z for a,z in zip(A,b)),'source marginal moment');v=[dot(v,[P[i][j] for i in range(n)]) for j in range(n)]
    if events:
        need(mode=='stationary' and isinstance(events,list) and len(events)<=16,'source lag events require stationarity')
        work=0
        for e in events:
            need(set(e)=={'length','words','target'},'source event fields');h=e['length'];W=e['words'];need(type(h)is int and 1<=h<=16 and isinstance(W,list) and all(isinstance(w,list) and len(w)==h and all(type(f)is int and 0<=f<K for f in w) for w in W),'source event words');need(len(set(map(tuple,W)))==len(W),'duplicate event word');work+=len(W)*h*n*n;need(work<=2000000,'source event work cap');mass=Z
            for w in W:
                v=q
                for f in w:v=[sum(v[i]*E[i][f]*D[i][f][j] for i in range(n)) for j in range(n)]
                mass+=sum(v)
            need(mass==rat(e['target']),'source temporal event')
    if mode=='conditional':
        # Sufficient (stronger than conditional on observed response history): all internal rows feasible.
        need(all(dot(a,e)==z for e in E for a,z in zip(A,b)),'source conditional row')
    N=n*len(S);PP=[];rr=[];world=[]
    for i in range(n):
        for s in range(len(S)):
            row=[Z]*N
            for f,w in enumerate(E[i]):
                if w:
                    for j,v in enumerate(D[i][f]):row[j*len(S)+J[s][f]]+=w*v
            PP.append(row);rr.append(stage[s]);world.append(R[s])
    init=[a*p for a in q for p in mu];g=markov_gain_bias(PP,rr)[0];avg=dot(init,g)
    if criterion=='average_stage':return avg
    gs=[markov_gain_bias(PP,[r[j] for r in world])[0] for j in range(len(R[0]))];L=defaultdict(Q)
    for C in recurrent(PP):
        mass=dot(init,hit(PP,C))
        if mass:L[payoff([g[C[0]] for g in gs],objective,u)]+=mass
    need(sum(L.values())==1,'source gain law')
    return rho(list(L.values()),list(L),alpha) if criterion=='limit_cvar' else sum(z*p for z,p in L.items())

def source_summary(job):
    d,u,stage=options(job['model'],job['objective'],job['threshold']);mode=job['mode'];c=job['criterion'];a=rat(job['alpha']);need(mode in MODES and c in ('average_stage','limit_risk','limit_cvar') and 0<a<=1,'source contract');v=source_eval(d,stage,job['source'],mode,job['objective'],u,c,a,job.get('events'));return dict(value=v,mode=mode,criterion=c,certificates=1,exact=1)

def period_value(data,stage,w):
    # Uniform random initial phase; initial physical state remains independent.
    T,A,b,S,mu,J,R=data;H=len(w);val=Z
    for phase in range(H):
        for x,p in enumerate(mu):
            if not p:continue
            s=x;t=phase;seen={};hist=[]
            while (s,t) not in seen:
                seen[s,t]=len(hist);hist.append(stage[s]);s=J[s][w[t]];t=(t+1)%H
            C=hist[seen[s,t]:];val+=p*sum(C)/len(C)/H
    return val

def periodic_lp(data,stage,period):
    T,A,b,*_=data;K=len(T);need(type(period)is int and 1<=period<=12 and sum(K**h for h in range(1,period+1))<=4096,'period menu cap');W=[w for h in range(1,period+1) for w in product(range(K),repeat=h) if w==min(w[i:]+w[:i] for i in range(h))];need(len(W)*len(data[3])*period*period<=2000000,'period work limit');c=[period_value(data,stage,w) for w in W];eq=[[sum(a[f] for f in w)/len(w) for w in W] for a in A];return W,c,eq,b

def conditional_policy_values(data,stage):
    from .global_average_contract import vertices
    T,A,b,*_=data;V=vertices(A,b);states,J,p=reachable_map(data);n=len(states);need(len(V)**n<=4096 and len(V)**n*n**3<=4000000,'conditional policy enumeration cap');r=[sum(w*stage[x] for x,w in zip(s,p)) for s in states];rows=[]
    for i in range(n):
        row=[]
        for v in V:
            z=[Z]*n
            for f,w in enumerate(v):z[J[i][f]]+=w
            row.append(z)
        rows.append(row)
    vals=[];choices=list(product(range(len(V)),repeat=n))
    for p in choices:vals.append(markov_gain_bias([rows[i][j] for i,j in enumerate(p)],r)[0][0])
    l=min(range(len(vals)),key=vals.__getitem__);h=max(range(len(vals)),key=vals.__getitem__)
    return vals[l],vals[h],len(vals),dict(states=states,minimum=[V[j] for j in choices[l]],maximum=[V[j] for j in choices[h]])

def stationary_cocycle(data,stage):
    """Binary quotient with state-independent flips: stationary correlations
    have nonnegative Cesaro limit (mean ergodic theorem)."""
    levels=sorted(set(stage))
    if len(levels)!=2:return None
    lo,hi=levels;bits=[int(x==hi) for x in stage];J=data[5];flips=[]
    for f in range(len(data[0])):
        b={bits[s]^bits[row[f]] for s,row in enumerate(J)}
        if len(b)!=1:return None
        flips.append(next(iter(b)))
    a=dot(data[4],stage);m=(lo+hi)/2
    return dict(bounds=[min(a,m),max(a,m)],initial_cost=a,midpoint=m,flip_types=flips)

def average_summary(job):
    d,u,stage=options(job['model'],job['objective'],job['threshold']);mode=job['mode'];need(mode in MODES,'average mode');states,J,p,c,A,b=occupation_data(d,stage,mode);l,h=lp_pair(c,A,b,job['occupation']);outer=[l[0],h[1]];cocycle=stationary_cocycle(d,stage) if mode=='stationary' else None;
    if cocycle:outer=[max(outer[0],cocycle['bounds'][0]),min(outer[1],cocycle['bounds'][1])]
    sources=job['sources'];need(1<=len(sources)<=8,'source menu');vals=[source_eval(d,stage,s,mode,job['objective'],u,'average_stage',ONE) for s in sources];count=2+len(vals);exact=int(l[0]==l[1])+int(h[0]==h[1])+len(vals);period=None
    if mode!='conditional':
        W,c,A,b=periodic_lp(d,stage,job['period']);l,h=lp_pair(c,A,b,job['periodic']);vals.extend([l[1],h[0]]);period=dict(words=len(W),minimum=l,maximum=h,minimum_witness=[(w,rat(x)) for w,x in zip(W,job['periodic']['minimum']['x']) if rat(x)],maximum_witness=[(w,rat(x)) for w,x in zip(W,job['periodic']['maximum']['x']) if rat(x)]);count+=2;exact+=int(l[0]==l[1])+int(h[0]==h[1])
    else:need(job['periodic'] is None,'conditional periodic contract')
    if job['enumerate_conditional']:
        need(mode=='conditional','conditional enumeration');a,z,n,policy=conditional_policy_values(d,stage);outer=[a,z];vals.extend([a,z]);count+=2;exact+=2
    else:n=None;policy=None
    lo=[outer[0],min(vals)];hi=[max(vals),outer[1]];need(lo[0]<=lo[1]<=hi[0]<=hi[1],'average bounds');return dict(minimum=lo,maximum=hi,outer_occupation=outer,stationary_cocycle=cocycle,periodic=period,source_values=vals,map_states=len(states),enumerated_policies=n,conditional_witness=policy,certificates=count+2,exact=exact+int(lo[0]==lo[1])+int(hi[0]==hi[1]))

def audit_data(job,indices=None):
    data=model_data(job['model']);H=job['horizon'];events=job['events'];need(isinstance(events,list) and len(events)<=16,'event limit');W,A,b=block_lp(data,H,'stationary',[]);E,t=event_rows(events,H,len(data[0]),W);ids=range(len(E)) if indices is None else indices;n=len(W);B=[];d=[]
    for i in ids:B.extend([E[i]+[-ONE],[-x for x in E[i]]+[-ONE]]);d.extend([t[i],-t[i]])
    return [Z]*n+[ONE],[r+[Z] for r in A],b,B,d

def audit_result(job,cert,ids=None):
    l,h=lpcheck(audit_data(job,ids),cert);return [max(Z,l),min(ONE,h)]

def audit_summary(job):
    l,h=audit_result(job,job['certificate']);return dict(bounds=[l,h],status='coherent' if h==0 else 'incoherent' if l>0 else 'undetermined',certificates=1,exact=int(l==h))

def profile_summary(job):
    from itertools import combinations
    n=len(job['events']);need(1<=n<=6,'temporal profile size');J=[s for k in range(1,n+1) for s in combinations(range(n),k)];need(len(job['checks'])==len(J),'temporal subset coverage');R=[audit_result(job,c,j) for c,j in zip(job['checks'],J)];levels=[[max(r[i] for r,j in zip(R,J) if len(j)<=k) for i in (0,1)] for k in range(1,n+1)];l,h=levels[-1];a,b=levels[min(1,n-1)];return dict(levels=levels,bounds=[l,h],collective_excess=[max(Z,l-b),h-a],certificates=len(R)+n,exact=sum(l==h for l,h in R)+sum(l==h for l,h in levels))

def endogenous_summary(job):
    from .structural_multiworld_contract import endogenous_model
    raw,keys=endogenous_model(**job['model']);inner=job['inner'];need(inner['kind'] in KINDS-{'temporal_structural_endogenous'} and canonical(raw)==canonical(inner['model']),'endogenous binding');r=verify(inner);return dict(context_keys=keys,result=r,certificates=r['certificates'],exact=r['exact'])

def verify(job):
    k=job['kind'];need(k in KINDS,'temporal kind');f={'temporal_structural_prefix':prefix_summary,'temporal_structural_discounted':prefix_summary,'temporal_structural_cvar':cvar_summary,'temporal_structural_source':source_summary,'temporal_structural_average':average_summary,'temporal_structural_endogenous':endogenous_summary,'temporal_structural_audit':audit_summary,'temporal_structural_profile':profile_summary,'temporal_structural_discounted_cvar':cvar_summary,'temporal_structural_crossing':prefix_summary};r=f[k](job);need(canonical(r)==canonical(job['summary']),'temporal summary mismatch');return r
