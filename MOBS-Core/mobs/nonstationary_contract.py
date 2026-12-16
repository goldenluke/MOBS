"""Nonstationary kernels: exact contracts and verifier, standard library only.
Nature chooses a complete feasible path before play. Mode changes are not announced.
"""
from fractions import Fraction as Q
from math import isqrt
from .protocol import need,canonical
from .adaptive_contract import rat
from .pomdp_contract import model,matrix,vm,word,distribution
from .regret_contract import prepare as regret_prepare,verify_regret
from .regret_bandit import rate_summary,verify_symmetric_regret,verify_continuous_bandit

Z=Q(0); ONE=Q(1)

def tv(p,q):
    return sum(abs(x-y) for x,y in zip(p,q))/2

def regimes(raw):
    need(isinstance(raw,list) and 1<=len(raw)<=16,'regime count 1..16')
    ms=[]
    for r in raw:
        m=model(r); c=r['losses']; n=m['n_states']; A=m['actions']
        need(isinstance(c,list) and len(c)==len(A) and all(isinstance(x,list) and len(x)==n for x in c),'loss dimensions')
        c=[list(map(rat,x)) for x in c];need(all(0<=v<=1 for x in c for v in x),'losses in [0,1]')
        ms.append(m|{'losses':c})
    need(all(all(m[k]==ms[0][k] for k in ('n_states','actions','observations')) for m in ms),'common physical states and alphabets')
    return ms

def metric(a,b):
    # Maximum of row TV and uniform stage-loss displacement. Initial laws apply only at time 0.
    return max(max(tv(p,q) for p,q in zip(a['rows'],b['rows'])),max(abs(x-y) for p,q in zip(a['losses'],b['losses']) for x,y in zip(p,q)))

def path_contract(models,horizon,max_switches=None,variation=None):
    ms=regimes(models); need(type(horizon)is int and 1<=horizon<=12,'path horizon 1..12')
    S=horizon-1 if max_switches is None else max_switches
    V=Q(horizon-1) if variation is None else rat(variation)
    need(type(S)is int and 0<=S<=horizon-1 and 0<=V<=horizon-1,'change budgets')
    m=len(ms); D=[[metric(a,b) for b in ms] for a in ms];P=[]
    def visit(path,s,v):
        if len(path)==horizon:
            P.append(path);need(len(P)<=64,'path count exceeds 64 (no truncation)');return
        for j in range(m):
            ds=int(bool(path) and path[-1]!=j);dv=D[path[-1]][j] if path else Z
            if s+ds<=S and v+dv<=V:visit(path+[j],s+ds,v+dv)
    visit([],0,Z)
    return dict(models=ms,horizon=horizon,max_switches=S,variation=V),P,D

def lift(ms,path,initial=None):
    """Clock augmentation; mode remains hidden. Last transition stays in last layer."""
    n=ms[0]['n_states']; H=len(path); N=n*H;A=ms[0]['actions'];O=ms[0]['observations']
    need(H>=1 and N<=12 and N*N*len(A)*len(O)+N<=2048,'clock-augmented model exceeds state/kernel limits')
    I=ms[path[0]]['initial'] if initial is None else distribution(initial,n)
    rows=[];losses=[]
    for a in range(len(A)):
        C=[]
        for t,i in enumerate(path):
            m=ms[i];C+=m['losses'][a];dest=min(t+1,H-1)*n
            for x in range(n):
                row=[Z]*(len(O)*N)
                for o in range(len(O)):
                    for y in range(n):row[o*N+dest+y]=m['rows'][a*n+x][o*n+y]
                rows.append(row)
        losses.append(C)
    return dict(n_states=N,actions=A,observations=O,initial=I+[Z]*(N-n),rows=rows,losses=losses)

def filter_paths(s,P,history,alpha,prior=None):
    ms=s['models'];H=s['horizon']; h=word(history,ms[0]['actions'],ms[0]['observations']);need(len(h)<=H,'history exceeds horizon');alpha=rat(alpha);need(0<alpha<1,'alpha')
    prior=[Q(1,len(P))]*len(P) if prior is None else distribution(prior,len(P));need(min(prior)>0,'strictly positive precommitted reference prior')
    v=[ms[p[0]]['initial'][:] for p in P];alive=set(range(len(P)));prefix=[]
    for t,(a,o) in enumerate(h):
        v=[vm(row,matrix(ms[p[t]],a,o)) for p,row in zip(P,v)]
        L=[sum(x) for x in v];ref=sum(w*x for w,x in zip(prior,L));need(ref>0,'history impossible under every path')
        alive={i for i in alive if L[i]>=alpha*ref and L[i]>0};prefix.append(dict(reference=ref,likelihoods=L,survivors=sorted(alive)))
    L=[sum(x) for x in v];ref=sum(w*x for w,x in zip(prior,L));post=[w*x/ref for w,x in zip(prior,L)]
    beliefs=[([x/l for x in row] if l else None) for row,l in zip(v,L)]
    # Empty simultaneous confidence sets can occur off the coverage event. Do not repair them silently.
    live=sorted(alive); t=len(h);next_modes=sorted({P[i][t] for i in live}) if t<H else []
    n=ms[0]['n_states'];bounds=[[min(beliefs[i][x] for i in live),max(beliefs[i][x] for i in live)] for x in range(n)] if live else None
    predictive={}
    if t<H and live:
        for a in ms[0]['actions']:
            vals=[[sum(vm(beliefs[i],matrix(ms[P[i][t]],a,o))) for o in ms[0]['observations']] for i in live]
            predictive[a]=[[min(v[j] for v in vals),max(v[j] for v in vals)] for j in range(len(ms[0]['observations']))]
    return dict(prefix=prefix,survivors=live,posterior=post,beliefs=beliefs,next_modes=next_modes,state_bounds=bounds,predictive=predictive,confidence=1-alpha,reference_prior=prior)

def input_paths(job):
    s,P,D=path_contract(**job['model']);need(canonical(P)==canonical(job['paths']),'incomplete or altered path coverage');return s,P,D

def regret_summary(job):
    s,P,D=input_paths(job);inner=job['finite_job'];need(inner['kind']=='minimax_regret','wrong nested job')
    args=job['decision'];m=regret_prepare([lift(s['models'],p) for p in P],s['horizon'],**args)
    need(canonical(m)==canonical(regret_prepare(**inner['model'])),'clock lift mismatch')
    need(inner['profile']==job['profile'] and inner['compare_open_loop']==job['compare_open_loop'],'decision class mismatch')
    r=verify_regret(inner);return r|dict(path_count=len(P),regime_distances=D,max_switches=s['max_switches'],variation=s['variation'],comparator='path-known, partially observable, same resource constraints')

def filter_summary(job):
    s,P,D=input_paths(job);r=filter_paths(s,P,job['history'],job['alpha'],job['prior']);return r|dict(path_count=len(P),certificates=1,exact=1)

def continuation_spec(inference):
    s,P,D=input_paths(inference);r=verify_nonstationary(inference);t=len(inference['history']);live=r['survivors'];need(t<s['horizon'] and bool(live),'no remaining horizon or empty confidence set')
    return s,[lift(s['models'],P[i][t:],r['beliefs'][i]) for i in live],live

def continuation_summary(job):
    s,ms,live=continuation_spec(job['inference']);h=s['horizon']-len(job['inference']['history']);inner=job['finite_job'];need(inner['kind']=='minimax_regret' and not inner['profile'] and not inner['compare_open_loop'],'conditional job class')
    need(canonical(regret_prepare(ms,h,**job['decision']))==canonical(regret_prepare(**inner['model'])),'conditional lift mismatch')
    r=verify_regret(inner);return r|dict(surviving_paths=live,remaining_horizon=h,confidence=1-rat(job['inference']['alpha']),certificates=r['certificates']+1,exact=r['exact']+1)

def log2ceil(x):
    x=rat(x);need(x>0,'log argument');k=max(0,x.numerator.bit_length()-x.denominator.bit_length());return k+int(Q(2**k)<x)

def sqrt_up(x,scale=10**9):
    y=rat(x)*scale*scale; a=isqrt(y.numerator//y.denominator);return Q(a+int(a*a<y),scale)

def window_summary(job):
    """Predictable row sampling; simultaneous finite-horizon intervals and drift radii."""
    R,K,H=job['rows'],job['outcomes'],job['max_steps'];alpha=rat(job['alpha']);log=job['log'];t=len(log)
    need(type(R)is int and 1<=R<=32 and type(K)is int and 2<=K<=32 and type(H)is int and 1<=H<=512 and t<=H and 0<alpha<1,'window contract limits')
    drift=list(map(rat,job['drift']));need(len(drift)==H and all(0<=x<=1 for x in drift),'drift length H, increments in [0,1]')
    need(all(x is None or (isinstance(x,list) and len(x)==2 and type(x[0])is int and type(x[1])is int and 0<=x[0]<R and 0<=x[1]<K) for x in log),'row/outcome log')
    # All row, outcome-subset, start, end and visit-count choices are union bounded.
    L=log2ceil(Q(2**K*R*H**3)/alpha);rad=[ONE]+[min(ONE,sqrt_up(Q(L,2*n))) for n in range(1,H+1)]
    cum=[Z]
    for x in drift:cum.append(cum[-1]+x)
    results=[]
    for r in range(R):
        obs=[(j,x[1]) for j,x in enumerate(log) if x is not None and x[0]==r];m=len(obs)
        # Use suffixes in visit order; all are among calendar-time intervals.
        counts=[0]*K;bias=Z;best=dict(radius=ONE,empirical=[Q(1,K)]*K,visits=0,start=t,bias=Z,sampling_radius=ONE)
        for a in range(m-1,-1,-1):
            j,o=obs[a];counts[o]+=1;bias+=min(ONE,cum[t]-cum[j]);n=m-a;b=bias/n;v=min(ONE,rad[n]+b)
            if v<=best['radius']:best=dict(radius=v,empirical=[Q(c,n) for c in counts],visits=n,start=j,bias=b,sampling_radius=rad[n])
        # Adjacent intervals ending at the current prefix. Under stationary row law,
        # distance exceeding both sampling radii is a simultaneous rejection.
        pre=[[0]*K]
        for _,o in obs:
            z=pre[-1][:];z[o]+=1;pre.append(z)
        alarm=None;score=Z
        for c in range(1,m):
            right=[Q(pre[m][j]-pre[c][j],m-c) for j in range(K)]
            for a in range(c):
                left=[Q(pre[c][j]-pre[a][j],c-a) for j in range(K)];dist=tv(left,right);ex=dist-rad[c-a]-rad[m-c]
                if ex>score:score=ex;alarm=dict(start=obs[a][0],split=obs[c][0],end=t,tv=dist,left_radius=rad[c-a],right_radius=rad[m-c],excess=ex)
        results.append(best|dict(row=r,stationarity_alarm=alarm,total_visits=m))
    return dict(time=t,confidence=1-alpha,log2_budget=L,rows=results,certificates=R,exact=0)

def block_summary(job):
    lengths=job['lengths'];need(isinstance(lengths,list) and 1<=len(lengths)<=128 and all(type(h)is int and 1<=h<=10**12 for h in lengths),'block lengths')
    mode=job['mode'];need(mode in ('fixed','continuous','rate'),'block mode');inner=job['blocks'];need(len(inner)==len(lengths),'block coverage')
    rs=[]
    for h,j in zip(lengths,inner):
        need(j['horizon']==h,'block horizon mismatch')
        if mode=='fixed':
            need(j['kind']=='symmetric_bandit_regret' and rat(j['gap'])==rat(job['gap']) and rat(j['discount'])==1,'block fixed contract');r=verify_symmetric_regret(j)
        elif mode=='continuous':
            need(j['kind']=='continuous_symmetric_bandit' and rat(j['discount'])==1,'block continuous contract');r=verify_continuous_bandit(j)
        else:
            need(j['kind']=='bandit_regret_rate','block rate contract');r=rate_summary(j);need(canonical(r)==canonical(j['summary']),'rate summary')
        rs.append(r)
    b=[sum(r['bounds'][i] for r in rs) for i in (0,1)]
    return dict(bounds=b,blocks=len(lengths),horizon=sum(lengths),block_bounds=[r['bounds'] for r in rs],certificates=1+sum(r['certificates'] for r in rs),exact=int(b[0]==b[1])+sum(r['exact'] for r in rs))

def verify_nonstationary(job):
    f={'nonstationary_regret':regret_summary,'nonstationary_filter':filter_summary,'nonstationary_replan':continuation_summary,'drift_windows':window_summary,'nonstationary_blocks':block_summary,'perfect_tracking':tracking_summary}[job['kind']]
    r=f(job);need(canonical(r)==canonical(job['summary']),'nonstationary summary mismatch');return r


def tracking_future(r,s,m):
    """E[min(s,Bin(r,(m-1)/m))], exact integer arithmetic."""
    from math import comb
    need(type(r)is int and 0<=r<=2048 and type(s)is int and 0<=s<=2048 and type(m)is int and 2<=m<=8,'tracking limits')
    if s==0 or r==0:return Z
    if s>=r:return Q(r*(m-1),m)
    # P(B=j)=C(r,j)(m-1)^j/m^r.
    return s-Q(sum((s-j)*comb(r,j)*(m-1)**j for j in range(s)),m**r)


def tracking_change_probability(r,s,m):
    """Probability of predicting a change with r rounds left, last mode known."""
    need(type(r)is int and r>=1,'remaining rounds');A=tracking_future(r-1,s,m)
    if s==0:return Z
    B=tracking_future(r-1,s-1,m);p=Q(m-1,m)*(1+B-A);need(0<=p<=1,'tracking rule');return p


def tracking_summary(job):
    H,S,m=job['horizon'],job['max_switches'],job['modes'];need(type(H)is int and 1<=H<=2048 and type(S)is int and 0<=S<H and type(m)is int and 2<=m<=8,'tracking parameters')
    q=Q(m-1,m);v=q+tracking_future(H-1,S,m)
    return dict(bounds=[v,v],horizon=H,max_switches=S,modes=m,initial_error=q,next_change_probability=tracking_change_probability(H-1,S,m) if H>1 else None,normalized=v/H,certificates=1,exact=1)
