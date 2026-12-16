"""Time-uniform regret contracts. Verification uses only exact rational arithmetic."""
from fractions import Fraction as Q
from math import isqrt
from .protocol import need,canonical
from .adaptive_contract import rat
from .regret_contract import prepare,submodel,oracles,simplex,subsets,key
from .tail_regret_contract import TailGame
from .pomdp_contract import model

KINDS={'anytime_regret','anytime_quantile','undiscounted_controller','undiscounted_bandit','undiscounted_lockin','undiscounted_persistent'}
Z=Q(0)

class CrossingGame(TailGame):
    """The crossing flag is latent: no decision can condition on it except via observations."""
    def __init__(self,s,boundary):
        self.s=s;self.ms=s['models'];self.H=s['horizon'];self.beta=Q(1);self.N=len(self.ms)
        self.O=len(self.ms[0]['observations']);self.cost=s['action_costs'];self.B=s['budget'];self.work=0
        need(self.H>=1 and s['discount']==1,'positive undiscounted horizon required')
        self.boundary=list(map(rat,boundary));need(len(self.boundary)==self.H,'boundary length')
        self.prefix=[oracles(s|{'horizon':t}) for t in range(1,self.H+1)]
        self.flag=Q(self.H+1)
    def step(self,v,a,o,t):
        from collections import defaultdict
        raw=super().step(v,a,o,t);out=[]
        for i,row in enumerate(raw):
            d=defaultdict(Q)
            for x,z,w in row:
                zz=self.flag if z>=self.flag or z-self.prefix[t][i]>self.boundary[t] else z
                d[x,zz]+=w
            out.append(tuple((x,z,w) for (x,z),w in sorted(d.items()) if w))
        return tuple(out)
    def loss(self,i,z,u,objective):return Q(z==self.flag)
    def values(self,p,u=0,objective='tail',open_loop=False):
        return [sum((w for z,w in law if z==self.flag),Z) for law in self.laws(p,open_loop)]

def crossing_certificate(g,c,open_loop=False):
    ps=c['policies'];need(isinstance(ps,list) and 1<=len(ps)<=256,'policy count')
    w=simplex(c['weights'],len(ps));prior=simplex(c['prior'],g.N)
    d=g.best(prior,0,'tail',open_loop)[0];vs=[g.values(p,0,'tail',open_loop) for p in ps]
    risks=[sum(wj*v[i] for wj,v in zip(w,vs)) for i in range(g.N)];U=max(risks)
    need(0<=d<=U<=1,'crossing certificate')
    return dict(bounds=[d,U],risks=risks,certificates=1,exact=int(d==U))

def anytime_summary(job):
    s=prepare(**job['model']);n=len(s['models']);Js=subsets(n,job['profile']);compare=job['compare_open_loop'];need(type(compare)is bool,'compare flag')
    need(set(job['subproblems'])=={key(J) for J in Js},'subset coverage');out={};count=exact=0
    for J in Js:
        g=CrossingGame(submodel(s,J),job['boundary']);cs=job['subproblems'][key(J)];need(set(cs)==({'adaptive','open_loop'} if compare else {'adaptive'}),'policy class coverage')
        r={mode:crossing_certificate(g,c,mode=='open_loop') for mode,c in cs.items()};out[key(J)]=r;count+=sum(z['certificates'] for z in r.values());exact+=sum(z['exact'] for z in r.values())
    g=CrossingGame(s,job['boundary']);full=out[key(tuple(range(n)))];r=dict(full['adaptive'],subproblems=out,prefix_oracles=g.prefix,certificates=count,exact=exact)
    if compare:r['open_loop_bounds']=full['open_loop']['bounds']
    if job['profile']:r['levels']=[[max(out[key(J)]['adaptive']['bounds'][i] for J in Js if len(J)<=k) for i in (0,1)] for k in range(1,n+1)]
    return r

def quantile_points(s):
    # Superset of all possible maximum average prefix regrets.
    g=CrossingGame(s,[0]*s['horizon']);pts=set()
    for i,m in enumerate(s['models']):
        z={Z};cs={c for a in m['losses'] for c in a}
        for t in range(1,g.H+1):
            need(len(z)*len(cs)<=200000,'support work limit');z={x+c for x in z for c in cs};pts.update((x-g.prefix[t-1][i])/t for x in z);need(len(pts)<=4096,'support limit')
    return sorted(pts)

def quantile_summary(job):
    s=prepare(**job['model']);alpha=rat(job['alpha']);need(0<=alpha<1,'alpha');pts=quantile_points(s);lo=0;hi=len(pts)-1;count=exact=0;seen=set();rows=[]
    for item in job['checks']:
        j=item['index'];need(type(j)is int and 0<=j<len(pts) and j not in seen,'quantile check index');seen.add(j)
        g=CrossingGame(s,[t*pts[j] for t in range(1,s['horizon']+1)]);r=crossing_certificate(g,item['certificate']);D,U=r['bounds'];count+=1;exact+=r['exact'];rows.append(dict(index=j,threshold=pts[j],bounds=[D,U]))
        if D>alpha:lo=max(lo,j+1)
        if U<=alpha:hi=min(hi,j)
    need(len(seen)<=64 and lo<=hi and any(x['index']==hi and x['bounds'][1]<=alpha for x in rows),'quantile bracket / witness')
    return dict(bounds=[pts[lo],pts[hi]],alpha=alpha,support_size=len(pts),checks=rows,certificates=count+1,exact=exact+int(lo==hi))

def ceil_log2(x):
    x=Q(x);need(x>=1,'log argument');k=max(0,x.numerator.bit_length()-x.denominator.bit_length());return k+int(Q(2**k)<x)

def sqrt_up(x,den=10**6):
    x=Q(x);need(x>=0,'sqrt argument');a=x.numerator*den*den;b=x.denominator;y=isqrt(a//b);return Q(y+int(y*y*b<a),den)

def epoch_radius(j,width,alpha):
    # On [2^j,2^(j+1)-1], maximal Hoeffding up to 2^(j+1).
    return sqrt_up(Q(2**j)*width**2*ceil_log2(Q((j+1)*(j+2))/alpha))

def horizon_list(ts):
    need(isinstance(ts,list) and 1<=len(ts)<=256 and all(type(t)is int and 1<=t<=10**12 for t in ts) and ts==sorted(set(ts)),'horizon list');return ts

def span(v):return max(v)-min(v)
def dot(p,h):return sum((x*y for x,y in zip(p,h)),Z)

def controller_data(models,controller):
    # Use prepare at horizon 0 for common alphabet, no resource constraints.
    ms=prepare(models,0)['models'];n=ms[0]['n_states'];A=len(ms[0]['actions']);O=len(ms[0]['observations']);a=controller['actions'];nxt=controller['next'];j0=controller['initial'];m=len(a)
    need(all(x['n_states']==n for x in ms),'common state count');need(1<=m<=32 and n*m<=128 and type(j0)is int and 0<=j0<m,'controller size')
    need(all(type(x)is int and 0<=x<A for x in a) and len(nxt)==m and all(len(row)==O and all(type(x)is int and 0<=x<m for x in row) for row in nxt),'controller transition')
    allP=[];allr=[];allphys=[]
    for M in ms:
        P=[];r=[];phys=[]
        for action in range(A):
            for x in range(n):
                row=M['rows'][action*n+x];phys.append((x,[sum(row[o*n+y] for o in range(O)) for y in range(n)],M['losses'][action][x]))
        for j,action in enumerate(a):
            for x in range(n):
                p=[Z]*(n*m);row=M['rows'][action*n+x]
                for o in range(O):
                    for y in range(n):p[nxt[j][o]*n+y]+=row[o*n+y]
                P.append(p);r.append(M['losses'][action][x])
        allP.append(P);allr.append(r);allphys.append(phys)
    return allP,allr,allphys

def controller_summary(job):
    P,r,phys=controller_data(job['models'],job['controller']);ts=horizon_list(job['horizons']);alpha=rat(job['alpha']);need(0<alpha<1,'alpha');switch=job['switching'];need(type(switch)is bool,'switching flag')
    groups=[list(range(len(P)))] if switch else [[i] for i in range(len(P))];need(len(groups)==len(job['potentials']),'potential coverage');rows=[]
    for group,cert in zip(groups,job['potentials']):
        h=list(map(rat,cert['controller_bias']));v=list(map(rat,cert['oracle_bias']));need(len(h)==len(P[0]) and len(v)==len(phys[0][0][1]),'bias dimensions')
        upper=max(r[i][x]+dot(p,h)-h[x] for i in group for x,p in enumerate(P[i]));lower=min(c+dot(p,v)-v[x] for i in group for x,p,c in phys[i]);need(0<=upper<=1 and 0<=lower<=1,'gain range')
        width=max(span([h[y] for y,q in enumerate(p) if q]) for i in group for p in P[i]);offset=span(h)+span(v);gap=upper-lower;need(gap>=0,'gain gap')
        bounds=[min(Q(t),t*gap+offset+epoch_radius(t.bit_length()-1,width,alpha)) for t in ts]
        rows.append(dict(controller_gain_upper=upper,oracle_gain_lower=lower,gap=gap,bias_offset=offset,increment_width=width,upper_bounds=bounds,sublinear_certified=gap==0))
    U=[max(r['upper_bounds'][j] for r in rows) for j in range(len(ts))];return dict(horizons=ts,alpha=alpha,upper_bounds=U,average_upper_bounds=[u/t for u,t in zip(U,ts)],models=rows,uniform=True,sublinear_certified=all(r['sublinear_certified'] for r in rows),certificates=len(rows),exact=0)

def bandit_summary(job):
    ts=horizon_list(job['horizons']);alpha=rat(job['alpha']);need(0<alpha<1,'alpha');realized=job['realized'];need(type(realized)is bool,'realized flag');a=alpha/2 if realized else alpha
    rows=[]
    for t in ts:
        # Two-sided concentration of transformed Bernoulli signals, for all times.
        rem=t-1;u=Q(1)
        for j in range(rem.bit_length()):
            k=min(2**j,rem-2**j+1);rad=epoch_radius(j,Q(1),a/2)
            u+=k*min(Q(1),2*rad/2**j)
        if realized:u+=epoch_radius(t.bit_length()-1,Q(1),alpha/2)
        m=isqrt(t);m+=int(m*m<t);delta=Q(1,8*m)
        # Fixed-horizon Markov bound on nonnegative pseudo-regret using the
        # symmetric-family expected-regret theorem; for realized losses split alpha.
        fixed=min(Q(t,2),Q(m+1))/a
        if realized:fixed+=sqrt_up(Q(t,2)*ceil_log2(2/alpha))
        # At delta=0 every realized Bernoulli loss is fair regardless of actions.
        # Paley-Zygmund on the squared Rademacher sum gives a one-sided probability >=3/32.
        failure=Q(3,32) if realized else Q(3,8)
        lower=(Q(isqrt(t),4) if realized else delta*t) if alpha<failure else None
        rows.append(dict(horizon=t,upper=min(Q(t),u),fixed_upper=min(Q(t),fixed,u),delta_witness=Z if realized else delta,lower=lower,lower_failure=failure))
    return dict(alpha=alpha,uniform=True,realized=realized,rows=rows,upper_bounds=[r['upper'] for r in rows],certificates=len(rows),exact=0)

def lockin_summary(job):
    m=job['actions'];need(type(m)is int and 2<=m<=10000,'actions');b=list(map(rat,job['boundary']));need(1<=len(b)<=100000,'boundary length');q=1-Q(1,m)
    v=Q(1) if any(x<0 for x in b) else q if any(x<t for t,x in enumerate(b,1)) else Z
    return dict(bounds=[v,v],worst_failure=q,certificates=1,exact=1)

def persistent_summary(job):
    p=rat(job['probability']);need(0<=p<=1,'probability');b=list(map(rat,job['boundary']));need(1<=len(b)<=100000,'boundary length');v=(1-p)*int(any(-p*t>x for t,x in enumerate(b,1)))+p*int(any((1-p)*t>x for t,x in enumerate(b,1)))
    return dict(bounds=[v,v],mean_regret=Z,certificates=1,exact=1)

SUMMARIES={'anytime_regret':anytime_summary,'anytime_quantile':quantile_summary,'undiscounted_controller':controller_summary,'undiscounted_bandit':bandit_summary,'undiscounted_lockin':lockin_summary,'undiscounted_persistent':persistent_summary}
def verify(job):
    r=SUMMARIES[job['kind']](job);need(canonical(r)==canonical(job['summary']),'undiscounted summary mismatch');return r

def nonstationary_summary(job):
    from .nonstationary_contract import path_contract,lift
    s,paths,_=path_contract(**job['path_model']);need(canonical(paths)==canonical(job['paths']),'path coverage')
    inner=job['finite_job'];need(inner['kind'] in ('anytime_regret','anytime_quantile'),'finite anytime job')
    expected=prepare([lift(s['models'],p) for p in paths],s['horizon'],**job['decision'])
    need(canonical(expected)==canonical(prepare(**inner['model'])),'clock reduction mismatch')
    r=verify(inner);return r|{'paths':len(paths)}
KINDS.add('nonstationary_anytime_regret');SUMMARIES['nonstationary_anytime_regret']=nonstationary_summary
