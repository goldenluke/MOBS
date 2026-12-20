"""Finite active change detection, exact rational certificates.
A scenario is a time-indexed sequence of joint observation/next-state kernels.
No alarm is an admissible policy, including for alpha=0. Time t counts observations.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from .adaptive_contract import rat
from .protocol import need, canonical
from .pomdp_contract import model, matrix, vm

Z=Q(0); ONE=Q(1)

def prepare(scenarios,horizon,alpha='1/20',criterion='delay',action_costs=None,budget=None):
    need(type(horizon)is int and 1<=horizon<=12,'horizon 1..12')
    need(isinstance(scenarios,list) and 2<=len(scenarios)<=32,'scenario count 2..32')
    need(criterion in ('delay','miss'),'criterion')
    alpha=rat(alpha);need(0<=alpha<=1,'false alarm probability')
    ss=[]
    for raw in scenarios:
        nu=raw['change'];need(nu is None or (type(nu)is int and 1<=nu<=horizon),'change index')
        ms=raw['models'];need(isinstance(ms,list) and len(ms)==horizon,'one kernel per observation')
        ms=[model(m) for m in ms];first=ms[0]
        need(all(all(m[k]==first[k] for k in ('n_states','actions','observations')) for m in ms),'within-scenario structure')
        # Initial distribution is used only at time zero; require it to be constant to prevent ambiguity.
        need(all(m['initial']==first['initial'] for m in ms),'initial distribution must not change; use kernel transitions')
        ss.append(dict(change=nu,models=ms))
    A,O=ss[0]['models'][0]['actions'],ss[0]['models'][0]['observations']
    need(all(z['models'][0]['actions']==A and z['models'][0]['observations']==O for z in ss),'common observable alphabet')
    need(any(z['change'] is None for z in ss) and any(z['change'] is not None for z in ss),'need null and alternative')
    need(sum((len(A)*len(O))**t for t in range(horizon+1))*sum(z['models'][0]['n_states']**2 for z in ss)<=2_000_000,'Bellman work limit')
    costs=[Z]*len(A) if action_costs is None else list(map(rat,action_costs));need(len(costs)==len(A) and min(costs)>=0,'action costs')
    B=horizon*max(costs) if budget is None else rat(budget);need(B>=0,'budget')
    return dict(scenarios=ss,horizon=horizon,alpha=alpha,criterion=criterion,action_costs=costs,budget=B)

def alt_indices(s):return [i for i,z in enumerate(s['scenarios']) if z['change'] is not None]

def submodel(s,J):return s|{'scenarios':[z for i,z in enumerate(s['scenarios']) if z['change'] is None or i in J]}

def subsets(s,profile):
    J=alt_indices(s);need(not profile or len(J)<=6,'full alternative profile <=6')
    return [u for k in range(1,len(J)+1) for u in combinations(J,k)] if profile else [tuple(J)]

def key(J):return ','.join(map(str,J))

def terminal(s,t,alarm):
    """Risk on alternatives; false alarms on nulls and pre-change alternatives."""
    H=s['horizon'];L=[];F=[]
    for z in s['scenarios']:
        nu=z['change'];valid=alarm and nu is not None and t>=nu
        F.append(Q(int(alarm and (nu is None or t<nu))))
        if nu is not None:
            L.append(Q((t-nu if valid else H+1-nu) if s['criterion']=='delay' else int(not valid)))
    return L,F

def operators(s):
    A=s['scenarios'][0]['models'][0]['actions'];O=s['scenarios'][0]['models'][0]['observations']
    return [[[[matrix(m,a,o) for o in O] for a in A] for m in z['models']] for z in s['scenarios']]

def step(T,t,a,o,v):return tuple(tuple(vm(row,T[i][t][a][o])) for i,row in enumerate(v))
def initial(s):return tuple(tuple(z['models'][0]['initial']) for z in s['scenarios'])

def simplex(v,n):
    need(isinstance(v,list) and len(v)==n,'simplex length');v=list(map(rat,v));need(min(v)>=0 and sum(v)==1,'simplex');return v

def best_response(s,prior,multipliers):
    """Minimum lambda-weighted risk + mu-weighted false alarm over all trees."""
    J=alt_indices(s);p=simplex(prior,len(J));mu=list(map(rat,multipliers));need(len(mu)==len(s['scenarios']) and min(mu)>=0,'nonnegative multipliers')
    T=operators(s);H=s['horizon'];cost=s['action_costs'];O=len(T[0][0][0]);A=len(cost)
    def stop_value(t,v,alarm):
        L,F=terminal(s,t,alarm);m=[sum(row) for row in v]
        return sum(w*l*m[i] for w,l,i in zip(p,L,J))+sum(w*f*x for w,f,x in zip(mu,F,m))
    @lru_cache(None)
    def rec(t,b,v):
        best=(stop_value(t,v,False),None);a=(stop_value(t,v,True),'alarm')
        if a[0]<best[0]:best=a
        if t<H:
            for j in range(A):
                if cost[j]>b:continue
                children=[rec(t+1,b-cost[j],step(T,t,j,o,v)) for o in range(O)]
                val=sum(x[0] for x in children)
                if val<best[0]:best=(val,[j,[x[1] for x in children]])
        return best
    return rec(0,s['budget'],initial(s))

def evaluate(s,policy):
    T=operators(s);H=s['horizon'];cost=s['action_costs'];O=len(T[0][0][0]);J=alt_indices(s)
    def rec(t,b,v,p):
        if p is None or p=='alarm':
            L,F=terminal(s,t,p=='alarm');m=[sum(x) for x in v]
            return [l*m[i] for l,i in zip(L,J)],[f*x for f,x in zip(F,m)]
        need(t<H and isinstance(p,list) and len(p)==2 and type(p[0])is int and 0<=p[0]<len(cost) and cost[p[0]]<=b and isinstance(p[1],list) and len(p[1])==O,'invalid alarm tree or budget')
        a,children=p;L=[Z]*len(J);F=[Z]*len(v)
        for o,c in enumerate(children):
            ll,ff=rec(t+1,b-cost[a],step(T,t,a,o,v),c);L=[x+y for x,y in zip(L,ll)];F=[x+y for x,y in zip(F,ff)]
        return L,F
    return rec(0,s['budget'],initial(s),policy)

def controlled_tv(s,i,j,horizon):
    """Maximal observation-history TV for a pair over all adaptive sensing policies.
    Stopping is allowed, so the bound applies to any alarm event through horizon.
    """
    T=operators(s);T=[T[i],T[j]];v=initial(s);cost=s['action_costs'];O=len(T[0][0][0])
    @lru_cache(None)
    def rec(t,b,v):
        val=abs(sum(v[0])-sum(v[1]))
        if t<horizon:
            for a,c in enumerate(cost):
                if c<=b:val=max(val,sum(rec(t+1,b-c,step(T,t,a,o,v)) for o in range(O)))
        return val
    return rec(0,s['budget'],(v[i],v[j]))/2

def tv_bounds(s):
    J=alt_indices(s);N=[i for i,z in enumerate(s['scenarios']) if z['change'] is None];out=[]
    for i in J:
        nu=s['scenarios'][i]['change'];times=range(nu,s['horizon']+1) if s['criterion']=='delay' else [s['horizon']]
        vals=[min(controlled_tv(s,i,j,t) for j in N) for t in times]
        out.append(dict(change=nu,times=list(times),tv=vals,lower=sum(max(Z,ONE-s['alpha']-v) for v in vals)))
    return out

def certificate(s,c,tv=None):
    P=c['policies'];need(isinstance(P,list) and 1<=len(P)<=256,'policy count');w=simplex(c['weights'],len(P));p=simplex(c['prior'],len(alt_indices(s)))
    mu=list(map(rat,c['multipliers']));need(len(mu)==len(s['scenarios']) and min(mu)>=0,'multipliers')
    vals=[evaluate(s,t) for t in P];L=[sum(wj*v[0][i] for wj,v in zip(w,vals)) for i in range(len(p))];F=[sum(wj*v[1][i] for wj,v in zip(w,vals)) for i in range(len(mu))]
    need(max(F)<=s['alpha'],'false alarm constraint violated')
    D=max(Z,best_response(s,p,mu)[0]-s['alpha']*sum(mu));U=max(L)
    tv=tv_bounds(s) if tv is None else tv;lower=max(D,max(z['lower'] for z in tv));need(lower<=U,'inconsistent lower bound')
    return dict(bounds=[lower,U],dual_lower=D,tv_lower=max(z['lower'] for z in tv),risks=L,false_alarms=F,tv=tv,certificates=1,exact=int(lower==U))

def summary(job):
    raw=job['model'];s=prepare(**raw);need(type(job['profile'])is bool,'profile flag');J=alt_indices(s);subs=subsets(s,job['profile']);need(set(job['subproblems'])=={key(u) for u in subs},'subset coverage')
    # Compute all pair TV bounds once on the full model, then select corresponding alternatives.
    tv=dict(zip(J,tv_bounds(s)));reports={key(u):certificate(submodel(s,u),job['subproblems'][key(u)],[tv[i] for i in u]) for u in subs}
    full=reports[key(J)];levels=[]
    if job['profile']:
        for k in range(1,len(J)+1):
            rows=[reports[key(u)]['bounds'] for u in subs if len(u)<=k];levels.append([max(v[j] for v in rows) for j in (0,1)])
    return full|dict(levels=levels,subsets=reports,certificates=len(reports),exact=sum(v['exact'] for v in reports.values()))

def verify_change_detection(job):
    r=summary(job);need(canonical(r)==canonical(job['summary']),'change detection summary mismatch');return r


def exchangeable_nulls(horizon):
    """Extreme points of all exchangeable binary laws of length H: uniform count orbits.
    Urn state = remaining ones; the clock is explicit in the kernel schedule.
    """
    need(type(horizon)is int and 1<=horizon<=8,'exchangeable horizon 1..8')
    H=horizon;n=H+1;out=[]
    for K in range(H+1):
        ms=[];I=[int(x==K) for x in range(n)]
        for t in range(H):
            r=H-t;rows=[]
            for x in range(n):
                p=Q(x,r) if x<=r else Q(0) # impossible states receive a valid arbitrary row
                row=[Z]*(2*n);row[x]=1-p
                if x>0:row[n+x-1]=p
                rows.append(row)
            ms.append(dict(n_states=n,actions=['a'],observations=['0','1'],initial=I,rows=rows))
        out.append(dict(change=None,models=ms))
    return out


def exchangeable_summary(job):
    H=job['horizon'];alternatives=job['alternatives'];need(isinstance(alternatives,list) and bool(alternatives) and all(z['change'] is not None for z in alternatives),'alternatives only')
    child=job['finite_job'];need(child['kind']=='minimax_change_detection','inner detection kind')
    s=prepare(exchangeable_nulls(H)+alternatives,H,job['alpha'],job['criterion']);need(canonical(s)==canonical(prepare(**child['model'])) and child['profile']==job['profile'],'exchangeable coverage mismatch')
    r=verify_change_detection(child)
    return r|dict(null_orbits=H+1,null_class='all exchangeable binary laws on the fixed horizon',certificates=r['certificates']+1,exact=r['exact']+int(r['bounds'][0]==r['bounds'][1]))

def verify_exchangeable_detection(job):
    r=exchangeable_summary(job);need(canonical(r)==canonical(job['summary']),'exchangeable summary mismatch');return r
