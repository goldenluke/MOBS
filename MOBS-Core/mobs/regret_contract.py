"""Finite-horizon minimax expected regret: exact standard-library contracts.
A model is fixed throughout the episode. Observations are the only feedback.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
from math import comb
from .protocol import need, canonical
from .adaptive_contract import rat
from .pomdp_contract import model, matrix, vm

Z=Q(0); ONE=Q(1)

def prepare(models,horizon,discount=1,action_costs=None,budget=None):
    need(isinstance(models,list) and 1<=len(models)<=64,'catalog size 1..64')
    ms=[]
    for raw in models:
        m=model(raw); n=m['n_states']; A=m['actions']; O=m['observations']
        c=raw['losses'];need(len(c)==len(A) and all(len(v)==n for v in c),'loss shape action x state')
        c=[list(map(rat,v)) for v in c];need(all(0<=x<=1 for v in c for x in v),'stage loss in [0,1]')
        m['losses']=c;ms.append(m)
    A,O=ms[0]['actions'],ms[0]['observations'];need(all(m['actions']==A and m['observations']==O for m in ms),'common observable alphabet')
    need(type(horizon)is int and 0<=horizon<=12,'horizon 0..12')
    need(sum((len(A)*len(O))**t for t in range(horizon+1))*sum(m['n_states']**2 for m in ms)<=2_000_000,'Bellman work limit')
    b=rat(discount);need(0<b<=1,'discount')
    costs=[Z]*len(A) if action_costs is None else list(map(rat,action_costs));need(len(costs)==len(A) and min(costs)>=0,'action costs')
    B=horizon*max(costs) if budget is None else rat(budget);need(B>=horizon*min(costs),'infeasible path budget')
    return dict(models=ms,horizon=horizon,discount=b,action_costs=costs,budget=B)

def simplex(v,n):
    need(isinstance(v,list) and len(v)==n,'simplex length');v=list(map(rat,v));need(min(v)>=0 and sum(v)==1,'simplex');return v

def mass_start(s,p):return tuple(tuple(w*x for x in m['initial']) for w,m in zip(p,s['models']))

def operators(s):
    return [[[matrix(m,a,o) for o in m['observations']] for a in m['actions']] for m in s['models']]

def feasible(s,h,b):return [a for a,c in enumerate(s['action_costs']) if c+(h-1)*min(s['action_costs'])<=b]

def bayes(s,p,open_loop=False):
    """Exact Bayes optimum and a deterministic observable policy; no numerical solver."""
    p=simplex(p,len(s['models']));ms=s['models'];T=operators(s);beta=s['discount'];O=ms[0]['observations'];cost=s['action_costs']
    def immediate(v,a):return sum(x*y for m,row in zip(ms,v) for x,y in zip(row,m['losses'][a]))
    @lru_cache(None)
    def rec(h,b,v):
        if h==0:return Z,None
        best=None
        for a in feasible(s,h,b):
            val=immediate(v,a);children=[]
            for o in range(len(O)):
                vv=tuple(tuple(vm(row,T[i][a][o])) for i,row in enumerate(v))
                r,t=rec(h-1,b-cost[a],vv);val+=beta*r;children.append(t)
            if best is None or val<best[0]:best=(val,[a,children])
        return best
    @lru_cache(None)
    def fixed(h,b,v):
        if h==0:return Z,()
        best=None
        for a in feasible(s,h,b):
            vv=tuple(tuple(sum(vm(row,T[i][a][o])[j] for o in range(len(O))) for j in range(len(row))) for i,row in enumerate(v))
            r,w=fixed(h-1,b-cost[a],vv);val=immediate(v,a)+beta*r
            if best is None or val<best[0]:best=(val,(a,)+w)
        return best
    if open_loop:
        value,w=fixed(s['horizon'],s['budget'],mass_start(s,p))
        return value,list(w)
    return rec(s['horizon'],s['budget'],mass_start(s,p))

def evaluate(s,policy,open_loop=False):
    """Validate every history (including probability-zero histories), evaluate every model."""
    ms=s['models'];T=operators(s);O=ms[0]['observations'];beta=s['discount'];cost=s['action_costs'];N=len(ms)
    def rec(h,b,v,t):
        if h==0:need(t is None,'terminal policy');return [Z]*N
        need(isinstance(t,list) and len(t)==2 and type(t[0])is int and t[0] in feasible(s,h,b) and isinstance(t[1],list) and len(t[1])==len(O),'policy tree / budget')
        a,children=t;R=[sum(x*y for x,y in zip(row,m['losses'][a])) for row,m in zip(v,ms)]
        for o,c in enumerate(children):
            vv=tuple(tuple(vm(row,T[i][a][o])) for i,row in enumerate(v));z=rec(h-1,b-cost[a],vv,c)
            R=[r+beta*x for r,x in zip(R,z)]
        return R
    if open_loop:
        need(isinstance(policy,list) and len(policy)==s['horizon'],'schedule length');v=tuple(tuple(m['initial']) for m in ms);R=[Z]*N;b=s['budget']
        for t,a in enumerate(policy):
            need(type(a)is int and a in feasible(s,s['horizon']-t,b),'schedule / budget');b-=cost[a]
            R=[r+beta**t*sum(x*y for x,y in zip(row,m['losses'][a])) for r,row,m in zip(R,v,ms)]
            v=tuple(tuple(sum(vm(row,T[i][a][o])[j] for o in range(len(O))) for j in range(len(row))) for i,row in enumerate(v))
        return R
    return rec(s['horizon'],s['budget'],tuple(tuple(m['initial']) for m in ms),policy)

def oracles(s):
    N=len(s['models']);return [bayes(s,[int(i==j) for i in range(N)])[0] for j in range(N)]

def submodel(s,J):return s|{'models':[s['models'][i] for i in J]}

def certificate(s,c,base,open_loop=False):
    N=len(s['models']);pol=c['policies'];need(isinstance(pol,list) and 1<=len(pol)<=256,'policy count');w=simplex(c['weights'],len(pol));p=simplex(c['prior'],N)
    values=[evaluate(s,t,open_loop) for t in pol];R=[sum(wj*v[i] for wj,v in zip(w,values))-base[i] for i in range(N)]
    D=bayes(s,p,open_loop)[0]-sum(x*y for x,y in zip(p,base));U=max(R);need(0<=D<=U and min(R)>=0,'regret certificate')
    return dict(bounds=[D,U],regrets=R,oracle_losses=base,policies=len(pol),certificates=1,exact=int(D==U))

def subsets(n,profile):
    need(type(profile)is bool and (not profile or n<=8),'profile limit 8');return [J for k in range(1,n+1) for J in combinations(range(n),k)] if profile else [tuple(range(n))]

def key(J):return ','.join(map(str,J))

def summary(job):
    s=prepare(**job['model']);n=len(s['models']);profile=job['profile'];compare=job['compare_open_loop'];need(type(compare)is bool,'compare flag');Js=subsets(n,profile);need(set(job['subproblems'])=={key(J) for J in Js},'subset coverage');base=oracles(s);out={};count=exact=0
    for J in Js:
        c=job['subproblems'][key(J)];need(set(c)==({'adaptive','open_loop'} if compare else {'adaptive'}),'policy class coverage');ss=submodel(s,J);b=[base[i] for i in J];row={}
        for mode,cert in c.items():
            r=certificate(ss,cert,b,mode=='open_loop');row[mode]=r;count+=r['certificates'];exact+=r['exact']
        out[key(J)]=row
    full=out[key(tuple(range(n)))];result=dict(bounds=full['adaptive']['bounds'],oracle_losses=base,regrets=full['adaptive']['regrets'],subproblems=out,certificates=count,exact=exact)
    if compare:
        b=full['open_loop']['bounds'];a=result['bounds'];result.update(open_loop_bounds=b,adaptivity_advantage=[max(Z,b[0]-a[1]),b[1]-a[0]])
    if profile:
        levels=[[max(out[key(J)]['adaptive']['bounds'][i] for J in Js if len(J)<=k) for i in (0,1)] for k in range(1,n+1)]
        M=sum(s['discount']**t for t in range(s['horizon']));D=levels[-1][0];levels=[ [max(v[0],(n*D-(n-k)*M)/k,Z),v[1]] for k,v in enumerate(levels,1)]
        result['levels']=levels
    return result

def verify_regret(job):
    r=summary(job);need(canonical(r)==canonical(job['summary']),'regret summary mismatch');return r


def discounted_summary(job):
    inner=job['finite_job'];r=verify_regret(inner);s=prepare(**inner['model']);need(s['discount']<1 and not any(s['action_costs']) and not inner['profile'] and not inner['compare_open_loop'],'infinite extension requires discount and no resource restriction');b=s['discount'];tail=b**s['horizon']/(1-b);D,U=r['bounds'];bounds=[max(Z,D-tail),min(1/(1-b),U+tail)];return dict(bounds=bounds,normalized_bounds=[(1-b)*v for v in bounds],finite_bounds=r['bounds'],tail=tail,certificates=r['certificates']+1,exact=r['exact']+int(bounds[0]==bounds[1]))

def verify_discounted_regret(job):
    r=discounted_summary(job);need(canonical(r)==canonical(job['summary']),'discounted regret summary');return r
