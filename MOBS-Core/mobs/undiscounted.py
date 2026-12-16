"""Undiscounted time-uniform regret: finite minimax and infinite certificates."""
from fractions import Fraction as Q
from .adaptive_contract import rat
from .protocol import need
from .regret_contract import prepare,subsets,key,submodel
from .tail_regret import propose
from .undiscounted_contract import CrossingGame,quantile_points,crossing_certificate,controller_data,SUMMARIES

def finish(kind,**data):
    job=dict(kind=kind,**data);job['summary']=SUMMARIES[kind](job);return job

def anytime_regret(models,horizon,boundary,action_costs=None,budget=None,profile=False,compare_open_loop=False,rounds=32,tol='0'):
    raw=dict(models=models,horizon=horizon,discount=1,action_costs=action_costs,budget=budget);s=prepare(**raw);out={}
    for J in subsets(len(s['models']),profile):
        g=CrossingGame(submodel(s,J),boundary);out[key(J)]={'adaptive':propose(g,0,rounds=rounds,tol=tol)}
        if compare_open_loop:out[key(J)]['open_loop']=propose(g,0,open_loop=True,rounds=rounds,tol=tol)
    return finish('anytime_regret',model=raw,boundary=boundary,profile=profile,compare_open_loop=compare_open_loop,subproblems=out)

def anytime_quantile(models,horizon,alpha='1/20',action_costs=None,budget=None,rounds=32,tol='0'):
    raw=dict(models=models,horizon=horizon,discount=1,action_costs=action_costs,budget=budget);s=prepare(**raw);alpha=rat(alpha);need(0<=alpha<1,'alpha');pts=quantile_points(s);lo=0;hi=len(pts)-1;checks=[]
    def check(j):
        g=CrossingGame(s,[t*pts[j] for t in range(1,horizon+1)]);c=propose(g,0,rounds=rounds,tol=tol);checks.append(dict(index=j,certificate=c));return crossing_certificate(g,c)['bounds']
    check(hi)
    while lo<hi:
        j=(lo+hi)//2;D,U=check(j)
        if D>alpha:lo=j+1
        elif U<=alpha:hi=j
        else:break
    return finish('anytime_quantile',model=raw,alpha=alpha,checks=checks)

def potentials_lp(rows,n,upper):
    # Optimize scalar drift with bounded potentials. Recompute exact drift after rounding;
    # LP status and floating-point objective are not used as certificates.
    from scipy.optimize import linprog
    A=[];B=[];sgn=1 if upper else -1
    for x,p,c in rows:
        A.append([sgn*(float(z)-int(x==j)) for j,z in enumerate(p)]+[-1]);B.append(-sgn*float(c))
    lp=linprog([0]*n+[1],A_ub=A,b_ub=B,bounds=[(0,0)]+[(-100000,100000)]*(n-1)+[(None,None)],method='highs')
    return [Q(float(x)).limit_denominator(10**6) for x in lp.x[:-1]] if lp.success else [Q(0)]*n

def undiscounted_controller(models,controller,horizons,alpha='1/20',switching=False,potentials=None):
    P,r,phys=controller_data(models,controller)
    if potentials is None:
        groups=[list(range(len(P)))] if switching else [[i] for i in range(len(P))];potentials=[]
        for group in groups:
            h=potentials_lp([(x,p,r[i][x]) for i in group for x,p in enumerate(P[i])],len(P[0]),True)
            v=potentials_lp([row for i in group for row in phys[i]],len(phys[0][0][1]),False)
            # Degenerate numerical proposals may be inferior to zero potentials.
            from .undiscounted_contract import dot
            if max(r[i][x]+dot(p,h)-h[x] for i in group for x,p in enumerate(P[i]))>max(r[i][x] for i in group for x in range(len(h))):h=[Q(0)]*len(h)
            if min(c+dot(p,v)-v[x] for i in group for x,p,c in phys[i])<min(c for i in group for x,p,c in phys[i]):v=[Q(0)]*len(v)
            potentials.append(dict(controller_bias=h,oracle_bias=v))
    return finish('undiscounted_controller',models=models,controller=controller,horizons=horizons,alpha=alpha,switching=switching,potentials=potentials)

def undiscounted_bandit(horizons,alpha='1/20',realized=False):return finish('undiscounted_bandit',horizons=horizons,alpha=alpha,realized=realized)
def undiscounted_lockin(actions,boundary):return finish('undiscounted_lockin',actions=actions,boundary=boundary)
def undiscounted_persistent(probability,boundary):return finish('undiscounted_persistent',probability=probability,boundary=boundary)

def nonstationary_anytime_regret(models,horizon,max_switches=None,variation=None,boundary=None,alpha=None,action_costs=None,budget=None,profile=False,compare_open_loop=False,rounds=32,tol='0'):
    from .nonstationary_contract import path_contract,lift
    s,paths,_=path_contract(models,horizon,max_switches,variation);ms=[lift(s['models'],p) for p in paths];need((boundary is None)!=(alpha is None),'specify boundary or alpha')
    opts=dict(action_costs=action_costs,budget=budget,rounds=rounds,tol=tol)
    if alpha is not None:
        need(not profile and not compare_open_loop,'quantile profile not implemented');inner=anytime_quantile(ms,horizon,alpha,**opts)
    else:inner=anytime_regret(ms,horizon,boundary,profile=profile,compare_open_loop=compare_open_loop,**opts)
    return finish('nonstationary_anytime_regret',path_model=s,paths=paths,decision=dict(discount=1,action_costs=action_costs,budget=budget),finite_job=inner)
