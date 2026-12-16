"""Joint trajectory CVaR synthesis, finite prefixes and unlimited horizons."""
from fractions import Fraction as Q
from itertools import product
from .protocol import need,canonical
from .adaptive_contract import rat
from .cvar_contract import alpha_value,cvar_law,phi,common_risk
from .endogenous_tail import propose_matrix
from .reactive_history import _propose,_prior,_rounds
from .joint_cvar_contract import TrajectoryGame,lower,law_bank,mixture_lower,scenario_data,scenario_matrix,mix_law,finite_summary,discounted_summary,average_setup,average_summary,profile_summary
Z=Q(0); ONE=Q(1)

def model(marginals,worlds,initial,horizon,constraints=None,timing='post',state_information=False,discount=1,stage_objective='spread',cost_table=None,open_loop=False):
    return dict(marginals=marginals,worlds=worlds,initial=initial,horizon=horizon,constraints=constraints,timing=timing,state_information=state_information,objective='risk',discount=discount,threshold=0,stage_objective=stage_objective,cost_table=cost_table,open_loop=open_loop)

def solve(g,rounds,tol,max_nodes):
    need(type(max_nodes)is int and 1<=max_nodes<=255,'partition node cap');best=None;leaves=[];bank=[];seen=set();witness=None;md=g.lower
    def add(rules):
        for r in rules:
            k=canonical(r)
            if k not in seen and len(bank)<64:seen.add(k);bank.append(r)
    def improve():
        nonlocal witness,md
        try:laws,pts=law_bank(g,bank)
        except ValueError:return
        M=[[sum(p*phi(z,t,g.alpha) for z,p in law) for law in row for t in pts] for row in laws];c=propose_matrix(M);candidate=dict(rules=bank[:],prior=_prior(c,len(M)));d=mixture_lower(g,candidate)
        if witness is None or d>md:witness=candidate;md=d
        _,t,_=common_risk([mix_law(r,best[2]) for r in laws],g.alpha);upper(t)
    def upper(t,w=None):
        nonlocal best
        g.interval=(t,t)
        if w is None:
            c=_propose(g,rounds,tol);w=c['weights'];add(c['rules'])
        U,r=g.best_response(w);add([r])
        if best is None or U<best[0]:best=(U,t,w)
    def node(l,u):
        g.interval=(l,u);c=_propose(g,rounds,tol);D=lower(g,c);add(c['rules']);w=c.pop('weights');upper((l+u)/2,w);leaves.append((D,l,u,c));return c
    upper(g.lower);upper(g.upper);root=node(g.lower,g.upper);n=1;improve()
    while n+2<=max_nodes:
        D,l,u,c=min(leaves,key=lambda x:x[0])
        if best[0]-max(D,md)<=tol or l==u:break
        leaves.remove((D,l,u,c));m=(l+u)/2;upper(m);c['children']=[node(l,m),node(m,u)];n+=2;improve()
    return dict(weights=best[2],eta=best[1],partition=root,**({'mixture_witness':witness} if witness is not None else {}))

def scenario(g,cap):
    laws,pts,n=scenario_data(g,cap);priors=[];best=None
    for etas in product(*pts):
        M=scenario_matrix(laws,etas,g.alpha);c=propose_matrix(M);w=c['learner_weights'];priors.append(_prior(c,len(M)));U=max(cvar_law(mix_law(row,w),g.alpha)['value'] for row in laws)
        if best is None or U<best[0]:best=(U,w)
    return dict(weights=best[1],priors=priors)

def joint_trajectory_cvar(marginals,worlds,initial,horizon,alpha='1/2',aggregation='stage_sum',nature_risk='mixture',max_nodes=31,max_rules=64,rounds=16,tol='1/1000',**kwargs):
    raw=model(marginals,worlds,initial,horizon,**kwargs);g=TrajectoryGame(raw,aggregation,alpha);t=_rounds(rounds,tol);need(nature_risk in ('mixture','scenario'),'nature risk');c=solve(g,rounds,t,max_nodes) if nature_risk=='mixture' else scenario(g,max_rules);j=dict(kind='joint_trajectory_cvar',model=raw,alpha=g.alpha,aggregation=aggregation,nature_risk=nature_risk,max_rules=max_rules,certificate=c);j['summary']=finite_summary(j);return j

def joint_trajectory_discounted_cvar(marginals,worlds,initial,horizon,discount='1/2',**kwargs):
    j=dict(kind='joint_trajectory_discounted_cvar',inner=joint_trajectory_cvar(marginals,worlds,initial,horizon,discount=discount,**kwargs));j['summary']=discounted_summary(j);return j

def joint_trajectory_average_cvar(marginals,worlds,initial,horizon,alpha='1/2',aggregation='stage_sum',blocks=None,rounds=16,tol=0,**kwargs):
    raw=model(marginals,worlds,initial,horizon,**kwargs);t=_rounds(rounds,tol);v,reset,gs=average_setup(raw,aggregation,alpha);j=dict(kind='joint_trajectory_average_cvar',model=raw,alpha=alpha_value(alpha),aggregation=aggregation,blocks=[] if blocks is None else blocks,certificate=None)
    if v is not None:j['summary']=average_summary(j);return j
    N=len(gs[0].P);rules=[];rows=[];seen=set();D=U=None
    def add(rule):
        k=canonical(rule)
        if k in seen:return False
        seen.add(k);rules.append(rule);rows.append([g.payoff(rule) for g in gs]);return True
    add(gs[0].best_response([Q(1,N)]*N)[1])
    for _ in range(rounds):
        L=[sum(r,[]) for r in rows];M=[r for s in rows for r in s];p=_prior(propose_matrix(L),len(L));w=propose_matrix(M)['learner_weights'];d=min(sum(x*r[j] for x,r in zip(p,L)) for j in range(len(L[0])));u,rule=max((g.best_response(w) for g in gs),key=lambda r:r[0])
        if D is None or d>D:D=d;bank=rules[:];prior=p
        if U is None or u<U:U=u;weights=w
        if U-D<=t or not add(rule):break
    j['certificate']=dict(weights=weights,prior=prior,rules=bank);j['summary']=average_summary(j);return j

def joint_trajectory_cvar_profile(marginals,worlds,initial,horizon,alphas=('1','1/2','1/20'),**kwargs):
    checks=[joint_trajectory_cvar(marginals,worlds,initial,horizon,alpha=a,**kwargs) for a in alphas];need(checks,'risk curve');j=dict(kind='joint_trajectory_cvar_profile',model=checks[0]['model'],alphas=list(alphas),aggregation=checks[0]['aggregation'],nature_risk=checks[0]['nature_risk'],checks=checks);j['summary']=profile_summary(j);return j
