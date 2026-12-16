"""Reactive history synthesis: exact separation, numerical proposals only."""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need,canonical
from .adaptive_contract import rat
from .reactive_history_contract import (spec,HistoryGame,history_summary,discounted_summary,block_summary,block_data,reset_check,reset_discounted_summary,password_summary,profile_summary,markov_spec,local_matrices,local_bounds,markov_summary,polytope_models,polytope_summary,unrestricted,dot)
from .endogenous_tail import propose_matrix
Z=Q(0);ONE=Q(1)

def _prior(c,n):
    p=[Z]*n
    for i,x in zip(c['rows'],c['adversary_weights']):p[i]=x
    return p

def _rounds(rounds,tol):
    need(type(rounds)is int and 1<=rounds<=128 and rat(tol)>=0,'iteration settings');return rat(tol)

def _propose(g,rounds,tol):
    N=len(g.P);trees=[];rows=[];seen=set();bestD=bestU=None
    def add(t):
        k=canonical(t)
        if k in seen:return False
        seen.add(k);trees.append(t);rows.append(g.payoff(t));return True
    _,t=g.best_response([Q(1,N)]*N);add(t)
    for _ in range(rounds):
        c=propose_matrix(rows);w=c['learner_weights'];p=_prior(c,len(rows));D=min(sum(x*r[j] for x,r in zip(p,rows)) for j in range(N));U,t=g.best_response(w)
        if bestD is None or D>bestD:bestD=D;bank=trees[:];prior=p
        if bestU is None or U<bestU:bestU=U;weights=w
        if bestU-bestD<=tol or not add(t):break
    return dict(weights=weights,rules=bank,prior=prior)

def reactive_history(models,horizon,timing='post',state_information=False,objective='risk',discount=1,threshold=0,reference='adaptive',max_switches=None,variation=None,action_costs=None,budget=None,rounds=32,tol=0,compare_pure=False):
    need(type(compare_pure)is bool,'compare pure');s=spec(models,horizon,timing,state_information,objective,discount,threshold,reference,max_switches,variation,action_costs,budget);g=HistoryGame(s);t=_rounds(rounds,tol);j=dict(kind='reactive_history',model=s,certificate=_propose(g,rounds,t),compare_pure=compare_pure);j['summary']=history_summary(j);return j

def reactive_discounted(models,horizon,discount='1/2',**kwargs):
    inner=reactive_history(models,horizon,discount=discount,**kwargs);j=dict(kind='reactive_discounted',inner=inner);j['summary']=discounted_summary(j);return j

def reactive_block_average(models,horizon,adversary_scope='unrestricted',rounds=32,tol=0,**kwargs):
    t=_rounds(rounds,tol);s=spec(models,horizon,**kwargs);unrestricted(s);need(s['discount']==1,'average discount');j=dict(kind='reactive_block_average',model=s,adversary_scope=adversary_scope)
    if ONE in s['models'][0]['initial'] and reset_check(s):j['inner']=reactive_history(**s,rounds=rounds,tol=t)
    else:
        need(adversary_scope=='unrestricted' and s['objective']=='risk','general block risk only');_,gs=block_data(s);N=len(gs[0].P);trees=[];R=[];seen=set()
        def add(tree):
            k=canonical(tree)
            if k in seen:return False
            seen.add(k);trees.append(tree);R.append([g.payoff(tree) for g in gs]);return True
        _,tree=gs[0].best_response([Q(1,N)]*N);add(tree);bestD=bestU=None
        for _ in range(rounds):
            low=[sum(r,[]) for r in R];up=[row for r in R for row in r];c=propose_matrix(low);p=_prior(c,len(R));D=min(sum(x*r[k] for x,r in zip(p,low)) for k in range(N*len(gs)));w=propose_matrix(up)['learner_weights'];U,tree=max((g.best_response(w) for g in gs),key=lambda x:x[0]);
            if bestD is None or D>bestD:bestD=D;bank=trees[:];prior=p
            if bestU is None or U<bestU:bestU=U;weights=w
            if bestU-bestD<=t or not add(tree):break
        j['certificate']=dict(weights=weights,rules=bank,prior=prior)
    j['summary']=block_summary(j);return j

def reactive_reset_discounted(models,horizon,discount='1/2',adversary_scope='unrestricted',**kwargs):
    inner=reactive_history(models,horizon,discount=discount,**kwargs);j=dict(kind='reactive_reset_discounted',inner=inner,adversary_scope=adversary_scope);j['summary']=reset_discounted_summary(j);return j

def reactive_password(actions=2,horizon=8,discount='1/2',timing='post'):
    raw=dict(actions=actions,horizon=horizon,discount=discount,timing=timing);return dict(kind='reactive_password',model=raw,summary=password_summary(**raw))

def reactive_history_profile(models,horizon,rounds=32,tol=0,**kwargs):
    s=spec(models,horizon,**kwargs);n=len(models);need(1<=n<=4,'profile mode count');subs={','.join(map(str,J)):reactive_history(**(s|{'models':[s['models'][i] for i in J]}),rounds=rounds,tol=tol) for k in range(1,n+1) for J in combinations(range(n),k)};j=dict(kind='reactive_history_profile',model=s,subproblems=subs);j['summary']=profile_summary(j);return j

def _local(M,timing):
    if timing=='post':
        a=min(range(len(M[0])),key=lambda a:max(row[a] for row in M));return dict(weights=[Q(i==a) for i in range(len(M[0]))],prior=[])
    c=propose_matrix(M);return dict(weights=c['learner_weights'],prior=_prior(c,len(M)))

def reactive_markov(models,discount='1/2',timing='post',iterations=32,potential=None,tol='1/1000000'):
    raw=dict(models=models,discount=discount,timing=timing);s=markov_spec(raw);_,n,tim,b=s;need(type(iterations)is int and 0<=iterations<=256 and rat(tol)>=0,'Markov iteration limit');v=[Z]*n if potential is None else list(map(rat,potential));need(len(v)==n,'potential size');best=None
    for _ in range(iterations+1):
        M=local_matrices(s,v);cs=[_local(m,tim) for m in M];j=dict(kind='reactive_markov',model=raw,potential=v,local=cs);r=markov_summary(j);j['summary']=r;l,u=r['bounds']
        if best is None or u-l<best['summary']['bounds'][1]-best['summary']['bounds'][0]:best=j
        if u-l<=rat(tol):break
        vs=[sum(local_bounds(m,tim,c['weights'],c['prior']))/2 for m,c in zip(M,cs)]
        # Limit denominator growth in proposals only. Verification exact.
        v=[(x-vs[0] if b==1 else x).limit_denominator(10**9) for x in vs]
    return best

def reactive_polytope(generators,horizon,equalities=None,targets=None,**kwargs):
    raw=dict(generators=generators,equalities=[] if equalities is None else equalities,targets=[] if targets is None else targets);_,M=polytope_models(raw);inner=reactive_history(M,horizon,**kwargs);j=dict(kind='reactive_polytope',model=raw,inner=inner);j['summary']=polytope_summary(j);return j


def reactive_joint(marginals,worlds,initial,horizon,constraints=None,timing='post',state_information=False,objective='risk',discount=1,threshold=0,stage_objective='spread',cost_table=None,open_loop=False,rounds=32,tol=0,compare_pure=False):
    from .reactive_history_contract import joint_game,joint_summary
    raw=dict(marginals=marginals,worlds=worlds,initial=initial,horizon=horizon,constraints=constraints,timing=timing,state_information=state_information,objective=objective,discount=discount,threshold=threshold,stage_objective=stage_objective,cost_table=cost_table,open_loop=open_loop);g,_=joint_game(raw);t=_rounds(rounds,tol);j=dict(kind='reactive_joint',model=raw,certificate=_propose(g,rounds,t),compare_pure=compare_pure);j['summary']=joint_summary(j);return j

def reactive_joint_discounted(marginals,worlds,initial,horizon,discount='1/2',**kwargs):
    from .reactive_history_contract import joint_infinite_summary
    j=dict(kind='reactive_joint_discounted',inner=reactive_joint(marginals,worlds,initial,horizon,discount=discount,**kwargs));j['summary']=joint_infinite_summary(j);return j

def reactive_joint_reset(marginals,worlds,initial,horizon,**kwargs):
    from .reactive_history_contract import joint_infinite_summary
    j=dict(kind='reactive_joint_reset',inner=reactive_joint(marginals,worlds,initial,horizon,**kwargs));j['summary']=joint_infinite_summary(j);return j


def reactive_quantile(models,horizon,alpha='1/20',rounds=32,tol=0,**kwargs):
    from .reactive_history_contract import support,quantile_summary
    s=spec(models,horizon,objective='tail',**kwargs);j=dict(kind='reactive_quantile',model=s,alpha=alpha,checks=[reactive_history(**(s|{'threshold':u}),rounds=rounds,tol=tol) for u in support(s)]);j['summary']=quantile_summary(j);return j

def reactive_discounted_tail(models,horizon,threshold=0,discount='1/2',**kwargs):
    from .reactive_history_contract import discounted_tail_summary
    b=rat(discount);u=rat(threshold);need(0<b<1,'discount');e=b**horizon;l=reactive_history(models,horizon,objective='tail',threshold=u/(1-b),discount=b,**kwargs);h=reactive_history(models,horizon,objective='tail',threshold=(u-e)/(1-b),discount=b,**kwargs);j=dict(kind='reactive_discounted_tail',threshold=u,lower=l,upper=h);j['summary']=discounted_tail_summary(j);return j
