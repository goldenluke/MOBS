"""Temporal structural solvers; LP proposals verified rationally."""
from fractions import Fraction as Q
from collections import defaultdict
from .protocol import need
from .adaptive_contract import rat
from .structural_multiworld import propose_lp
from .temporal_structural_contract import (options,model_data,prefix_data,prefix_summary,cvar_data,cvar_summary,occupation_data,periodic_lp,average_summary,source_summary,endogenous_summary,block_lp,dot)

def _checks(c,A,b):return dict(minimum=propose_lp((c,A,b,[],[])),maximum=propose_lp(([-x for x in c],A,b,[],[])))

def _raw(marginals,worlds,initial,constraints):return dict(marginals=marginals,worlds=worlds,initial=initial,constraints=constraints)

def _prefix(kind,marginals,worlds,initial,horizon,mode,objective,threshold,criterion,discount,constraints,events,intercept,slope):
    return dict(kind=kind,model=_raw(marginals,worlds,initial,constraints),horizon=horizon,mode=mode,objective=objective,threshold=threshold,criterion=criterion,discount=discount,events=[] if events is None else events,intercept=intercept,slope=slope)

def temporal_structural_prefix(marginals,worlds,initial,horizon,mode='marginal',objective='spread',threshold=0,criterion='average_stage',discount='1/2',constraints=None,events=None,intercept=0,slope=0):
    j=_prefix('temporal_structural_prefix',marginals,worlds,initial,horizon,mode,objective,threshold,criterion,discount,constraints,events,intercept,slope);_,W,A,b,L,c,_=prefix_data(j);j['checks']=_checks(c,A,b);j['summary']=prefix_summary(j);return j

def temporal_structural_discounted(marginals,worlds,initial,horizon,mode='marginal',objective='spread',threshold=0,discount='1/2',constraints=None,events=None):
    j=_prefix('temporal_structural_discounted',marginals,worlds,initial,horizon,mode,objective,threshold,'discounted_stage',discount,constraints,events,0,0);_,W,A,b,L,c,_=prefix_data(j);j['checks']=_checks(c,A,b);j['summary']=prefix_summary(j);return j

def temporal_structural_cvar(marginals,worlds,initial,horizon,alpha='1/2',mode='marginal',objective='spread',threshold=0,criterion='gain_risk',discount='1/2',constraints=None,events=None,intercept=0,slope=0):
    j=_prefix('temporal_structural_cvar',marginals,worlds,initial,horizon,mode,objective,threshold,criterion,discount,constraints,events,intercept,slope);j['alpha']=alpha;pts,mins,P=cvar_data(j);j['minimum_checks']=[propose_lp(p) for p in mins];j['maximum_check']=propose_lp(P);j['summary']=cvar_summary(j);return j

def iid_source(law):return dict(initial=[1],emissions=[list(law)],next=[[[1] for _ in law]])

def stationary_block_source(job,extreme='maximum'):
    """Extend the certified stationary H-block witness to a stationary source.
    The resulting source is exact on H-blocks, not necessarily infinite optimal.
    """
    need(job['kind'] in ('temporal_structural_prefix','temporal_structural_discounted') and job['mode']=='stationary' and extreme in ('minimum','maximum'),'stationary prefix witness');prefix_summary(job);d,W,A,b,L,c,_=prefix_data(job);p=list(map(rat,job['checks'][extreme]['x']));K=len(d[0]);m=defaultdict(Q)
    for w,v in zip(W,p):m[w[:-1]]+=v
    S=sorted(h for h,v in m.items() if v);need(len(S)<=64,'stationary source memory cap');ix={h:i for i,h in enumerate(S)};mass=dict(zip(W,p));E=[];D=[]
    for h in S:
        row=[mass.get(h+(f,),Q(0))/m[h] for f in range(K)];E.append(row);out=[]
        for f,v in enumerate(row):
            g=(h+(f,))[1:] if h else ();j=ix[g] if v else 0;out.append([int(i==j) for i in range(len(S))])
        D.append(out)
    return dict(initial=[m[h] for h in S],emissions=E,next=D)

def temporal_structural_source(marginals,worlds,initial,source,mode='marginal',objective='spread',threshold=0,criterion='average_stage',alpha='1/2',constraints=None,events=None):
    j=dict(kind='temporal_structural_source',model=_raw(marginals,worlds,initial,constraints),source=source,mode=mode,objective=objective,threshold=threshold,criterion=criterion,alpha=alpha,events=[] if events is None else events);j['summary']=source_summary(j);return j

def temporal_structural_average(marginals,worlds,initial,mode='marginal',objective='spread',threshold=0,constraints=None,period=3,sources=None,enumerate_conditional=False):
    raw=_raw(marginals,worlds,initial,constraints);d,u,stage=options(raw,objective,threshold);T,A,b,*_=d;law=propose_lp(([Q(0)]*len(T),A,b,[],[]))['x'];ls=[iid_source(law)]+([] if sources is None else sources);S,J,p,c,A,b=occupation_data(d,stage,mode);occ=_checks(c,A,b);per=None
    if mode!='conditional':W,c,A,b=periodic_lp(d,stage,period);per=_checks(c,A,b)
    j=dict(kind='temporal_structural_average',model=raw,mode=mode,objective=objective,threshold=threshold,period=period,sources=ls,occupation=occ,periodic=per,enumerate_conditional=enumerate_conditional);j['summary']=average_summary(j);return j

def temporal_structural_endogenous(models,rule,controllers,initial_mode='shared_physical',analysis='prefix',**options):
    from .structural_multiworld_contract import endogenous_model
    raw=dict(models=models,rule=rule,controllers=controllers,initial_mode=initial_mode);data,_=endogenous_model(**raw);f={'prefix':temporal_structural_prefix,'discounted':temporal_structural_discounted,'cvar':temporal_structural_cvar,'average':temporal_structural_average,'source':temporal_structural_source,'discounted_cvar':temporal_structural_discounted_cvar,'crossing':temporal_structural_crossing,'audit':temporal_structural_audit,'profile':temporal_structural_profile};need(analysis in f,'temporal analysis');j=dict(kind='temporal_structural_endogenous',model=raw,inner=f[analysis](**data,**options));j['summary']=endogenous_summary(j);return j


def temporal_structural_discounted_cvar(marginals,worlds,initial,horizon,alpha='1/2',mode='marginal',objective='spread',threshold=0,discount='1/2',constraints=None,events=None):
    j=_prefix('temporal_structural_discounted_cvar',marginals,worlds,initial,horizon,mode,objective,threshold,'discounted_stage',discount,constraints,events,0,0);j['alpha']=alpha;pts,mins,P=cvar_data(j);j['minimum_checks']=[propose_lp(p) for p in mins];j['maximum_check']=propose_lp(P);j['summary']=cvar_summary(j);return j

def temporal_structural_crossing(marginals,worlds,initial,horizon,mode='marginal',objective='spread',threshold=0,constraints=None,events=None,intercept=0,slope=0):
    j=_prefix('temporal_structural_crossing',marginals,worlds,initial,horizon,mode,objective,threshold,'crossing','1/2',constraints,events,intercept,slope);_,W,A,b,L,c,_=prefix_data(j);j['checks']=_checks(c,A,b);j['summary']=prefix_summary(j);return j

def temporal_structural_audit(marginals,worlds,initial,horizon,events,constraints=None):
    from .temporal_structural_contract import audit_data,audit_summary
    j=dict(kind='temporal_structural_audit',model=_raw(marginals,worlds,initial,constraints),horizon=horizon,events=events);j['certificate']=propose_lp(audit_data(j));j['summary']=audit_summary(j);return j

def temporal_structural_profile(marginals,worlds,initial,horizon,events,constraints=None):
    from itertools import combinations
    from .temporal_structural_contract import audit_data,profile_summary
    n=len(events);need(1<=n<=6,'temporal profile size');j=dict(kind='temporal_structural_profile',model=_raw(marginals,worlds,initial,constraints),horizon=horizon,events=events);j['checks']=[propose_lp(audit_data(j,ids)) for k in range(1,n+1) for ids in combinations(range(n),k)];j['summary']=profile_summary(j);return j
