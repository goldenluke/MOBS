"""Public construction APIs for nonstationary learning and regret."""
from .nonstationary_contract import (path_contract,lift,regret_summary,filter_summary,continuation_spec,continuation_summary,window_summary,block_summary)
from .regret import minimax_regret
from .regret_bandit import symmetric_bandit_regret,continuous_symmetric_bandit,bandit_rate
from .adaptive_contract import rat
from .protocol import need

def nonstationary_regret(models,horizon,max_switches=None,variation=None,discount=1,action_costs=None,budget=None,profile=False,compare_open_loop=False,rounds=32,tol='0'):
    s,P,_=path_contract(models,horizon,max_switches,variation);decision=dict(discount=discount,action_costs=action_costs,budget=budget)
    inner=minimax_regret([lift(s['models'],p) for p in P],horizon,**decision,profile=profile,compare_open_loop=compare_open_loop,rounds=rounds,tol=tol)
    job=dict(kind='nonstationary_regret',model=s,paths=P,decision=decision,profile=profile,compare_open_loop=compare_open_loop,finite_job=inner);job['summary']=regret_summary(job);return job

def nonstationary_filter(models,horizon,history,max_switches=None,variation=None,alpha='1/20',prior=None):
    s,P,_=path_contract(models,horizon,max_switches,variation);job=dict(kind='nonstationary_filter',model=s,paths=P,history=history,alpha=alpha,prior=prior);job['summary']=filter_summary(job);return job

def nonstationary_replan(inference,discount=1,action_costs=None,budget=None,rounds=32,tol='0'):
    need(inference['kind']=='nonstationary_filter','requires filtering certificate');s,ms,_=continuation_spec(inference);h=s['horizon']-len(inference['history']);decision=dict(discount=discount,action_costs=action_costs,budget=budget)
    inner=minimax_regret(ms,h,**decision,rounds=rounds,tol=tol);job=dict(kind='nonstationary_replan',inference=inference,decision=decision,finite_job=inner);job['summary']=continuation_summary(job);return job

def drift_windows(rows,outcomes,max_steps,log,drift=None,alpha='1/20'):
    need(type(max_steps)is int and 1<=max_steps<=512,'window horizon')
    if drift is None:drift=[1]*max_steps
    job=dict(kind='drift_windows',rows=rows,outcomes=outcomes,max_steps=max_steps,log=log,drift=drift,alpha=alpha);job['summary']=window_summary(job);return job

def nonstationary_blocks(lengths,mode='rate',gap='1/4',splits=32):
    need(isinstance(lengths,list) and 1<=len(lengths)<=128 and all(type(h)is int and 1<=h<=10**12 for h in lengths),'block lengths')
    need(mode in ('rate','fixed','continuous'),'block mode');blocks=[bandit_rate(h) if mode=='rate' else symmetric_bandit_regret(h,gap) if mode=='fixed' else continuous_symmetric_bandit(h,splits=splits) for h in lengths]
    job=dict(kind='nonstationary_blocks',lengths=lengths,mode=mode,gap=gap,blocks=blocks);job['summary']=block_summary(job);return job


def perfect_tracking(horizon,max_switches,modes=2):
    """Exact minimax prediction with full mode feedback after each action."""
    from .nonstationary_contract import tracking_summary
    job=dict(kind='perfect_tracking',horizon=horizon,max_switches=max_switches,modes=modes);job['summary']=tracking_summary(job);return job
