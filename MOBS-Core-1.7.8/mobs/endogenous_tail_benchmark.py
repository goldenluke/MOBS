"""Synthetic exact controls for causal probabilistic regret."""
from .endogenous_tail import (endogenous_tail_regret as tail,endogenous_quantile_regret as quantile,endogenous_tail_profile as profile,endogenous_tail_lockin as lockin,endogenous_discounted_quantile as dq,endogenous_discounted_tail as dt)
from .endogenous_cvar import endogenous_cvar as cvar
from .endogenous_benchmark import lockin_models,state_models
from .nonstationary_benchmark import mode_catalog
from .regret_benchmark import coin
from .tail_regret_benchmark import forced_model


def tied_oracles():
    return dict(n_states=2,actions=['risky','safe'],observations=['o'],initial=['1/2','1/2'],rows=[[1,0],[0,1]]*2,losses=[[0,1],['1/2','1/2']])


def mixture_gap_models():
    # Common initial distribution; two swapped losses with the same transition.
    return [dict(n_states=2,actions=['a'],observations=['o'],initial=['1/4','3/4'],rows=[[1,0],[0,1]],losses=[c]) for c in ([0,1],[1,0])]


def jobs():
    M=mode_catalog();L=lockin_models();R=[forced_model()];T=[tied_oracles()];B=[coin('3/4'),coin('1/4')];S=state_models()
    out={}
    for timing in ('oblivious','pre','post'):
        out[f'endogenous-tail/prediction-{timing}']=tail(M,2,threshold=1,timing=timing)
        out[f'endogenous-tail/lockin-{timing}']=tail(L,3,timing=timing,max_switches=0)
    for ref in ('expected_oracle','independent_oracle','independent_worst_optimal'):
        out[f'endogenous-tail/tie-{ref}']=tail(T,1,reference=ref)
    out.update({
        'endogenous-tail/hidden-public':tail(S,2,threshold='1/2',timing='pre'),
        'endogenous-tail/hidden-informed':tail(S,2,threshold='1/2',timing='pre',state_information=True),
        'endogenous-tail/noisy-pre':tail(B,2,threshold='1/4',timing='pre'),
        'endogenous-tail/noisy-post':tail(B,2,threshold='1/4',timing='post'),
        'endogenous-tail/noisy-variation':tail(B,2,threshold='1/4',timing='post',variation='1/4'),
        'endogenous-tail/rare-expected':tail(R,3),
        'endogenous-tail/rare-independent':tail(R,3,reference='independent_oracle'),
        'endogenous-tail/rare-quantile':quantile(R,3,alpha='1/20'),
        'endogenous-tail/lockin-quantile':quantile(L,3,alpha='1/4',timing='post',max_switches=0),
        'endogenous-tail/lockin-quantile-boundary':quantile(L,3,alpha='1/2',timing='post',max_switches=0),
        'endogenous-tail/lockin-excess':tail(L,3,threshold=1,objective='excess',timing='post',max_switches=0),
        'endogenous-tail/mean-equivalence':tail(M,2,objective='mean',timing='post'),
        'endogenous-tail/resource-budget':tail(M,2,timing='post',action_costs=[0,1],budget=0),
        'endogenous-tail/profile-three':profile(mode_catalog(3),1,timing='post'),
        'endogenous-tail/limited-enumeration':tail(L,3,timing='post',max_switches=0,max_adversaries=1),
        'endogenous-tail/limited-envelope-exact':tail(R*2,3,timing='pre',max_adversaries=1,threshold=1),
        'endogenous-tail/discounted-quantile':dq(L,3,timing='post',max_switches=0,alpha='1/4'),
        'endogenous-tail/discounted-tail':dt(L,3,timing='post',max_switches=0,threshold='1/2'),
        'endogenous-tail/analytic-lockin-1000':lockin(1000,2,threshold=100,alpha='1/20'),
        'endogenous-tail/analytic-lockin-three':lockin(1000,3,threshold=100,alpha='2/3'),
        'endogenous-tail/analytic-lockin-pre':lockin(1000,3,timing='pre'),
        'endogenous-tail/cvar-lockin':cvar(L,3,timing='post',max_switches=0,alpha='3/4'),
        'endogenous-tail/cvar-lockin-mixture':cvar(L,3,timing='post',max_switches=0,alpha='3/4',aggregation='mixture'),
        'endogenous-tail/cvar-scenario-gap':cvar(mixture_gap_models(),1,alpha='1/2'),
        'endogenous-tail/cvar-mixture-gap':cvar(mixture_gap_models(),1,alpha='1/2',aggregation='mixture'),
        'endogenous-tail/cvar-tied-worst':cvar(T,1,reference='independent_worst_optimal',alpha='1/2'),
        'endogenous-tail/cvar-early':cvar(L,3,timing='post',max_switches=0,alpha='3/4',max_nodes=1),
    })
    return out
