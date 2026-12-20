"""Synthetic controls for causal nature, information and counterfactual regret."""
from fractions import Fraction as Q
from .nonstationary_benchmark import mode_catalog
from .regret_benchmark import coin
from .endogenous import endogenous_game,endogenous_profile,endogenous_lockin

def lockin_models(m=2):
    A=[str(j) for j in range(m)]
    return [dict(n_states=1,actions=A,observations=['o'],initial=[1],rows=[[1] for _ in A],losses=[[j] for _ in A]) for j in range(2)]

def state_models(reveal=True):
    # Each step redraws a fair state; loss is 1 if state equals chosen mode.
    O=['0','1'] if reveal else ['o']; row=[Q(1,2),0,0,Q(1,2)] if reveal else [Q(1,2),Q(1,2)]
    return [dict(n_states=2,actions=['a'],observations=O,initial=[Q(1,2)]*2,rows=[row[:],row[:]],losses=[[int(j==x) for x in range(2)]]) for j in range(2)]

def jobs():
    M=mode_catalog();L=lockin_models();S=state_models();C=[coin('3/4'),coin('1/4')]
    out={}
    for timing in ('oblivious','pre','post'):
        for objective in ('risk','policy_regret'):
            out[f'endogenous/prediction-{timing}-{objective}']=endogenous_game(M,2,timing=timing,objective=objective)
    for t in ('oblivious','pre','post'):
        out[f'endogenous/lockin-{t}']=endogenous_game(L,3,timing=t,objective='policy_regret',max_switches=0)
    out.update({
        'endogenous/state-oblivious':endogenous_game(S,2,timing='oblivious'),
        'endogenous/state-public-history':endogenous_game(S,2,timing='pre'),
        'endogenous/state-informed':endogenous_game(S,2,timing='pre',state_information=True),
        'endogenous/state-informed-no-switch':endogenous_game(S,2,timing='pre',state_information=True,max_switches=0),
        'endogenous/state-blind':endogenous_game(state_models(False),2,timing='pre'),
        'endogenous/noisy-pre':endogenous_game(C,2,timing='pre'),
        'endogenous/noisy-post':endogenous_game(C,2,timing='post'),
        'endogenous/variation':endogenous_game(C,2,timing='post',variation='1/4',objective='policy_regret'),
        'endogenous/budget':endogenous_game(M,2,timing='post',action_costs=[0,1],budget=0,objective='policy_regret'),
        'endogenous/discount':endogenous_game(M,2,timing='post',discount='1/2'),
        'endogenous/profile':endogenous_profile(mode_catalog(3),1,timing='post',objective='policy_regret'),
        'endogenous/analytic-lockin':endogenous_lockin(1000,2),
        'endogenous/analytic-lockin-three':endogenous_lockin(1000,3),
        'endogenous/analytic-lockin-discount':endogenous_lockin(8,3,discount='1/2'),
        'endogenous/analytic-lockin-pre':endogenous_lockin(1000,2,timing='pre'),
    })
    return out
