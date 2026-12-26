"""Synthetic nested-risk controls, with explicit risk filtration."""
from .nested_cvar import *
from .regret_benchmark import coin
from .nonstationary_benchmark import mode_catalog

def delayed():
    return {'loss':0,'children':[{'p':'1/2','node':{'loss':0}},{'p':'1/2','node':{'loss':0,'children':[{'p':'1/2','node':{'loss':0}},{'p':'1/2','node':{'loss':1}}]}}]}

def reverse_gap():
    # One branch is constant; the other contains a small chance of a worse loss.
    # This gives static risk strictly above the nested risk.
    return {'loss':0,'children':[{'p':'1/2','node':{'loss':0,'children':[{'p':'1/10','node':{'loss':1}},{'p':'9/10','node':{'loss':0}}]}},{'p':'1/2','node':{'loss':'1/2'}}]}

def hidden():
    return dict(n_states=2,actions=['a'],observations=['o'],initial=['1/2','1/2'],rows=[[1,0],[0,1]],losses=[[0,1]])

def risk_choice():
    # state 0 choice: risky goes to bad state with 1/10; safe costs 1/5 now.
    R=[[[[1,0,0]],[[0,'9/10','1/10']]],[[[0,1,0]]],[[[0,0,1]]]]
    C=[[['1/5'],[0]],[[0]],[[1]]]
    return R,C

def robust_rows():
    R=[[[['3/4','1/4'],['1/4','3/4']],[[1,0]]],[[[0,1]]]]
    C=[[[0,0],['1/3']],[[1]]]
    return R,C

def mixture_rows():
    R=[[[["1/4",0,"3/4",0],[0,"3/4",0,"1/4"]]]]+[[[[int(j==i) for j in range(4)]]] for i in range(1,4)]
    C=[[[0,0]]]+[[[0]] for _ in range(3)]
    return R,C,[0,"1/4","1/2","3/4"]

def jobs():
    M=mode_catalog();B=[coin('3/4'),coin('1/4')];R,C=risk_choice();S,D=robust_rows();H=hidden();Q,K,V=mixture_rows()
    return {
      'nested/tree-amplification':nested_cvar_tree(delayed()),
      'nested/tree-expectation':nested_cvar_tree(delayed(),1),
      'nested/tree-schedule':nested_cvar_tree(delayed(),['1/2',1]),
      'nested/tree-reverse-gap':nested_cvar_tree(reverse_gap()),
      'nested/tree-discount':nested_cvar_tree(delayed(),discount='1/2'),
      'nested/hidden-physical':nested_cvar([H],2,latent_alpha='1/2'),
      'nested/hidden-observable':nested_cvar([H],2,filtration='observable'),
      'nested/hidden-terminal-risk':nested_cvar([H],2,filtration='observable',latent_alpha='1/2'),
      'nested/catalog-pure':nested_cvar(M,2),
      'nested/catalog-lottery':nested_cvar(M,2,mix=True),
      'nested/catalog-risky-lottery':nested_cvar(M,2,mix=True,lottery_alpha='1/2'),
      'nested/catalog-regret-profile':nested_cvar_profile(mode_catalog(3),1,objective='regret',mix=True),
      'nested/bandit-adaptation':nested_cvar(B,3,alpha='3/4',mix=True,compare_open_loop=True,objective='regret'),
      'nested/bandit-public':nested_cvar(B,3,alpha='3/4',filtration='observable',mix=True),
      'nested/nonstationary':nested_cvar_nonstationary(M,2,max_switches=1,mix=True,objective='regret'),
      'nested/nonstationary-fixed':nested_cvar_nonstationary(M,2,max_switches=0,mix=True,objective='regret'),
      'nested/mdp-risk-choice-mean':nested_cvar_mdp(R,C,2,alpha=1),
      'nested/mdp-risk-choice-tail':nested_cvar_mdp(R,C,2,alpha='1/20'),
      'nested/mdp-robust':nested_cvar_mdp(S,D,3),
      'nested/mdp-scheduled':nested_cvar_mdp(S,D,3,alpha_schedule=[1,'1/2','1/4']),
      'nested/mdp-finite-row-gap':nested_cvar_mdp(Q,K,1,terminal=V),
      'nested/mdp-mixture-row-gap':nested_cvar_mdp(Q,K,1,terminal=V,row_aggregation='mixture'),
      'nested/infinite-discount':nested_cvar_infinite(S,D,discount='1/2',iterations=24),
      'nested/infinite-exact':nested_cvar_infinite([[[[1]]]],[[['1/4']]],discount='3/4',iterations=0,value=[1]),
      'nested/infinite-truncated':nested_cvar_infinite(S,D,discount='9/10',iterations=0),
      'nested/average-exact':nested_cvar_average([[[[0,1]]],[[[1,0]]]],[[[0]],[[1]]],potential=[0,'1/2']),
      'nested/average-multichain':nested_cvar_average([[[[1,0]]],[[[0,1]]]],[[[0]],[[1]]],iterations=8),
    }
