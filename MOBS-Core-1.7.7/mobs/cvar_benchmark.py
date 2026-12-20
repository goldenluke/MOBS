"""Synthetic, domain-independent CVaR controls."""
from fractions import Fraction as Q
from .cvar import minimax_cvar,continuous_cvar,discounted_cvar,nonstationary_cvar
from .regret_benchmark import coin,hidden,costly_probe
from .tail_regret_benchmark import rare_model,forced_model
from .nonstationary_benchmark import mode_catalog

def mixture_gap_models():
    return [dict(n_states=2,actions=['a'],observations=['x'],initial=[p,1-p],rows=[[1,0],[0,1]],losses=[[1,0]]) for p in (Q(3,4),Q(1,4))]

def jobs():
    B=[coin('3/4'),coin('1/4')];P=[costly_probe(0),costly_probe(1)];G=mixture_gap_models();R=[rare_model()];F=[forced_model()]
    return {
        'cvar/empty':minimax_cvar(B,0),
        'cvar/mean-limit':minimax_cvar(B,4,alpha=1,profile=True,compare_open_loop=True),
        'cvar/bandit':minimax_cvar(B,4,alpha='1/2',compare_open_loop=True),
        'cvar/bandit-mixture':minimax_cvar(B,3,alpha='1/2',aggregation='mixture'),
        'cvar/rare-regret':minimax_cvar(R,1,alpha='1/20'),
        'cvar/rare-loss':minimax_cvar(R,1,alpha='1/20',target='loss'),
        'cvar/rare-mean':minimax_cvar(R,1,alpha=1),
        'cvar/persistent-rare':minimax_cvar(F,8,alpha='1/20'),
        'cvar/persistent-boundary-atom':minimax_cvar(F,3,alpha='1/5'),
        'cvar/independent-reference':minimax_cvar(F,3,alpha='1/5',reference='independent_oracle'),
        'cvar/scenario-gap':minimax_cvar(G,1,alpha='1/2',profile=True),
        'cvar/mixture-gap':minimax_cvar(G,1,alpha='1/2',aggregation='mixture',profile=True),
        'cvar/randomization-required':minimax_cvar(mode_catalog(),1,alpha='3/4',profile=True),
        'cvar/three-modes':minimax_cvar(mode_catalog(3),1,alpha='3/4',profile=True),
        'cvar/hidden':minimax_cvar([hidden(),hidden(True)],2,alpha='1/2',compare_open_loop=True),
        'cvar/probe':minimax_cvar(P,3,alpha='1/2',action_costs=[0,0,1],budget=1),
        'cvar/no-probe':minimax_cvar(P,3,alpha='1/2',action_costs=[0,0,1],budget=0),
        'cvar/early-stop':minimax_cvar(B,4,alpha='1/2',max_nodes=1,rounds=1),
        'cvar/nonstationary':nonstationary_cvar(mode_catalog(),3,max_switches=1,alpha='1/2'),
        'cvar/nonstationary-mean-profile':nonstationary_cvar(mode_catalog(),3,max_switches=1,alpha=1,profile=True),
        'cvar/continuous-coarse':continuous_cvar([coin(0),coin(1)],1,2,2,alpha=1),
        'cvar/continuous-fine':continuous_cvar([coin(0),coin(1)],1,8,2,alpha=1),
        'cvar/continuous-tail':continuous_cvar([coin(0),coin(1)],1,8,2,alpha='1/2'),
        'cvar/continuous-constant':continuous_cvar(F*2,1,2,2,alpha='1/2',aggregation='mixture'),
        'cvar/discounted':discounted_cvar(B,4,alpha='1/2'),
    }
