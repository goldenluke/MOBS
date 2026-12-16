"""Synthetic controls for uniform, undiscounted probabilistic regret."""
from .undiscounted import *
from .regret_benchmark import coin,costly_probe,hidden
from .tail_regret_benchmark import forced_model
from .nonstationary_benchmark import mode_catalog

def iid(p='1/2'):
    p=Q(p);return dict(n_states=2,actions=['a'],observations=['x'],initial=[1-p,p],rows=[[1-p,p]]*2,losses=[[0,1]])
def periodic():
    return dict(n_states=2,actions=['a'],observations=['x'],initial=[1,0],rows=[[0,1],[1,0]],losses=[[0,1]])
def ctl():return dict(actions=[0],next=[[0]],initial=0)

def jobs():
    M=[coin('3/4'),coin('1/4')];T=[100,10000,1000000,10**9];B=[coin(0,True),coin(1,True)]
    return {'undiscounted/bandit-crossing':anytime_regret(M,4,['1/2']*4,compare_open_loop=True,profile=True),
        'undiscounted/strict':anytime_regret(M,3,[0,0,0]),
        'undiscounted/terminal-only':anytime_regret(M,4,[1,2,3,'1/2']),
        'undiscounted/early-only':anytime_regret(M,4,[0,2,3,4]),
        'undiscounted/zero-risk':anytime_regret(M,4,[1,2,3,4]),
        'undiscounted/blind':anytime_regret(B,3,[0,1,1],compare_open_loop=True),
        'undiscounted/quantile':anytime_quantile(M,3,'1/4'),
        'undiscounted/hidden':anytime_regret([hidden(),hidden(True)],2,[0,0]),
        'undiscounted/forced':anytime_regret([forced_model()],4,[0,1,2,3]),
        'undiscounted/budget':anytime_regret([costly_probe(0),costly_probe(1)],3,['1/4']*3,action_costs=[0,0,1],budget=1),
        'undiscounted/nonstationary':nonstationary_anytime_regret(mode_catalog(),3,max_switches=1,boundary=[0,1,1],profile=True),
        'undiscounted/nonstationary-quantile':nonstationary_anytime_regret(mode_catalog(),3,max_switches=1,alpha='1/4'),
        'undiscounted/iid-controller':undiscounted_controller([iid()],ctl(),T),
        'undiscounted/periodic-controller':undiscounted_controller([periodic()],ctl(),T),
        'undiscounted/persistent-controller':undiscounted_controller([forced_model()],ctl(),T),
        'undiscounted/fixed-catalog':undiscounted_controller([iid('1/4'),iid('3/4')],ctl(),T),
        'undiscounted/arbitrary-switching':undiscounted_controller([iid('1/4'),iid('3/4')],ctl(),T,switching=True),
        'undiscounted/learning-rate':undiscounted_bandit(T),
        'undiscounted/realized-rate':undiscounted_bandit(T,realized=True),
        'undiscounted/lockin-1000':undiscounted_lockin(2,[t//2 for t in range(1,1001)]),
        'undiscounted/lockin-three':undiscounted_lockin(3,[1,1,1]),
        'undiscounted/rare-persistent':undiscounted_persistent('1/10',[t//2 for t in range(1,1001)]),
        'undiscounted/no-crossing':undiscounted_persistent('1/10',list(range(1,101))),
    }
