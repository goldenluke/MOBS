"""Synthetic nonstationary controls, including full-path and scalable solutions."""
from fractions import Fraction as Q
from .regret_benchmark import coin,hidden,costly_probe
from .nonstationary import nonstationary_regret,nonstationary_filter,nonstationary_replan,drift_windows,nonstationary_blocks,perfect_tracking

def mode_catalog(m=2):
    A=[str(i) for i in range(m)]
    return [dict(n_states=1,actions=A,observations=A,initial=[1],rows=[[int(o==j) for o in range(m)] for a in range(m)],losses=[[int(a!=j)] for a in range(m)]) for j in range(m)]

from .nonstationary_continuous import continuous_drift_regret

def jobs():
    M=mode_catalog();C=[coin('3/4'),coin('1/4')]
    f=nonstationary_filter(M,3,[['0','0']],max_switches=1)
    out={
       'nonstationary/stationary':nonstationary_regret(M,3,max_switches=0,compare_open_loop=True),
       'nonstationary/one-switch':nonstationary_regret(M,3,max_switches=1,profile=True,compare_open_loop=True),
       'nonstationary/unrestricted':nonstationary_regret(M,3,max_switches=2,compare_open_loop=True),
       'nonstationary/variation-half':nonstationary_regret(C,3,variation='1/2'),
       'nonstationary/no-drift':nonstationary_regret(C,3,variation=0),
       'nonstationary/hidden':nonstationary_regret([hidden(),hidden(True)],2,max_switches=1),
       'nonstationary/budget':nonstationary_regret([costly_probe(0),costly_probe(1)],2,max_switches=1,action_costs=[0,0,1],budget=0),
       'nonstationary/discount':nonstationary_regret(M,3,max_switches=1,discount='1/2'),
       'nonstationary/filter':f,
       'nonstationary/replan':nonstationary_replan(f),
       'nonstationary/noisy-filter':nonstationary_filter(C,4,[['a','1'],['b','0'],['a','1']],max_switches=1),
       'nonstationary/hidden-filter':nonstationary_filter([hidden(),hidden(True)],3,[['b','1'],['a','0']],max_switches=1),
       'nonstationary/windows-stable':drift_windows(1,2,100,[[0,0],[0,1]]*50,[0]*100),
       'nonstationary/windows-change':drift_windows(1,2,200,[[0,0]]*100+[[0,1]]*100,[0]*200),
       'nonstationary/windows-drift':drift_windows(2,2,200,[[0,0]]*100+[[0,1]]*100,[0]*99+[1]+[0]*100),
       'nonstationary/windows-missing':drift_windows(2,3,20,[None]*20,[0]*20),
       'nonstationary/blocks-fixed':nonstationary_blocks([4,4],mode='fixed'),
       'nonstationary/blocks-continuous':nonstationary_blocks([2,8],mode='continuous'),
       'nonstationary/blocks-rate':nonstationary_blocks([100]*10),
       'nonstationary/continuous-coarse':continuous_drift_regret([coin(0),coin(1)],1,2,2,'1/4'),
       'nonstationary/continuous-refined':continuous_drift_regret([coin(0),coin(1)],1,6,2,'1/4'),
       'nonstationary/continuous-constant':continuous_drift_regret([coin('3/4'),coin('3/4')],1,2,2,0),
       'nonstationary/tracking-small':perfect_tracking(3,1),
       'nonstationary/tracking-three-modes':perfect_tracking(5,2,3),
       'nonstationary/tracking-large':perfect_tracking(1000,10),
       'nonstationary/tracking-unrestricted':perfect_tracking(1000,999),
    }
    return out
