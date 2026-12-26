"""Abstract reproducible controls of risk-sensitive regret."""
from .tail_regret import *
from .regret_benchmark import coin,hidden,costly_probe
from .nonstationary_benchmark import mode_catalog

def rare_model():
    return dict(n_states=2,actions=['risky','safe'],observations=['x'],initial=['9/10','1/10'],rows=[[1,0],[0,1]]*2,losses=[[0,1],['1/5','1/5']])
def forced_model():
    return dict(n_states=2,actions=['a'],observations=['x'],initial=['9/10','1/10'],rows=[[1,0],[0,1]],losses=[[0,1]])
def jobs():
    M=[coin('3/4'),coin('1/4')];B=[coin(0,True),coin(1,True)];P=[costly_probe(0),costly_probe(1)];R=[rare_model()]
    return {
        'tail-regret/zero':tail_regret(M,0),
        'tail-regret/one-step':tail_regret(M,1,profile=True),
        'tail-regret/four-steps':tail_regret(M,4,threshold='1/2',compare_open_loop=True),
        'tail-regret/strict-threshold':tail_regret(M,2,threshold='1/2'),
        'tail-regret/hinge':tail_regret(M,4,threshold='1/4',objective='excess'),
        'tail-regret/blind':tail_regret(B,3,threshold=1,compare_open_loop=True),
        'tail-regret/three-models':tail_regret(mode_catalog(3),1,profile=True),
        'tail-regret/rare-tail':tail_regret(R,1,threshold='3/20'),
        'tail-regret/rare-quantile-95':quantile_regret(R,1,alpha='1/20'),
        'tail-regret/rare-quantile-90':quantile_regret(R,1,alpha='1/10'),
        'tail-regret/forced-singleton':tail_regret([forced_model()],8,threshold=1),
        'tail-regret/independent-oracle':tail_regret([forced_model()],3,threshold=0,reference='independent_oracle'),
        'tail-regret/hidden':tail_regret([hidden(),hidden(True)],3,threshold=0,compare_open_loop=True),
        'tail-regret/quantile-bandit':quantile_regret(M,4,alpha='1/4'),
        'tail-regret/probe':tail_regret(P,3,threshold='1/4',action_costs=[0,0,1],budget=1),
        'tail-regret/no-probe':tail_regret(P,3,threshold='1/4',action_costs=[0,0,1],budget=0),
        'tail-regret/discounted-quantile':discounted_quantile_regret(M,4,alpha='1/4'),
        'tail-regret/nonstationary':nonstationary_tail_regret(mode_catalog(),3,max_switches=1,threshold=1,profile=True),
        'tail-regret/nonstationary-quantile':nonstationary_tail_regret(mode_catalog(),3,max_switches=1,alpha='1/4'),
        'tail-regret/continuous-coarse':continuous_tail_regret([coin(0),coin(1)],1,2,2,threshold='1/2'),
        'tail-regret/continuous-refined':continuous_tail_regret([coin(0),coin(1)],1,16,2,threshold='1/2'),
        'tail-regret/continuous-constant':continuous_tail_regret([forced_model(),forced_model()],1,2,2,threshold=0),
        'tail-regret/concentration':regret_concentration([1]*100,alpha='1/20'),
        'tail-regret/anytime':regret_concentration([1,'1/2','1/4','1/8'],alpha='1/20',anytime=True),
    }
