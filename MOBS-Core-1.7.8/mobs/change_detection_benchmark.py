"""Synthetic controls for minimax and distribution-free change detection."""
from fractions import Fraction as Q
from .change_detection import minimax_change_detection,exchangeable_change_detection
from .change_nonparametric import conditional_split_test,permutation_change_scan,change_scan_power

def bernoulli(p):
    p=Q(p);return dict(n_states=1,actions=['a'],observations=['0','1'],initial=[1],rows=[[1-p,p]])

def binary_scenarios(p,q,H,changes=None):
    a,b=bernoulli(p),bernoulli(q);changes=list(range(1,H+1)) if changes is None else changes
    return [dict(change=None,models=[a]*H)]+[dict(change=nu,models=[a]*(nu-1)+[b]*(H-nu+1)) for nu in changes]

def sensor_scenarios(H=2):
    a=dict(n_states=1,actions=['a','b'],observations=['0','1'],initial=[1],rows=[[1,0],[1,0]])
    b=a|{'rows':[[0,1],[1,0]]};c=a|{'rows':[[1,0],[0,1]]}
    return [dict(change=None,models=[a]*H),dict(change=1,models=[b]*H),dict(change=1,models=[c]*H)]

def hidden_scenarios():
    a=dict(n_states=2,actions=['a'],observations=['0','1'],initial=[1,0],rows=[[1,0,0,0],[0,1,0,0]])
    b=a|{'rows':[[0,1,0,0],[1,0,0,0]]}
    return [dict(change=None,models=[a]*3),dict(change=2,models=[a,b,b])]

def jobs():
    return {
        'change/perfect':minimax_change_detection(binary_scenarios(0,1,3),3,alpha=0,profile=True),
        'change/indistinguishable':minimax_change_detection(binary_scenarios('1/2','1/2',3,[2]),3,alpha='1/4'),
        'change/hidden-invisible':minimax_change_detection(hidden_scenarios(),3,alpha='1/4'),
        'change/noisy':minimax_change_detection(binary_scenarios('1/4','3/4',3,[2]),3,alpha='1/4'),
        'change/noisy-unknown-time':minimax_change_detection(binary_scenarios('1/4','3/4',3),3,alpha='1/4',profile=True),
        'change/weak':minimax_change_detection(binary_scenarios('1/2','51/100',3,[2]),3,alpha='1/20'),
        'change/miss':minimax_change_detection(binary_scenarios('1/4','3/4',2,[1]),2,alpha='1/4',criterion='miss'),
        'change/zero-alpha':minimax_change_detection(binary_scenarios('1/4','3/4',2),2,alpha=0),
        'change/full-alpha':minimax_change_detection(binary_scenarios('1/2','1/2',2,[1]),2,alpha=1),
        'change/sensors':minimax_change_detection(sensor_scenarios(),2,alpha=0,profile=True),
        'change/sensors-budget':minimax_change_detection(sensor_scenarios(),2,alpha=0,action_costs=[1,1],budget=1,profile=True),
        'change/no-acquisition':minimax_change_detection(sensor_scenarios(),2,alpha='1/4',action_costs=[1,1],budget=0),
        'change/exchangeable':exchangeable_change_detection(binary_scenarios(0,1,4,[3])[1:],4,alpha='1/6'),
        'change/exchangeable-small-alpha':exchangeable_change_detection(binary_scenarios(0,1,4,[3])[1:],4,alpha='1/20'),
        'change/exchangeable-miss':exchangeable_change_detection(binary_scenarios(0,1,4,[3])[1:],4,alpha='1/6',criterion='miss'),
        'change/conditional-up':conditional_split_test(2,2,2,2,alpha='1/4'),
        'change/conditional-down':conditional_split_test(3,4,3,0,alpha='1/20',direction='down'),
        'change/conditional-ties':conditional_split_test(4,4,0,0,alpha='1/20'),
        'change/permutation-stable':permutation_change_scan([0,1]*20,2),
        'change/permutation-abrupt':permutation_change_scan([0]*20+[1]*20,2),
        'change/permutation-prefix':permutation_change_scan([0]*20+[1]*20,2,mode='prefix'),
        'change/permutation-categorical':permutation_change_scan([0,1]*15+[2,3]*15,4),
        'change/power-strong':change_scan_power(2,1000,2000,1),
        'change/power-weak':change_scan_power(4,100,200,'1/10'),
    }
