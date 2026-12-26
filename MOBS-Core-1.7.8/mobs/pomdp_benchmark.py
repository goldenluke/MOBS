"""Synthetic controls for full finite joint-kernel identification."""
from fractions import Fraction as Q
from .pomdp import fit_pomdp,pomdp_model_analysis,pomdp_order_scan,pomdp_recovery

A=['a'];O=['0','1']
def blind(flip=False):
    # Observation is always 0; identity versus deterministic flip.
    return dict(n_states=2,actions=A,observations=O,initial=[1,0],rows=[[int(y==(1-x if flip else x)) if o==0 else 0 for o in range(2) for y in range(2)] for x in range(2)])
def visible(flip=False):
    # Observation reveals destination, with a fixed transition rule.
    return dict(n_states=2,actions=A,observations=O,initial=[1,0],rows=[[int(y==(1-x if flip else x) and o==y) for o in range(2) for y in range(2)] for x in range(2)])
def delayed(n):
    return dict(n_states=n,actions=A,observations=O,initial=[1]+[0]*(n-1),rows=[[int(y==min(n-1,x+1) and o==int(x==n-1)) for o in range(2) for y in range(n)] for x in range(n)])
def coin(p):return dict(n_states=1,actions=A,observations=O,initial=[1],rows=[[Q(p),1-Q(p)]])
def actions_coin():return dict(n_states=1,actions=['a','b'],observations=O,initial=[1],rows=[[1,0],[0,1]])

def jobs():
    a,b=blind(),blind(True);v=visible(True);target=dict(kind='mean_self_transition',action='a')
    out={
        'pomdp/blind-obstruction':pomdp_model_analysis([a,b,coin(1)],target),
        'pomdp/revealed-alternation':pomdp_model_analysis([v,visible(),a],target),
        'pomdp/delayed-distinction':pomdp_model_analysis([delayed(3),delayed(4)]),
        'pomdp/empty-log':fit_pomdp(2,A,O,[],splits=4,restarts=0,queries=[[['a','0']]]),
        'pomdp/bernoulli':fit_pomdp(1,A,O,[[['a','0']]*3+[['a','1']]],splits=64,queries=[[['a','0']]]),
        'pomdp/deterministic-actions':fit_pomdp(1,['a','b'],O,[[['a','0'],['b','1']]*3],splits=64,queries=[[['a','0']],[['b','1']]]),
        'pomdp/alternating-hidden':fit_pomdp(2,A,O,[[['a','1'],['a','0']]*2],initial=[1,0],splits=32,candidates=[v],queries=[[['a','1']]]),
        'pomdp/hidden-no-seed':fit_pomdp(2,A,O,[[['a','1'],['a','0']]*2]*2,initial=[1,0],splits=32,restarts=4,em_steps=50,queries=[[['a','1']]]),
        'pomdp/mixed-hidden':fit_pomdp(2,A,O,[[['a','0'],['a','1']],[['a','0'],['a','0']],[['a','1'],['a','1']]],splits=48,restarts=3,em_steps=30,queries=[[['a','0']]]),
        'pomdp/unknown-order':pomdp_order_scan([1,2],A,O,[[['a','1'],['a','0']]*2]*4,splits=32,restarts=3,em_steps=40,queries=[[['a','1']]]),
    }
    # Exact distribution of three distinct words under a single schedule.
    exact=dict(n_states=2,actions=A,observations=O,initial=[1,0],rows=[[Q(1,2),Q(1,6),0,Q(1,3)],[0,0,0,1]])
    out['pomdp/mixed-exact']=fit_pomdp(2,A,O,[[['a','0'],['a','1']],[['a','0'],['a','0']],[['a','1'],['a','1']]],splits=8,restarts=0,candidates=[exact])
    out['pomdp/recovery-no-data']=pomdp_recovery(out['pomdp/empty-log'])
    out['pomdp/recovery-bernoulli']=pomdp_recovery(out['pomdp/bernoulli'])
    out['pomdp/recovery-hidden']=pomdp_recovery(out['pomdp/alternating-hidden'])
    return out
