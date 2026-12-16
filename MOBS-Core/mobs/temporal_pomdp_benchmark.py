"""Reproducible controls, no application-specific data."""
from .temporal_pomdp import *

def binary_data(n=8):return [[['a','0'],['a','1']]]*n

def blind_models():
    return [dict(initial=[1,0],rows=[[1,0],[0,1],[1,0],[0,1]]),dict(initial=[1,0],rows=[[1,0],[0,1],[0,1],[1,0]])]

def jobs():
    A=['a'];O=['0','1'];E=binary_data();kw=dict(n_states=1,actions=A,observations=O,horizon=2,episodes=E,splits=0)
    out={}
    out['temporal-pomdp/unrestricted']=fit_temporal_pomdp(**kw)
    out['temporal-pomdp/stationary']=fit_temporal_pomdp(**kw,blocks=[0,0])
    out['temporal-pomdp/zero-drift']=fit_temporal_pomdp(**kw,variation=0)
    out['temporal-pomdp/switch-scan']=temporal_pomdp_switch_scan(**kw,max_switches=1)
    out['temporal-pomdp/bounded-drift']=fit_temporal_pomdp(**(kw|dict(episodes=binary_data(1),splits=128)),variation='1/2')
    out['temporal-pomdp/no-data']=fit_temporal_pomdp(2,A,O,2,[],queries=[[['a','1']]],splits=0)
    out['temporal-pomdp/offsets']=fit_temporal_pomdp(1,A,O,2,[[['a','0']],[['a','1']]],starts=[0,1],splits=0)
    out['temporal-pomdp/hidden']=fit_temporal_pomdp(2,A,O,2,[[['a','0'],['a','1']]],splits=8)
    out['temporal-pomdp/hidden-blind']=temporal_pomdp_equivalence(2,A,['o'],2,blind_models())
    out['temporal-pomdp/late-distinction']=temporal_pomdp_equivalence(1,A,O,6,[dict(initial=[1],rows=[[1,0]]*6),dict(initial=[1],rows=[[1,0]]*5+[[0,1]])])
    f=fit_temporal_pomdp(2,A,['o'],2,[],splits=0)
    w=[dict(initial=[i,1-i],rows=m['rows']) for i in (0,1) for m in blind_models()]
    out['temporal-pomdp/hidden-recovery']=temporal_pomdp_recovery(f,w)
    f=fit_temporal_pomdp(1,A,O,2,[[['a','0']]],queries=[[['a','1']]],splits=0)
    out['temporal-pomdp/future-recovery']=temporal_pomdp_recovery(f,[dict(initial=[1],rows=[[1,0],[i,1-i]]) for i in (0,1)])
    out['temporal-pomdp/order-scan']=temporal_pomdp_order_scan([1,2],A,O,2,E,blocks=[0,0],splits=0,restarts=2)
    out['temporal-pomdp/single-trajectory-rate']=temporal_bernoulli_rate([1]*1000)
    out['temporal-pomdp/uneven-replication-rate']=temporal_bernoulli_rate([0,1,4,9])
    out['temporal-pomdp/irrational-rate']=temporal_bernoulli_rate([2,3,5])
    return out
