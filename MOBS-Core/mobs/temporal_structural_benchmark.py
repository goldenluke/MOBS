"""Synthetic controls of temporal, coherent structural noise."""
from .temporal_structural import *
from .global_average_benchmark import parity
from .structural_multiworld_benchmark import binary,reset,mismatch
from .infinite_endogenous_benchmark import constant_modes,lockin_rules,constant_controller
from itertools import product

def lag():
    # Current state of the first world is the preceding noise bit. The other
    # world retains two bits and reports the older one. Initial histories zero.
    W=[dict(contexts=[0,0],next=[[0,1],[0,1]],losses=[0,1]),dict(contexts=[0]*4,next=[[0,1],[2,3],[0,1],[2,3]],losses=[0,0,1,1])]
    return binary(1),W,[1]+[0]*7

def persistent():return dict(initial=['1/2','1/2'],emissions=[[1,0],[0,1]],next=[[[1,0],[1,0]],[[0,1],[0,1]]])
def alternating():return dict(initial=['1/2','1/2'],emissions=[[1,0],[0,1]],next=[[[0,1],[0,1]],[[1,0],[1,0]]])
def transient_mismatch():return dict(initial=[1,0],emissions=[[0,'1/2','1/2',0],['1/2',0,0,'1/2']],next=[[[0,1]]*4,[[0,1]]*4])
def flip_event(d):return dict(length=2,words=[[0,1],[1,0]],target=d)
def temporal_triangle():
    T=list(product(range(2),repeat=3));E=[]
    for i,j,h in [(0,1,2),(1,2,2),(0,2,3)]:
        W=[list(w) for w in product(range(8),repeat=h) if T[w[0]][i]!=T[w[-1]][j]];E.append(dict(length=h,words=W,target=1))
    return E

def jobs():
    L=lag();P=(binary(2),parity(),[1,0,0,0]);T=(binary(3),reset(2),[1,0,0,0]);e=[flip_event('1/4')];j=temporal_structural_prefix(*L,4,mode='stationary',events=e);src=stationary_block_source(j);M=constant_modes();r=lockin_rules()[0];C=[constant_controller(2,i) for i in range(2)]
    return {
      'temporal/lag-marginal-prefix':temporal_structural_prefix(*L,4),
      'temporal/lag-stationary-prefix':temporal_structural_prefix(*L,4,mode='stationary'),
      'temporal/lag-conditional-prefix':temporal_structural_prefix(*L,4,mode='conditional'),
      'temporal/lag-fixed-correlation':j,
      'temporal/lag-discounted-coarse':temporal_structural_discounted(*L,3),
      'temporal/lag-discounted-fine':temporal_structural_discounted(*L,8),
      'temporal/lag-discounted-stationary':temporal_structural_discounted(*L,6,mode='stationary'),
      'temporal/lag-discounted-cvar':temporal_structural_discounted_cvar(*L,4),
      'temporal/lag-cvar':temporal_structural_cvar(*L,4,criterion='average_stage'),
      'temporal/lag-terminal':temporal_structural_prefix(*L,4,criterion='terminal'),
      'temporal/lag-crossing':temporal_structural_crossing(*L,4,slope='1/2'),
      'temporal/lag-crossing-exact':temporal_structural_crossing(*L,4,slope=1),
      'temporal/lag-average-marginal':temporal_structural_average(*L,period=2),
      'temporal/lag-average-stationary':temporal_structural_average(*L,mode='stationary',period=2),
      'temporal/lag-average-conditional':temporal_structural_average(*L,mode='conditional',enumerate_conditional=True),
      'temporal/lag-iid':temporal_structural_source(*L,iid_source(['1/2','1/2']),mode='stationary'),
      'temporal/lag-persistent':temporal_structural_source(*L,persistent(),mode='stationary'),
      'temporal/lag-alternating':temporal_structural_source(*L,alternating(),mode='stationary'),
      'temporal/lag-block-extension':temporal_structural_source(*L,src,mode='stationary',events=e),
      'temporal/lag-limit-cvar':temporal_structural_source(*L,alternating(),mode='stationary',criterion='limit_cvar'),
      'temporal/parity-stationary-prefix':temporal_structural_prefix(*P,3,mode='stationary'),
      'temporal/parity-conditional-average':temporal_structural_average(*P,mode='conditional',enumerate_conditional=True),
      'temporal/parity-marginal-average':temporal_structural_average(*P,sources=[transient_mismatch()],period=2),
      'temporal/parity-stationary-average':temporal_structural_average(*P,mode='stationary',period=2),
      'temporal/parity-transient-source':temporal_structural_source(*P,transient_mismatch()),
      'temporal/triangle-audit':temporal_structural_audit(*T,3,temporal_triangle()),
      'temporal/triangle-profile':temporal_structural_profile(*T,3,temporal_triangle()),
      'temporal/endogenous-lockin':temporal_structural_endogenous(M,r,C,analysis='average',period=2),
    }
