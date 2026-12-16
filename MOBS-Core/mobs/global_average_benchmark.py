"""Domain-independent controls for continuous undiscounted synthesis."""
from .global_average import *
from .structural_multiworld_benchmark import binary,reset,alternating,mismatch
from .structural_multiworld import structural_endogenous
from .infinite_endogenous_benchmark import constant_modes,lockin_rules,constant_controller

def parity():return [dict(contexts=[i,i],next=[[0,1],[1,0]],losses=[0,1]) for i in range(2)]
def nonattainment():return [[[1,0,0],[0,1,0],[0,1,0]],[[0,1,0],[0,0,1],[1,0,0]]],[[1,0],[0,0],[0,0]],[1,0,0]
def product_two():
    P0=[[0,1,0,0,0],[0,0,0,0,1],[0,0,0,0,1],[1,0,0,0,0],[1,0,0,0,0]];P1=[[0,0,1,0,0],[0,0,0,1,0],[0,0,0,0,1],[1,0,0,0,0],[1,0,0,0,0]]
    return [P0,P1],[[0,0],[0,0],[0,0],[1,0],[0,0]],[1,0,0,0,0]
def product_three():
    P=[]
    for i in range(3):
        dst=[1 if i==0 else 2,3 if i==1 else 4,4,5 if i==2 else 6,6,0,0];P.append([[int(j==v) for j in range(7)] for v in dst])
    return P,[[int(i==5),0] for i in range(7)],[1]+[0]*6

def directional():return [[[1,0,0],[0,1,0],[0,0,1]],[[0,1,0],[0,1,0],[0,0,1]],[[0,0,1],[0,1,0],[0,0,1]]],[['1/2',0],[0,0],[1,0]],[1,0,0]
def multichain():return [[[0,'3/4','1/4'],[0,1,0],[0,0,1]],[[0,'1/4','3/4'],[0,1,0],[0,0,1]]],[[0,0],[0,0],[1,0]],[1,0,0]
def jobs():
    p=binary(2);w=reset(2);mu=[1,0,0,0];M=constant_modes();C=[constant_controller(2,i) for i in range(2)];r=lockin_rules()[0]
    return {
      'global-average/parity-stage':structural_global_average(p,parity(),mu,objective='spread'),
      'global-average/parity-limit':structural_global_average(p,parity(),mu,objective='spread',criterion='limit'),
      'global-average/parity-tail':structural_global_average(p,parity(),mu,objective='tail',criterion='limit'),
      'global-average/parity-cvar':structural_global_average(p,parity(),mu,criterion='limit_cvar'),
      'global-average/reset-stage':structural_global_average(p,w,mu,objective='spread'),
      'global-average/reset-limit':structural_global_average(p,w,mu,objective='spread',criterion='limit'),
      'global-average/reset-difference':structural_global_average(p,w,mu,objective='difference'),
      'global-average/reset-constrained':structural_global_average(p,w,mu,objective='spread',constraints=[mismatch(0,1,'1/3')]),
      'global-average/alternating':structural_global_average(p,alternating(),[1]+[0]*15,objective='spread'),
      'global-average/single-context':structural_global_average([p[0]],[w[0],w[0]],mu,objective='spread'),
      'global-average/nonattainment':parametric_global_average(*nonattainment()),
      'global-average/nonattainment-negated':parametric_global_average(nonattainment()[0],[[r[1],r[0]] for r in nonattainment()[1]],nonattainment()[2],objective='difference'),
      'global-average/product-two-coarse':parametric_global_average(*product_two(),depth=0),
      'global-average/product-two-refined':parametric_global_average(*product_two(),depth=1),
      'global-average/product-three-coarse':parametric_global_average(*product_three(),depth=0,max_cells=0),
      'global-average/product-three-refined':parametric_global_average(*product_three(),depth=4,max_cells=16),
      'global-average/directional-coarse':parametric_global_average(*directional(),depth=0,max_cells=0),
      'global-average/directional-log':parametric_global_average(*directional(),depth=0,max_cells=32),
      'global-average/multichain-mean':parametric_global_average(*multichain(),criterion='limit'),
      'global-average/multichain-cvar':parametric_global_average(*multichain(),criterion='limit_cvar',alpha='1/2'),
      'global-average/multichain-tail':parametric_global_average(*multichain(),criterion='limit',objective='tail',threshold='1/2'),
      'global-average/multichain-excess':parametric_global_average(*multichain(),criterion='limit',objective='excess',threshold='1/2'),
      'global-average/endogenous-lockin':structural_endogenous(M,r,C,analysis='global_average'),
    }
