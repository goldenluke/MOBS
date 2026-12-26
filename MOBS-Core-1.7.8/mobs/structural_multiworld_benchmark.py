"""Synthetic controls of structural coherence (no domain semantics)."""
from .structural_multiworld import *
from .infinite_endogenous_benchmark import constant_modes,lockin_rules,constant_controller,fixed_rule,tied_models

def binary(n):return [['1/2','1/2'] for _ in range(n)]
def mismatch(i,j,target=1):return dict(scope=[i,j],event=[[0,1],[1,0]],target=target)
def cycle(n):return [mismatch(i,(i+1)%n) for i in range(n)]
def triangle_cost():return [sum(f[i]!=f[j] for i,j in combinations(range(3),2)) for f in product(range(2),repeat=3)]
def triangle_game():return [[int(f[i]!=f[j]) for f in product(range(2),repeat=3)] for i,j in combinations(range(3),2)]
def reset(n):return [dict(contexts=[i,i],next=[[0,1],[0,1]],losses=[0,1]) for i in range(n)]
def alternating():return [dict(contexts=[0]*4,next=[[2,3],[2,3],[0,1],[0,1]],losses=[0,1,0,1]),dict(contexts=[1]*4,next=[[2,3],[2,3],[1,0],[1,0]],losses=[0,1,0,1])]
def jobs():
    m=binary(3);p=binary(2);q=cycle(3);w=reset(2);a=alternating();z=[1]+[0]*15;u=[1,0,0,0];same=['1/2',0,0,'1/2'];anti=[0,'1/2','1/2',0];M=constant_modes();r=lockin_rules()[0];C=[constant_controller(2,i) for i in range(2)]
    return {
      'structural/triangle-audit':structural_audit(m,q),
      'structural/triangle-profile':structural_profile(m,q),
      'structural/odd-cycle-five':structural_audit(binary(5),cycle(5)),
      'structural/even-cycle-four':structural_audit(binary(4),cycle(4)),
      'structural/consistent-triangle':structural_audit(m,[mismatch(0,1),mismatch(1,2),mismatch(2,0,0)]),
      'structural/triangle-sum':structural_bounds(m,triangle_cost()),
      'structural/triangle-game':structural_game(m,triangle_game()),
      'structural/triangle-game-truncated':structural_game(m,triangle_game(),iterations=1),
      'structural/triangle-constrained':structural_bounds(m,triangle_cost(),[mismatch(0,1,1)]),
      'structural/triangle-cvar':structural_cvar(m,triangle_cost(),alpha='3/4'),
      'structural/paired-cvar':structural_cvar(p,[0,-1,1,0],alpha='3/4'),
      'structural/paired-mean':structural_bounds(p,[0,-1,1,0]),
      'structural/independent-pairs-not-identifying':structural_bounds(m,[int(f==(1,1,1)) for f in product(range(2),repeat=3)],[mismatch(i,j,'1/2') for i,j in combinations(range(3),2)]),
      'structural/same-context':structural_fixed([p[0]],[w[0],w[0]],u,['1/2','1/2'],objective='spread',discount='1/2'),
      'structural/iid-same':structural_fixed(p,w,u,same,discount='1/2'),
      'structural/iid-anti':structural_fixed(p,w,u,anti,discount='1/2'),
      'structural/iid-three':structural_fixed(m,reset(3),[1]+[0]*7,['1/8']*8,objective='spread',discount='1/2'),
      'structural/persistent-limit':structural_persistent_bounds(p,w,u),
      'structural/persistent-discount':structural_persistent_bounds(p,w,u,criterion='discounted_stage',discount='1/2'),
      'structural/persistent-average':structural_persistent_bounds(p,w,u,criterion='average_stage'),
      'structural/dynamic-reset':structural_dynamic_bounds(p,w,u,iterations=2),
      'structural/dynamic-alternating':structural_dynamic_bounds(p,a,z,objective='spread',iterations=4),
      'structural/global-alternating-coarse':structural_global_discounted(p,a,z,objective='spread',depth=2),
      'structural/global-alternating-fine':structural_global_discounted(p,a,z,objective='spread',depth=5),
      'structural/global-singleton':structural_global_discounted(p,w,u,constraints=[mismatch(0,1,1)],depth=2),
      'structural/endogenous-lockin':structural_endogenous(M,r,C,analysis='dynamic'),
      'structural/endogenous-shared':structural_endogenous(tied_models(),fixed_rule(tied_models()),[C[0],C[0]],analysis='dynamic',objective='spread'),
      'structural/endogenous-independent':structural_endogenous(tied_models(),fixed_rule(tied_models()),[C[0],C[0]],initial_mode='independent',analysis='dynamic',objective='spread'),
    }
