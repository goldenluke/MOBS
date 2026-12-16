"""Synthetic benchmark controls for unrestricted observable-history references."""
from .unlimited_comparator import *
from .infinite_endogenous_benchmark import constant_modes, lockin_rules, constant_controller, uniform_controller, reveal_models, remember, fixed_rule, modes

def noisy(p='3/4'):
    p=Q(p);q=1-p
    return dict(n_states=2,actions=['0','1'],observations=['0','1'],initial=['1/2','1/2'],rows=[[p,0,q,0],[0,q,0,p]]*2,losses=[[0,1],[1,0]])

def identical():return noisy('1/2')

def distinct_groups():
    # Types 0 and 1 indistinguishable, type 2 has a distinct law.
    return dict(n_states=3,actions=['a','b'],observations=['0','1'],initial=['1/4','1/4','1/2'],rows=[['3/4',0,0,'1/4',0,0],[0,'3/4',0,0,'1/4',0],[0,0,'1/4',0,0,'3/4']]*2,losses=[[0,1,1],[1,0,0]])

def saturated(k=1):
    n=2*k+1;nodes=[]
    for j in range(n):
        a=[1,0] if j<k else [0,1] if j>k else ['1/2','1/2']
        z=[int(i==max(0,j-1)) for i in range(n)];o=[int(i==min(n-1,j+1)) for i in range(n)]
        nodes.append(dict(action=a,update=[[z,o],[z,o]]))
    return dict(initial=k,nodes=nodes)

def nonpassive():
    # Initial action 0 reveals a static type, action 1 yields no signal.
    return dict(n_states=2,actions=['a','b'],observations=['0','1'],initial=['1/2','1/2'],rows=[[1,0,0,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]],losses=[[0,1],[1,0]])

def jobs():
    M=[noisy()];C=[constant_controller(2,i,2) for i in range(2)];L=constant_modes();R=lockin_rules();LC=[constant_controller(2,i) for i in range(2)];V=reveal_models();VR=[fixed_rule(V,i) for i in range(2)];VC=[constant_controller(2,i,2) for i in range(2)];N=modes(3);NC=[constant_controller(3,i) for i in range(3)]
    return {
      'unlimited/noisy-average':unlimited_oracle(M,criterion='average',horizon=0),
      'unlimited/noisy-discounted-0':unlimited_oracle(M,horizon=0),
      'unlimited/noisy-discounted-3':unlimited_oracle(M,horizon=3),
      'unlimited/noisy-discounted-5':unlimited_oracle(M,horizon=5),
      'unlimited/noisy-discounted-tail':unlimited_oracle(M,horizon=3,tails=[saturated()]),
      'unlimited/passive-identical':unlimited_passive_oracle([identical()]),
      'unlimited/passive-groups':unlimited_passive_oracle([distinct_groups()]),
      'unlimited/passive-endogenous':unlimited_passive_oracle(M,fixed_rule(M)),
      'unlimited/binary-radius-zero':unlimited_binary_memory(memory_radius=0),
      'unlimited/binary-radius-one':unlimited_binary_memory(memory_radius=1),
      'unlimited/binary-radius-ten':unlimited_binary_memory(memory_radius=10),
      'unlimited/binary-near-unit-discount':unlimited_binary_memory(discount='999/1000',memory_radius=16,horizon=50),
      'unlimited/binary-weak-signal':unlimited_binary_memory(p='51/100',memory_radius=5),
      'unlimited/nonconvergence':unlimited_oscillation(12),
      'unlimited/nonpassive-average':unlimited_oracle([nonpassive()],criterion='average',horizon=1,tails=[remember()]),
      'unlimited/nonpassive-discounted':unlimited_oracle([nonpassive()],horizon=2,tails=[remember()]),
      'unlimited/lockin-oracle':unlimited_oracle(L,rule=R[0],criterion='average',horizon=1),
      'unlimited/lockin-discounted-oracle':unlimited_oracle(L,rule=R[0],horizon=1),
      'unlimited/lockin-mean':unlimited_comparator_game(L,LC,rules=R,horizon=1),
      'unlimited/lockin-tail':unlimited_comparator_game(L,LC,rules=R,objective='tail',horizon=1),
      'unlimited/lockin-quantile':unlimited_comparator_quantile(L,LC,rules=R,horizon=1),
      'unlimited/lockin-discounted':unlimited_comparator_game(L,LC,rules=R,criterion='discounted',horizon=1),
      'unlimited/noisy-menu':unlimited_comparator_game(M,C+[saturated()],horizon=0),
      'unlimited/noisy-tail':unlimited_comparator_game(M,C+[saturated()],objective='tail',horizon=0),
      'unlimited/reveal-no-memory':unlimited_comparator_game(V,VC,rules=VR,horizon=1),
      'unlimited/reveal-memory':unlimited_comparator_game(V,VC+[remember()],rules=VR,horizon=1),
      'unlimited/passive-pair-shared':unlimited_passive_pair([identical()],C[1]),
      'unlimited/passive-pair-independent':unlimited_passive_pair([identical()],C[1],initial='independent'),
      'unlimited/passive-pair-free':unlimited_passive_pair([identical()],C[1],initial='free'),
      'unlimited/passive-pair-cvar':unlimited_passive_pair([identical()],C[1],initial='free',objective='cvar',alpha='3/4'),
      'unlimited/passive-pair-quantile':unlimited_passive_pair([identical()],C[1],initial='free',objective='quantile',alpha='1/4'),
      'unlimited/passive-pair-noisy':unlimited_passive_pair(M,saturated(),initial='free'),
      'unlimited/passive-pair-terminal':unlimited_passive_pair([distinct_groups()],C[1],initial='terminal',objective='excess'),
      'unlimited/profile':unlimited_comparator_profile(N,NC,horizon=0),
      'unlimited/quantile-uncertain':unlimited_comparator_quantile([nonpassive()],[constant_controller(2,0,2),constant_controller(2,1,2)],horizon=0),
    }
