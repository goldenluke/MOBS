"""Synthetic controls, no domain assumptions."""
from .infinite_endogenous import *

def modes(m=2):
    return [dict(n_states=1,actions=[str(a) for a in range(m)],observations=['o'],initial=[1],rows=[[1] for a in range(m)],losses=[[int(a!=i)] for a in range(m)]) for i in range(m)]
def constant_modes(m=2):
    return [dict(n_states=1,actions=[str(a) for a in range(m)],observations=['o'],initial=[1],rows=[[1] for a in range(m)],losses=[[i] for a in range(m)]) for i in range(2)]
def constant_controller(m,a,O=1):return dict(initial=0,nodes=[dict(action=[int(a==j) for j in range(m)],update=[[[1] for _ in range(O)] for _ in range(m)])])
def uniform_controller(m,O=1):return dict(initial=0,nodes=[dict(action=[Q(1,m)]*m,update=[[[1] for _ in range(O)] for _ in range(m)])])
def lockin_rules(m=2):
    M=constant_modes(m)
    # k=0 initial; k=1 good, k=2 bad; update uses selected regime.
    return [deterministic_rule(M,3,'post',choose=lambda k,x,a,j=j:int(a!=j) if k==0 else k-1,update=lambda k,x,a,i,o,y:i+1) for j in range(m)]
def tied_models():
    # hidden absorbing state; action a loss Bernoulli, b constant half.
    return [dict(n_states=2,actions=['a','b'],observations=['o'],initial=['1/2','1/2'],rows=[[1,0],[0,1],[1,0],[0,1]],losses=[[0,1],['1/2','1/2']])]
def fixed_rule(M,i=0):return deterministic_rule(M,1,choose=lambda *x:i,update=lambda *x:0)
def reveal_models():
    return [dict(n_states=1,actions=['a','b'],observations=['0','1'],initial=[1],rows=[[int(i==0),int(i==1)]]*2,losses=[[int(i!=a)] for a in range(2)]) for i in range(2)]
def remember():return dict(initial=0,nodes=[dict(action=[int(i==j) for j in range(2)],update=[[[1,0],[0,1]] for _ in range(2)]) for i in range(2)])
def delayed_endogenous():
    M=[]
    for i in range(2):
        P=[['0','0','1/2','1/2'] if i==0 else [0,1,0,0], [0,0,'1/2','1/2'],[0,0,1,0],[0,0,0,1]]
        M.append(dict(n_states=4,actions=['a','b'],observations=['o'],initial=[1,0,0,0],rows=P*2,losses=[[0,0,0,1]]*2))
    s=deterministic_rule(M,1,'post',choose=lambda k,x,a:a,update=lambda *x:0)
    return M,s,constant_controller(2,0),constant_controller(2,1)

def jobs():
    M=constant_modes();R=lockin_rules();C=[constant_controller(2,i) for i in range(2)];T=tied_models();S=[fixed_rule(T)];N=modes();V=reveal_models();VC=[constant_controller(2,i,2) for i in range(2)];VR=[fixed_rule(V,i) for i in range(2)]
    return {
      'infinite-endogenous/lockin-mean':infinite_endogenous_game(M,R,C,objective='mean'),
      'infinite-endogenous/lockin-tail':infinite_endogenous_game(M,R,C),
      'infinite-endogenous/lockin-quantile':infinite_endogenous_quantile(M,R,C),
      'infinite-endogenous/lockin-profile':infinite_endogenous_profile(constant_modes(3),lockin_rules(3),[constant_controller(3,i) for i in range(3)]),
      'infinite-endogenous/lockin-random-controller':infinite_endogenous_game(M,R,C+[uniform_controller(2)],reference='worst_optimal'),
      'infinite-endogenous/lockin-independent':infinite_endogenous_game(M,R,C,reference='first_optimal',coupling='independent'),
      'infinite-endogenous/lockin-pair':infinite_endogenous_pair(M,R[0],C[1],C[0]),
      'infinite-endogenous/lockin-discounted':infinite_endogenous_pair(M,R[0],C[1],C[0],analysis='discounted',horizon=4,objective='mean'),
      'infinite-endogenous/lockin-crossing':infinite_endogenous_pair(M,R[0],C[1],C[0],analysis='crossing',horizon=3,slope='1/2'),
      'infinite-endogenous/lockin-cvar':infinite_endogenous_pair(M,R[0],uniform_controller(2),C[0],analysis='cvar',alpha='3/4'),
      'infinite-endogenous/lockin-discounted-game':infinite_endogenous_game(M,R,C,objective='mean',discount='1/2',prefix=4),
      'infinite-endogenous/lockin-discounted-tail-game':infinite_endogenous_game(M,R,C,discount='1/2',prefix=4,threshold=1),
      'infinite-endogenous/lockin-discounted-atom':infinite_endogenous_game(M,R,C,discount='1/2',prefix=4,threshold=2),
      'infinite-endogenous/lockin-analytic':infinite_endogenous_lockin(100),
      'infinite-endogenous/anticipating':infinite_endogenous_enumerated(N,C,timing='pre'),
      'infinite-endogenous/reactive':infinite_endogenous_enumerated(N,C,timing='post'),
      'infinite-endogenous/anticipated-oracle':infinite_endogenous_game(N,enumerate_rules(N,timing='pre'),C,objective='mean'),
      'infinite-endogenous/tied-expected':infinite_endogenous_game(T,S,C,reference='expected_oracle'),
      'infinite-endogenous/tied-first':infinite_endogenous_game(T,S,C,reference='first_optimal',coupling='independent'),
      'infinite-endogenous/tied-worst':infinite_endogenous_game(T,S,C,reference='worst_optimal',coupling='independent'),
      'infinite-endogenous/tied-lottery':infinite_endogenous_game(T,S,C,reference='random_optimal',coupling='independent'),
      'infinite-endogenous/tied-specified':infinite_endogenous_game(T,S,C,reference='specified',reference_weights=[['1/4','3/4']],coupling='independent'),
      'infinite-endogenous/tied-shared':infinite_endogenous_game(T,S,C,reference='first_optimal',initial='shared_physical'),
      'infinite-endogenous/reveal-memoryless':infinite_endogenous_game(V,VR,VC,comparators=VC+[remember()]),
      'infinite-endogenous/reveal-memory':infinite_endogenous_game(V,VR,VC+[remember()]),
      'infinite-endogenous/causal-separation':infinite_endogenous_pair(*delayed_endogenous()),
      'infinite-endogenous/causal-quantile':infinite_endogenous_pair(*delayed_endogenous(),analysis='quantile',alpha='1/4'),
      'infinite-endogenous/causal-cvar':infinite_endogenous_pair(*delayed_endogenous(),analysis='cvar',alpha='1/2'),
      'infinite-endogenous/stochastic-rule':infinite_endogenous_game(N,[fixed_rule(N)|{'mode_rows':[['1/2','1/2']]}],C),
      'infinite-endogenous/reveal-uniform':infinite_endogenous_pair(V,VR[1],remember(),VC[1],analysis='uniform',horizons=[10,1000,10**12]),
    }
