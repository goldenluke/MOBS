"""Domain-independent synthetic controls for unlimited-horizon synthesis."""
from fractions import Fraction as Q
from .controller_synthesis import *
from .nonstationary_benchmark import mode_catalog
from .undiscounted_benchmark import periodic,iid

def hazard():
    # State 1 is absorbing and unsafe. Action 0 stays safe, action 1 risks entry.
    return dict(n_states=2,actions=['safe','risk'],observations=['o'],initial=[1,0],rows=[[1,0],[0,1],[Q(9,10),Q(1,10)],[0,1]],losses=[[1,1],[0,1]])

def rare():
    return dict(n_states=2,actions=['a'],observations=['o'],initial=[Q(9,10),Q(1,10)],rows=[[1,0],[0,1]],losses=[[0,1]])

def hazard_tradeoff():
    # Each action risks absorption in one model; a private initial mixture helps
    # unlike per-step mixing, which eventually visits the dangerous action.
    a=hazard();b=dict(a,rows=a['rows'][2:]+a['rows'][:2],losses=a['losses'][::-1]);return [a,b]

def jobs():
    M=mode_catalog();H=hazard_tradeoff()
    return {
      'controller/average-memoryless':synthesize_controller(M),
      'controller/average-memory-two':synthesize_controller(M,memory=2),
      'controller/average-pure':synthesize_controller(M,mix=False),
      'controller/average-regret':synthesize_controller(M,objective='average_regret'),
      'controller/average-regret-two':synthesize_controller(M,memory=2,objective='average_regret'),
      'controller/tail-private-mixture':synthesize_controller(M,objective='limit_tail',threshold='3/4'),
      'controller/tail-randomized':synthesize_controller(M,denominator=2,objective='limit_tail',threshold='3/4'),
      'controller/limit-regret':synthesize_controller(M,denominator=2,objective='limit_regret',threshold='3/4'),
      'controller/discounted-memoryless':synthesize_controller(M,objective='discounted'),
      'controller/discounted-memory-two':synthesize_controller(M,memory=2,objective='discounted'),
      'controller/discounted-grid':synthesize_controller(M,denominator=8,objective='discounted',discount='1/2'),
      'controller/safety':synthesize_controller([hazard()],objective='safety',bad_states=[1]),
      'controller/safety-robust':synthesize_controller(H,objective='safety',bad_states=[1],denominator=2),
      'controller/rare-average':synthesize_controller([rare()]),
      'controller/rare-tail':synthesize_controller([rare()],objective='limit_regret',threshold='1/2'),
      'controller/truncated':synthesize_controller(M,memory=2,max_controllers=1),
      'controller/truncated-regret':synthesize_controller(M,memory=2,max_controllers=1,objective='average_regret'),
      'controller/memory-profile':controller_memory_profile(M,max_memory=2),
      'controller/cardinal-profile':controller_cardinal_profile(mode_catalog(3),objective='average_regret'),
      'controller/switching':synthesize_switching(M),
      'controller/switching-memory-two':synthesize_switching(M,memory=2),
      'controller/switching-safety':synthesize_switching(H,objective='safety',bad_states=[1]),
      'controller/switching-discounted':synthesize_switching(M,objective='discounted'),
      'controller/uniform-memoryless':synthesize_uniform(M),
      'controller/uniform-memory-two':synthesize_uniform(M,memory=2),
      'controller/uniform-switching':synthesize_uniform(M,switching=True),
      'controller/uniform-periodic':synthesize_uniform([periodic()]),
      'controller/uniform-iid':synthesize_uniform([iid()]),
      'controller/uniform-persistent':synthesize_uniform([rare()]),
    }
