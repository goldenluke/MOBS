"""Abstract controls for random comparators in unlimited horizon."""
from .random_comparator import *
from .random_comparator_contract import mixture_chain
from .nonstationary_benchmark import mode_catalog

def constant(x):return dict(initial=[1],transitions=[[1]],losses=[x])
def absorbing(p='1/2'):
    p=Q(p);return dict(initial=[1-p,p],transitions=[[1,0],[0,1]],losses=[0,1])
def simultaneous():return dict(initial=[1,0,0],transitions=[[0,'1/2','1/2'],[0,1,0],[0,0,1]],losses=[0,0,1])
def delayed():return dict(initial=[1,0,0,0],transitions=[[0,1,0,0],[0,0,'1/2','1/2'],[0,0,1,0],[0,0,0,1]],losses=[0,0,0,1])
def iid():return dict(initial=['1/2','1/2'],transitions=[['1/2','1/2'],['1/2','1/2']],losses=[0,1])
def alternating():return dict(initial=[1,0],transitions=[[0,1],[1,0]],losses=[0,1])
def tied():return dict(n_states=2,actions=['a','b'],observations=['o'],initial=['1/2','1/2'],rows=[[1,0],[0,1],[1,0],[0,1]],losses=[[0,1],['1/2','1/2']])
def jobs():
    B=absorbing();A=simultaneous();D=delayed();M=mode_catalog();I=iid();C=constant('1/2')
    return {
      'random-comparator/absorbing-free':random_comparator_limit(B,B),
      'random-comparator/absorbing-shared':random_comparator_limit(B,B,initial='shared'),
      'random-comparator/rare':random_comparator_limit(absorbing('1/10'),absorbing('1/10')),
      'random-comparator/simultaneous':random_comparator_limit(A,A),
      'random-comparator/delayed':random_comparator_limit(A,D),
      'random-comparator/truncated':random_comparator_limit(A,A,iterations=0),
      'random-comparator/expected':random_comparator_limit(A,D,objective='mean'),
      'random-comparator/excess':random_comparator_limit(A,D,threshold='1/4',objective='excess'),
      'random-comparator/quantile-delayed':random_comparator_quantile(A,D),
      'random-comparator/quantile-independent':random_comparator_quantile(B,B,alpha='1/4',coupling='independent'),
      'random-comparator/mixture':random_comparator_limit(C,mixture_chain([constant(0),constant(1)],['1/4','3/4'])),
      'random-comparator/cvar-free':random_comparator_cvar(B,B,alpha='3/4'),
      'random-comparator/cvar-delayed':random_comparator_cvar(A,D,alpha='1/2'),
      'random-comparator/cvar-shared':random_comparator_cvar(B,B,initial='shared',alpha='1/2'),
      'random-comparator/discounted-tail':random_comparator_discounted(A,D,4,threshold='1/4'),
      'random-comparator/discounted-mean':random_comparator_discounted(A,D,4,objective='mean'),
      'random-comparator/discounted-constant':random_comparator_discounted(constant(1),constant(0),5,threshold=1),
      'random-comparator/uniform-iid':random_comparator_uniform(I,I,[100,10000,1000000,10**12]),
      'random-comparator/uniform-periodic':random_comparator_uniform(alternating(),C,[10,100,1000]),
      'random-comparator/crossing-negative':random_comparator_crossing(constant(0),constant(1),4),
      'random-comparator/crossing-positive':random_comparator_crossing(constant(1),constant(0),4,slope='1/2'),
      'random-comparator/crossing-rare':random_comparator_crossing(absorbing('1/10'),absorbing('1/10'),4,intercept=1),
      'random-comparator/crossing-affine':random_comparator_crossing(I,C,12,intercept=4,slope='1/4'),
      'random-comparator/synthesis-two':random_comparator_synthesis(M),
      'random-comparator/synthesis-grid':random_comparator_synthesis(M,denominator=2,threshold='3/4'),
      'random-comparator/synthesis-remember':random_comparator_synthesis(M,memory=2,reference='first_optimal'),
      'random-comparator/oracle-worst':random_comparator_synthesis([tied()],initial='independent',reference='worst_optimal'),
      'random-comparator/oracle-lottery':random_comparator_synthesis([tied()],initial='independent',reference='random_optimal'),
      'random-comparator/oracle-specified':random_comparator_synthesis(M,reference='specified',reference_weights=[['1/2','1/2']]*2),
      'random-comparator/cardinal':random_comparator_profile(mode_catalog(3)),
    }
