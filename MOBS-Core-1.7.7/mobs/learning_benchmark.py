"""Synthetic learning controls; counts are prescribed, not empirical evidence."""
from fractions import Fraction as Q
from .learning import learn_kernel,learn_catalog
from .robust_infinite_benchmark import calibrated
from .infinite_benchmark import blind,memory


def perfect(N,missing=False):
    return {'a':dict(cost=1,outcomes={'0':[[N,0],[0,0]],'1':[[0,0],[0,0 if missing else N]]})}


def noisy(N):
    # Fixed empirical joint law: correct current-state reveal, with 1/8 crossover.
    return {'a':dict(cost=0,outcomes={'0':[[7*N,0],[0,N]],'1':[[N,0],[0,7*N]]})}


def coin(p):
    return {'a':dict(cost=0,outcomes={'0':[[p,0],[0,p]],'1':[[1-p,0],[0,1-p]]})}


def jobs():
    J={};g=[0,1];P=dict(mode='finite',horizon=1,profile=True)
    for N in (0,100,1000,10000):J[f'learning/count-anytime-{N}']=learn_kernel(perfect(N),g,plan=P)
    J['learning/count-fixed-1000']=learn_kernel(perfect(1000),g,anytime=False,plan=P)
    J['learning/count-unvisited']=learn_kernel(perfect(10000,True),g,plan=P)
    J['learning/noisy-count']=learn_kernel(noisy(1000),g,plan=P)
    J['learning/expected-cost']=learn_kernel(perfect(10000),g,plan=dict(mode='finite',horizon=1,stop=True,expected_budget='1/2',profile=False))
    J['learning/infinite']=learn_kernel(perfect(10000),g,plan=dict(mode='infinite',discount='1/2',horizon=1,controllers=memory(),gamma=0))
    kw=dict(training_initial=['1/2','1/2'],alpha='1/20')
    J['learning/catalog-untrained']=learn_catalog([calibrated(0),calibrated(1)],g,episodes=[],plan=dict(mode='finite',horizon=1,profile=False),**kw)
    J['learning/catalog-calibration']=learn_catalog([calibrated(0),calibrated(1)],g,episodes=[[['calibrate','0']]],plan=dict(mode='finite',horizon=1,profile=False),**kw)
    J['learning/catalog-nonidentifiable']=learn_catalog([blind([[1,0],[0,1]]),blind([[0,1],[1,0]])],g,episodes=[[['a','*']]*8],**kw)
    J['learning/catalog-stochastic']=learn_catalog([coin(Q(3,4)),coin(Q(1,4))],g,episodes=[[['a','0']]*5],**kw)
    B=blind([[1,0],[0,1]]);D=blind([[0,1],[1,0]])
    for A in (B,D):A['a']['outcomes']['impossible']=[[0,0],[0,0]]
    J['learning/catalog-misspecification']=learn_catalog([B,D],g,episodes=[[['a','impossible']]],**kw)
    return J
