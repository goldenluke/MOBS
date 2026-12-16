"""Domain-independent synthetic regret controls."""
from fractions import Fraction as Q
from .regret import minimax_regret,discounted_regret
from .regret_continuous import continuous_regret
from .regret_bandit import symmetric_bandit_regret,continuous_symmetric_bandit,bandit_rate


def coin(p,blind=False):
    p=Q(p);return dict(n_states=1,actions=['a','b'],observations=['0','1'] if not blind else ['x'],initial=[1],rows=[[1-p,p],[p,1-p]] if not blind else [[1],[1]],losses=[[1-p],[p]])

def hidden(flip=False):
    # The state changes deterministically. The observation reveals destination
    # only when using action b. Action a has a lower loss at state 0.
    return dict(n_states=2,actions=['a','b'],observations=['0','1'],initial=[Q(1,2)]*2,rows=[[int(y==(1-x if flip else x) and o==(y if a else 0)) for o in range(2) for y in range(2)] for a in range(2) for x in range(2)],losses=[[0,1],[1,0]])

def costly_probe(i):
    # probe reveals identity, takes loss 1/4; exploitation has no feedback.
    return dict(n_states=1,actions=['a','b','probe'],observations=['0','1'],initial=[1],rows=[[1,0],[1,0],[int(i==0),int(i==1)]],losses=[[i],[1-i],[Q(1,4)]])

def jobs():
    M=[coin(Q(3,4)),coin(Q(1,4))];P=[costly_probe(0),costly_probe(1)]
    out={
        'regret/single-model':minimax_regret([hidden()],3),
        'regret/empty-horizon':minimax_regret(M,0),
        'regret/bandit-1':minimax_regret(M,1,profile=True),
        'regret/bandit-4':minimax_regret(M,4,compare_open_loop=True),
        'regret/blind-4':minimax_regret([coin(0,True),coin(1,True)],4,profile=True),
        'regret/hidden-3':minimax_regret([hidden(),hidden(True)],3,compare_open_loop=True),
        'regret/probe-1':minimax_regret(P,1),
        'regret/probe-3':minimax_regret(P,3,compare_open_loop=True),
        'regret/probe-forbidden':minimax_regret(P,3,action_costs=[0,0,1],budget=0),
        'regret/probe-budget':minimax_regret(P,3,action_costs=[0,0,1],budget=1),
        'regret/infinite-discounted':discounted_regret(M,5,discount='1/2'),
        'regret/discounted':minimax_regret(M,4,discount='3/4'),
        'regret/profile-three':minimax_regret([coin(0),coin('1/2'),coin(1)],2,profile=True),
        'regret/continuous-grid-4':continuous_regret([coin(0),coin(1)],1,4,2),
        'regret/continuous-grid-16':continuous_regret([coin(0),coin(1)],1,16,2),
        'regret/continuous-constant':continuous_regret([coin('3/4'),coin('3/4')],1,2,2),
        'regret/symmetric-16':symmetric_bandit_regret(16,'1/4'),
        'regret/symmetric-100':symmetric_bandit_regret(100,'1/10'),
        'regret/continuous-bandit-2':continuous_symmetric_bandit(2),
        'regret/continuous-bandit-8':continuous_symmetric_bandit(8,splits=24),
        'regret/continuous-bandit-32':continuous_symmetric_bandit(32,splits=24),
        'regret/rate-10000':bandit_rate(10000),
    }
    return out
