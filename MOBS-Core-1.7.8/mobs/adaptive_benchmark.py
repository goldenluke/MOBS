"""Abstract rational controls; no external data."""
from fractions import Fraction as Q
from .adaptive import adaptive

def leaf():return {'stop':True}
def action(cost,*pairs):return {'cost':cost,'outcomes':[{'p':p,'next':t} for p,t in pairs]}
def test(p,cost=1):return action(cost,(p,leaf()),([1-x for x in p],leaf()))
def branch_tree():
    # First observation reveals context, not the target. A/B reverse roles in the two contexts.
    t0={'actions':{'A':test([1,0,1,1]),'B':test([1,1,1,0])}}
    t1={'actions':{'A':test([1,0,1,1]),'B':test([1,1,1,0])}}
    return {'actions':{'probe':action(1,([1,1,0,0],t0),([0,0,1,1],t1))}}
def choice_tree():
    return {'actions':{'A':test([1,0,1]),'B':test([1,1,0])}}
def dependent_tree():
    # First binary outcome is noisy; conditional second observation differs by history.
    return {'actions':{'first':action(1,([Q(3,4),Q(1,4)],{'actions':{'next':test([1,0])}}),([Q(1,4),Q(3,4)],{'actions':{'next':test([1,1])}}))}}
def jobs():
    J={}
    for b in (0,1,2):J[f'adaptive/context-budget-{b}']=adaptive(branch_tree(),[0,1,0,1],budget=b,compare_open_loop=True)
    for gamma in (Q(1,16),Q(1,4),1):J[f'adaptive/context-cost-{gamma}']=adaptive(branch_tree(),[0,1,0,1],budget=2,gamma=gamma,compare_open_loop=True)
    J['adaptive/randomized-choice']=adaptive(choice_tree(),[0,1,1],budget=1,compare_open_loop=True)
    J['adaptive/dependent']=adaptive(dependent_tree(),[0,1],budget=2,compare_open_loop=True)
    J['adaptive/heterogeneous']=adaptive(dependent_tree(),[0,3],[2,5],budget=2,gamma=Q(1,20),compare_open_loop=True)
    J['adaptive/stop-only']=adaptive(leaf(),[0,2],budget=0,compare_open_loop=True)
    return J
