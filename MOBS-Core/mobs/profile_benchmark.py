"""Abstract controls: high-order adaptive obstruction and constrained profiles."""
from fractions import Fraction as Q
from .adaptive_profile import adaptive_profile
from .dynamic_contract import lift_static
from .adaptive_benchmark import branch_tree,dependent_tree
from .dynamic_benchmark import moving_context,reveal_before,no_common,node,leaf
from .expected_benchmark import optional,asymmetric
from .infinite_benchmark import blind

def collision(n):
    """n even: each action merges one disjoint opposing-target pair, reveals all others."""
    assert n>=2 and n%2==0
    acts={}
    for j in range(0,n,2):
        groups=[[j,j+1]]+[[i] for i in range(n) if i not in (j,j+1)]
        acts[f'pair-{j//2}']={'cost':1,'outcomes':[{'p':[int(i in G) for i in range(n)],'next':{'stop':True}} for G in groups]}
    return lift_static({'stop':True,'actions':acts},n)

def budget_conflict():
    eye=[[1,0],[0,1]]
    costly=node('pay',[eye],cost=1)
    A=node('A',[[[1,0],[0,0]],[[0,0],[0,1]]],[leaf(),costly],cost=0)
    B=node('B',[[[1,0],[0,0]],[[0,0],[0,1]]],[costly,leaf()],cost=0)
    return {'stop':False,'actions':A['actions']|B['actions']}

def jobs():
    J={}
    def add(name,model,**kw):J['adaptive-profile/'+name]=adaptive_profile(model,**kw)
    for n in (4,6):
        add('collision-'+str(n),dict(kind='dynamic',tree=collision(n),g=[0,1]*(n//2),budget=1),compare_open_loop=True,threshold=0,tol=Q(1,10))
    add('context',dict(kind='dynamic',tree=lift_static(branch_tree(),4),g=[0,1,0,1],budget=2),compare_open_loop=True,threshold=0)
    add('moving-context',dict(kind='dynamic',tree=moving_context(),g=[0,1,0,1],budget=2,gamma=Q(1,16)),compare_open_loop=True,threshold=Q(1,8))
    add('dependent',dict(kind='dynamic',tree=lift_static(dependent_tree(),2),g=[0,3],s=[2,5],budget=2,gamma=Q(1,20)),compare_open_loop=True,threshold=Q(7,25))
    add('aging',dict(kind='dynamic',tree=reveal_before(Q(1,4)),g=[0,1],budget=1),compare_open_loop=True,threshold=Q(1,5))
    add('no-common',dict(kind='dynamic',tree=no_common(),g=[0,1],budget=1),compare_open_loop=True)
    add('expected',dict(kind='expected_cost',tree=optional(),g=[0,1],expected_budget=[Q(1,4),Q(3,4)]),threshold=Q(1,4))
    add('budget-conflict',dict(kind='expected_cost',tree=budget_conflict(),g=[0,1],expected_budget=0),threshold=0)
    add('infinite',dict(kind='infinite',actions=blind([[1,0],[0,1]]),g=[0,1],discount=Q(3,4),horizon=2),tol=Q(1,4),threshold=1)
    add('discounted-budget',dict(kind='expected_discounted_cost',actions=blind([[Q(1,2)]*2]*2,1),g=[0,1],discount=Q(1,2),horizon=2,expected_budget=2),threshold=Q(3,4))
    add('mixtures',dict(kind='dynamic',tree=leaf(),g=[0,1],initial=[[Q(3,4),Q(1,4)],[Q(2,3),Q(1,3)],[Q(1,4),Q(3,4)]],budget=0),compare_open_loop=True,threshold=Q(2,5))
    return J
