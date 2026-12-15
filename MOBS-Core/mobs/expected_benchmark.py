"""Abstract rational controls for expected resource ceilings."""
from fractions import Fraction as Q
from .expected import expected_cost,expected_discounted_cost
from .dynamic_benchmark import reveal_after,reveal_before,moving_context,node,leaf
from .infinite_benchmark import blind,reveal_after as infinite_reveal

def optional():
    t=reveal_after(0);t['stop']=True;return t

def asymmetric():
    # Mandatory free first observation reveals whether a costly second action is possible.
    # The second observation is informative about the target only within its branch.
    t=node('probe',[[[Q(1,2),0],[0,Q(1,4)]],[[Q(1,2),0],[0,Q(3,4)]]],[optional(),leaf()],cost=0)
    return t

def jobs():
    j={}
    for b in [0,Q(1,4),Q(1,2),Q(3,4),1]:j['expected/reveal-'+str(b)]=expected_cost(optional(),[0,1],expected_budget=b)
    j['expected/hard-path']=expected_cost(optional(),[0,1],expected_budget=Q(1,2),path_budget=Q(1,2))
    j['expected/forced-infeasible']=expected_cost(reveal_after(0),[0,1],expected_budget=Q(1,2))
    j['expected/structural-infeasible']=expected_cost(reveal_after(0),[0,1],expected_budget=1,path_budget=0)
    j['expected/asymmetric']=expected_cost(asymmetric(),[0,1],expected_budget=[Q(1,4),Q(1,4)])
    j['expected/heterogeneous-budget']=expected_cost(asymmetric(),[0,1],expected_budget=[Q(1,2),Q(1,8)])
    j['expected/moving-context']=expected_cost(moving_context(),[0,1,0,1],expected_budget=2)
    j['expected/initial-mixtures']=expected_cost(optional(),[0,3],[2,5],initial=[[Q(1,4),Q(3,4)],[Q(3,4),Q(1,4)]],expected_budget=Q(2,3))
    j['expected/aging']=expected_cost(reveal_before(Q(1,4)),[0,1],expected_budget=1)
    I=[[1,0],[0,1]];P=[[Q(1,2)]*2 for _ in range(2)]
    j['expected-infinite/forced-infeasible']=expected_discounted_cost(blind(I,1),[0,1],expected_budget=1,discount='1/2',horizon=2)
    j['expected-infinite/reset']=expected_discounted_cost(blind(P,1),[0,1],expected_budget=2,discount='1/2',horizon=2)
    j['expected-infinite/constant-target']=expected_discounted_cost(blind(I,'1/3'),[2,2],expected_budget='2/3',discount='1/2',horizon=2)
    A=blind(I);A['reveal']=infinite_reveal(I,1)['a'];mem=[dict(action='a',estimate=i,next={'*':i}) for i in range(2)];C=[dict(initial=i,memory=mem) for i in range(2)]
    for h in [1,2,3]:j[f'expected-infinite/reveal-h{h}']=expected_discounted_cost(A,[0,1],expected_budget='1/2',discount='1/2',horizon=h,controllers=C)
    return j
