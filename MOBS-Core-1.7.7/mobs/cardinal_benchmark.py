"""Controls of scalar adaptive cardinal laws, with no domain-specific data."""
from fractions import Fraction as Q
from .cardinal_law import cardinal_law
from .profile_benchmark import collision,budget_conflict
from .dynamic_contract import lift_static
from .dynamic_benchmark import node,leaf,reveal_before,moving_context
from .adaptive_benchmark import branch_tree
from .expected_benchmark import optional
from .infinite_benchmark import blind

def star(n):
    K=[[Q(1,n-1)]*(n-1)]+[[Q(int(i==j)) for j in range(n-1)] for i in range(n-1)]
    return node('star',[[[row[o] if i==j else 0 for j in range(n)] for i,row in enumerate(K)] for o in range(n-1)])

def menu(n):
    # two abstract kernels with non-identical weights, both retaining some overlap
    from .dynamic_contract import lift_static
    acts={}
    for j in range(2):
        rows=[[Q(2+((i+j)%3),6),Q(4-((i+j)%3),6)] for i in range(n)]
        acts[str(j)]={'cost':1,'outcomes':[{'p':[r[o] for r in rows],'next':{'stop':True}} for o in range(2)]}
    return lift_static({'stop':True,'actions':acts},n)

def odd_cover(n):
    # Pair cover of every state; last pair overlaps one previous vertex.
    assert n>=3 and n%2==1
    pairs=[(i,i+1) for i in range(0,n-1,2)]+[(n-2,n-1)]
    acts={}
    for j,T in enumerate(pairs):
        groups=[list(T)]+[[i] for i in range(n) if i not in T]
        acts[str(j)]={'cost':1,'outcomes':[{'p':[int(i in G) for i in range(n)],'next':{'stop':True}} for G in groups]}
    return lift_static({'stop':True,'actions':acts},n)

def rank_one_menu():
    acts={str(j):{'cost':1,'outcomes':[{'p':[Q(1,3)]*2,'next':{'stop':True}} for _ in range(3)]} for j in range(3)}
    return lift_static({'stop':True,'actions':acts},2)

def models():
    return {
        'star-5':dict(kind='dynamic',tree=star(5),g=[0,1,1,1,1],budget=1),
        'collision-4':dict(kind='dynamic',tree=collision(4),g=[0,1]*2,budget=1),
        'collision-6':dict(kind='dynamic',tree=collision(6),g=[0,1]*3,budget=1),
        'collision-5-odd':dict(kind='dynamic',tree=odd_cover(5),g=[0,1,0,1,0],budget=1),
        'menu-6':dict(kind='dynamic',tree=menu(6),g=[0,1,2,0,1,2],s=[1,2,1,2,1,2],budget=1),
        'context':dict(kind='dynamic',tree=lift_static(branch_tree(),4),g=[0,1,0,1],budget=2),
        'moving-context':dict(kind='dynamic',tree=moving_context(),g=[0,1,0,1],budget=2,gamma=Q(1,16)),
        'aging':dict(kind='dynamic',tree=reveal_before(Q(1,4)),g=[0,1],budget=1),
        'rank-one':dict(kind='dynamic',tree=leaf(),g=[0,1],initial=[[Q(i,5),Q(5-i,5)] for i in range(6)],budget=0),
        'rank-one-menu':dict(kind='dynamic',tree=rank_one_menu(),g=[0,1],initial=[[Q(i,5),Q(5-i,5)] for i in range(6)],budget=1),
        'budget-conflict':dict(kind='expected_cost',tree=budget_conflict(),g=[0,1],expected_budget=0),
        'expected':dict(kind='expected_cost',tree=optional(),g=[0,1],expected_budget=[Q(1,4),Q(3,4)]),
        'infinite':dict(kind='infinite',actions=blind([[1,0],[0,1]]),g=[0,1],discount=Q(3,4),horizon=2),
        'infinite-mixtures':dict(kind='infinite',actions=blind([[1,0],[0,1]]),g=[0,1],initial=[[Q(i,3),Q(3-i,3)] for i in range(4)],discount=Q(1,2),horizon=2),
    }

def jobs():return {'cardinal-law/'+k:cardinal_law(v) for k,v in models().items()}
