"""Abstract finite vector-adaptive controls, including sharp support thresholds."""
from fractions import Fraction as Q
from .vector_adaptive import vector_adaptive_profile as profile
from .dynamic_benchmark import leaf, reveal_before, moving_context, no_common
from .dynamic_contract import lift_static
from .adaptive_benchmark import branch_tree, dependent_tree
from .profile_benchmark import collision, budget_conflict
from .expected_benchmark import optional
from .cardinal_benchmark import menu


def block_collision(q,r):
    """q plans, each merges a different block of r+1 states; incompatible affine equations."""
    n=q*(r+1);g=[];F=[];actions={}
    for i in range(n):
        j=i%(r+1);u=[int(k==j) if j<r else 1 for k in range(r)]
        g.append([int(j==r and k==0) for k in range(r)])
        F.append([[u,0],[[-v for v in u],0],[[0]*r,0]])
    for j in range(q):
        T=list(range(j*(r+1),(j+1)*(r+1)));groups=[T]+[[i] for i in range(n) if i not in T]
        actions[str(j)]={'cost':1,'outcomes':[{'p':[int(i in H) for i in range(n)],'next':leaf()} for H in groups]}
    return dict(tree=lift_static({'stop':False,'actions':actions},n),g=g,facets=F,path_budget=1)


def jobs():
    J={}
    def add(name,**kw):J['vector-adaptive/'+name]=profile(**kw)
    add('sharp-r2-q1',**block_collision(1,2),compare_open_loop=True)
    add('sharp-r2-q2',**block_collision(2,2),compare_open_loop=True)
    add('sharp-r3-q1',**block_collision(1,3))
    add('l1-collision',tree=collision(4),g=[[0,0],[1,1]]*2,path_budget=1,compare_open_loop=True)
    add('context-linf',tree=lift_static(branch_tree(),4),g=[[0,0],[1,1],[0,0],[1,1]],norm='linf',path_budget=2,compare_open_loop=True)
    add('moving-l1',tree=moving_context(),g=[[0,0],[1,1],[0,0],[1,1]],path_budget=2,gamma=Q(1,16),compare_open_loop=True)
    add('dependent-polyhedral',tree=lift_static(dependent_tree(),2),g=[[0,0],[3,1]],s=[2,5],norm='polyhedral',directions=[[1,0],[0,1],[1,1]],path_budget=2,gamma=Q(1,20),compare_open_loop=True)
    add('expected-vector',tree=optional(),g=[[0,0],[1,1]],norm='l1',expected_budget=Q(1,2),compare_open_loop=True)
    add('budget-conflict',tree=budget_conflict(),g=[[0,0],[1,1]],expected_budget=0)
    add('drift-linf',tree=reveal_before(Q(1,4)),g=[[0,0],[1,1]],norm='linf',path_budget=1)
    add('rank-deficient',tree=leaf(),g=[[0,0],[2,5]],facets=[[[[1,0],0],[[-1,0],0],[[0,0],0]]]*2)
    add('no-common',tree=no_common(),g=[[0,0],[1,1]],path_budget=1,compare_open_loop=True)
    add('tolerance',tree=leaf(),g=[[0,0],[2,2]],facets=[[[[1,0],'-1/2'],[[-1,0],'-1/2'],[[0,1],'-1/4'],[[0,-1],'-1/4'],[[0,0],0]]]*2)
    add('menu-l1',tree=menu(4),g=[[0,0],[1,2],[2,0],[0,1]],s=[1,2,1,2],path_budget=1)
    add('menu-l1-six',tree=menu(6),g=[[0,0],[1,2],[2,0],[0,1],[2,2],[1,0]],s=[1,2,1,2,1,2],path_budget=1)
    from .cardinal_benchmark import star
    add('star-linf',tree=star(4),g=[[0,0],[1,1],[1,1],[1,1]],norm='linf',path_budget=1)
    return J
