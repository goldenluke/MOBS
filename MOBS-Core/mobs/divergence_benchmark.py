"""Synthetic comparison of finite conditional transport and entropy balls."""
from fractions import Fraction as Q
from .divergence import divergence_robust as solve
from .conditional_benchmark import reveal,branch_cost
from .expected_benchmark import optional
from .dynamic_benchmark import reveal_before


def geometry():
    z=[0,2,5,7];return {'4':[[abs(i-j) for j in z] for i in z]}


def jobs():
    out={}
    def add(name,tree=None,**kw):
        out['divergence/'+name]=solve([reveal() if tree is None else tree],kw.pop('g',[[0],[1]]),**({'radius':'1/4','tol':'1/100000'}|kw))
    add('w1-discrete')
    add('w1-geometry',metrics=geometry())
    add('w1-zero',radius=0)
    add('w1-vector',g=[[0,0],[1,1]],metrics=geometry())
    add('w1-aging',tree=reveal_before(Q(1,4)),radius='1/8')
    add('w1-expected-cost',tree=optional(),expected_budget='1/2')
    add('w1-interrupted',rounds=1)
    add('kl-forward-zero-support',ambiguity='kl_forward')
    add('kl-reverse-zero-support',ambiguity='kl_reverse')
    add('kl-forward-noisy',tree=reveal(Q(1,4)),ambiguity='kl_forward',radius='1/20')
    add('kl-reverse-noisy',tree=reveal(Q(1,4)),ambiguity='kl_reverse',radius='1/20')
    add('kl-reverse-budget-infeasible',tree=branch_cost(),ambiguity='kl_reverse',expected_budget='1/8')
    add('kl-forward-budget-feasible',tree=branch_cost(),ambiguity='kl_forward',expected_budget='1/8')
    add('w1-structural-infeasible',path_budget=0)
    return out
