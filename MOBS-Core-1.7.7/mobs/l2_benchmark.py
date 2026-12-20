"""Abstract Euclidean recovery controls."""
from fractions import Fraction as Q
from .l2 import l2_robust as solve
from .dynamic_benchmark import leaf
from .conditional_benchmark import reveal,correlated,branch_cost
from .nonrectangular_benchmark import interior
from .expected_benchmark import optional
from .profile_benchmark import budget_conflict


def models():
    base=dict(trees=[leaf()],g=[[0,0],[1,1]])
    binary=dict(trees=[reveal()],g=[[0],[1]],resolution=2,profile=False,refinement_rounds=2)
    return {
        'pythagorean':base|dict(g=[[0,0],[3,4]]),
        'irrational-pair':base,
        'weighted-pair':base|dict(s=[1,2]),
        'acute-triangle':base|dict(g=[[0,0],[4,0],[2,3]]),
        'right-triangle':base|dict(g=[[0,0],[3,0],[0,4]]),
        'obtuse-triangle':base|dict(g=[[0,0],[4,0],[1,1]]),
        'tetrahedron':base|dict(g=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],resolution=1),
        'box-boundary':base|dict(box=[[2,3],[2,3]]),
        'hidden-mixture':base|dict(initial=[['1/2','1/2']],profile=False,resolution=2),
        'hidden-triple':base|dict(g=[[0,0],[4,0],[2,3]],initial=[['1/3']*3],profile=False,resolution=3,refinement_rounds=4),
        'nominal-reveal':binary,
        'noisy-reveal':binary|dict(trees=[reveal(Q(1,4))]),
        'tv-vector':binary|dict(g=[[0,0],[1,1]],ambiguity='tv',radius='1/4'),
        'wasserstein':binary|dict(ambiguity='wasserstein',radius='1/4'),
        'kl-forward':binary|dict(ambiguity='kl_forward',radius='1/4'),
        'kl-reverse':binary|dict(ambiguity='kl_reverse',radius='1/4'),
        'persistent':binary|dict(trees=[correlated(0),correlated(1)]),
        'rectangular':binary|dict(trees=[correlated(0),correlated(1)],ambiguity='rectangular'),
        'segment':binary|dict(trees=[interior(0),interior(1)],ambiguity='segment'),
        'expected-budget':binary|dict(trees=[optional()],expected_budget='1/2'),
        'budget-infeasible':binary|dict(trees=[branch_cost()],ambiguity='tv',radius='1/4',expected_budget='1/8'),
        'collective-budget':binary|dict(trees=[budget_conflict()],expected_budget=0,profile=True),
        'structural-infeasible':binary|dict(path_budget=0),
    }


def jobs():return {'l2/'+k:solve(**v) for k,v in models().items()}
