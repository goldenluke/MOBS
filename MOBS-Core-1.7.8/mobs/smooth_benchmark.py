"""Synthetic smooth vector controls, no empirical datasets."""
from fractions import Fraction as Q
from .smooth import smooth_robust as solve
from .dynamic_benchmark import leaf
from .conditional_benchmark import reveal,correlated,branch_cost
from .nonrectangular_benchmark import interior
from .expected_benchmark import optional
from .profile_benchmark import budget_conflict
from .vector_adaptive_benchmark import block_collision


def sharp(q,r):
    b=block_collision(q,r);return dict(trees=[b['tree']],g=b['g'],path_budget=1,box=[[0,1]]*r,resolution=r+1,terms=[[dict(direction=row[0][0])] for row in b['facets']])


def models():
    base=dict(trees=[leaf()],g=[[0],[1]],box=[[0,1]])
    power4=[[dict(direction=[1],power=4)]]*2
    huber=[[dict(direction=[1],kind='huber',delta='1/4')]]*2
    return {
        'quadratic-coarse':base|dict(resolution=1),
        'quadratic-fine':base|dict(resolution=4),
        'quartic':base|dict(terms=power4,resolution=2),
        'huber':base|dict(terms=huber,resolution=2),
        'one-sided':base|dict(terms=[[dict(direction=[1],kind='positive_power',power=3)],[dict(direction=[-1],kind='positive_power',power=3)]],resolution=2),
        'heterogeneous-quadratic':base|dict(s=[1,4],resolution=3,refinement_rounds=5),
        'off-grid-coarse':base|dict(s=[1,2],resolution=1),
        'off-grid-fine':base|dict(s=[1,2],resolution=16),
        'off-grid-enriched':base|dict(s=[1,2],resolution=1,refinement_rounds=6),
        'bregman-quartic':base|dict(terms=[[dict(direction=[1],kind='bregman_power',power=4,offset=1)]]*2,resolution=8,refinement_rounds=3),
        'separable-vector':dict(trees=[leaf()],g=[[0,0],[1,1]],box=[[0,1],[0,1]],resolution=1),
        'box-boundary':base|dict(g=[[2],[3]],resolution=2),
        'correlated-quadratic':dict(trees=[leaf()],g=[[0,0],[1,1]],box=[[0,1],[0,1]],resolution=2,terms=[[dict(direction=[1,1]),dict(direction=[1,-1],weight=2)]]*2),
        'sharp-vector':sharp(1,2),
        'sharp-adaptive':sharp(2,1),
        'tv-quadratic':base|dict(trees=[reveal()],ambiguity='tv',radius='1/4',resolution=4,refinement_rounds=4),
        'wasserstein-quadratic':base|dict(trees=[reveal()],ambiguity='wasserstein',radius='1/4',resolution=4,refinement_rounds=4),
        'kl-reverse':base|dict(trees=[reveal()],ambiguity='kl_reverse',radius='1/4',resolution=4,profile=False),
        'kl-forward':base|dict(trees=[reveal(Q(1,4))],ambiguity='kl_forward',radius='1/20',resolution=4,profile=False),
        'persistent':base|dict(trees=[correlated(0),correlated(1)],resolution=2,profile=False),
        'rectangular':base|dict(trees=[correlated(0),correlated(1)],ambiguity='rectangular',resolution=2,profile=False),
        'continuous-interior':base|dict(trees=[interior(0),interior(1)],ambiguity='segment',resolution=4,profile=False),
        'expected-budget':base|dict(trees=[optional()],expected_budget='1/2',resolution=2,refinement_rounds=5),
        'budget-infeasible':base|dict(trees=[branch_cost()],ambiguity='tv',radius='1/4',expected_budget='1/8',resolution=2,profile=False),
        'collective-budget-conflict':base|dict(trees=[budget_conflict()],expected_budget=0,resolution=2),
        'structural-infeasible':base|dict(trees=[reveal()],path_budget=0,resolution=2,profile=False),
    }


def jobs():return {'smooth/'+k:solve(**v) for k,v in models().items()}
