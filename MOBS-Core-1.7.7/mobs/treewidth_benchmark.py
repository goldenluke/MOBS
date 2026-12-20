"""Synthetic scale and cross-family controls for sparse and treewidth profiles."""
from fractions import Fraction as Q
from .treewidth_profile import treewidth_density_profile
from .sparse_robust import sparse_robust_profile
from .conditional_benchmark import reveal,correlated,branch_cost
from .profile_benchmark import budget_conflict
from .dynamic_benchmark import leaf
from .nonrectangular_benchmark import interior
from .infinite_benchmark import blind
from .multidimensional_benchmark import models as multi
from .smooth_benchmark import models as smooth
from .l2_benchmark import models as l2

def mixtures(n):return [[Q(i,n-1),1-Q(i,n-1)] for i in range(n)]
def sparse_models():
    base=dict(kind='conditional_robust',trees=[leaf()],g=[[0,0],[1,1]],initial=mixtures(8))
    return {
        'vector-fixed-30':base|dict(initial=mixtures(30)),
        'vector-rank-one':base|dict(initial=[[Q(1,2)]*2]*30),
        'tv-vector-12':base|dict(trees=[reveal()],ambiguity='tv',radius='1/4',initial=mixtures(12)),
        'rectangle':base|dict(trees=[correlated(0),correlated(1)],ambiguity='rectangular',initial=mixtures(6)),
        'persistent':base|dict(trees=[correlated(0),correlated(1)],initial=mixtures(6)),
        'segment':dict(kind='nonrectangular_robust',trees=[interior(0),interior(1)],g=[[0],[1]],initial=mixtures(6),splits=16),
        'multidimensional':dict(kind='multidimensional_robust',**(multi()['triangle-domain']|dict(initial=mixtures(4)))),
        'wasserstein':base|dict(kind='divergence_robust',trees=[reveal()],ambiguity='wasserstein',radius='1/4',initial=mixtures(5)),
        'kl-interval':base|dict(kind='divergence_robust',trees=[reveal()],ambiguity='kl_reverse',radius='1/4',initial=mixtures(4)),
        'smooth-vector':dict(kind='smooth_robust',**(smooth()['separable-vector']|dict(initial=mixtures(6)))),
        'l2-algebraic':dict(kind='l2_robust',**l2()['acute-triangle']),
        'l2-robust':dict(kind='l2_robust',**(l2()['tv-vector']|dict(initial=mixtures(4)))),
        'infinite-tv':dict(kind='robust_infinite',models=[blind([[1,0],[0,1]])],g=[0,1],ambiguity='tv',radius=0,initial=mixtures(8),horizon=1),
        'budget-conflict':dict(kind='conditional_robust',trees=[budget_conflict()],g=[[0],[1]],expected_budget=0),
        'budget-heterogeneous':base|dict(trees=[branch_cost()],ambiguity='tv',radius='1/4',initial=mixtures(4),expected_budget=['1/4','1/3','1/2','3/4']),
        'structural':base|dict(trees=[reveal()],path_budget=0),
    }

def path_edges(n):return [((i,i+1),1) for i in range(n-1)]
def jobs():
    J={}
    for name,m in sparse_models().items():J['sparse-robust/'+name]=sparse_robust_profile(m)
    J['sparse-robust/limited']=sparse_robust_profile(sparse_models()['vector-fixed-30'],max_solves=2)
    for n in (12,60,120):J[f'treewidth/path-{n}']=treewidth_density_profile(n,path_edges(n))
    n=60;J['treewidth/cycle-60']=treewidth_density_profile(n,path_edges(n)+[((0,n-1),1)])
    n=40;J['treewidth/triples-40']=treewidth_density_profile(n,[((i,i+1,i+2),1) for i in range(n-2)])
    J['treewidth/weighted-path']=treewidth_density_profile(10,[(T,Q(i+1,3)) for i,(T,_) in enumerate(path_edges(10))],[Q(i%3+1,2) for i in range(10)])
    J['treewidth/disconnected']=treewidth_density_profile(9,[((0,1,2),3),((3,4),2),((5,),1)])
    from .treewidth_transfer import treewidth_vector_profile,treewidth_witness_profile
    from .robust_cardinal import robust_cardinal_law
    from .robust_cardinal_benchmark import models as rc
    from .coupling import optimal_witness_coupling
    J['treewidth/vector-triples-40']=treewidth_vector_profile(40,2,[((i,i+1,i+2),1) for i in range(38)])
    J['treewidth/vector-path-120']=treewidth_vector_profile(120,1,path_edges(120))
    J['treewidth/witness-tv']=treewidth_witness_profile(robust_cardinal_law(rc()['star-global-only']))
    J['treewidth/witness-budget']=treewidth_witness_profile(robust_cardinal_law(rc()['budget-correction']))
    J['treewidth/witness-coupling']=treewidth_witness_profile(optimal_witness_coupling(model=rc()['menu-l1']|dict(profile=False)))
    return J
