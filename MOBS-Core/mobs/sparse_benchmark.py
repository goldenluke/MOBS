"""Scaling and adversarial controls for rank and cover profile algorithms."""
from fractions import Fraction as Q
from itertools import combinations
from .sparse_profile import sparse_profile
from .cover_profile import density_profile
from .dynamic_benchmark import leaf,moving_context
from .cardinal_benchmark import models,star

def mixtures(n):
    return dict(kind='dynamic',tree=leaf(),g=[0,1],initial=[[Q(i,n-1),Q(n-1-i,n-1)] for i in range(n)],budget=0)

def cover_graph(n,t):
    C=list(range(t));E=[((i,j),1+(i+2*j)%5) for i in C for j in range(i+1,n) if (i+j)%3!=0];return dict(n=n,edges=E,cover=C)

def jobs():
    out={}
    for n in (8,16,30):out[f'sparse-profile/rank2-{n}']=sparse_profile(mixtures(n))
    out['sparse-profile/rank1-30']=sparse_profile(mixtures(30)|{'initial':[[Q(1,3),Q(2,3)]]*30})
    # rank 3, 21 scenarios on a triangular rational grid
    I=[[Q(i,5),Q(j,5),Q(5-i-j,5)] for i in range(6) for j in range(6-i)]
    out['sparse-profile/rank3-21']=sparse_profile(dict(kind='dynamic',tree=star(3),g=[0,1,1],initial=I,budget=1))
    m=models()
    for name in ('menu-6','context','moving-context','collision-6','budget-conflict','expected','infinite-mixtures'):
        out['sparse-profile/'+name]=sparse_profile(m[name])
    out['sparse-profile/interrupted']=sparse_profile(m['collision-6'],max_solves=3)
    out['sparse-profile/candidate-cap']=sparse_profile(m['collision-6'],max_candidates=3)
    for n,t in ((10,2),(60,4),(120,5)):
        out[f'cover-profile/graph-{n}']=density_profile(**cover_graph(n,t))
    out['cover-profile/weighted-vertices']=density_profile(**cover_graph(9,2),vertex_weights=[1,2,3,1,2,3,1,2,3])
    out['cover-profile/hyperedges']=density_profile(24,[((0,1,i),1+i%4) for i in range(3,24)]+[((0,2,i),2) for i in range(3,24)]+[((0,1,2),3)],[0,1,2])
    return out
