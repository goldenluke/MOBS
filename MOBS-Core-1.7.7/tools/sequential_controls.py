from itertools import product
from fractions import Fraction as Q
from pathlib import Path
from mobs.selection_obstruction import selection_job
from mobs.acquisition_cad import acquisition_cad_eliminate,acquisition_cad_after_probe
from mobs.exact_real_contract import var,atom,plus
from mobs.cli import publish

def jobs():
    N='selection_obstruction_noisy';P='selection_obstruction_unknown_kernel';root='selection/sequential/'
    pair=dict(outcomes=[[0],[1]],K=[['3/4','1/4'],['1/4','3/4']],costs=[0],losses=[[0,1],[1,0]],budget=0)
    yield root+'noisy-pair',selection_job(N,**pair)
    yield root+'noisy-cost',selection_job(N,**dict(pair,costs=['1/8'],budget=1))
    yield root+'correlated-repeat',selection_job(N,**dict(pair,outcomes=[[0,0],[1,1]],costs=[0,0]))
    X=list(product(range(2),repeat=3)); K=[[Q((3**sum(v==i for v in x)),64) for x in X] for i in range(2)]
    yield root+'independent-repeat',selection_job(N,outcomes=X,K=K,costs=[0]*3,losses=[[0,1],[1,0]],budget=0)
    for n in (1,1000):
        yield root+'unknown-kernel-'+str(n),selection_job(P,counts=[[3*n,n],[n,3*n]],samples=[[[[int(i!=a)]*n for a in range(2)] for x in range(2)] for i in range(2)],bound=1)
    model=selection_job(N,outcomes=[[0],[1]],K=[[1,0],[0,1]],costs=[0],losses=[[0,1,1,1],[1,0,1,1]],budget=0)
    yield root+'cad-query',acquisition_cad_eliminate(1,atom(var(1,0),'eq'),model,['has_equality'])
    yield root+'cad-fallback',acquisition_cad_eliminate(2,atom(var(2,0),'eq'),model,['dimension'])
    yield root+'cad-probe-acquire',acquisition_cad_after_probe(2,atom(var(2,0),'ge'),model,['has_equality'])
    yield root+'cad-probe-conclude',acquisition_cad_after_probe(1,atom(var(1,0),'eq'),model,['has_equality'],probe_route='integral')
if __name__=='__main__':publish(Path('release/artifacts/reports/sequential_controls.json'),dict(jobs()),dict(scope='Finite synthetic controls; not population validation'))
