"""Generate finite controls and bind historical one-observation sensitivity analysis."""
from itertools import product
from pathlib import Path
from mobs.selection_obstruction import selection_job
from mobs.protocol import canonical, json_read, sha
from mobs.cli import publish
from tools.selection_obstruction_audit import inputs, CAP

def jobs():
    X=list(product(range(2),repeat=3)); L=[[0,100] if (b if g else a)==0 else [100,0] for g,a,b in X]
    A='selection_obstruction_adaptive'; P='selection_obstruction_population'
    root='selection/adaptive-inference/'
    yield root+'adaptive-gate',selection_job(A,features=X,costs=[1]*3,losses=L,budget=2,max_trees=100000)
    yield root+'adaptive-zero-budget',selection_job(A,features=[[0],[1]],costs=[1],losses=[[0,1],[1,0]],budget=0)
    yield root+'adaptive-free',selection_job(A,features=[[0],[1]],costs=[0],losses=[[0,1],[1,0]],budget=0)
    yield root+'population-pair',selection_job(P,K=[[1],[1]],samples=[[[[0]*100,[1]*100]],[[[1]*100,[0]*100]]],bound=1)
    yield root+'population-collective',selection_job(P,K=[[1]]*3,samples=[[[[int(i==a)]*1000 for a in range(3)]] for i in range(3)],bound=1)
    yield root+'population-stochastic',selection_job(P,K=[['3/4','1/4'],['1/4','3/4']],samples=[[[[int(i!=a)]*100 for a in range(2)] for _ in range(2)] for i in range(2)],bound=1)
    yield root+'population-absolute',selection_job(P,K=[[1]],samples=[[[[1]*100]]],bound=1,regret=False)
    source=inputs('release/artifacts/reports/learned_cad_telemetry.json')['combined']; names=['degree-drop','new-cubic-fiber']; ix=[source['instances'].index(n) for n in names]
    assert source['representations']['raw_context'][ix[0]]==source['representations']['raw_context'][ix[1]]
    yield root+'historical-pair-sensitivity',selection_job(P,K=[[1],[1]],samples=[[[[z] for z in source['losses'][i]]] for i in ix],bound=2*CAP)

if __name__=='__main__':
    p=Path('release/artifacts/reports/selection_adaptive_inference_controls.json');j=dict(jobs());publish(p,j,dict(scope='Synthetic controls plus conditional historical sensitivity, not prospectively collected data',telemetry_sha256=sha(Path('release/artifacts/reports/learned_cad_telemetry.json'))))
