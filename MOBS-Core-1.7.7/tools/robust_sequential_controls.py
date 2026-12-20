"""Synthetic controls for the robust sequential acquisition contract."""
from itertools import product
from pathlib import Path
from mobs.selection_obstruction import selection_job
from mobs.cli import publish


def jobs():
    root='selection/robust-sequential/'
    X=[[0],[1]]; N='selection_obstruction_robust_acquisition'; B='selection_obstruction_robust_box'; C='selection_obstruction_robust_confidence'
    def model(k,l):return dict(kernel=k,losses=l)
    nominal=[[model(['3/4','1/4'],[0,1])],[model(['1/4','3/4'],[1,0])]]
    yield root+'nominal',selection_job(N,outcomes=X,models=nominal,costs=[0],budget=0)
    ambiguous=[r+[model(list(reversed(r[0]['kernel'])),r[0]['losses'])] for r in nominal]
    yield root+'ambiguous-orientation',selection_job(N,outcomes=X,models=ambiguous,costs=[0],budget=0)
    yield root+'cost',selection_job(N,outcomes=X,models=nominal,costs=['1/8'],budget=1)
    yield root+'no-budget',selection_job(N,outcomes=X,models=nominal,costs=[1],budget=0)
    yield root+'correlated-repeat',selection_job(N,outcomes=[[0,0],[1,1]],models=nominal,costs=[0,0],budget=0)
    boxes=[dict(kernel_lower=['2/3','1/6'],kernel_upper=['5/6','1/3'],loss_lower=[0,1],loss_upper=['1/4',1]),dict(kernel_lower=['1/6','2/3'],kernel_upper=['1/3','5/6'],loss_lower=[1,0],loss_upper=[1,'1/4'])]
    yield root+'continuous-box',selection_job(B,outcomes=X,boxes=boxes,costs=[0],budget=0)
    yield root+'uncertain-loss',selection_job(B,outcomes=[[]],boxes=[dict(kernel_lower=[1],kernel_upper=[1],loss_lower=[0,0],loss_upper=[1,1])],costs=[],budget=0)
    yield root+'raw-loss',selection_job(B,outcomes=[[]],boxes=[dict(kernel_lower=[1],kernel_upper=[1],loss_lower=[1,0],loss_upper=[3,2])],costs=[],budget=0,regret=False)
    # Genuine adaptive tree: second query depends on gate, uncertain loss scale.
    Y=list(product(range(2),repeat=3)); models=[]
    for i,(g,a,b) in enumerate(Y):
        wrong=int((b if g else a)==0); k=[int(i==j) for j in range(len(Y))]
        models.append([model(k,[scale*int(j==wrong) for j in range(2)]) for scale in [50,100]])
    yield root+'adaptive-gate',selection_job(N,outcomes=Y,models=models,costs=[1]*3,budget=2,max_trees=100000)
    for n in (1,1000):
        yield root+'confidence-'+str(n),selection_job(C,outcomes=X,counts=[[3*n,n],[n,3*n]],samples=[[[0]*n,[1]*n],[[1]*n,[0]*n]],costs=[0],budget=0,bound=1)

if __name__=='__main__':publish(Path('release/artifacts/reports/robust_sequential_controls.json'),dict(jobs()),dict(scope='Synthetic finite robust and continuous product-box controls; no empirical CAD generalization'))
