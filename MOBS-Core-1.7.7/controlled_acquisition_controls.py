"""Synthetic controls for action-dependent observation kernels."""
from itertools import product
from pathlib import Path
from mobs.cli import publish
from mobs.selection_obstruction import selection_job


def setup_case(mode='prepare',horizon=2,budget=2,eta=0,uncertain=False):
    alphabets=[['ok'],[0,1]]; models=[]
    for i in range(2):
        group=[]
        for orientation in ([0,1] if uncertain else [0]):
            rows=[]
            histories=[()]
            for t in range(horizon):
                nxt=[]
                for h in histories:
                    for k,alphabet in enumerate(alphabets):
                        if k==0:p=[1]
                        elif mode=='prepare' and any(j==0 for j,_ in h):p=[int(z==(i^orientation)) for z in alphabet]
                        elif mode=='repeat' and any(j==1 for j,_ in h):p=[int(z==(i^orientation)) for z in alphabet]
                        elif mode=='destroy' and not any(j==0 for j,_ in h):p=[int(z==(i^orientation)) for z in alphabet]
                        else:p=['1/2','1/2']
                        rows.append(dict(history=[list(x) for x in h],query=k,probabilities=p))
                        nxt.extend(h+((k,z),) for z,v in zip(alphabet,p) if v!=0)
                histories=nxt
            group.append(dict(losses=[100*int(a!=i) for a in range(2)],transitions=rows))
        models.append(group)
    return dict(alphabets=alphabets,models=models,costs=[1,1],budget=budget,horizon=horizon,eta=eta)


def jobs():
    k='selection_obstruction_controlled'; root='selection/controlled/'
    for name,p in [('prepare',setup_case()),('one-query',setup_case(horizon=1)),('budget-one',setup_case(budget=1)),('prepare-cost',setup_case(eta=1)),('repeat',setup_case('repeat')),('destroy',setup_case('destroy')),('robust-orientation',setup_case(uncertain=True)),('no-query',setup_case(horizon=0))]:
        yield root+name,selection_job(k,**p)

if __name__=='__main__':publish(Path('controlled_acquisition_controls.json'),dict(jobs()),dict(scope='Synthetic finite controlled-observation controls; no external CAD evidence'))
