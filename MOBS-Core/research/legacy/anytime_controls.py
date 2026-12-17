"""Synthetic controls, not newly measured solver performance."""
from pathlib import Path
from mobs.cli import publish
from mobs.selection_obstruction import selection_job
from fractions import Fraction as Q


def loss(i,x,a,v,n):return dict(kind='loss',scenario=i,context=x,action=a,runs=[[v,n]])
def kernel(i,runs):return dict(kind='kernel',scenario=i,runs=runs)


def case(mode='pair',unknown=False):
    n=q=3 if mode=='collective' else 2;m=2 if unknown else 1
    events=[];looks=[0]
    for count in (10,90,900,9000):
        for i in range(n):
            if unknown:events.append(kernel(i,[[i,3*count],[1-i,count]]))
            for x in range(m):
                for a in range(q):
                    v=int(i==a) if mode=='collective' else int(i!=a) if mode!='zero' else 0
                    events.append(loss(i,x,a,v,count))
        looks.append(len(events))
    return dict(n=n,m=m,q=q,events=events,looks=looks,bound=1,K=None if unknown else [[1]]*n,threshold='1/10',target='collective_excess' if mode=='collective' else 'risk')


def specs():
    yield 'pair-positive',case()
    yield 'collective-positive',case('collective')
    yield 'small-risk',case('zero')
    yield 'unknown-kernel',case(unknown=True)
    p=case();p.update(events=p['events'][:4],looks=[0,4]);yield 'insufficient',p
    p=case();p.update(threshold=None,precision='1/10');yield 'precision',p
    p=case();p.update(events=[],looks=[0]);yield 'no-observations',p

if __name__=='__main__':
    k='selection_obstruction_anytime';publish(Path('anytime_controls.json'),{'selection/anytime/'+name:selection_job(k,**p) for name,p in specs()},dict(scope='Synthetic deterministic transcripts; coverage conditional on stated sampling assumptions, not population validation'))
