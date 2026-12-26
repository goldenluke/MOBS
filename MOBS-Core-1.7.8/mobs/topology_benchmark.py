"""Abstract controls for higher-order compatibility and persistence."""
from fractions import Fraction as Q
from .topology import topology

def boundary(p):
    # p coordinate upper constraints and one average lower constraint; shared dummy risk 1/2.
    m=p+3;dummy=[1]+[0]*(m-1)
    def point(i):return [int(j==i) for j in range(m)]
    P=[]
    for t in range(p+1):
        P.append([dummy[:],dummy[:],point(t+1 if t<p else p+1),point(p+2) if t<p else [0]+[Q(1,p)]*p+[0,0]])
    return P,[0,1,0,1],[1,1,Q(1,2),1]

def jobs():
    out={};ts=[0,Q(1,12),Q(1,6),Q(1,3),Q(1,2)]
    for p in (2,3,4):
        P,g,s=boundary(p);out[f'topology/boundary-{p}']=topology(P,g,s,thresholds=ts)
    P=[[[1,0],[0,1]],[[0,1],[1,0]],[[1,0],[0,1]]];out['topology/components']=topology(P,[0,1],thresholds=ts)
    out['topology/constant']=topology([[[1],[1]]]*3,[0,1],thresholds=ts)
    P,g,s=boundary(2);R=[[list(row) for row in phase] for phase in P];R[0][2]=[0,Q(3,4),0,Q(1,4),0];out['topology/perturbation']=topology(P,g,s,thresholds=ts,comparison=R)
    return out
