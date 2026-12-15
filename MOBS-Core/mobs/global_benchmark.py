"""Domain-free controls, global rather than catalog-only proofs."""
from fractions import Fraction as Q
from itertools import product
from .global_capacity import global_capacity

def jobs():
    I=[[1,0,0],[0,1,0],[0,0,1]];G=[[0,1,0],[0,0,1]];E=[[Q(1,2),Q(1,2)],[1,0],[0,1]];J={}
    for r in (1,3):J[f'global-capacity/risk-{r}']=global_capacity([I],G,r,max_nodes=1,deterministic_reference=True)
    J['global-capacity/stochastic-gap']=global_capacity([I],G,2,max_nodes=1,encoders=[E],deterministic_reference=True,geometry=False)
    J['global-capacity/stochastic-branch']=global_capacity([I],G,2,max_nodes=127,encoders=[E],deterministic_reference=True,geometry=False)
    J['global-capacity/stochastic-exact']=global_capacity([I],G,2,max_nodes=1,encoders=[E],deterministic_reference=True)
    J['global-capacity/phase-I']=global_capacity([[[1],[1]]],[[0,1]],1,beta=0,max_nodes=1)
    J['global-capacity/structural-infeasible']=global_capacity([I],G,2,beta=0,max_nodes=1)
    P=[[[1,0],[0,1]],[[0,1],[1,0]]]
    J['global-capacity/phase-swap']=global_capacity(P,[[0,1]],2,objective='obstruction',alpha=0,beta=0,max_nodes=1)
    J['global-capacity/phase-swap-degradation']=global_capacity(P,[[0,1]],1,objective='obstruction',alpha=Q(1,2),beta=Q(1,2),max_nodes=1)
    J['global-capacity/weighted']=global_capacity([[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]]],[[0,2]],2,scales=[[1,2]],max_nodes=1)
    patterns=list(product(range(2),repeat=2));P=[]
    for t in range(2):
        K=[]
        for a,b in patterns:
            j=2*(2*a+(b^t));row=[Q(0)]*8;row[j]=Q(3-2*t,4);row[j+1]=1-row[j];K.append(row)
        P.append(K)
    G=[[a for a,b in patterns],[b for a,b in patterns]]
    for r in (3,4,8):J[f'global-capacity/perfect-local-{r}']=global_capacity(P,G,r,objective='obstruction',alpha=0,beta=0,max_nodes=1)
    return J
