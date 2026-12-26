"""Abstract fixed-seed controls for the finite combinatorial master."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from .combinatorial import optimize

def jobs():
    J={};O=list(product(range(2),repeat=2));I=[[int(i==j) for j in range(4)] for i in range(4)];g=[a^b for a,b in O]
    for b in [1,2]:J[f'combinatorial/xor-{b}']=optimize(I,g,[1,1],b,outcomes=O,reference=True)
    J['combinatorial/xor-cost']=optimize(I,g,[Q(3,2),Q(5,2)],4,outcomes=O,objective='cost',threshold=0,reference=True)
    J['combinatorial/xor-infeasible']=optimize(I,g,[Q(3,2),Q(5,2)],3,outcomes=O,objective='cost',threshold=0,reference=True)
    K=[[1,0],[1,0],[0,1],[0,1]];g=[0,1,0,1]
    for b in [1,2]:J[f'combinatorial/complement-{b}']=optimize(K,g,[1,1],b,operation='intervention',reference=True)
    J['combinatorial/complement-cost']=optimize(K,g,[Q(2,3),Q(5,3)],3,operation='intervention',objective='cost',threshold=0,reference=True)
    rng=Random(1300);O=list(product(range(2),repeat=3))
    for t in range(4):
        K=[]
        for i in range(5):
            w=[rng.randint(0,5) for _ in O];w[0]+=1;K.append([Q(x,sum(w)) for x in w])
        g=[rng.randrange(-2,5) for i in K];s=[1,2,1,3,1];costs=[Q(1,2),Q(3,2),2]
        J[f'combinatorial/selection-{t}']=optimize(K,g,costs,2,s,outcomes=O,reference=True)
        J[f'combinatorial/intervention-{t}']=optimize(K,g,[Q(1,2),1,2,1,2,Q(1,2),1,3],2,s,operation='intervention',reference=True)
    J['combinatorial/bounded-steps']=optimize(I,[0,1,1,0],[1,1],2,outcomes=list(product(range(2),repeat=2)),max_steps=1,reference=True)
    return J
