"""Independent exhaustive tree generator/evaluator for small controls.
Uses shared rational LP verifier, but not the production tree enumerator or
box extreme-loss reduction. Synthetic audit, not external validation.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random
from pathlib import Path
from mobs.selection_obstruction import solve_game
from mobs.selection_robust_sequential import robust_acquisition,robust_box_acquisition
from mobs.protocol import canonical


def brute_trees(d,q,costs,B):
    def rec(rem,b):
        yield from [('stop',a) for a in range(q)]
        for j in rem:
            if costs[j]>b:continue
            children=list(rec(tuple(k for k in rem if k!=j),b-costs[j]))
            for left,right in product(children,repeat=2):yield ('query',j,left,right)
    return list(rec(tuple(range(d)),B))


def terminal(t,y,c):
    total=0
    while t[0]=='query':
        j=t[1];total+=c[j];t=t[2+y[j]]
    return t[1],total


def brute_value(X,models,c,B,eta,regret):
    T=brute_trees(len(c),len(models[0][0]['losses']),c,B);L=[]
    for row in models:
        for mod in row:
            k=list(map(Q,mod['kernel']));l=list(map(Q,mod['losses']));offset=min(l) if regret else 0;v=[]
            for t in T:
                v.append(sum(p*(l[a]-offset+eta*cost) for y,p in zip(X,k) for a,cost in [terminal(t,y,c)]))
            L.append([v])
    z=solve_game([[1]]*len(L),L,regret=False)
    return z,len(T)


def main():
    rng=Random(164);rows=[];X=list(product(range(2),repeat=2))
    for case in range(32):
        M=[]
        for i in range(2):
            row=[]
            for j in range(2):
                w=[rng.randrange(0,5) for _ in X];w[0]+=1
                row.append(dict(kernel=[Q(v,sum(w)) for v in w],losses=[rng.randrange(0,5) for _ in range(2)]))
            M.append(row)
        c=[rng.randrange(0,2) for _ in range(2)];B=rng.randrange(0,3);eta=Q(1,2);regret=bool(case%2)
        ref,n=brute_value(X,M,c,B,eta,regret);z=robust_acquisition(X,M,c,budget=B,eta=eta,regret=regret)['certificate']
        assert ref['exact'] and z['exact'] and ref['upper']==z['upper'],case
        rows.append(dict(case=case,kind='finite',brute_trees=n,value=z['upper']))
    # Binary simplex boxes: endpoints are directly determined by p0. Enumerate
    # all 2^q loss corners, rather than the q comparator-specific extremes.
    for case in range(16):
        boxes=[];models=[]
        for i in range(2):
            a,b=sorted([Q(rng.randrange(5),4),Q(rng.randrange(5),4)]);lo=[rng.randrange(3) for _ in range(2)];hi=[x+rng.randrange(3) for x in lo]
            boxes.append(dict(kernel_lower=[a,1-b],kernel_upper=[b,1-a],loss_lower=lo,loss_upper=hi))
            models.append([dict(kernel=[p,1-p],losses=list(l)) for p in [a,b] for l in product(*zip(lo,hi))])
        regret=bool(case%2);ref,n=brute_value([[0],[1]],models,[0],0,1,regret)
        z=robust_box_acquisition([[0],[1]],boxes,[0],budget=0,regret=regret)['certificate']
        assert ref['exact'] and z['exact'] and ref['upper']==z['upper'],case
        rows.append(dict(case=case,kind='box-all-corners',brute_trees=n,value=z['upper']))
    out=dict(seed=164,cases=len(rows),equal_exact=len(rows),rows=rows,scope='Independent tree enumeration and full binary box corners; shared LP and rational verifier; synthetic only')
    Path('release/artifacts/reports/robust_sequential_crosscheck.json').write_text(canonical(out)+'\n');print('exact agreement:',len(rows))

if __name__=='__main__':main()
