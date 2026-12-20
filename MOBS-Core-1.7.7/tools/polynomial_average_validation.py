"""Independent pointwise checks of symbolic class statistics and risk branches.
Supplemental, not counted as new reference jobs or unittest methods.
"""
from fractions import Fraction as Q
from random import Random
from pathlib import Path
from mobs.polynomial_average import model,polynomial_average
from mobs.polynomial_average_contract import (validate,Algebra,eval_poly,entry,rational_truth,fixed)
from mobs.polynomial_average_benchmark import box,two_state
from mobs.exact_real_contract import const,var,plus,times,ser,atom,conj
from mobs.protocol import canonical
from mobs.verify import verify_job
from itertools import product

def main():
    d=2;p,q=var(d,0),var(d,1);p2=times(p,p);one=const(d,1)
    transitions=[[0,ser(p2),0,ser(plus(one,p2,-1))], [0,ser(plus(one,p2,-1)),ser(p2),0], [0,ser(q),ser(plus(one,q,-1)),0], [0,0,0,1]]
    rewards=[[0,0],[0,1],[1,0],[ser(p),ser(plus(one,p,-1))]]
    rng=Random(6651);points=[(Q(i),Q(j)) for i,j in product(range(2),repeat=2)]+[(Q(rng.randint(1,19),20),Q(rng.randint(1,19),20)) for _ in range(20)]+[(Q(0),Q(1,2)),(Q(1,2),Q(0)),(Q(1),Q(1,2)),(Q(1,2),Q(1))]
    raw=model(d,box(d),transitions,[1,0,0,0],rewards,objective='difference');P,mu,R=validate(raw);edges=[(i,j) for i,r in enumerate(P) for j,a in enumerate(r) if i!=j and a];A=Algebra(d,1024);Pe=[[A.expr(a) for a in r] for r in P];me=[A.expr(a) for a in mu];Re=[[A.expr(a) for a in r] for r in R];cache={};counts={}
    criteria=['average_stage','limit','limit_tail','limit_excess','limit_cvar']
    for x in points:
        mask=tuple(eval_poly(P[i][j],x)>0 for i,j in edges)
        if mask not in cache:
            Cs,pi,weights,gains=A.statistics(Pe,me,Re,edges,mask);cache[mask]={}
            for objective in ('difference','spread','max_regret'):
                for criterion in criteria:
                    if criterion=='average_stage':
                        ws=[A.cancel(weights[k]*pi[k][j]) for k,C in enumerate(Cs) for j in range(len(C))];pieces=A.weighted(ws,[A.payoff(Re[i],objective) for C in Cs for i in C])
                    else:pieces=A.risk(weights,[A.payoff(g,objective) for g in gains],criterion,A.rat('1/2'),A.rat('1/4'))
                    cache[mask][objective,criterion]=[(c,A.rational_object(v)) for c,v in pieces]
        for (objective,criterion),pieces in cache[mask].items():
            r=fixed(raw|dict(objective=objective,criterion=criterion,alpha='1/2',threshold='1/4'),x);hits=0
            for c,v in pieces:
                if all(rational_truth(f,x) for f in c):
                    den=eval_poly(entry(v['denominator'],d),x);assert den!=0
                    assert r['value']==eval_poly(entry(v['numerator'],d),x)/den, (x,objective,criterion)
                    hits+=1
            assert hits>0
            k=objective+'/'+criterion;counts[k]=counts.get(k,0)+1
    # A discontinuous limit at excluded t=0: state 1 exits to state 0 at t².
    # For every t>0 the infinite average is 0; the supremum of each finite
    # expected average equals 1 by t→0+, since it is a finite polynomial sum.
    x=var(1,0);a=times(x,x);j=polynomial_average(**two_state(1,{},a,domain=box(1,True),initial=[0,1]));r=verify_job(j);assert r['minimum']['value']['rational']==r['maximum']['value']['rational']==0
    out=dict(pointwise_checks=sum(counts.values()),points=len(points),support_patterns=len(cache),checks_by_criterion=counts,arithmetic='exact rational',nonuniform_limit_control=dict(infinite_optimum=r,finite_horizon_supremum='1 (analytical, for every finite T)',limit_interchange=False))
    Path('release/artifacts/reports/polynomial_average_validation.json').write_text(canonical(out)+'\n');print(canonical({k:v for k,v in out.items() if k!='nonuniform_limit_control'}))
if __name__=='__main__':main()
