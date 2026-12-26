"""Exact finite-horizon crossing probabilities for a single iid Bernoulli stream.
No Monte Carlo and no LP. Uses an integer recursion on surviving binomial paths.
This checks selected finite controls, not the general infinite-horizon theorem.
"""
from fractions import Fraction as Q
from pathlib import Path
from mobs.selection_anytime import confidence_radius
from mobs.protocol import canonical


def crossing(p,horizon=400,alpha=Q(1,20)):
    den=p.denominator;num=p.numerator;alive=[1]
    for n in range(1,horizon+1):
        nxt=[0]*(n+1);r,_=confidence_radius(n,1,alpha)
        for k,w in enumerate(alive):
            nxt[k]+=w*(den-num);nxt[k+1]+=w*num
        for k in range(n+1):
            if abs(Q(k,n)-p)>r:nxt[k]=0
        alive=nxt
    total=den**horizon
    v=Q(total-sum(alive),total)
    assert 0<=v<=alpha
    return dict(p=p,horizon=horizon,crossing_probability=v,decimal=float(v),within_alpha=True)

if __name__=='__main__':
    rows=[crossing(Q(p)) for p in ('1/10','1/4','1/2','3/4','9/10')]
    Path('release/artifacts/reports/anytime_crosscheck.json').write_text(canonical(dict(scope='Finite iid Bernoulli exact path-count checks, not empirical coverage or general proof',cases=rows))+'\n')
    for r in rows:print(r['p'],r['decimal'])
