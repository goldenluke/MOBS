"""Bounded finite sequential acquisition with noisy correlated observations.
Each query slot is used at most once. Repeated measurements are separate slots.
Noisy joint laws are declared, not learned. Rational replay checks all tree vectors.
"""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from .selection_obstruction import _q,_require,_data,solve_game,verify_game,stochastic_profile,verify_stochastic
from .selection_adaptive_inference import _population_inputs,_radius
from .protocol import canonical


def _trees(outcomes,K,costs,losses,*,budget,eta=1,regret=True,max_trees=20000):
    c=tuple(map(_q,costs)); B=_q(budget); w=_q(eta); d=len(c)
    _require(0<=d<=12 and B>=0 and w>=0 and all(x>=0 for x in c),'invalid costs/budget')
    _require(type(max_trees) is int and 0<max_trees<=100000,'tree cap')
    _require(len(outcomes)>0 and all(len(row)==d and all(type(v) in (str,int) for v in row) for row in outcomes),'outcome labels')
    _require(len(K)==len(losses)>0 and all(len(r)==len(outcomes) for r in K),'kernel alignment')
    C,_=_data(K,[[r for _ in outcomes] for r in losses],regret)
    P=[list(map(_q,r)) for r in K]; n=len(P); q=len(losses[0]); work=0
    @lru_cache(None)
    def enum(ids,remaining,left):
        nonlocal work
        out={}
        def add(v,t):
            nonlocal work
            work+=1; _require(work<=max_trees,'tree construction cap exceeded')
            out.setdefault(v,t)
        for a in range(q): add(tuple(sum(C[i][j][a] for j in ids) for i in range(n)),['stop',a])
        for f in remaining:
            if c[f]>left:continue
            groups={}
            for j in ids:groups.setdefault(outcomes[j][f],[]).append(j)
            if len(groups)<2:continue
            rem=tuple(k for k in remaining if k!=f); g=list(groups.items())
            children=[enum(tuple(js),rem,left-c[f]) for _,js in g]
            mass=[sum(P[i][j] for j in ids) for i in range(n)]
            for choices in product(*children):
                v=tuple(sum(vv[i] for vv,_ in choices)+w*c[f]*mass[i] for i in range(n))
                add(v,['query',f,[[label,t] for (label,_),(_,t) in zip(g,choices)]])
        return tuple(out.items())
    active=tuple(j for j in range(len(outcomes)) if any(p[j]>0 for p in P)); entries=enum(active,tuple(range(d)),B)
    _require(n*len(entries)<=100000,'dense game cap')
    return [t for _,t in entries],[[[v[i] for v,_ in entries]] for i in range(n)],work


def _summary(trees,work,z):
    return dict(tree_count=len(trees),construction_work=work,certificate=z,support=[dict(tree=t,probability=p) for t,p in zip(trees,z['policy'][0]) if p>0])


def noisy_acquisition(outcomes,K,costs,losses,**kw):
    T,L,w=_trees(outcomes,K,costs,losses,**kw)
    return _summary(T,w,solve_game([[1]]*len(L),L,regret=False))


def verify_noisy_acquisition(outcomes,K,costs,losses,result,**kw):
    T,L,w=_trees(outcomes,K,costs,losses,**kw); z=result['certificate']
    actual=_summary(T,w,verify_game([[1]]*len(L),L,z['policy'],z['prior'],regret=False))
    _require(canonical(actual)==canonical(result),'noisy acquisition replay mismatch');return actual


def _joint_inputs(counts,samples,bound,alpha,grid,regret):
    _require(len(counts)>0 and len(counts[0])>0 and all(len(r)==len(counts[0]) and all(type(x) is int and x>=0 for x in r) and sum(r)>0 for r in counts),'invalid kernel counts')
    n,m=len(counts),len(counts[0]); a=_q(alpha)
    _require(0<a<1,'invalid alpha'); K=[[Q(x,sum(r)) for x in r] for r in counts]
    means,ns,h,lo,hi=_population_inputs(K,samples,bound,a/2,grid,regret)
    hk=0
    while Q(2*n*m,2**hk)>a/2:hk+=1;_require(hk<=4096,'alpha too small')
    kl=[];ku=[]
    for row,p in zip(counts,K):
        r=_radius(sum(row),hk,grid);kl.append([max(Q(0),x-r) for x in p]);ku.append([min(Q(1),x+r) for x in p])
    # The true objective coefficients are K_ix * d_ixa. Enclose them
    # coordinatewise, then use a uniform artificial kernel to encode the bounds.
    U=[[Q(1,m)]*m for _ in counts]
    L=[[[m*kl[i][x]*v for v in lo[i][x]] for x in range(m)] for i in range(n)]
    H=[[[m*ku[i][x]*v for v in hi[i][x]] for x in range(m)] for i in range(n)]
    return dict(kernel_hat=K,kernel_lower=kl,kernel_upper=ku,kernel_exponent=hk,loss_exponent=h,means=means,counts=ns,loss_lower=lo,loss_upper=hi),U,L,H


def _joint_summary(meta,l,u,alpha,regret):
    p=[dict(k=x['k'],lower=x['lower'],upper=y['upper']) for x,y in zip(l['profile'],u['profile'])]
    if regret:p[0].update(lower=Q(0),upper=Q(0))
    end=p[-1];pair=p[min(1,len(p)-1)];ex=[max(Q(0),end['lower']-pair['upper']),end['upper']-pair['lower']] if len(p)>2 else [Q(0),Q(0)]
    return dict(meta,confidence=1-_q(alpha),profile=p,collective_excess=ex,critical_order_lower=max([1]+[r['k']+1 for r in p[:-1] if r['upper']<end['lower']]),critical_order_upper=l['helly_limit'],lower_game=l,upper_game=u,assumption='Fixed finite scenarios/alphabet, fixed sample sizes, iid categorical draws per kernel row and iid bounded loss draws per declared stratum; no independence between strata needed for union bound. No transfer to new scenarios.')


def unknown_kernel_profile(counts,samples,*,bound,alpha='1/20',grid=10000,regret=True,max_subsets=10000):
    meta,K,L,H=_joint_inputs(counts,samples,bound,alpha,grid,regret)
    return _joint_summary(meta,stochastic_profile(K,L,regret=False,max_subsets=max_subsets),stochastic_profile(K,H,regret=False,max_subsets=max_subsets),alpha,regret)


def verify_unknown_kernel_profile(counts,samples,result,*,bound,alpha='1/20',grid=10000,regret=True,max_subsets=10000):
    meta,K,L,H=_joint_inputs(counts,samples,bound,alpha,grid,regret)
    l=verify_stochastic(K,L,result['lower_game']['records'],regret=False,max_subsets=max_subsets);u=verify_stochastic(K,H,result['upper_game']['records'],regret=False,max_subsets=max_subsets)
    z=_joint_summary(meta,l,u,alpha,regret);_require(canonical(z)==canonical(result),'joint inference replay mismatch');return z
