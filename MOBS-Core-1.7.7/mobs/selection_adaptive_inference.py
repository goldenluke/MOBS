"""Finite adaptive feature acquisition and conditional population confidence bounds.
LPs only propose; verifiers reconstruct finite action spaces and rational bounds.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import isqrt
from functools import lru_cache
from .selection_obstruction import (_q, _require, _data, solve_game, verify_game,
    stochastic_profile, verify_stochastic)
from .protocol import canonical


def _adaptive_game(features, costs, losses, *, budget, eta=1, regret=True, max_trees=10000):
    n=len(losses); d=len(costs)
    _require(n>0 and len(features)==n and 0<=d<=12 and all(len(r)==d for r in features),'feature alignment')
    _require(all(type(v) in (int,str) for row in features for v in row),'feature labels')
    _require(type(max_trees) is int and 0<max_trees<=100000,'tree cap')
    c=tuple(map(_q,costs)); B=_q(budget); eta=_q(eta)
    _require(B>=0 and eta>=0 and all(z>=0 for z in c),'negative resource')
    C,_=_data([[1] for _ in losses],[[r] for r in losses],regret)
    q=len(C[0][0]); work=0
    @lru_cache(None)
    def enumerate_node(ids, remaining, left):
        nonlocal work
        # Each loss vector has one canonical representative. This is safe because
        # the objective and constraints depend only on the scenario loss vector.
        out={}
        def add(v,t):
            nonlocal work
            work+=1
            _require(work<=max_trees,'tree construction budget exceeded')
            if v not in out: out[v]=t
        for a in range(q): add(tuple(C[i][0][a] for i in ids),['stop',a])
        for j in remaining:
            if c[j]>left: continue
            groups={}
            for i in ids: groups.setdefault(features[i][j],[]).append(i)
            # A query constant on this node never improves performance or feasibility.
            if len(groups)<2: continue
            branches=list(groups.items()); rem=tuple(k for k in remaining if k!=j)
            choices=[enumerate_node(tuple(g),rem,left-c[j]) for _,g in branches]
            for combo in product(*choices):
                vals={}; children=[]
                for (label,g),(v,t) in zip(branches,combo):
                    children.append([label,t]); vals.update(zip(g,v))
                add(tuple(vals[i]+eta*c[j] for i in ids),['query',j,children])
        return tuple(out.items())
    entries=enumerate_node(tuple(range(n)),tuple(range(d)),B)
    _require(n*len(entries)<=100000,'dense adaptive game limit')
    trees=[t for _,t in entries]; L=[[[v[i] for v,_ in entries]] for i in range(n)]
    return trees,L,work


def _static_game(features,costs,losses,*,budget,eta=1,regret=True,max_trees=10000):
    n=len(losses); d=len(costs); c=list(map(_q,costs)); B=_q(budget); eta=_q(eta)
    C,_=_data([[1] for _ in losses],[[r] for r in losses],regret); q=len(C[0][0])
    out={}; work=0
    for k in range(d+1):
        for J in combinations(range(d),k):
            cost=sum(c[j] for j in J)
            if cost>B: continue
            groups={}
            for i,row in enumerate(features): groups.setdefault(tuple(row[j] for j in J),[]).append(i)
            for acts in product(range(q),repeat=len(groups)):
                work+=1; _require(work<=max_trees,'static construction budget exceeded')
                v=[None]*n
                for ids,a in zip(groups.values(),acts):
                    for i in ids: v[i]=C[i][0][a]+eta*cost
                out.setdefault(tuple(v),dict(features=list(J),decisions=[[list(x),a] for x,a in zip(groups,acts)]))
    _require(n*len(out)<=100000,'dense static game limit')
    return list(out.values()),[[[v[i] for v in out]] for i in range(n)],work


def _adaptive_summary(trees,L,work,cert,static,static_L,static_work,static_cert):
    gap=[max(Q(0),static_cert['lower']-cert['upper']),static_cert['upper']-cert['lower']]
    _require(gap[1]>=gap[0],'inconsistent adaptive/static bounds')
    return dict(tree_count=len(trees),construction_work=work,certificate=cert,
                support=[dict(tree=trees[j],probability=p) for j,p in enumerate(cert['policy'][0]) if p>0],
                static_count=len(static),static_work=static_work,static_certificate=static_cert,
                static_support=[dict(plan=static[j],probability=p) for j,p in enumerate(static_cert['policy'][0]) if p>0],
                adaptivity_gain=gap)


def adaptive_acquisition(features,costs,losses,**kwargs):
    trees,L,work=_adaptive_game(features,costs,losses,**kwargs)
    static,SL,sw=_static_game(features,costs,losses,**kwargs)
    cert=solve_game([[1] for _ in L],L,regret=False)
    sc=solve_game([[1] for _ in L],SL,regret=False)
    return _adaptive_summary(trees,L,work,cert,static,SL,sw,sc)


def verify_adaptive_acquisition(features,costs,losses,result,**kwargs):
    trees,L,work=_adaptive_game(features,costs,losses,**kwargs)
    static,SL,sw=_static_game(features,costs,losses,**kwargs)
    cert=verify_game([[1] for _ in L],L,result['certificate']['policy'],result['certificate']['prior'],regret=False)
    sc=verify_game([[1] for _ in L],SL,result['static_certificate']['policy'],result['static_certificate']['prior'],regret=False)
    z=_adaptive_summary(trees,L,work,cert,static,SL,sw,sc)
    _require(canonical(z)==canonical(result),'adaptive certificate mismatch')
    return z


def _radius(n,h,grid):
    # ceil(grid*sqrt(h/(2*n)))/grid, entirely rational; h chosen so
    # 2 exp(-h) <= 2*2**(-h). Clipping at 1 remains valid on [0,1].
    top=h*grid*grid; den=2*n; k=isqrt(top//den)
    if k*k*den<top: k+=1
    return min(Q(1),Q(k,grid))


def _population_inputs(K,samples,bound,alpha,grid,regret):
    B=_q(bound); alpha=_q(alpha)
    _require(B>0 and 0<alpha<1,'invalid bound or alpha')
    _require(type(grid) is int and 1<=grid<=10**6,'invalid grid')
    _require(type(regret) is bool,'invalid regret flag')
    _require(len(samples)>0 and len(samples)==len(K),'sample alignment')
    means=[]; counts=[]; total=0
    for row in samples:
        mr=[]; nr=[]
        for col in row:
            mc=[]; nc=[]
            for observations in col:
                _require(isinstance(observations,(list,tuple)) and len(observations)>0,'empty stratum')
                total+=len(observations); _require(total<=1000000,'sample cap')
                vals=list(map(_q,observations)); _require(all(0<=v<=B for v in vals),'outcome outside declared bound')
                mc.append(sum(vals)/len(vals)); nc.append(len(vals))
            mr.append(mc); nr.append(nc)
        means.append(mr); counts.append(nr)
    _data(K,means,False)
    N=sum(len(col) for row in means for col in row); h=0
    while Q(2*N,2**h)>alpha:
        h+=1; _require(h<=4096,'alpha too small')
    lo=[]; hi=[]
    for row,nrow in zip(means,counts):
        lr=[]; ur=[]
        for col,ncol in zip(row,nrow):
            radii=[B*_radius(n,h,grid) for n in ncol]
            l=[max(Q(0),v-r) for v,r in zip(col,radii)]; u=[min(B,v+r) for v,r in zip(col,radii)]
            if regret:
                # Exact coordinatewise envelope of d_a = mu_a - min_b mu_b.
                l0,u0=l,u
                l=[max(Q(0),l0[a]-min([u0[b] for b in range(len(l0)) if b!=a],default=l0[a])) for a in range(len(l0))]
                u=[max(Q(0),u0[a]-min([l0[b] for b in range(len(l0)) if b!=a],default=u0[a])) for a in range(len(l0))]
            lr.append(l); ur.append(u)
        lo.append(lr); hi.append(ur)
    return means,counts,h,lo,hi


def _population_summary(means,counts,h,lo,hi,lower,upper,alpha,regret):
    profile=[dict(k=l['k'],lower=l['lower'],upper=u['upper']) for l,u in zip(lower['profile'],upper['profile'])]
    end=profile[-1]; pair=profile[min(1,len(profile)-1)]
    excess=[max(Q(0),end['lower']-pair['upper']),end['upper']-pair['lower']]
    if len(profile)<=2: excess=[Q(0),Q(0)]
    if regret: profile[0].update(lower=Q(0),upper=Q(0))
    # A strict separation certifies the critical order exceeds k, but an
    # overlapping interval never establishes equality of population risks.
    critical_lower=max([1]+[r['k']+1 for r in profile[:-1] if r['upper']<end['lower']])
    return dict(confidence=1-_q(alpha),means=means,counts=counts,dyadic_exponent=h,
                loss_lower=lo,loss_upper=hi,profile=profile,collective_excess=excess,
                critical_order_lower=critical_lower,critical_order_upper=lower['helly_limit'],
                lower_game=lower,upper_game=upper,
                assumption='Known fixed K; fixed strata and sample sizes; iid bounded loss draws within each stratum; common actions; no population transfer beyond declared scenarios.')


def population_profile(K,samples,*,bound,alpha='1/20',grid=10000,regret=True,max_subsets=10000):
    means,counts,h,lo,hi=_population_inputs(K,samples,bound,alpha,grid,regret)
    lower=stochastic_profile(K,lo,regret=False,max_subsets=max_subsets)
    upper=stochastic_profile(K,hi,regret=False,max_subsets=max_subsets)
    return _population_summary(means,counts,h,lo,hi,lower,upper,alpha,regret)


def verify_population_profile(K,samples,result,*,bound,alpha='1/20',grid=10000,regret=True,max_subsets=10000):
    means,counts,h,lo,hi=_population_inputs(K,samples,bound,alpha,grid,regret)
    lower=verify_stochastic(K,lo,result['lower_game']['records'],regret=False,max_subsets=max_subsets)
    upper=verify_stochastic(K,hi,result['upper_game']['records'],regret=False,max_subsets=max_subsets)
    z=_population_summary(means,counts,h,lo,hi,lower,upper,alpha,regret)
    _require(canonical(z)==canonical(result),'population certificate mismatch')
    return z
