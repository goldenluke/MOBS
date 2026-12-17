"""Robust finite sequential acquisition, with exact rational replay.
Nature chooses a hidden scenario/model once, before the policy randomizes.
Independent row boxes are reduced exactly to kernel vertices and loss extremes.
No rectangularity across time is imposed on the joint observation law.
"""
from fractions import Fraction as Q
from itertools import product
from .selection_obstruction import _q, _require, solve_game, verify_game
from .selection_sequential import _trees
from .selection_adaptive_inference import _radius
from .protocol import canonical


def _cap(cap):
    _require(type(cap) is int and 0 < cap <= 100000, 'invalid model cap')
    return cap


def simplex_box_vertices(lower, upper, *, max_models=10000):
    """Vertices of {p: sum p=1, lower<=p<=upper}; fail closed on enumeration cap."""
    cap=_cap(max_models); l=list(map(_q,lower)); u=list(map(_q,upper)); m=len(l)
    _require(m>0 and len(u)==m and all(0<=a<=b<=1 for a,b in zip(l,u)) and sum(l)<=1<=sum(u),'infeasible kernel box')
    free=[j for j in range(m) if l[j]!=u[j]]
    if not free or sum(l)==1:return [l]
    if sum(u)==1:return [u]
    _require(len(free)<=18 and len(free)*2**(len(free)-1)<=cap,'kernel vertex enumeration cap exceeded')
    out=set()
    for f in free:
        rest=[j for j in free if j!=f]
        for ends in product((0,1),repeat=len(rest)):
            p=l.copy()
            for j,e in zip(rest,ends):p[j]=u[j] if e else l[j]
            p[f]=1-sum(p[j] for j in range(m) if j!=f)
            if l[f]<=p[f]<=u[f]:out.add(tuple(p))
    _require(bool(out),'empty vertex set')
    return [list(p) for p in sorted(out)]


def box_models(boxes, *, regret=True, max_models=10000):
    """Exact robust reduction for independently varying kernel and loss row boxes.
    For regret, comparator b is set to its lower endpoint and all other actions
    to upper endpoints. This suffices for every randomized policy, not just an
    optimal one. Costs are independent of the terminal loss vector.
    """
    cap=_cap(max_models); _require(type(regret) is bool and len(boxes)>0,'invalid boxes')
    out=[]; count=0
    for box in boxes:
        _require(set(box)=={'kernel_lower','kernel_upper','loss_lower','loss_upper'},'invalid box fields')
        vs=simplex_box_vertices(box['kernel_lower'],box['kernel_upper'],max_models=cap)
        l=list(map(_q,box['loss_lower'])); u=list(map(_q,box['loss_upper']))
        _require(len(l)>0 and len(l)==len(u) and all(0<=a<=b for a,b in zip(l,u)),'invalid loss box')
        if regret:
            ls=[tuple(l[j] if j==b else u[j] for j in range(len(l))) for b in range(len(l))]
        else:ls=[tuple(u)]
        ls=sorted(set(ls));count+=len(vs)*len(ls);_require(count<=cap,'model cap exceeded')
        out.append([dict(kernel=p,losses=list(z)) for p in vs for z in ls])
    return out


def _game(outcomes, models, costs, *, budget, eta=1, regret=True, max_trees=20000, max_models=10000):
    cap=_cap(max_models); _require(len(models)>0 and all(len(row)>0 for row in models),'empty model catalog')
    _require(sum(map(len,models))<=cap,'model cap exceeded')
    K=[]; L=[]; ids=[]
    for i,row in enumerate(models):
        for j,model in enumerate(row):
            _require(set(model)=={'kernel','losses'},'invalid model fields')
            K.append(model['kernel']);L.append(model['losses']);ids.append([i,j])
    trees, matrix, work=_trees(outcomes,K,costs,L,budget=budget,eta=eta,regret=regret,max_trees=max_trees)
    return trees,matrix,work,ids


def _summarize(T,work,ids,z):
    worst=[ids[j] for j,x in enumerate(z['scenario_losses']) if x==z['upper']]
    return dict(tree_count=len(T),construction_work=work,model_count=len(ids),model_ids=ids,
                certificate=z,worst_models=worst,
                support=[dict(tree=t,probability=p) for t,p in zip(T,z['policy'][0]) if p>0],
                nature_support=[dict(model=i,probability=p) for i,p in zip(ids,z['prior']) if p>0])


def robust_acquisition(outcomes,models,costs,**kw):
    """Explicit finite catalog of joint (kernel, terminal loss) models per scenario."""
    T,L,w,ids=_game(outcomes,models,costs,**kw)
    return _summarize(T,w,ids,solve_game([[1]]*len(L),L,regret=False))


def verify_robust_acquisition(outcomes,models,costs,result,**kw):
    T,L,w,ids=_game(outcomes,models,costs,**kw); c=result['certificate']
    z=_summarize(T,w,ids,verify_game([[1]]*len(L),L,c['policy'],c['prior'],regret=False))
    _require(canonical(z)==canonical(result),'robust certificate mismatch');return z


def robust_box_acquisition(outcomes,boxes,costs,**kw):
    return robust_acquisition(outcomes,box_models(boxes,regret=kw.get('regret',True),max_models=kw.get('max_models',10000)),costs,**kw)


def verify_robust_box_acquisition(outcomes,boxes,costs,result,**kw):
    return verify_robust_acquisition(outcomes,box_models(boxes,regret=kw.get('regret',True),max_models=kw.get('max_models',10000)),costs,result,**kw)


def confidence_boxes(counts,samples,*,bound,alpha='1/20',grid=10000):
    """Simultaneous fixed-sample Hoeffding boxes for joint outcomes and action means.
    Samples per scenario/action estimate unconditional terminal loss (not a
    loss conditional on the acquired observation). No optional stopping claim.
    """
    B=_q(bound); a=_q(alpha); _require(B>0 and 0<a<1 and type(grid) is int and 1<=grid<=10**6,'invalid confidence settings')
    n=len(counts);_require(n>0 and len(samples)==n and len(counts[0])>0 and len(samples[0])>0,'sample alignment')
    m=len(counts[0]);q=len(samples[0]);h=0
    _require(all(len(r)==m and all(type(x) is int and x>=0 for x in r) and sum(r)>0 for r in counts),'invalid kernel counts')
    _require(all(len(r)==q for r in samples),'loss sample alignment')
    while Q(2*n*(m+q),2**h)>a:
        h+=1;_require(h<=4096,'alpha too small')
    boxes=[]; estimates=[]
    for cr,sr in zip(counts,samples):
        k=[Q(v,sum(cr)) for v in cr];r=_radius(sum(cr),h,grid)
        means=[];lo=[];hi=[]
        for obs in sr:
            v=list(map(_q,obs));_require(bool(v) and all(0<=x<=B for x in v),'invalid bounded losses')
            mu=sum(v)/len(v);delta=B*_radius(len(v),h,grid)
            means.append(mu);lo.append(max(Q(0),mu-delta));hi.append(min(B,mu+delta))
        boxes.append(dict(kernel_lower=[max(Q(0),v-r) for v in k],kernel_upper=[min(Q(1),v+r) for v in k],loss_lower=lo,loss_upper=hi))
        estimates.append([dict(kernel=k,losses=means)])
    return dict(confidence=1-a,exponent=h,boxes=boxes,estimates=estimates)


def _confidence_summary(meta,robust,nominal,*,bound,budget,eta=1,regret=True):
    r=robust['certificate'];n=nominal['certificate']
    premium=[max(Q(0),r['lower']-n['upper']),r['upper']-n['lower']]
    _require(premium[1]>=premium[0],'inconsistent uncertainty premium')
    # Uniform deviation for any feasible tree or mixture: the terminal regret
    # is in [0,B_loss], path acquisition cost in [0,eta*B_budget].
    # TV times this range bounds change of kernel; loss mean movement adds
    # at most twice max coordinate deviation for regret, once for raw cost.
    errors=[]
    for box,row in zip(meta['boxes'],meta['estimates']):
        est=row[0];tv=min(Q(1),sum(max(v-l,u-v) for v,l,u in zip(est['kernel'],box['kernel_lower'],box['kernel_upper']))/2)
        delta=max(max(v-l,u-v) for v,l,u in zip(est['losses'],box['loss_lower'],box['loss_upper']))
        errors.append(tv*(_q(bound)+_q(eta)*_q(budget))+(2 if regret else 1)*delta)
    error=max(errors)
    return dict(meta,robust=robust,nominal=nominal,uncertainty_premium=premium,uniform_deviation_bound=error,
                guaranteed_policy_upper=r['upper'],true_optimum_interval=[max(Q(0),n['lower']-error),r['upper']],
                assumptions='Fixed scenarios and sample sizes; iid bounded draws per loss action and iid joint categorical observations per scenario. Terminal expected losses independent of observation conditional on scenario/model; no independence between strata required. No transfer or optional stopping guarantee.')


def robust_confidence_acquisition(outcomes,counts,samples,costs,*,bound,alpha='1/20',grid=10000,**kw):
    meta=confidence_boxes(counts,samples,bound=bound,alpha=alpha,grid=grid)
    return _confidence_summary(meta,robust_box_acquisition(outcomes,meta['boxes'],costs,**kw),robust_acquisition(outcomes,meta['estimates'],costs,**kw),bound=bound,budget=kw['budget'],eta=kw.get('eta',1),regret=kw.get('regret',True))


def verify_robust_confidence_acquisition(outcomes,counts,samples,costs,result,*,bound,alpha='1/20',grid=10000,**kw):
    meta=confidence_boxes(counts,samples,bound=bound,alpha=alpha,grid=grid)
    r=verify_robust_box_acquisition(outcomes,meta['boxes'],costs,result['robust'],**kw)
    n=verify_robust_acquisition(outcomes,meta['estimates'],costs,result['nominal'],**kw)
    z=_confidence_summary(meta,r,n,bound=bound,budget=kw['budget'],eta=kw.get('eta',1),regret=kw.get('regret',True));_require(canonical(z)==canonical(result),'confidence replay mismatch');return z
