"""Robust cardinal laws: verify projected finite adversarial priors and union packings.
The verifier does not use a numerical optimizer. The nested robust job verifies
admissibility of every adversarial witness before any cardinal inference.
"""
from fractions import Fraction as Q
from .protocol import need,canonical
from .profile_contract import subsets,key
from .verify_cardinal_law import plan_count,plans,plan_data,ratio,separated_ratio
from .vector_adaptive_contract import is_l1
from .vector_contract import value
from .conditional_contract import prepare,admissible
from .dynamic_contract import structure
from .nonrectangular_contract import prepare_segment,mix
from .multidimensional_contract import prepare_multi,mix as multi_mix
from .divergence_contract import prepare_divergence,witness

MAX_PLANS=128
MAX_SCENARIOS=8
MAX_WITNESS_WORK=50000000

def explicit_enabled(ts,a,n,q):
    return 0<q<=MAX_PLANS and q*len(structure(ts[0]))*len(a)*n*(1<<n)<=MAX_WITNESS_WORK

def setup(job):
    k=job['kind'];need(k in ('conditional_robust','nonrectangular_robust','divergence_robust','multidimensional_robust'),'finite robust kind')
    spec,ts,a={'conditional_robust':prepare,'nonrectangular_robust':prepare_segment,'divergence_robust':prepare_divergence,'multidimensional_robust':prepare_multi}[k](**job['model'])
    n=len(spec['initial']);need(n<=MAX_SCENARIOS,'robust cardinal scenario limit')
    q=0 if ts[0] is None else plan_count(ts[0]);r=1 if is_l1(spec['g'],spec['facets']) else len(spec['g'][0]);return spec,ts,a,n,q,r

def witness_models(job,spec,ts,c):
    if job['kind']=='conditional_robust':return [admissible(spec,ts,w) for w in c['witnesses']]
    if job['kind']=='multidimensional_robust':return [multi_mix(spec,ts,t) for t in c['parameters']]
    if job['kind']=='nonrectangular_robust':return [mix(ts,Q(t)) for t in c['parameters']]
    return [ts[0]]+[witness(spec,ts,p) for p in c['witnesses']]

def masks(n):return range(1,1<<n)
def ids(m,n):return [i for i in range(n) if m>>i&1]
def aggregate(v,m):return sum(v[i] for i in range(len(v)) if m>>i&1)

def capacities(job,spec,ts,a,J):
    """Compute exact F(S)=min_plan unnormalized restricted Lagrangian Bayes.
    The scenario grouping preserves all model labels, never resamples the model.
    """
    c=job['subproblems'][key(J)]['master'];W=witness_models(job,spec,ts,job['subproblems'][key(J)]);l=len(J)
    p=list(map(Q,c['prior']));mu=list(map(Q,c['multipliers'])) if spec['expected_budget'] is not None else [Q(0)]*len(p)
    need(len(p)==len(mu)==len(W)*l,'prior ordering');lam=[sum(p[i::l]) for i in range(l)];muu=[sum(mu[i::l]) for i in range(l)];B=[Q(0)]*l if spec['expected_budget'] is None else [spec['expected_budget'][i] for i in J];offset=[u*b for u,b in zip(muu,B)]
    I=[spec['initial'][i] for i in J];g,s,F=map(spec.get,('g','s','facets'));L=[[value(d,x,f)/v for x,f,v in zip(g,F,s)] for d in a];n=len(g);cap={m:None for m in masks(l)}
    for plan in plans(ts[0]):
        P=[plan_data(t,plan,I) for t in W];leaves=len(P[0][0]);cost=[sum((spec['gamma']*p[b*l+i]+mu[b*l+i])*P[b][1][i] for b in range(len(W))) for i in range(l)]
        vals={m:aggregate(cost,m) for m in masks(l)}
        for h in range(leaves):
            masses=[[sum(p[b*l+i]*P[b][0][h][i][x] for b in range(len(W))) for x in range(n)] for i in range(l)]
            dl=[[sum(w*z for w,z in zip(mass,loss)) for mass in masses] for loss in L]
            for m in vals:vals[m]+=min(aggregate(row,m) for row in dl)
        for m,v in vals.items():cap[m]=v if cap[m] is None else min(cap[m],v)
    gross=cap[(1<<l)-1];need(gross>=0,'nonnegative gross Bayes');return cap,lam,offset,gross,len(W)

def selected(job,report,n):
    """One strongest source per cardinal, including the full family. No hidden optimization."""
    choices=[]
    for ell in range(1,n+1):
        J=[j for j in subsets(n) if len(j)==ell and key(j) in job['subproblems'] and job['subproblems'][key(j)]['master'] is not None]
        if J:
            def score(j):
                c=job['subproblems'][key(j)]['master'];v=c['evaluation'];return (v['status']=='infeasible',Q(v['violation_lower']) if v['status']=='infeasible' else Q(v['bounds'][0]),key(j))
            choices.append(max(J,key=score))
    return choices

def packing_summary(cap,weights,lam,offset,gross,d):
    l=len(lam);W={int(m):Q(v) for m,v in weights.items()};need(all(0<m<1<<l and m.bit_count()<=d and v>0 for m,v in W.items()),'union packing support/nonnegative')
    need(len(W)==len(weights) and all(str(m) in weights for m in W),'canonical packing masks')
    for m,b in cap.items():need(sum(v for t,v in W.items() if t&m==t)<=b,'union packing violates restricted Bayes')
    total=sum(W.values(),Q(0));need(total<=gross,'packing mass')
    records=[];B=sum(offset);mass=sum(lam)
    for k in range(1,l+1):
        uniform=gross*ratio(k,l,min(d,l));refined=sum(v*ratio(k,l,t.bit_count()) for t,v in W.items())
        best=max(Q(0),uniform-B,refined-B) if mass else None
        direct=Q(0);inf=False
        for m,b in cap.items():
            if m.bit_count()>k:continue
            z=b-aggregate(offset,m);p=aggregate(lam,m)
            if p:direct=max(direct,z/p)
            elif z>0:inf=True
        # All subsets feasible implies lambda(J) A_k >= F(J)-offset(J).
        if mass:best=max(best,direct)
        else:inf=inf or uniform>B or refined>B
        records.append(dict(k=k,binomial_gross=uniform,packed_gross=refined,budget_offset=B,lower=best,direct_lower=direct if mass else None,infeasibility=inf))
    return records,total

def summarize(o):
    from .verify import verify_job
    job=o['robust'];R=verify_job(job);spec,ts,a,n,q,r=setup(job);d=q*(r+1);enabled=explicit_enabled(ts,a,n,q)
    Jset=selected(job,R,n) if enabled else [];need(set(o['packings'])=={key(j) for j in Jset},'packing coverage')
    out=[];low=[Q(0)]*n;inf=[False]*n;closed=0;improved=0
    for J in Jset:
        cap,lam,offset,gross,nmodels=capacities(job,spec,ts,a,J);ell=len(J);W=o['packings'][key(J)];rows,total=packing_summary(cap,W,lam,offset,gross,d);closed+=total==gross
        # Verify consistency with the original master's lower bound, before clipping.
        c=job['subproblems'][key(J)]['master'];ev=c['evaluation'];D=gross-sum(offset);need(sum(lam) in (0,1),'grouped risk prior')
        if ev['status']=='infeasible':need(sum(lam)==0 and D==Q(ev['violation_lower']),'gross infeasibility mismatch')
        else:need(sum(lam)==1 and max(Q(0),D)>=Q(ev['bounds'][0]),'gross dual mismatch')
        for z in rows:
            k=z['k'];improved+=z['packed_gross']>z['binomial_gross']
            if z['lower'] is not None:
                low[k-1]=max(low[k-1],z['lower'])
                if spec['expected_budget'] is None:
                    sep=gross*separated_ratio(k,ell,q,r);z['separated']=sep;low[k-1]=max(low[k-1],sep)
            inf[k-1]|=z['infeasibility']
        out.append(dict(subset=list(J),models=nmodels,prior=lam,offset=offset,gross=gross,packing_mass=total,packing_edges=len(W),levels=rows))
    # The theorem also transfers any independently certified robust lower to smaller orders.
    profile=R.get('profile');raw=profile['levels'] if profile else None
    laws=[]
    if q and spec['expected_budget'] is None:
        for ell in range(1,n+1):
            b=raw[ell-1]['bounds'] if raw else R['bounds'] if ell==n else None
            if b is None:continue
            for k in range(1,ell+1):
                D=Q(b[0]);v=D*ratio(k,ell,min(d,ell));w=D*separated_ratio(k,ell,q,r);low[k-1]=max(low[k-1],v,w);laws.append(dict(k=k,ell=ell,binomial=v,separated=w))
    levels=[]
    for k in range(1,n+1):
        if k>1:low[k-1]=max(low[k-1],low[k-2]);inf[k-1]|=inf[k-2]
        z=raw[k-1] if raw else None;b=z['bounds'] if z else R['bounds'];u=None if b is None or b[1] is None else Q(b[1]);known_infeasible=(z is not None and z['status']=='infeasible') or (k==n and R['status']=='infeasible')
        if z and b is not None:low[k-1]=max(low[k-1],Q(b[0]))
        if k==n and b is not None:low[k-1]=max(low[k-1],Q(b[0]))
        need(not (inf[k-1] and u is not None),'infeasibility contradicts robust policy');need(u is None or low[k-1]<=u,'robust cardinal law exceeds upper')
        levels.append(dict(k=k,lower=None if inf[k-1] or known_infeasible else low[k-1],upper=u,infeasible=inf[k-1] or known_infeasible))
    return dict(status=R['status'],bounds=R['bounds'],scenario_count=n,plan_count=q,loss_dimension=r,support_limit=d,law_status='verified' if enabled else 'structural_infeasible' if not q else 'explicit_work_limit',sources=out,laws=laws,levels=levels,full_profile=raw is not None,closed_packings=closed,strict_packing_improvements=improved,certificates=R['certificates'],exact=R['exact'])

def verify_robust_cardinal(o):
    need(set(o)=={'kind','robust','packings','summary'},'robust cardinal fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'robust cardinal summary mismatch');return r
