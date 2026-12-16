"""Unrestricted finite joint-kernel fitting: EM proposes, rational boxes certify.
No known emission/transition factorization or low-dimensional family is assumed.
"""
from fractions import Fraction as Q
from random import Random
from .protocol import need
from .pomdp_contract import (prepare,validate_candidate,uniform,root,tighten,split,point,likelihood,interval_likelihood,confidence,evaluate_fit,analyze_models,model)


def _quantize(v,D=1000000):
    v=[Q(str(max(0.,float(x)))) for x in v];s=sum(v);v=[x/s*D for x in v] if s else [Q(D,len(v))]*len(v)
    q=[int(x) for x in v];order=sorted(range(len(q)),key=lambda i:(v[i]-q[i],-i),reverse=True)
    for i in order[:D-sum(q)]:q[i]+=1
    return [Q(x,D) for x in q]


def _em(s,seed,steps):
    import numpy as np
    n=s['n_states'];A=s['actions'];O=s['observations'];m=validate_candidate(s,seed)
    I=np.array(m['initial'],float);R=np.array(m['rows'],float).reshape(len(A),n,len(O),n)
    E=[[(A.index(a),O.index(o)) for a,o in ep] for ep in s['episodes'] if ep]
    for _ in range(steps):
        C=np.zeros_like(R);ic=np.zeros(n);valid=True
        for ep in E:
            F=[I];scale=[]
            for a,o in ep:
                v=F[-1]@R[a,:,o,:];z=v.sum()
                if not z>0:valid=False;break
                F.append(v/z);scale.append(z)
            if not valid:break
            b=np.ones(n)
            for t in range(len(ep)-1,-1,-1):
                a,o=ep[t];M=R[a,:,o,:];C[a,:,o,:]+=F[t][:,None]*M*b[None,:]/scale[t];b=M@b/scale[t]
            ic+=I*b
        if not valid:break
        if s['initial'] is None and ic.sum()>0:I=ic/ic.sum()
        for a in range(len(A)):
            for x in range(n):
                z=C[a,x].sum()
                if z>0:R[a,x]=C[a,x]/z
    return dict(n_states=n,actions=A,observations=O,initial=s['initial'] if s['initial'] is not None else _quantize(I),rows=[_quantize(r) for r in R.reshape(len(A)*n,len(O)*n)])


def fit_pomdp(n_states,actions,observations,episodes,*,initial=None,alpha='1/20',queries=None,splits=128,tol='1/1000000',restarts=4,em_steps=40,seed=2026,candidates=None):
    """Global likelihood interval, sequential confidence cover and predictions.
    `splits` is a hard refinement budget; no global optimality is assumed from EM.
    """
    s=prepare(n_states,actions,observations,episodes,initial,alpha,queries,splits,tol)
    need(type(restarts)is int and 0<=restarts<=32 and type(em_steps)is int and 0<=em_steps<=500 and type(seed)is int,'EM settings')
    n,A,O=s['n_states'],s['actions'],s['observations'];base=uniform(n,A,O,s['initial']);best=base;D=likelihood(best,s['episodes'])[0]
    def consider(m):
        nonlocal best,D
        m=validate_candidate(s,m);v=likelihood(m,s['episodes'])[0]
        if v>D:best,D=m,v
    for m in (candidates or []):consider(m)
    rng=Random(seed)
    def randrow(k):
        w=[rng.randint(1,1000) for _ in range(k)];return [Q(x,sum(w)) for x in w]
    if n==1:
        counts=[[0]*len(O) for a in A]
        for ep in s['episodes']:
            for a,o in ep:counts[A.index(a)][O.index(o)]+=1
        consider(base|dict(rows=[[Q(x,sum(r)) for x in r] if sum(r) else base['rows'][i] for i,r in enumerate(counts)]))
    else:
        for j in range(restarts):
            m=base if j==0 else base|dict(initial=s['initial'] or randrow(n),rows=[randrow(n*len(O)) for _ in range(len(A)*n)])
            consider(_em(s,m,em_steps))
    # Every leaf retained for confidence even when its likelihood is below incumbent.
    B=tighten(root(s));leaves={1:(B,*interval_likelihood(s,B))};history=[]
    for _ in range(splits):
        # Upper-first when optimizing, widest confidence box once gap is small.
        U=max(z[1][1] for z in leaves.values());opt=U-D>s['tol']
        eligible=[]
        for i,(b,(l,u),p) in leaves.items():
            if not opt and not confidence(s,p):continue
            width,r,j=max((v-a,r,j) for r,(lo,hi) in enumerate(b) for j,(a,v) in enumerate(zip(lo,hi)))
            if width:eligible.append(((u if opt else width,width,-i),i,r,j))
        if not eligible:break
        _,i,r,j=max(eligible);b=leaves.pop(i)[0];history.append([i,r,j])
        for k,child in enumerate(split(b,r,j)):
            if child is not None:
                leaves[2*i+k]=(child,*interval_likelihood(s,child));consider(point(s,child))
    # independent contract reconstructs full coverage, not the proposed search priorities
    summary=evaluate_fit(s,best,history)
    return dict(kind='fit_pomdp',spec=s,candidate=best,splits=history,summary=summary)


def pomdp_model_analysis(models,target=None):
    models=[model(m) for m in models];return dict(kind='pomdp_model_analysis',models=models,target=target,summary=analyze_models(models,target))


def pomdp_order_scan(state_counts,actions,observations,episodes,*,alpha='1/20',queries=None,splits=64,restarts=2,em_steps=30):
    """Finite union of unrestricted state-count classes (unknown initial law)."""
    need(isinstance(state_counts,list) and 1<=len(state_counts)<=8 and len(set(state_counts))==len(state_counts),'state count catalog')
    jobs=[fit_pomdp(n,actions,observations,episodes,alpha=alpha,queries=queries,splits=splits,restarts=restarts,em_steps=em_steps) for n in state_counts]
    from .pomdp_contract import evaluate_orders
    return dict(kind='pomdp_order_scan',fits=jobs,summary=evaluate_orders(jobs))


def as_active_model(m,costs=None):
    """Convert a fitted model to the existing active-learning catalog contract.
    This is a candidate only, not a confidence-set replacement.
    """
    from .pomdp_contract import matrix
    m=model(m);costs={} if costs is None else costs
    return {a:dict(cost=costs.get(a,0),outcomes={o:matrix(m,a,o) for o in m['observations']}) for a in m['actions']}


def pomdp_recovery(fit,witnesses=None):
    """Minimax radius for conditional predictive and posterior probabilities.
    Candidate posteriors are compared in a common hidden-state labeling.
    """
    from .pomdp_contract import verify_pomdp_fit,witness_values,evaluate_recovery
    verify_pomdp_fit(fit);s=prepare(**fit['spec']);W=[]
    if witnesses is not None:
        W=[validate_candidate(s,m) for m in witnesses]
    else:
        # Replay the cover, retain extreme witnessed probabilities, not every cell.
        leaves={1:tighten(root(s))}
        for i,r,j in fit['splits']:
            b=leaves.pop(i)
            for k,child in enumerate(split(b,r,j)):
                if child is not None:leaves[2*i+k]=child
        candidates=[fit['candidate']]+[point(s,b) for b in leaves.values()]
        # Add pure row corners only for small models (including full range with no data).
        n=s['n_states'];A=s['actions'];O=s['observations']
        if n*len(A)<=4 and n*len(O)<=4:
            for o in range(len(O)):
                for x in range(n):
                    I=s['initial'] if s['initial'] is not None else [Q(int(y==x)) for y in range(n)]
                    candidates.append(dict(n_states=n,actions=A,observations=O,initial=I,rows=[[Q(int(j==o*n+x)) for j in range(n*len(O))] for _ in range(n*len(A))]))
        extrema={}
        for m in candidates:
            try:v,p=witness_values(s,m)
            except ValueError:continue
            for j,z in enumerate(v+p):
                for sign in (1,-1):
                    k=(j,sign)
                    if k not in extrema or sign*z>extrema[k][0]:extrema[k]=(sign*z,m)
        from .protocol import canonical
        seen=set()
        for z,m in extrema.values():
            k=canonical(m)
            if k not in seen:seen.add(k);W.append(m)
    return dict(kind='pomdp_recovery',fit=fit,witnesses=W,summary=evaluate_recovery(fit,W))
