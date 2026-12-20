"""Nonstationary finite POMDP estimation; EM is a proposal, not a certificate."""
from fractions import Fraction as Q
from random import Random
from .protocol import need
from .pomdp import _quantize
from .temporal_pomdp_contract import (prepare,dimensions,rid,drift,validate,root,tighten,split,constrain,possible,point,likelihood,interval_likelihood,confident,reference_prefix,evaluate,counts,recovery,partitions,union_summary,equivalence,order_summary,bernoulli_rate)

def _em(s,m,steps):
    import numpy as np
    n,A,B,K=dimensions(s);I=np.array(m['initial'],float);R=np.array(m['rows'],float).reshape(K,A,n,B,n)
    E=[[(s['blocks'][t+j],s['actions'].index(a),s['observations'].index(o)) for j,(a,o) in enumerate(e)] for t,e in zip(s['starts'],s['episodes']) if e]
    for _ in range(steps):
        C=np.zeros_like(R);ic=np.zeros(n);valid=True
        for ep in E:
            F=[I];sc=[]
            for k,a,o in ep:
                v=F[-1]@R[k,a,:,o,:];z=v.sum()
                if z<=0:valid=False;break
                F.append(v/z);sc.append(z)
            if not valid:break
            b=np.ones(n)
            for t in range(len(ep)-1,-1,-1):
                k,a,o=ep[t];M=R[k,a,:,o,:];C[k,a,:,o,:]+=F[t][:,None]*M*b[None,:]/sc[t];b=M@b/sc[t]
            ic+=I*b
        if not valid:break
        if s['initial'] is None and ic.sum()>0:I=ic/ic.sum()
        for k in range(K):
            for a in range(A):
                for x in range(n):
                    z=C[k,a,x].sum()
                    if z>0:R[k,a,x]=C[k,a,x]/z
    return dict(initial=s['initial'] if s['initial'] is not None else _quantize(I),rows=[_quantize(r) for r in R.reshape(K*A*n,B*n)])

def fit_temporal_pomdp(n_states,actions,observations,horizon,episodes,*,starts=None,initial=None,blocks=None,variation=None,alpha='1/20',queries=None,splits=64,tol='1/1000000',restarts=3,em_steps=40,seed=2026,candidates=None):
    s=prepare(n_states,actions,observations,horizon,episodes,starts=starts,initial=initial,blocks=blocks,variation=variation,alpha=alpha,queries=queries,splits=splits,tol=tol)
    need(type(restarts)is int and 0<=restarts<=32 and type(em_steps)is int and 0<=em_steps<=500 and type(seed)is int,'EM settings')
    n,A,B,K=dimensions(s);base=point(s,root(s));best=base;D=likelihood(s,base)[0];rng=Random(seed)
    def consider(m,project=False):
        nonlocal best,D
        if project and s['variation'] is not None:
            v=drift(s,m['rows'])
            if v>s['variation']:
                # Mix with a stationary anchor. Convexity and homogeneity of TV yield exact feasibility.
                k=s['variation']/v;m=dict(initial=m['initial'],rows=[[k*x+(1-k)*y for x,y in zip(r,u)] for r,u in zip(m['rows'],base['rows'])])
        m=validate(s,m);v=likelihood(s,m)[0]
        if v>D:best,D=m,v
    for m in candidates or []:consider(m)
    if n==1:
        cc=counts(s)
        if s['variation']==0:cc=[[sum(cc[k*A+a][j] for k in range(K)) for j in range(B)] for a in range(A)]*K
        consider(dict(initial=[Q(1)],rows=[[Q(c,sum(row)) for c in row] if sum(row) else base['rows'][i] for i,row in enumerate(cc)]),True)
    else:
        def randomrow(k):
            v=[rng.randint(1,1000) for _ in range(k)];return [Q(x,sum(v)) for x in v]
        for j in range(restarts):
            m=base if j==0 else dict(initial=s['initial'] or randomrow(n),rows=[randomrow(n*B) for _ in range(K*A*n)])
            consider(_em(s,m,em_steps),True)
    # Full tree retained even when likelihood is inferior: confidence is not an MLE region.
    b=tighten(root(s));leaves={1:(b,*interval_likelihood(s,b))};history=[];refs=reference_prefix(s)
    for _ in range(splits):
        opt=max(z[1] for z in leaves.values())-D>s['tol'];eligible=[]
        for i,(b,u,p) in leaves.items():
            if not opt and not confident(s,p,refs):continue
            width,r,j=max((v-a,r,j) for r,(lo,hi) in enumerate(b) for j,(a,v) in enumerate(zip(lo,hi)))
            if width:eligible.append(((u if opt else width,width,-i),i,r,j))
        if not eligible:break
        _,i,r,j=max(eligible);b=leaves.pop(i)[0];history.append([i,r,j])
        for k,child in enumerate(split(b,r,j)):
            child=constrain(s,child)
            if child is not None:
                leaves[2*i+k]=(child,*interval_likelihood(s,child));consider(point(s,child),True)
    return dict(kind='fit_temporal_pomdp',spec=s,candidate=best,splits=history,summary=evaluate(s,best,history))

def temporal_pomdp_switch_scan(n_states,actions,observations,horizon,episodes,max_switches,**kwargs):
    need('blocks' not in kwargs and 'candidates' not in kwargs,'scan defines its own blocks')
    P=partitions(horizon,max_switches)
    fits=[fit_temporal_pomdp(n_states,actions,observations,horizon,episodes,blocks=p,**kwargs) for p in P]
    return dict(kind='temporal_pomdp_switch_scan',fits=fits,max_switches=max_switches,summary=union_summary(fits,max_switches))

def temporal_pomdp_recovery(fit,witnesses=None):
    witnesses=([fit['candidate']] if fit['summary']['candidate_in_confidence'] else []) if witnesses is None else witnesses
    return dict(kind='temporal_pomdp_recovery',fit=fit,witnesses=witnesses,summary=recovery(fit,witnesses))

def temporal_pomdp_equivalence(n_states,actions,observations,horizon,models,**kwargs):
    s=prepare(n_states,actions,observations,horizon,[],**kwargs);need(len(models)==2,'two models');M=[validate(s,m) for m in models]
    return dict(kind='temporal_pomdp_equivalence',spec=s,models=M,summary=equivalence(s,*M))


def temporal_pomdp_order_scan(state_counts,actions,observations,horizon,episodes,**kwargs):
    need(isinstance(state_counts,list) and 1<=len(state_counts)<=8 and len(set(state_counts))==len(state_counts) and 'initial' not in kwargs and 'candidates' not in kwargs,'order scan settings')
    fits=[fit_temporal_pomdp(n,actions,observations,horizon,episodes,**kwargs) for n in state_counts]
    return dict(kind='temporal_pomdp_order_scan',fits=fits,summary=order_summary(fits))

def temporal_bernoulli_rate(counts):
    return dict(kind='temporal_bernoulli_rate',counts=counts,summary=bernoulli_rate(counts))
