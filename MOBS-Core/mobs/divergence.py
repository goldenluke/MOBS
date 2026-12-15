"""Proposals for robust finite policies with W1 and KL row balls."""
from fractions import Fraction as Q
from itertools import combinations
from .divergence_contract import prepare_divergence,kl_bounds,kl_affine,upper, evaluate_policy,witness
from .conditional_contract import master,MAX_MODELS,MAX_AGG_STATES
from .expected import propose
from .verify_expected import dot
from .protocol import canonical,need
from .profile_contract import subsets,key


def breakpoints(lines):
    return {Q(0)}|{(a-b)/(d-c) for (a,c),(b,d) in combinations(lines,2) if c!=d and (a-b)/(d-c)>=0}


def wasserstein(p,v,r,C):
    candidates={Q(0)}
    for c in C:candidates |= breakpoints(list(zip(v,[-z for z in c])))
    def dual(t):return t*r+sum(x*max(y-t*d for y,d in zip(v,c)) for x,c in zip(p,C))
    t=min(candidates,key=lambda t:(dual(t),t));m=len(p)
    lo=[];hi=[]
    for c in C:
        score=[y-t*d for y,d in zip(v,c)];idx=[j for j in range(m) if score[j]==max(score)];lo.append(min(idx,key=lambda j:(c[j],j)));hi.append(max(idx,key=lambda j:(c[j],j)))
    a=sum(p[i]*C[i][j] for i,j in enumerate(lo));b=sum(p[i]*C[i][j] for i,j in enumerate(hi));need(a<=r and (t==0 or b>=r),'transport breakpoint')
    w=min(Q(1),(r-a)/(b-a)) if t and b>a else Q(0)
    T=[[p[i]*((1-w)*int(j==lo[i])+w*int(j==hi[i])) for j in range(m)] for i in range(m)];q=[sum(z[j] for z in T) for j in range(m)]
    cert=dict(q=q,transport=T,multiplier=t);need(dot(q,v)==upper('wasserstein',p,v,r,cert,C),'W1 duality');return cert


def kl_proposal(kind,p,v,r):
    # Floating optimizer proposes an anchor; exact inequalities are the authority.
    import numpy as np
    from scipy.optimize import minimize
    m=len(p);ix=[i for i,x in enumerate(p) if x] if kind=='kl_forward' else list(range(m));P=np.array([float(p[i]) for i in ix]);V=np.array([float(v[i]) for i in ix]);support=P>0
    if r==0 or max(V)==min(V):return dict(q=list(p),anchor=list(p),multiplier=Q(0))
    V=(V-min(V))/(max(V)-min(V));tiny=1e-12
    def divergence(z):
        if kind=='kl_forward':return float(np.sum(z*np.log(np.maximum(z,tiny)/P)))
        return float(np.sum(P[support]*np.log(P[support]/np.maximum(z[support],tiny))))
    def grad(z):
        if kind=='kl_forward':return np.log(np.maximum(z,tiny)/P)+1
        out=np.zeros(len(P));out[support]=-P[support]/np.maximum(z[support],tiny);return out
    sol=minimize(lambda z:-np.dot(V,z),P,jac=lambda z:-V,method='SLSQP',bounds=[(tiny if s else 0,1) for s in support],constraints=[{'type':'eq','fun':lambda z:np.sum(z)-1,'jac':lambda z:np.ones(len(P))},{'type':'ineq','fun':lambda z:float(r)-divergence(z),'jac':lambda z:-grad(z)}],options={'ftol':1e-11,'maxiter':200})
    anchors=[list(p)];z=[Q(0)]*m
    for i,x in zip(ix,sol.x if np.all(np.isfinite(sol.x)) else P):z[i]=Q(max(1 if p[i] else 0,round(float(x)*10**8)),10**8)
    if sum(z):anchors.append([x/sum(z) for x in z])
    def valid(z):
        b=kl_bounds(z,p) if kind=='kl_forward' else kl_bounds(p,z)
        return b is not None and b[1]<=r
    best=None
    for u in anchors:
        # shrink toward nominal until membership is proved, not merely numerical.
        if valid(u):q=u
        else:
            lo=Q(0);hi=Q(1)
            for _ in range(26):
                mid=(lo+hi)/2;z=[(1-mid)*x+mid*y for x,y in zip(p,u)]
                if valid(z):lo=mid
                else:hi=mid
            q=[(1-lo)*x+lo*y for x,y in zip(p,u)]
        ids,a,b=kl_affine(kind,p,u);lines=[(v[i],-z) for i,z in zip(ids,a)];t=min(breakpoints(lines),key=lambda t:(t*(r-b)+max(x+t*y for x,y in lines),t));cert=dict(q=q,anchor=u,multiplier=t)
        U=upper(kind,p,v,r,cert);score=(U,-dot(q,v))
        if best is None or score<best[0]:best=(score,cert)
    # Preserve the strongest feasible witness, independently of the best upper tangent.
    if valid(anchors[-1]) and dot(anchors[-1],v)>dot(best[1]['q'],v):best[1]['q']=anchors[-1]
    return best[1]


def oracle(kind,p,v,r,C):
    if kind=='wasserstein':return wasserstein(p,v,r,C)
    return kl_proposal(kind,p,v,r)


def solve(spec,ts,a,J):
    if ts[0] is None:return dict(nominal=None,witnesses=[],master=None,policy=None,proofs=None)
    W=[ts[0]];proofs=[];nom=propose({},master(spec,W,a,J))['certificate'];m=nom;best=None;bestU=None;bestProof=None
    for k in range(spec['rounds']):
        m=nom if len(W)==1 else propose({},master(spec,W,a,J))['certificate']
        if m['mode']=='infeasible':best=None;bestProof=None;break
        p=m['policy']
        if p is None:break
        R,rp=evaluate_policy(spec,ts,a,p,J,'risk',oracle=oracle);C,cp=evaluate_policy(spec,ts,a,p,J,'cost',oracle=oracle);B=spec['expected_budget']
        if B is None or all(c<=B[i] for i,c in zip(J,C)):
            if bestU is None or max(R)<bestU:best=p;bestU=max(R);bestProof=[rp,cp]
        if bestU is not None and bestU-m['evaluation']['bounds'][0]<=spec['tol']:break
        if k==spec['rounds']-1:break
        seen={canonical(t) for t in W};extra=[];new=[]
        for pr in ([rp,cp] if B is not None else [rp]):
            t=witness(spec,ts,pr);s=canonical(t)
            if s not in seen:seen.add(s);extra.append(t);new.append(pr)
        if not extra or len(W)+len(extra)>min(MAX_MODELS,MAX_AGG_STATES//len(spec['g'])):break
        try:master(spec,W+extra,a,J)
        except ValueError:break
        W+=extra;proofs+=new
    return dict(nominal=nom,witnesses=proofs,master=m,policy=best,proofs=bestProof)


def divergence_robust(trees,g,s=None,**kw):
    from .verify_divergence import summarize
    spec,ts,a=prepare_divergence(trees,g,s,**kw);n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))]
    out=dict(kind='divergence_robust',model=spec,decoders=a,subproblems={key(J):solve(spec,ts,a,J) for J in Js});out['summary']=summarize(out);return out
