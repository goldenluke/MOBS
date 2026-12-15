"""Robust conditional kernels via exact adversarial separation and finite LP masters."""
from .conditional_contract import prepare,master,MAX_MODELS,MAX_AGG_STATES
from .verify_conditional import robust_values,summarize
from .expected import propose
from .profile_contract import subsets,key
from .protocol import canonical


def solve(spec,ts,a,J):
    if ts[0] is None:return dict(nominal=None,witnesses=[],master=None,policy=None)
    W=list({canonical(t):t for t in ts}.values());nom=propose({},master(spec,[ts[0]],a,J))['certificate'];best=None;bestU=None
    # Nominal policy is an admissible candidate only after robust evaluation.
    def assess(p):
        nonlocal best,bestU
        if p is None:return []
        R,C,ws=robust_values(spec,ts,a,p,J);B=spec['expected_budget']
        if B is None or all(c<=B[i] for i,c in zip(J,C)):
            if bestU is None or max(R)<bestU:bestU=max(R);best=p
        return ws if B is not None else ws[:1]
    assess(nom['policy']);m=None
    for k in range(spec['rounds']):
        m=nom if len(W)==1 else propose({},master(spec,W,a,J))['certificate'];v=m['evaluation']
        if v['status']=='infeasible':best=None;break
        candidates=assess(m['policy'])
        if bestU is not None and v['bounds'][0]==bestU:break
        if spec['ambiguity']=='fixed' or k==spec['rounds']-1:break
        keys={canonical(t) for t in W};extra=[]
        for t in candidates:
            s=canonical(t)
            if s not in keys:extra.append(t);keys.add(s)
        if not extra or len(W)+len(extra)>min(MAX_MODELS,MAX_AGG_STATES//len(spec['g'])):break
        # Do not expand past the documented resource limit. Last solved master is retained.
        try:master(spec,W+extra,a,J)
        except ValueError:break
        W+=extra
    return dict(nominal=nom,witnesses=W,master=m,policy=best)


def conditional_robust(trees,g,s=None,**kwargs):
    spec,ts,a=prepare(trees,g,s,**kwargs);n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))]
    out=dict(kind='conditional_robust',model=spec,decoders=a,subproblems={key(J):solve(spec,ts,a,J) for J in Js});out['summary']=summarize(out);return out
