"""Exchange of persistent parameter witnesses and rational global polynomial bounds."""
from fractions import Fraction as Q
from .nonrectangular_contract import prepare_segment,mix,assess
from .conditional_contract import master,MAX_MODELS,MAX_AGG_STATES
from .expected import propose
from .profile_contract import subsets,key
from .verify_nonrectangular import summarize


def solve(spec,ts,a,J):
    if ts[0] is None:return dict(endpoints=None,parameters=[],master=None,policy=None)
    T=[Q(0),Q(1)];ep=propose({},master(spec,ts,a,J))['certificate'];m=ep;best=None;bestU=None
    for k in range(spec['rounds']):
        m=ep if len(T)==2 else propose({},master(spec,[mix(ts,t) for t in T],a,J))['certificate'];v=m['evaluation']
        if v['status']=='infeasible':best=None;break
        p=m['policy'];extra=[]
        if p is not None:
            R,C=assess(spec,ts,a,p,J);B=spec['expected_budget'];U=max(z['upper'] for z in R)
            if B is None or all(z['upper']<=B[i] for i,z in zip(J,C)):
                if bestU is None or U<bestU:best,bestU=p,U
            extra=[z['theta'] for z in R]+([z['theta'] for z in C] if B is not None else [])
        if bestU is not None and v['bounds'][0]==bestU:break
        if k==spec['rounds']-1:break
        new=list(dict.fromkeys(t for t in extra if t not in T))
        if not new or len(T)+len(new)>min(MAX_MODELS,MAX_AGG_STATES//len(spec['g'])):break
        try:master(spec,[mix(ts,t) for t in T+new],a,J)
        except ValueError:break
        T+=new
    return dict(endpoints=ep,parameters=T,master=m,policy=best)


def nonrectangular_robust(trees,g,s=None,**kwargs):
    spec,ts,a=prepare_segment(trees,g,s,**kwargs);n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))]
    out=dict(kind='nonrectangular_robust',model=spec,decoders=a,subproblems={key(J):solve(spec,ts,a,J) for J in Js});out['summary']=summarize(out);return out
