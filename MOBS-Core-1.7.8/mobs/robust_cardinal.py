"""Generate robust cardinal certificates, optionally without full enumeration."""
from fractions import Fraction as Q
from .protocol import need
from .profile_contract import key
from .verify_robust_cardinal import setup,selected,capacities,summarize,explicit_enabled

def pack(cap,n,d):
    """LP proposal; rational repair by a common downward scaling, independently checked."""
    import numpy as np
    from scipy.optimize import linprog
    T=[m for m in cap if m.bit_count()<=d and cap[m]>0]
    if not T:return {}
    A=np.array([[int(t&m==t) for t in T] for m in cap]);b=np.array([float(v) for v in cap.values()]);c=-np.array([1+1e-4*(n-t.bit_count()) for t in T])
    res=linprog(c,A_ub=A,b_ub=b,bounds=(0,None),method='highs',options={'time_limit':60.})
    if not res.success:return {}
    w={t:Q(max(0,float(v))).limit_denominator(10**10) for t,v in zip(T,res.x) if v>0}
    for m,b in cap.items():
        if b==0:w={t:v for t,v in w.items() if t&m!=t}
    factor=min([Q(1)]+[b/s for m,b in cap.items() if (s:=sum(v for t,v in w.items() if t&m==t))>0]);return {str(t):v*factor for t,v in w.items() if v*factor>0}

def robust_cardinal_law(model):
    from .conditional import conditional_robust
    from .nonrectangular import nonrectangular_robust
    from .multidimensional import multidimensional_robust
    from .divergence import divergence_robust
    kind=model['kind'];job={'conditional_robust':conditional_robust,'nonrectangular_robust':nonrectangular_robust,'divergence_robust':divergence_robust,'multidimensional_robust':multidimensional_robust}[kind](**{k:v for k,v in model.items() if k!='kind'});report=job['summary']
    spec,ts,a,n,q,r=setup(job);W={}
    if explicit_enabled(ts,a,n,q):
        for J in selected(job,report,n):
            cap,lam,offset,gross,_=capacities(job,spec,ts,a,J);W[key(J)]=pack(cap,len(J),q*(r+1))
    o=dict(kind='robust_cardinal_law',robust=job,packings=W);o['summary']=summarize(o);return o
