"""Numerical proposals plus exact rational lower and upper certificates for smooth losses."""
from fractions import Fraction as Q
from itertools import product
from .smooth_contract import prepare_smooth,continuous_dual,weighted,tangent,mean_evaluate,enriched_menu,MAX_GRID,MAX_EXTRA
from .vector_adaptive_contract import intersection
from .profile_contract import subsets,key
from .divergence_contract import KINDS


def anchor(spec,w,grid):
    # A grid minimizer is always a valid anchor, even if optimization fails.
    best=min(grid,key=lambda a:weighted(spec,w,a)[0]);score=tangent(spec,w,best)
    f0,d0=weighted(spec,w,best)
    if score==f0:return best
    box=spec['box'];r=len(box)
    # Exact quadratic active-set candidate, including singular PSD and box boundaries.
    if all(t['kind'] in ('power','bregman_power') and t['power']==2 for row in spec['terms'] for t in row):
        zero=[Q(0)]*r;_,b=weighted(spec,w,zero);H=[]
        for j in range(r):
            a=zero.copy();a[j]=Q(1);_,d=weighted(spec,w,a);H.append([x-y for x,y in zip(d,b)])
        for status in product((0,-1,1),repeat=r):
            F=[j for j in range(r) if not status[j]];a=[box[j][0 if status[j]<0 else 1] if status[j] else Q(0) for j in range(r)]
            z=intersection([([H[k][j] for k in F],-b[j]-sum(H[k][j]*a[k] for k in range(r) if status[k])) for j in F],len(F)) if F else ()
            if z is None:continue
            for j,x in zip(F,z):a[j]=x
            if not all(l<=x<=h for x,(l,h) in zip(a,box)):continue
            f,_=weighted(spec,w,a);v=tangent(spec,w,a)
            if v==f:return a
            if v>score:best,score=a,v
    # General convex C1 proposal; optimizer's success flag is never a certificate.
    else:
        import numpy as np
        from scipy.optimize import minimize
        def fg(a):
            f,d=weighted(spec,w,[Q(float(x)) for x in a]);return float(f),np.array(list(map(float,d)))
        try:
            res=minimize(fg,list(map(float,best)),jac=True,bounds=[tuple(map(float,z)) for z in box],method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-12,'maxiter':100})
            if np.all(np.isfinite(res.x)):
                a=[min(h,max(l,Q(float(z)).limit_denominator(10**7))) for z,(l,h) in zip(res.x,box)]
                if tangent(spec,w,a)>score:best=a
        except (ValueError,OverflowError,FloatingPointError):pass
    return best


def smooth_robust(trees,g,s=None,**kwargs):
    from .conditional import solve as conditional
    from .nonrectangular import solve as segment
    from .multidimensional import solve as multidimensional
    from .divergence import solve as divergence,oracle
    from .verify_smooth import summarize,pass_report
    spec,base,ts,grid,L,errors=prepare_smooth(trees,g,s,**kwargs);n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];kind=spec['ambiguity'];solve=multidimensional if kind=='multidimensional' else segment if kind=='segment' else divergence if kind in KINDS else conditional
    subs={}
    for J in Js:
        extras=[];passes=[];bestD=Q(0);bestU=None
        for step in range(spec['refinement_rounds']):
            b,menu=enriched_menu(spec,base,ts,grid,extras);c=solve(b,ts,menu,J);a=None
            if c['master'] is not None and c['master']['mode']!='infeasible':_,_,a=continuous_dual(spec,b,ts,menu,J,c,proposer=anchor)
            proofs=None;means=[]
            if c['policy'] is not None:
                _,_,means,proofs=mean_evaluate(spec,b,ts,menu,J,c,oracle=oracle if kind in KINDS else None)
            record=dict(extra_actions=extras.copy(),discrete=c,anchors=a,mean_proofs=proofs);passes.append(record)
            result=pass_report(spec,base,ts,grid,max(errors),J,record)
            if result['status']=='infeasible':break
            D,U=result['bounds'];bestD=max(bestD,D);bestU=U if bestU is None else bestU if U is None else min(bestU,U)
            if bestU is not None and bestU-bestD<=spec['tol']:break
            if step+1==spec['refinement_rounds']:break
            seen=set(menu);new=[]
            for x in (a or [])+means:
                if x is not None and tuple(x) not in seen:
                    new.append(tuple(x));seen.add(tuple(x))
            extra_limit=min(MAX_EXTRA,MAX_GRID-len(grid))-len(extras)
            if not new or extra_limit<=0:break
            extra=extras+new[:extra_limit]
            try:enriched_menu(spec,base,ts,grid,extra)
            except ValueError:break
            extras=extra
        subs[key(J)]=passes
    out=dict(kind='smooth_robust',model=spec,subproblems=subs);out['summary']=summarize(out);return out
