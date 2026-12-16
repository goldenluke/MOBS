"""Euclidean robust recovery: numerical proposals, rational proof verification."""
from fractions import Fraction as Q
from .l2_contract import prepare_l2,menu_for,dual,mean_evaluate,algebraic_propose,sqrt_bounds,loss_bounds,sq,MAX_EXTRA,MAX_GRID,support_lower
from .profile_contract import subsets,key
from .divergence_contract import KINDS


def safe_unit(z,digits):
    h=sqrt_bounds(sq(z),digits)[1]
    return [v/h for v in z] if h else [Q(0)]*len(z)


def directions(spec,w,a):
    n=len(spec['g']);r=len(a);mass=[sum(w[x::n])/spec['s'][x] for x in range(n)];U=[safe_unit([v-b for v,b in zip(a,g)],spec['digits']) for g in spec['g']];zero=[x for x,g in enumerate(spec['g']) if list(a)==g and mass[x]>0];total=sum(mass[x] for x in zero)
    if total:
        z=[-sum(mass[x]*U[x][j] for x in range(n))/total for j in range(r)];v=z if sq(z)<=1 else safe_unit(z,spec['digits'])
        for x in zero:U[x]=v.copy()
    return U


def anchor(spec,w,grid):
    import numpy as np
    from scipy.optimize import minimize
    n=len(spec['g']);r=len(spec['box']);mass=[sum(w[x::n])/spec['s'][x] for x in range(n)]
    points=list(grid)+[tuple(min(h,max(l,v)) for v,(l,h) in zip(g,spec['box'])) for g in spec['g']]
    def val(a):return sum(sum(w[x::n])*loss_bounds(spec,x,a)[1] for x in range(n))
    best=min(points,key=val);cand=[best]+points[-n:]
    if sum(mass):
        g=np.array(spec['g'],float);weights=np.array(mass,float);weights/=sum(weights)
        def fun(a):return float(weights@np.linalg.norm(a-g,axis=1))
        def grad(a):
            z=a-g;norm=np.linalg.norm(z,axis=1);return (weights[:,None]*z/np.maximum(norm[:,None],1e-15)).sum(axis=0)
        try:
            res=minimize(fun,np.array(best,float),jac=grad,method='L-BFGS-B',bounds=[tuple(map(float,b)) for b in spec['box']],options={'ftol':1e-15,'gtol':1e-12,'maxiter':200})
            if np.all(np.isfinite(res.x)):cand.append([min(h,max(l,Q(float(x)).limit_denominator(10**8))) for x,(l,h) in zip(res.x,spec['box'])])
        except (ValueError,OverflowError,FloatingPointError):pass
    # A separate convex conic dual proposal optimizes unit-ball support vectors.
    # Verification only uses their rational norms and affine lower bounds.
    options=[dict(action=list(a),directions=directions(spec,w,a)) for a in cand]
    result=max(options,key=lambda v:support_lower(spec,w,v['directions']))
    if sum(mass):
        a=min(cand,key=val);u=np.array(result['directions'],float);g=np.array(spec['g'],float);weights=np.array(mass,float);weights/=sum(weights);lo=np.array([b[0] for b in spec['box']],float);hi=np.array([b[1] for b in spec['box']],float)
        # z_j <= l_j sum w*u_j and z_j <= h_j sum w*u_j. Maximize sum z - weighted target inner product.
        v=(weights[:,None]*u).sum(axis=0);start=np.r_[u.ravel(),np.minimum(lo*v,hi*v)]
        def obj(y):return float(np.sum(weights[:,None]*y[:n*r].reshape(n,r)*g)-np.sum(y[n*r:]))
        def cons(y):
            u=y[:n*r].reshape(n,r);v=(weights[:,None]*u).sum(axis=0);return np.r_[1-(u*u).sum(axis=1),lo*v-y[n*r:],hi*v-y[n*r:]]
        try:
            res=minimize(obj,start,method='SLSQP',constraints=[{'type':'ineq','fun':cons}],options={'ftol':1e-12,'maxiter':150})
            if np.all(np.isfinite(res.x)):
                U=[[Q(float(v)).limit_denominator(10**8) for v in row] for row in res.x[:n*r].reshape(n,r)];U=[safe_unit(u,spec['digits']) if sq(u)>1 else u for u in U];z=dict(action=list(a),directions=U)
                if support_lower(spec,w,U)>support_lower(spec,w,result['directions']):result=z
        except (ValueError,OverflowError,FloatingPointError):pass
    return result


def l2_robust(trees,g,s=None,**kwargs):
    from .conditional import solve as conditional
    from .nonrectangular import solve as segment
    from .multidimensional import solve as multidimensional
    from .divergence import solve as divergence,oracle
    from .verify_l2 import summarize,pass_report
    spec,base,ts,grid,err=prepare_l2(trees,g,s,**kwargs);n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];kind=spec['ambiguity'];solve=multidimensional if kind=='multidimensional' else segment if kind=='segment' else divergence if kind in KINDS else conditional
    subs={}
    for J in Js:
        alg=algebraic_propose(spec,ts,J)
        if alg is not None:subs[key(J)]=dict(algebraic=alg,passes=[]);continue
        extras=[];passes=[];bestD=Q(0);bestU=None
        for step in range(spec['refinement_rounds']):
            b,menu=menu_for(spec,base,ts,grid,extras);c=solve(b,ts,menu,J);proof=None
            if c['master'] is not None and c['master']['mode']!='infeasible':_,_,proof=dual(spec,b,ts,menu,J,c,proposer=anchor)
            proofs=None;means=[]
            if c['policy'] is not None:_,_,means,proofs=mean_evaluate(spec,b,ts,menu,J,c,oracle=oracle if kind in KINDS else None)
            record=dict(extra_actions=extras.copy(),discrete=c,dual=proof,mean_proofs=proofs);passes.append(record);res=pass_report(spec,base,ts,grid,err,J,record)
            if res['status']=='infeasible':break
            D,U=res['bounds'];bestD=max(bestD,D);bestU=U if bestU is None else bestU if U is None else min(bestU,U)
            if bestU is not None and bestU-bestD<=spec['tol']:break
            if step+1==spec['refinement_rounds']:break
            seen=set(menu);new=[]
            for a in [z['action'] for z in (proof or []) if z is not None]+means:
                if a is not None and tuple(a) not in seen:new.append(tuple(a));seen.add(tuple(a))
            limit=min(MAX_EXTRA,MAX_GRID-len(grid))-len(extras)
            if not new or limit<=0:break
            extra=extras+new[:limit]
            try:menu_for(spec,base,ts,grid,extra)
            except ValueError:break
            extras=extra
        subs[key(J)]=dict(algebraic=None,passes=passes)
    o=dict(kind='l2_robust',model=spec,subproblems=subs);o['summary']=summarize(o);return o
