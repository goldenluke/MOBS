"""Constraint and decoder generation for continuous persistent hidden kernels."""
from fractions import Fraction as Q
from .continuous_exploration_contract import (normalize,tree,grid_menu,terminal,bayes_lower,assess,summary,evaluate)
from .protocol import need


def finite_master(spec,data,nodes,points,menu):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    from .expected import exact_active
    E=[{} for _ in nodes];R=[{} for _ in points];C=[{} for _ in points];maps=[];size=0;den=[evaluate(data['den'],x) for x in points];targets=sorted(set(spec['g'])) if spec['recovery_weight'] else [spec['g'][0]]
    need(sum(len(menu)*len(targets) if c.get('stop') else 1 for n in nodes for c in n['choices'])*len(points)<=1000000,'exploration LP cell limit')
    for i,n in enumerate(nodes):
        m=[evaluate(n['mass'],x)/v for x,v in zip(points,den)];state=[[evaluate(w,x)/v for w in n['w']] for x,v in zip(points,den)];rows=[]
        for j,ch in enumerate(n['choices']):
            start=size
            if ch.get('stop'):
                for a in menu:
                    for b in targets:
                        for k,x in enumerate(points):
                            r=m[k]*sum(v*(z-t)**2 for v,z,t in zip(spec['parameter_weights'],a,x))+spec['recovery_weight']*sum(w*abs(b-g)/s for w,g,s in zip(state[k],spec['g'],spec['s']))
                            if r:R[k][size]=r
                        E[i][size]=Q(1);size+=1
            else:
                E[i][size]=Q(1)
                for k,v in enumerate(m):
                    c=v*ch['cost']
                    if c:C[k][size]=c
                    if spec['gamma']*c:R[k][size]=spec['gamma']*c
                for child in ch['children']:E[child][size]=Q(-1)
                size+=1
            rows.append((start,size))
        maps.append(rows)
    need(size<=50000,'exploration LP column limit')
    B=spec['expected_budget'];A=[r|{size:Q(-1)} for r in R]+(C if B is not None else []);rhs=[Q(0)]*len(points)+([B]*len(points) if B is not None else [])
    def sparse(rows):
        rr=[];cc=[];vv=[]
        for i,row in enumerate(rows):
            for j,v in row.items():rr.append(i);cc.append(j);vv.append(float(v))
        return coo_matrix((vv,(rr,cc)),shape=(len(rows),size+1)).tocsr()
    r=linprog([0]*size+[1],A_ub=sparse(A),b_ub=list(map(float,rhs)),A_eq=sparse(E),b_eq=[1]+[0]*(len(E)-1),bounds=[(0,1)]*size+[(0,None)],method='highs',options={'time_limit':30})
    if not r.success:return [],[]
    def decode(x):
        rows=[]
        for n,mm in zip(nodes,maps):
            p=[sum(max(Q(0),v) for v in x[a:b]) for a,b in mm];total=sum(p);est=[Q(1,2)]*len(spec['degrees']);b=targets[0]
            for j,ch in enumerate(n['choices']):
                if ch.get('stop') and p[j]:
                    lo,hi=mm[j];t=[max(Q(0),z)/p[j] for z in x[lo:hi]];est=[sum(z*a[k] for z,(a,c) in zip(t,((a,c) for a in menu for c in targets))) for k in range(len(est))];b=sum(z*c for z,(a,c) in zip(t,((a,c) for a in menu for c in targets)))
            rows.append(dict(probabilities=[v/total for v in p] if total else [Q(1)]+[Q(0)]*(len(p)-1),estimate=est,state_estimate=b))
        return rows
    policies=[];duals=[]
    for den in (10000,1000000,100000000,10000000000):
        p=[Q(max(0.,-float(v))).limit_denominator(den) for v in r.ineqlin.marginals];a=sum(p[:len(points)])
        if a:duals.append(([v/a for v in p[:len(points)]],[v/a for v in p[len(points):]] if B is not None else [Q(0)]*len(points)))
        policies.append(decode([Q(float(z)).limit_denominator(den) for z in r.x]))
    if size<=4000:
        x=exact_active(r.x,E,A,rhs,size)
        if x is not None:policies.append(decode(x))
    from .protocol import canonical
    policies=list({canonical(p):p for p in policies}.values());duals=list({canonical(p):p for p in duals}.values())
    return policies,duals


def safe_policy(spec,nodes):
    base=spec['models'][0];p=[]
    for n in nodes:
        def cost(c):
            if c.get('stop'):return Q(-1)
            if 'schedule' in c:return sum(base[a]['cost'] for a in c['schedule'])
            return c['cost']
        j=min(range(len(n['choices'])),key=lambda j:cost(n['choices'][j]));p.append(dict(probabilities=[Q(int(i==j)) for i in range(len(n['choices']))],estimate=[Q(1,2)]*len(spec['degrees']),state_estimate=spec['g'][0]))
    return p


def blend(nodes,p,q,a):
    """Mix policies via realization weights, not nodewise probabilities. Jensen at stop."""
    f=[Q(0)]*len(nodes);g=f.copy();f[0]=a;g[0]=1-a;out=[]
    for i,n in enumerate(nodes):
        A=[f[i]*z for z in p[i]['probabilities']];B=[g[i]*z for z in q[i]['probabilities']];C=[x+y for x,y in zip(A,B)];s=sum(C);est=p[i]['estimate'];b=p[i]['state_estimate']
        for j,ch in enumerate(n['choices']):
            if ch.get('stop') and C[j]:
                est=[(A[j]*x+B[j]*y)/C[j] for x,y in zip(p[i]['estimate'],q[i]['estimate'])];b=(A[j]*p[i]['state_estimate']+B[j]*q[i]['state_estimate'])/C[j]
            for k in ch['children']:f[k]=A[j];g[k]=B[j]
        out.append(dict(probabilities=[z/s for z in C] if s else p[i]['probabilities'],estimate=est,state_estimate=b))
    return out


def solve(spec,data,nodes):
    if nodes is None:return None
    T=data['seeds'][:];menu=grid_menu(spec);safe=safe_policy(spec,nodes);best=safe;R,C=assess(spec,data,nodes,safe,T);U=R['bounds'][1];safeC=C['bounds'][1];B=spec['expected_budget'];need(B is None or safeC<=B,'safe policy budget');p=[Q(1,len(T))]*len(T);u=[Q(0)]*len(T);D,means=bayes_lower(spec,data,nodes,T,p,u);oldT=T[:];iterations=0
    # Symmetric priors are candidates only, not assumptions. Preserve the best exact dual.
    from itertools import combinations
    from math import prod
    corners=[i for i,x in enumerate(T) if all(z in (0,1) for z in x)]
    candidates=[]
    if corners:
        a=[Q(int(i in corners),len(corners)) for i in range(len(T))];candidates.append(a)
        center=(Q(1,2),)*len(spec['degrees'])
        if center in T:
            b=[z/2 for z in a];b[T.index(center)]+=Q(1,2);candidates.append(b)
    for a in candidates:
        z,_=bayes_lower(spec,data,nodes,T,a,u)
        if z>D:D,p=z,a
    for it in range(spec['rounds']):
        iterations+=1;policies,duals=finite_master(spec,data,nodes,T,menu);extra=[];enrich=set()
        for a,b in duals:
            z,means=bayes_lower(spec,data,nodes,T,a,b);enrich.update(means)
            if z>D:D,p,u,oldT=z,a,b,T[:]
        for pp in policies:
            R,C=assess(spec,data,nodes,pp,T);extra.append(tuple(R['theta']));
            if B is not None:
                extra.append(tuple(C['theta']))
                if C['bounds'][1]>B:
                    weight=(B-safeC)/(C['bounds'][1]-safeC)
                    pp=blend(nodes,pp,safe,weight);R,C=assess(spec,data,nodes,pp,T)
            if (B is None or C['bounds'][1]<=B) and R['bounds'][1]<U:best,U=pp,R['bounds'][1]
        if U-D<=spec['tol'] or it+1==spec['rounds']:break
        new=[x for x in dict.fromkeys(extra) if x not in T];m=[a for a in sorted(enrich) if a not in menu][:max(0,min(64,1024-len(menu)))];new=new[:128-len(T)]
        if not new and not m:break
        T.extend(new);menu.extend(m)
    # Store all cut points, pad the best valid dual with zeros. Re-evaluation may tighten U.
    p=p+[Q(0)]*(len(T)-len(oldT));u=u+[Q(0)]*(len(T)-len(oldT))
    return dict(points=[list(x) for x in T],prior=p,multipliers=u,policy=best,menu_size=len(menu),iterations=iterations)


def continuous_exploration(models,initial,degrees,**kwargs):
    spec,data=normalize(models,initial,degrees,**kwargs);job=dict(kind='continuous_exploration',model=spec,adaptive=solve(spec,data,tree(spec,data)),open_loop=solve(spec,data,tree(spec,data,True)) if spec['compare_open_loop'] else None,summary=None);job['summary']=summary(job);return job


def policy_table(job,*,fixed=False):
    from .continuous_exploration_contract import verify_continuous_exploration
    from .adaptive_contract import rat
    verify_continuous_exploration(job);spec,data=normalize(**job['model']);nodes=tree(spec,data,fixed);cert=job['open_loop' if fixed else 'adaptive'];need(cert is not None,'no feasible policy');return [dict(history=n['history'],decisions=[dict(choice={k:v for k,v in c.items() if k!='children'},probability=rat(z)) for c,z in zip(n['choices'],p['probabilities']) if rat(z)],estimate=p['estimate'],state_estimate=p['state_estimate']) for n,p in zip(nodes,cert['policy'])]

_UNSET=object()

def replan_after_observation(job,action,observation,*,horizon=None,expected_budget=_UNSET):
    """Replan after executing an admissible first action of the adaptive policy.

    Keep the originally declared reference mixture and every past confidence
    constraint. Replanning is a new conditional minimax problem, not a claim
    of dynamic consistency of the previous minimax policy or its budget.
    """
    from copy import deepcopy
    from .continuous_exploration_contract import verify_continuous_exploration
    from .adaptive_contract import rat
    verify_continuous_exploration(job);spec=deepcopy(job['model']);need(job['adaptive'] is not None and spec['horizon']>0,'no acquisition remaining')
    row=policy_table(job)[0];need(any(z['choice'].get('action')==action and z['probability']>0 for z in row['decisions']),'action not supported by root policy');need(observation in spec['models'][0][action]['outcomes'],'unknown observation')
    if spec['expected_budget'] is not None:need(expected_budget is not _UNSET,'explicit new conditional expected budget required')
    if expected_budget is not _UNSET:spec['expected_budget']=expected_budget
    if spec['path_budget'] is not None:spec['path_budget']=rat(spec['path_budget'])-rat(spec['models'][0][action]['cost'])
    if not spec['continuation'] or not spec['episodes']:spec['episodes'].append([])
    spec['episodes'][-1].append([action,observation]);spec['continuation']=True
    spec['horizon']=spec['horizon']-1 if horizon is None else horizon
    return continuous_exploration(**spec)
