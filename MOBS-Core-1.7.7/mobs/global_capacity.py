"""Spatial branch-and-bound for a shared stochastic encoder, rational proofs."""
from fractions import Fraction as Q
from .global_contract import *
from .core import solve
from .engine import offset_solve


def reports(P,G,S,objective):
    flat=[row for p in P for row in p];out=[]
    for g,s in zip(G,S):
        local=[solve(p,g,s) for p in P];F=g*len(P);Z=s*len(P)
        if objective=='risk':out.append(dict(local=local,joint=solve(flat,F,Z)))
        else:
            low=offset_solve(flat,F,Z,[c['U'] for c in local for _ in g]);up=offset_solve(flat,F,Z,[c['D'] for c in local for _ in g]);out.append(dict(local=local,low=low,up=up))
    return out

def intervals(R,objective):
    return [dict(local=[(x['D'],x['U']) for x in r['local']],joint=(r['joint']['D'],r['joint']['U']) if objective=='risk' else (max(Q(0),r['low']['D']),r['up']['U'])) for r in R]

def propose(lp):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    rr=[];cc=[];vv=[]
    for i,(row,b) in enumerate(lp.rows):
        for j,a in row.items():rr.append(i);cc.append(j);vv.append(float(a))
    mat=coo_matrix((vv,(rr,cc)),shape=(len(lp.rows),len(lp.c))).tocsr()
    result=linprog(np.array(lp.c,dtype=float),A_ub=mat,b_ub=np.array([b for row,b in lp.rows],dtype=float),bounds=[(float(l),float(u)) for l,u in lp.bounds],method='highs',options={'time_limit':15})
    if not result.success:return None,None
    best=None;bestv=None
    for den in (10**4,10**6,10**8):
        y=[Q(max(0.,float(-v))).limit_denominator(den) for v in result.ineqlin.marginals];v=lp.lower(y)
        if best is None or v>bestv:best,bestv=y,v
    # Store sparse multipliers, including no zero entries.
    return [[i,y] for i,y in enumerate(best) if y],[Q(float(x)).limit_denominator(10**6) for x in result.x]

def global_capacity(phases,functions,states,scales=None,objective='risk',alpha=None,beta=None,max_nodes=63,tolerance='1/100',encoders=None,deterministic_reference=False,geometry=True):
    P,G,S,r,A,B=specification(phases,functions,states,scales,objective,alpha,beta);m=len(P[0][0]);need(type(max_nodes) is int and 1<=max_nodes<=1023,'node budget');tol=Q(tolerance);need(tol>=0,'negative tolerance')
    need(type(geometry) is bool and len(encoders or [])<=256,'geometry flag or initial encoder limit')
    base=reports(P,G,S,objective);baseI=intervals(base,objective);caps=derive_caps(G,S,baseI,A,B)
    candidates=[];seen={};inc=None;selected=None
    def candidate(E):
        nonlocal inc,selected
        E=[list(map(Q,row)) for row in E];k=tuple(tuple(row) for row in E)
        need(len(E)==m and all(len(row)==r for row in E),'encoder dimensions')
        if k in seen:return seen[k]
        coded=[encode(p,E) for p in P];R=reports(coded,G,S,objective);I=intervals(R,objective);u=feasible_upper(I,caps);j=len(candidates);seen[k]=j;candidates.append(dict(E=E,reports=R))
        if u is not None and (inc is None or u<inc):inc,selected=u,j
        return j
    # deterministic and stochastic feasible starting proposals, not restrictions on the global domain
    candidate([[Q(int(j==v%r)) for j in range(r)] for v in range(m)])
    candidate([[Q(1,r)]*r for v in range(m)])
    for E in encoders or []:candidate(E)
    need(type(deterministic_reference) is bool,'deterministic reference flag')
    if deterministic_reference:
        from itertools import product
        need(r**m<=256,'deterministic reference size')
        for labels in product(range(r),repeat=m):candidate([[Q(int(j==v)) for j in range(r)] for v in labels])
    groups=zero_conflict_groups(P,G,caps);structural=None;struct_lower=binary_triangle_bound(G,S,r,objective) if geometry else Q(0);struct_infeasible=False
    if groups is not None and len(groups)>=r:
        if len(groups)>r:structural=dict(groups=groups,candidate=None);struct_infeasible=True
        else:
            j=candidate(group_encoder(groups,m,r));I=intervals(candidates[j]['reports'],objective);structural=dict(groups=groups,candidate=j);struct_lower=max(struct_lower,max(f['joint'][0] for f in I));struct_infeasible=excluded(I,caps)
    nodes={};frontier={};box0=root_box(m,r)
    def visit(path,box,parent):
        if simplex_empty(box,r):nodes[path]={'kind':'empty'};return
        E0=center(box,r);j0=candidate(E0) if objective=='obstruction' else None
        acts=[[c['a'] for c in f['local']] for f in candidates[j0]['reports']] if j0 is not None else None
        lp,upper=relaxation(P,G,S,r,caps,objective,box,acts);y,x=propose(lp)
        D=max(parent,conservation(baseI,upper,objective));record=dict(kind='bound',local_candidate=j0,dual=y,phase_one=None)
        if y is not None:
            D=max(D,lp.lower(dense(lp,y)));candidate(center(box,r,x[:m*r]))
        else:
            aux=lp.phase_one();z,_=propose(aux)
            if z is not None:
                record['phase_one']=z
                if aux.lower(dense(aux,z))>0:record['kind']='infeasible';nodes[path]=record;return
        record['lower']=D;nodes[path]=record;frontier[path]=(box,D)
    if struct_infeasible:nodes['R']={'kind':'structural_infeasible'}
    else:visit('R',box0,struct_lower)
    while frontier:
        path,(box,D)=min(frontier.items(),key=lambda z:(z[1][1],z[0]))
        if inc is not None and D>=inc-tol:break
        if len(nodes)+2>max_nodes:break
        # Branch only on E: q is affine in E; shrinking E makes McCormick exact.
        widths=[u-l for l,u in box];j=max(range(len(box)),key=lambda k:(widths[k],-k))
        if widths[j]==0:break
        l,u=box[j];mid=(l+u)/2;a,b=split_box(box,j,mid)
        nodes[path]['split']=[j,mid];del frontier[path]
        visit(path+'0',a,D);visit(path+'1',b,D)
    lower=min((d for box,d in frontier.values()),default=None)
    if lower is not None and inc is not None:need(lower<=inc,'global bounds contradiction')
    status='infeasible' if lower is None else 'optimal' if inc is not None and lower==inc else 'epsilon_optimal' if inc is not None and inc-lower<=tol else 'interval'
    need(status!='infeasible' or inc is None,'infeasible with incumbent')
    return dict(kind='global_capacity',phases=P,functions=G,scales=S,states=r,objective=objective,alpha=A,beta=B,max_nodes=max_nodes,tolerance=tol,base=base,candidates=candidates,nodes=nodes,lower=lower,upper=inc,selected=selected,status=status,structure=structural,deterministic_reference=deterministic_reference,geometry=geometry)
