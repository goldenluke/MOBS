"""Exact global certificates. No solver imports; all bounds and coverage replayed."""
from fractions import Fraction as Q
from .global_contract import *
from .verify import cert,same


def verify_reports(P,G,S,R,objective):
    need(len(R)==len(G),'function coverage');I=[];count=exact=0;flat=[row for p in P for row in p]
    for g,s,f in zip(G,S,R):
        need(len(f['local'])==len(P),'local coverage');local=[cert(x,p,g,s) for x,p in zip(f['local'],P)];C=list(local);F=g*len(P);Z=s*len(P)
        if objective=='risk':joint=cert(f['joint'],flat,F,Z);C.append(joint)
        else:
            low=cert(f['low'],flat,F,Z,[u for d,u in local for _ in g]);up=cert(f['up'],flat,F,Z,[d for d,u in local for _ in g]);C.extend([low,up]);joint=(max(Q(0),low[0]),up[1]);need(joint[0]<=joint[1],'obstruction interval')
        I.append(dict(local=local,joint=joint));count+=len(C);exact+=sum(d==u for d,u in C)
    return I,count,exact


def verify_global(o):
    P,G,S,r,A,B=specification(o['phases'],o['functions'],o['states'],o['scales'],o['objective'],o['alpha'],o['beta']);obj=o['objective'];m=len(P[0][0]);tol=Q(o['tolerance']);need(tol>=0 and type(o['max_nodes']) is int and 1<=o['max_nodes']<=1023,'budget');base,c,e=verify_reports(P,G,S,o['base'],obj);caps=derive_caps(G,S,base,A,B)
    C=o['candidates'];need(bool(C) and len(C)<=2*o['max_nodes']+1000,'candidate coverage');inc=None;selected=None;seen=set();allI=[]
    for j,x in enumerate(C):
        E=[list(map(Q,row)) for row in x['E']];need(len(E)==m and all(len(row)==r for row in E),'encoder dimensions');k=tuple(map(tuple,E));need(k not in seen,'duplicate encoder');seen.add(k);I,n,h=verify_reports([encode(p,E) for p in P],G,S,x['reports'],obj);c+=n;e+=h;allI.append(I);U=feasible_upper(I,caps)
        if U is not None and (inc is None or U<inc):inc,selected=U,j
    groups=zero_conflict_groups(P,G,caps);struct=o['structure'];need(type(o['geometry']) is bool,'geometry flag');geom=binary_triangle_bound(G,S,r,obj) if o['geometry'] else Q(0);struct_lower=geom;struct_infeasible=False
    if groups is not None and len(groups)>=r:
        need(struct is not None and same(groups,struct['groups']),'structural partition');j=struct['candidate']
        if len(groups)>r:need(j is None,'structural candidate');struct_infeasible=True
        else:
            need(type(j) is int and 0<=j<len(C) and same(group_encoder(groups,m,r),C[j]['E']),'structural encoder')
            struct_lower=max(struct_lower,max(f['joint'][0] for f in allI[j]));struct_infeasible=excluded(allI[j],caps)
    else:need(struct is None,'unexpected structure')
    ref=o['deterministic_reference'];need(type(ref) is bool,'deterministic reference flag');det=deterministic_summary(C,allI,caps,m,r) if ref else None
    N=o['nodes'];need(1<=len(N)<=o['max_nodes'],'tree size');visited=set();leaves=[];infeasible=empty=duals=phase_one=0;root_lower=None
    def walk(path,box,parent):
        nonlocal infeasible,empty,duals,phase_one,root_lower
        need(path in N and path not in visited,'tree coverage');visited.add(path);x=N[path];kind=x['kind']
        if kind=='structural_infeasible':need(path=='R' and struct_infeasible and 'split' not in x,'structural infeasibility');infeasible+=1;return
        if kind=='empty':need(simplex_empty(box,r) and 'split' not in x,'false empty box');empty+=1;return
        need(not simplex_empty(box,r),'box contract');need(kind in ('bound','infeasible'),'node type');j=x['local_candidate']
        if obj=='obstruction':
            need(type(j) is int and 0<=j<len(C),'local candidate index');acts=[[f['a'] for f in a['local']] for a in C[j]['reports']]
        else:need(j is None,'unexpected local candidate');acts=None
        lp,upper=relaxation(P,G,S,r,caps,obj,box,acts);D=max(parent,conservation(base,upper,obj));y=x['dual'];z=x['phase_one'];need(y is None or z is None,'dual types')
        if y is not None:duals+=1;D=max(D,lp.lower(dense(lp,y)))
        if z is not None:
            phase_one+=1;aux=lp.phase_one();w=aux.lower(dense(aux,z))
            if kind=='infeasible':need(w>0 and 'split' not in x,'false infeasibility');infeasible+=1;return
            need(w<=0,'infeasible node mislabeled')
        need(kind=='bound' and same(D,x['lower']),'node lower');
        if path=='R':root_lower=D
        if 'split' in x:
            j,mid=x['split'];a,b=split_box(box,j,mid);walk(path+'0',a,D);walk(path+'1',b,D)
        else:leaves.append(D)
    need(not struct_infeasible or N['R']['kind']=='structural_infeasible','missing structural closure');walk('R',root_box(m,r),struct_lower);need(visited==set(N),'extra tree node');lower=min(leaves,default=None);need(lower is not None or inc is None,'infeasible incumbent');need(lower is None or inc is None or lower<=inc,'global bounds contradiction')
    status='infeasible' if lower is None else 'optimal' if inc is not None and lower==inc else 'epsilon_optimal' if inc is not None and inc-lower<=tol else 'interval'
    need(same([lower,inc,selected,status],[o['lower'],o['upper'],o['selected'],o['status']]),'global summary')
    return dict(objective=obj,states=r,status=status,bounds=[lower,inc],gap=None if lower is None or inc is None else inc-lower,root_lower=root_lower,selected=selected,encoders=len(C),nodes=len(N),live_leaves=len(leaves),infeasible_leaves=infeasible,empty_leaves=empty,relaxation_duals=duals,phase_one_duals=phase_one,structural_groups=None if struct is None else len(groups),deterministic_bounds=det,geometric_lower=geom,certificates=c,exact=e)
