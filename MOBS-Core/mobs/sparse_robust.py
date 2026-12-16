"""Sparse vector/robust cardinal profiles using verified saturation and transfers.
All subproblems keep the original hidden-state space, ambiguity and policy class.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb,prod
from .protocol import need,canonical
from .profile_contract import key
from .verify_cardinal_law import basis,compress,ratio,separated_ratio,plan_count
from .verify_sparse_profile import bounds,report_row,min_upper
from .adaptive_contract import rat

KINDS=('conditional_robust','nonrectangular_robust','divergence_robust','multidimensional_robust','smooth_robust','l2_robust','robust_infinite')
MAX_SOLVES=5000
MAX_CANDIDATES=100000

def run_model(kind,model):
    from .conditional import conditional_robust
    from .nonrectangular import nonrectangular_robust
    from .divergence import divergence_robust
    from .multidimensional import multidimensional_robust
    from .smooth import smooth_robust
    from .l2 import l2_robust
    from .robust_infinite import robust_infinite
    return dict(zip(KINDS,(conditional_robust,nonrectangular_robust,divergence_robust,multidimensional_robust,smooth_robust,l2_robust,robust_infinite)))[kind](**model)

def restrict(model,J):
    m=model|{'initial':[model['initial'][i] for i in J]}
    if m.get('expected_budget') is not None:m['expected_budget']=[model['expected_budget'][i] for i in J]
    return m

def prepare(job):
    k=job['kind'];m=job['model'];need(k in KINDS and not m.get('profile',False),'global-only robust job required')
    if k=='robust_infinite':
        from .robust_infinite_contract import prepare as p
        s,G,nodes,choices,C=p(**m);return s,None,None
    if k=='smooth_robust':
        from .smooth_contract import prepare_smooth
        s,b,t,a,L,e=prepare_smooth(**m);return s,t,a
    if k=='l2_robust':
        from .l2_contract import prepare_l2
        s,b,t,a,e=prepare_l2(**m);return s,t,a
    from .conditional_contract import prepare as c
    from .nonrectangular_contract import prepare_segment
    from .divergence_contract import prepare_divergence
    from .multidimensional_contract import prepare_multi
    return dict(zip(KINDS[:4],(c,prepare_segment,prepare_divergence,prepare_multi)))[k](**m)

def hull_rows(model):
    I=[list(map(Q,x)) for x in model['initial']];B=model.get('expected_budget');return I if B is None else [row+[Q(b)] for row,b in zip(I,B)]

def hull_propose(model):
    """Greedy removal with rational validation of numerical convex combinations.
    Equality in the augmented budget coordinate is sufficient, not necessary.
    """
    import numpy as np
    from scipy.optimize import linprog
    X=hull_rows(model);n=len(X);S=list(range(n));mix={i:{i:Q(1)} for i in S}
    for i in reversed(range(n)):
        if i not in S or len(S)==1:continue
        J=[j for j in S if j!=i]
        try:r=linprog(np.zeros(len(J)),A_eq=np.array([X[j] for j in J],float).T,b_eq=np.array(X[i],float),bounds=(0,None),method='highs')
        except (ValueError,OverflowError):continue
        if not r.success:continue
        w=[Q(float(v)).limit_denominator(10**8) for v in r.x]
        if min(w)<0 or sum(w)!=1 or any(sum(a*X[j][k] for j,a in zip(J,w))!=X[i][k] for k in range(len(X[i]))):continue
        S.remove(i)
        for h,d in mix.items():
            a=d.pop(i,Q(0))
            for j,v in zip(J,w):
                if a*v:d[j]=d.get(j,Q(0))+a*v
    return {str(i):{str(j):v for j,v in sorted(d.items()) if v} for i,d in mix.items()}

def hull_check(model,hull):
    X=hull_rows(model);n=len(X);need(isinstance(hull,dict) and set(hull)=={str(i) for i in range(n)},'hull coverage');S=set()
    for i,row in enumerate(X):
        d=hull[str(i)];need(isinstance(d,dict) and d,'hull weights');J={int(j):rat(w) for j,w in d.items()};need(all(str(j) in d and 0<=j<n and w>0 for j,w in J.items()) and len(J)==len(d) and sum(J.values())==1,'hull simplex');need(all(sum(w*X[j][k] for j,w in J.items())==v for k,v in enumerate(row)),'hull moments');S.update(J)
    need(all(hull[str(j)]=={str(j):1} or (set(hull[str(j)])=={str(j)} and rat(hull[str(j)][str(j)])==1) for j in S),'hull representatives');return sorted(S)

def depth(tree):return max([0]+[1+depth(o['next']) for a in tree.get('actions',{}).values() for o in a['outcomes']])

def structure(job,spec,ts,report,hull):
    n=len(spec['initial']);I=spec['initial'];r=len(basis(I));B=spec.get('expected_budget');kind=job['kind'];a=spec.get('ambiguity');rankcap=n;reason='no finite rank reduction';m=None
    if a in ('rectangular','tv','wasserstein','kl_forward','kl_reverse'):
        m=1;reason='rectangular simultaneous statewise supremum'
    elif a=='fixed':
        m=len(spec['models'] if kind=='robust_infinite' else spec['trees']);reason='finite persistent catalog'
    elif kind!='robust_infinite':
        if kind=='nonrectangular_robust' or a=='segment':m=depth(spec['trees'][0])+1;reason='univariate polynomial coefficients'
        elif kind=='multidimensional_robust' or a=='multidimensional':
            # Degree of each polynomial weight, not merely grid degrees, for signed mixtures.
            degrees=spec['degrees'] if kind=='multidimensional_robust' else spec['multi']['degrees'];m=prod(1+depth(spec['trees'][0])*v for v in degrees);reason='multivariate polynomial coefficients'
    if kind!='robust_infinite' and ts[0] is None:rankcap=1;reason='structural infeasibility'
    elif m is not None:rankcap=min(n,r*m*(2 if B is not None else 1))
    S=hull_check(spec,hull);cap=min(rankcap,len(S));return dict(initial_rank=r,feature_blocks=m,rank_cap=rankcap,rank_reason=reason,hull_representatives=S,saturation_cap=cap)

def global_witness(job,spec,report):
    """Compress each finite model's risk/cost prior independently.
    This preserves all initial masses (and the budget offset) in the dual.
    """
    n=len(spec['initial']);I=spec['initial'];B=spec.get('expected_budget');kind=job['kind']
    if kind in ('smooth_robust','l2_robust'):return None
    if kind=='robust_infinite':
        p=job['certificate']['prior'];u=[Q(0)]*len(p);D=Q(report['bounds'][0]);inf=False
    else:
        c=job['subproblems'][key(range(n))]['master']
        if c is None:return dict(support=[0],lower=None,infeasible=True,original_support=n)
        p=c['prior'];u=c['multipliers'];v=c['evaluation'];inf=v['status']=='infeasible';D=Q(v['violation_lower'] if inf else v['bounds'][0])
    need(len(p)==len(u) and len(p)%n==0,'dual block size');orig=set();S=set();X=hull_rows(spec)
    for b in range(0,len(p),n):
        pp=list(map(Q,p[b:b+n]));uu=list(map(Q,u[b:b+n]));orig.update(i for i in range(n) if pp[i] or uu[i]);a=compress(pp,I);c=compress(uu,X);S.update(i for i in range(n) if a[i] or c[i])
    need(bool(S),'empty witness');return dict(support=sorted(S),lower=D,infeasible=inf,original_support=len(orig))

def global_upper(job,report):
    if report['status'] not in ('optimal','interval'):return None
    n=len(job['model']['initial']);k=job['kind']
    if k=='robust_infinite':return list(map(Q,report['scenario_upper']))
    if k in ('smooth_robust','l2_robust'):return None
    z=report['subproblem_reports'][key(range(n))]
    if 'risk' in z:return list(map(Q,z['risk']))
    if 'risk_upper' in z:return list(map(Q,z['risk_upper']))
    return [Q(v['upper']) for v in z['risk_envelopes']]

def law_lower(job,spec,ts,report,k):
    n=len(spec['initial']);D,U,inf=bounds(report)
    if inf or spec.get('expected_budget') is not None or ts is None or ts[0] is None:return Q(0)
    q=plan_count(ts[0]);kind=job['kind']
    if kind in ('smooth_robust','l2_robust'):
        # Existing continuous verifier has already computed a valid cardinal lower.
        return Q(report['cardinal_lower'][k-1])
    from .vector_adaptive_contract import is_l1
    r=1 if is_l1(spec['g'],spec['facets']) else len(spec['g'][0]);return D*max(ratio(k,n,min(q*(r+1),n)),separated_ratio(k,n,q,r))

def checked(global_job,J,job):
    from .verify import verify_job
    need(job['kind']==global_job['kind'] and canonical(job['model'])==canonical(restrict(global_job['model'],J)),'sparse restricted model mismatch');return verify_job(job)

def setup(job,hull):
    from .verify import verify_job
    R=verify_job(job);spec,ts,a=prepare(job);n=len(spec['initial']);need(1<=n<=30,'sparse scenario limit');D,U,inf=bounds(R);st=structure(job,spec,ts,R,hull);w=global_witness(job,spec,R)
    if w and (w['infeasible'] or U is not None and w['lower']==U):st['saturation_cap']=min(st['saturation_cap'],len(w['support']))
    return R,spec,ts,st,w,global_upper(job,R)

def lower_at(k,cap,D,U,inf,w,law,previous):
    if k>=cap:return D,U,inf
    d,f=previous;d=max(d,law)
    if w and len(w['support'])<=k:
        if w['infeasible']:f=True
        else:d=max(d,w['lower'])
    return (None,None,True) if f else (d,U,False)

def sparse_robust_profile(model=None,*,global_job=None,max_solves=5000,max_candidates=100000):
    need((model is None)!=(global_job is None),'provide exactly one model or global job');need(type(max_solves)is int and 1<=max_solves<=MAX_SOLVES and type(max_candidates)is int and 1<=max_candidates<=MAX_CANDIDATES,'sparse limits')
    if global_job is None:
        kind=model['kind'];need(kind in KINDS,'sparse robust family');m={k:v for k,v in model.items() if k!='kind'}
        if kind!='robust_infinite':m['profile']=False
        global_job=run_model(kind,m)
    spec,_,_=prepare(global_job);hull=hull_propose(spec);R,spec,ts,st,w,pU=setup(global_job,hull);n=len(spec['initial']);D,U,inf=bounds(R);cap=st['saturation_cap'];jobs={};scanned=[];examined=0;lo=Q(0);f=False
    for k in range(1,cap):
        lo,_,f=lower_at(k,cap,D,U,inf,w,law_lower(global_job,spec,ts,R,k),(lo,f))
        if f or U is not None and lo==U:break
        if examined+comb(n,k)>max_candidates or len(jobs)+1>=max_solves:break
        scanned.append(k);examined+=comb(n,k)
        for J in combinations(range(n),k):
            if pU is not None and max(pU[i] for i in J)<=lo:continue
            if len(jobs)+1>=max_solves:break
            j=run_model(global_job['kind'],restrict(global_job['model'],J));jobs[key(J)]=j;d,u,f=bounds(j['summary'])
            if f:break
            lo=max(lo,d)
            if U is not None and lo==U:break
        if f:break
    o=dict(kind='sparse_robust_profile',global_job=global_job,hull=hull,subproblems=jobs,scanned_orders=scanned,max_solves=max_solves,max_candidates=max_candidates);o['summary']=summarize(o);return o

def summarize(o):
    g=o['global_job'];R,spec,ts,st,w,pU=setup(g,o['hull']);n=len(spec['initial']);D,U,inf=bounds(R);cap=st['saturation_cap'];jobs=o['subproblems'];sc=o['scanned_orders'];need(type(o['max_solves'])is int and 1<=o['max_solves']<=MAX_SOLVES and type(o['max_candidates'])is int and 1<=o['max_candidates']<=MAX_CANDIDATES,'sparse resource limits');need(isinstance(sc,list) and sc==list(range(1,len(sc)+1)) and len(sc)<cap and sum(comb(n,k) for k in sc)<=o['max_candidates'] and len(jobs)+1<=o['max_solves'],'sparse coverage/resource accounting')
    rr={};cert=R['certificates'];exact=R['exact'];alg=R.get('algebraic_certificates',0)
    for name,j in jobs.items():
        J=tuple(map(int,name.split(',')));need(J and tuple(sorted(set(J)))==J and min(J)>=0 and max(J)<n and len(J) in sc and key(J)==name,'invalid sparse subset');v=checked(g,J,j);rr[J]=bounds(v);cert+=v['certificates'];exact+=v['exact'];alg+=v.get('algebraic_certificates',0)
    rows=[];lo=Q(0);f=False;pruned=uncovered=examined=0
    for k in range(1,n+1):
        d,u,fi=lower_at(k,cap,D,U,inf,w,law_lower(g,spec,ts,R,k),(lo,f))
        if k>=cap and not fi:d=max(d,lo)
        if k in sc:
            for J in combinations(range(n),k):
                if J in rr:
                    a,b,c=rr[J];fi|=c
                    if not c and not fi:d=max(d,a)
            upper=Q(0);unknown=False
            for J in combinations(range(n),k):
                examined+=1;b=max(pU[i] for i in J) if pU is not None else U
                if J in rr:
                    a,x,c=rr[J]
                    if c:continue
                    b=min_upper(b,x)
                elif b is not None and not fi and b<=d:pruned+=1
                else:uncovered+=1
                if b is None:unknown=True
                else:upper=max(upper,b)
            u=min_upper(U,None if unknown else upper)
        if fi:need(inf,'subset infeasibility contradicts global certificate');d=u=None;f=True
        else:need(not f and (U is None or d<=U),'sparse global contradiction');lo=d
        rows.append(report_row(k,d,u,fi))
    later=None
    for i in reversed(range(n)):
        z=rows[i]
        if z['bounds'] is not None:
            d,u=z['bounds'];later=min_upper(later,u);rows[i]=report_row(i+1,d,later,False)
    crit=ic=None
    if inf:ic=[next(i for i,z in enumerate(rows,1) if z['bounds'] is None or z['bounds'][1] is None),next(i for i,z in enumerate(rows,1) if z['status']=='infeasible')]
    elif U is not None:
        low=next(i for i,z in enumerate(rows,1) if z['bounds'][1] is None or z['bounds'][1]>=D);high=min(cap,next((i for i,z in enumerate(rows,1) if z['bounds'][0]>=U),n));need(low<=high,'critical order contradiction');crit=[low,high]
    return dict(status=rows[-1]['status'],bounds=rows[-1]['bounds'],levels=rows,critical_order=crit,infeasibility_order=ic,**st,global_witness=w,scenario_count=n,solves=1+len(jobs),full_enumeration=2**n-1,structural_enumeration_bound=1+sum(comb(n,k) for k in range(1,cap)),examined_candidates=examined,policy_pruned=pruned,unresolved_candidates=uncovered,certificates=cert,exact=exact,algebraic_certificates=alg)

def verify_sparse_robust(o):
    need(set(o)=={'kind','global_job','hull','subproblems','scanned_orders','max_solves','max_candidates','summary'},'sparse robust fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'sparse robust summary mismatch');return r
