"""Numerical proposals for exact-verifiable cardinal witness transport."""
from fractions import Fraction as Q
from .protocol import need
from .profile_contract import key
from .coupling_contract import (lp_contract,objective,check_lp,check_fixed,fixed_contract,
    plan_tables,tilt_matrix,aggregate,MAX_PLANS,family_setup,family_selected)
from .verify_robust_cardinal import setup,selected,explicit_enabled


def sparse(L):
    import numpy as np
    from scipy.sparse import csc_matrix
    cols=L['columns'];ind=[];ptr=[0]
    for col in cols:ind.extend(col);ptr.append(len(ind))
    return csc_matrix((np.ones(len(ind)),np.array(ind,dtype=int),np.array(ptr,dtype=int)),shape=(len(L['b']),len(cols)))


def rational(v,den=10**10):return Q(float(v)).limit_denominator(den)
def sparse_json(x):return {str(i):v for i,v in x.items() if v>0}


def scale_primal(L,x):
    cols=L['columns'];b=L['b'];load=[Q(0)]*len(b)
    for j,v in x.items():
        for i in cols[j]:load[i]+=v
    f=min([Q(1)]+[bi/v for bi,v in zip(b,load) if v>0]);return {j:v*f for j,v in x.items() if v*f>0}


def solve_lp(L,c,baseline=None):
    """LP proposals with exact capacity scaling and dual deficit repair."""
    from scipy.optimize import linprog
    cols=L['columns'];b=L['b'];cert=dict(primal={},dual={})
    if not cols or not any(c):return cert
    row=L['full_row'];mx=max(c);cert['dual']={str(row):mx};best=check_lp(L,c,cert)
    if baseline is not None:
        z=dict(primal=baseline,dual=cert['dual']);v=check_lp(L,c,z)
        if v[0]>=best[0]:cert=z;best=v
    res=linprog([-float(v) for v in c],A_ub=sparse(L),b_ub=list(map(float,b)),bounds=(0,None),method='highs',options={'time_limit':20})
    if res.success:
        for den in (10**5,10**8,10**12):
            x=scale_primal(L,{j:max(Q(0),rational(v,den)) for j,v in enumerate(res.x) if v>0})
            y={i:max(Q(0),rational(-v,den)) for i,v in enumerate(res.ineqlin.marginals) if v<0}
            deficit=max([Q(0)]+[cj-sum(y.get(i,Q(0)) for i in col) for col,cj in zip(cols,c)]);y[row]=y.get(row,Q(0))+deficit
            z=dict(primal=sparse_json(x),dual=sparse_json(y));v=check_lp(L,c,z)
            if v[0]>best[0]:cert['primal']=z['primal']
            if v[1]<best[1]:cert['dual']=z['dual']
            best=check_lp(L,c,cert)
            if best[0]==best[1]:break
    return cert


def complete_fixed(L,x):
    """Scale down, then fill the exact residual marginals by greedy transport."""
    x=scale_primal(L,x);rem=list(L['b']);rows=L['rows'];q=max(e for e,t in rows)+1;ix={t:j for j,t in enumerate(L['tuples'])}
    for j,v in x.items():
        for i in L['columns'][j]:rem[i]-=v
    groups=[[i for i,(e,t) in enumerate(rows) if e==k] for k in range(q)]
    while any(rem):
        active=[next(i for i in g if rem[i]>0) for g in groups];z=min(rem[i] for i in active);j=ix[tuple(rows[i][1] for i in active)];x[j]=x.get(j,Q(0))+z
        for i in active:rem[i]-=z
    return x


def solve_fixed(L,c):
    from scipy.optimize import linprog
    cols=L['columns'];b=L['b'];mass=L['mass'];first=L['first_rows'];mx=max(c,default=Q(0));y=[Q(0)]*len(b)
    for i in first:y[i]=mx
    if not mass:return dict(primal={},potentials=y)
    # Product coupling is an exact feasible baseline.
    from math import prod
    x={j:prod(b[i] for i in col)/mass**(len(col)-1) for j,col in enumerate(cols)}
    cert=dict(primal=sparse_json(x),potentials=y);best=check_fixed(L,c,cert)
    if best[0]==best[1]:return cert
    res=linprog([-float(v) for v in c],A_eq=sparse(L),b_eq=list(map(float,b)),bounds=(0,None),method='highs',options={'time_limit':20})
    if res.success:
        for den in (10**5,10**8,10**12):
            x=complete_fixed(L,{j:rational(v,den) for j,v in enumerate(res.x) if v>0});y=[rational(-v,den) for v in res.eqlin.marginals]
            deficit=max([Q(0)]+[cj-sum(y[i] for i in col) for col,cj in zip(cols,c)])
            for i in first:y[i]+=deficit
            z=dict(primal=sparse_json(x),potentials=y);v=check_fixed(L,c,z)
            if v[0]>best[0]:cert['primal']=z['primal']
            if v[1]<best[1]:cert['potentials']=z['potentials']
            best=check_fixed(L,c,cert)
            if best[0]==best[1]:break
    return cert


def solve_tilt(tables,lam,off,S):
    from scipy.optimize import linprog
    T,A=tilt_matrix(tables,lam,off,S);n=len(T)
    if not n:return {}
    # Always include the best single restriction as a fallback.
    i=max(range(n),key=lambda j:min(row[j] for row in A));p={str(i):Q(1)};best=min(row[i] for row in A)
    if len(A)==1 or n==1:return p
    res=linprog([0]*n+[-1],A_ub=[[-float(v) for v in row]+[1] for row in A],b_ub=[0]*len(A),A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(0,None)]*n+[(None,None)],method='highs',options={'time_limit':10})
    if res.success:
        for den in (10**5,10**8,10**12):
            x=[max(Q(0),rational(v,den)) for v in res.x[:n]];z=sum(x)
            if not z:continue
            x=[v/z for v in x];lo=min(sum(v*a for v,a in zip(x,row)) for row in A)
            if lo>best:p=sparse_json(dict(enumerate(x)));best=lo
    return p


def source_cert(data,r,tilt=True):
    h=len(data['active']);tables=data['tables'];cap=data['cap'];g=data['gross'];q=len(tables);d=r+1
    C=lp_contract(tables,h,d,'coupling');U=lp_contract([cap],h,q*d,'union');need(U is not None,'union packing work limit')
    out=dict(local=[],fixed=[],joint=[],full=[],union=[],tilts={})
    edges=[];masses=[]
    for table in tables:
        L=lp_contract([table],h,d,'coupling');need(L is not None,'local packing work limit');c=objective(L,h,h);z=solve_lp(L,c);out['local'].append(z);x={int(j):Q(v) for j,v in z['primal'].items()};E={L['tuples'][j][0]:v for j,v in x.items()};edges.append(E);masses.append(sum(E.values(),Q(0)))
    mass=min(masses);edges=[{str(t):v*mass/m for t,v in E.items() if mass} if m else {} for E,m in zip(edges,masses)]
    F=fixed_contract(edges,h) if mass else None
    # Independently optimize each cardinal objective; union relaxation remains available on large tuple products.
    for k in range(1,h+1):
        if F is not None:out['fixed'].append(solve_fixed(F,objective(F,k,h)))
        if C is not None:
            out['joint'].append(solve_lp(C,objective(C,k,h)))
            if F is not None and mass==g:
                ix={t:j for j,t in enumerate(C['tuples'])};baseline={str(ix[F['tuples'][int(j)]]):v for j,v in out['fixed'][-1]['primal'].items()}
                out['full'].append(solve_full(C,objective(C,k,h),g,baseline))
        out['union'].append(solve_lp(U,objective(U,k,h)))
    if tilt and sum(data['lam']):
        # Exact lower certificates only; not a claim of optimality over all priors.
        for S in cap:
            if aggregate(data['lam'],S)>0:
                out['tilts'][str(S)]=solve_tilt(tables,data['lam'],data['offset'],S)
    return out


def optimal_witness_coupling(model=None,robust=None,tilt=True):
    """Reuse a certified robust job or solve a new one, then optimize witnesses."""
    from .verify import verify_job
    from .verify_coupling import summarize
    need((model is None)!=(robust is None),'supply model or robust job')
    need(isinstance(tilt,bool),'tilt flag')
    if model is not None:
        from .conditional import conditional_robust
        from .nonrectangular import nonrectangular_robust
        from .divergence import divergence_robust
        from .multidimensional import multidimensional_robust
        from .smooth import smooth_robust
        from .l2 import l2_robust
        robust={'conditional_robust':conditional_robust,'nonrectangular_robust':nonrectangular_robust,'divergence_robust':divergence_robust,'multidimensional_robust':multidimensional_robust,'smooth_robust':smooth_robust,'l2_robust':l2_robust}[model['kind']](**{k:v for k,v in model.items() if k!='kind'})
    R=verify_job(robust);spec,ts,a,n,q,r,base,err=family_setup(robust);sources={}
    if n<=8 and q<=MAX_PLANS and explicit_enabled(ts,a,n,q):
        for J,i in family_selected(robust,R,n):sources[key(J)]=source_cert(plan_tables(robust,spec,ts,a,J,base,err,i),r,tilt)
    o=dict(kind='optimal_witness_coupling',robust=robust,tilt=tilt,sources=sources);o['summary']=summarize(o);return o


def active_vertex(L,x,G):
    """Exact recovery of a basic feasible vertex from proposed active rows."""
    J=[j for j,v in enumerate(x) if v>1e-11]
    if not J or len(J)>192:return None
    load=[0.0]*len(L['b']);cols=L['columns'];idx={j:k for k,j in enumerate(J)}
    for j in J:
        for i in cols[j]:load[i]+=x[j]
    rows=[i for i,b in enumerate(L['b']) if abs(load[i]-float(b))<=1e-7*max(1.,abs(float(b)))]
    active={i:[] for i in rows}
    for j in J:
        for i in cols[j]:
            if i in active:active[i].append(idx[j])
    equations=[({k:Q(1) for k in range(len(J))},G)]+[({k:Q(1) for k in active[i]},L['b'][i]) for i in rows]
    piv={}
    for row,b in equations:
        while row:
            k=min(row);v=row[k]
            if k not in piv:piv[k]=({j:a/v for j,a in row.items()},b/v);break
            z,t=piv[k];b-=v*t
            for j,a in z.items():
                a2=row.get(j,Q(0))-v*a
                if a2:row[j]=a2
                else:row.pop(j,None)
        else:
            if b:return None
        if len(piv)==len(J):break
    if len(piv)!=len(J):return None
    y={}
    for k,(row,b) in sorted(piv.items(),reverse=True):y[k]=b-sum(v*y[j] for j,v in row.items() if j!=k)
    if min(y.values())<0:return None
    ans={J[k]:v for k,v in y.items() if v};load=[Q(0)]*len(L['b'])
    for j,v in ans.items():
        for i in cols[j]:load[i]+=v
    return ans if sum(ans.values(),Q(0))==G and all(a<=b for a,b in zip(load,L['b'])) else None


def solve_full(L,c,G,baseline):
    from scipy.optimize import linprog
    from .coupling_contract import check_full
    cert=dict(primal=baseline,dual={},mass_potential=max(c,default=Q(0)));best=check_full(L,c,G,cert)
    if best[0]==best[1]:return cert
    res=linprog([-float(v) for v in c],A_ub=sparse(L),b_ub=list(map(float,L['b'])),A_eq=[[1]*len(c)],b_eq=[float(G)],bounds=(0,None),method='highs',options={'time_limit':20})
    if res.success:
        x=active_vertex(L,res.x,G)
        if x is not None:
            v=sum(c[j]*a for j,a in x.items())
            if v>best[0]:cert['primal']=sparse_json(x)
        for den in (10**5,10**8,10**12):
            y={i:max(Q(0),rational(-v,den)) for i,v in enumerate(res.ineqlin.marginals) if v<0};z=rational(-res.eqlin.marginals[0],den);z+=max([Q(0)]+[cj-z-sum(y.get(i,Q(0)) for i in col) for col,cj in zip(L['columns'],c)]);hi=sum(L['b'][i]*v for i,v in y.items())+G*z
            if hi<best[1]:cert['dual']=sparse_json(y);cert['mass_potential']=z
            best=check_full(L,c,G,cert)
            if best[0]==best[1]:break
    return cert
