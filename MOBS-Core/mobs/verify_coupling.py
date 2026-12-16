"""Verification of optimal coupling and refined cardinal coefficients, stdlib only."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .profile_contract import key
from .verify_robust_cardinal import setup,selected,explicit_enabled
from .verify_cardinal_law import ratio,separated_ratio
from .coupling_contract import (plan_tables,lp_contract,fixed_contract,objective,check_lp,
    check_fixed,product_value,harmonic,check_tilt,aggregate,MAX_PLANS,check_full,reduced_plans,family_setup,family_selected,reevaluate_tilt)


def evaluate_source(data,r,cert,tilt):
    need(set(cert)=={'local','fixed','joint','full','union','tilts'},'source fields')
    h=len(data['active']);ts=data['tables'];cap=data['cap'];lam=data['lam'];off=data['offset'];G=data['gross'];q=len(ts);d=r+1;full=(1<<h)-1;B=sum(off);mass=sum(lam)
    C=lp_contract(ts,h,d,'coupling');U=lp_contract([cap],h,q*d,'union');need(U is not None,'union limit')
    need(len(cert['local'])==q,'local certificates');E=[];local=[];masses=[]
    for t,z in zip(ts,cert['local']):
        L=lp_contract([t],h,d,'coupling');need(L is not None,'local limit');lo,hi,m=check_lp(L,objective(L,h,h),z);need(lo==m<=t[full],'local mass');masses.append(m);E.append({L['tuples'][int(j)][0]:Q(v) for j,v in z['primal'].items()});local.append([lo,hi])
    m=min(masses);edges=[{str(t):v*m/b for t,v in e.items() if m} if b else {} for e,b in zip(E,masses)];F=fixed_contract(edges,h) if m else None
    need(len(cert['fixed'])==(h if F is not None else 0) and len(cert['joint'])==(h if C is not None else 0) and len(cert['union'])==h and len(cert['full'])==(h if C is not None and F is not None and m==G else 0),'cardinal LP coverage')
    T=cert['tilts'];need(set(T)==({str(S) for S in cap if aggregate(lam,S)>0} if tilt and mass else set()),'tilt coverage')
    tiltvals={int(S):check_tilt(ts,lam,off,int(S),z) for S,z in T.items()}
    reevaluated={int(S):reevaluate_tilt(data,int(S),z) for S,z in T.items()}
    keep=reduced_plans(ts) if data['table_exact'] else list(range(q));rows=[];exact=0;count=0
    for k in range(1,h+1):
        b=G*ratio(k,h,min(q*d,h));reduced=G*ratio(k,h,min(len(keep)*d,h));separated=G*separated_ratio(k,h,q,r) if mass and data['unconstrained'] else Q(0)
        # Only use the harmonic law when the cost multipliers vanish.
        hv,alloc=harmonic(ts,lam,h,r,k) if mass and data['unconstrained'] else (Q(0),[])
        # For risk-free phase I the pure gross transfer is reported as infeasibility.
        u=check_lp(U,objective(U,k,h),cert['union'][k-1]);exact+=u[0]==u[1];count+=1
        j=check_lp(C,objective(C,k,h),cert['joint'][k-1]) if C is not None else None
        f=check_fixed(F,objective(F,k,h),cert['fixed'][k-1]) if F is not None else None
        prod=product_value(F,objective(F,k,h)) if F is not None else Q(0)
        fullc=check_full(C,objective(C,k,h),G,cert['full'][k-1]) if cert['full'] else None
        for z in (j,f,fullc):
            if z is not None:exact+=z[0]==z[1];count+=1;need(z[0]<=u[1],'union relaxation dominance')
        if f is not None:need(f[0]<=f[1] and prod<=f[1],'product exceeds optimum upper')
        if j is not None and f is not None:need(f[0]<=j[1],'joint optimum dominance')
        if fullc is not None:need(f[0]<=fullc[1] and fullc[0]<=j[1],'full coupling dominance')
        gross=max(b,reduced,u[0],prod,j[0] if j else Q(0),f[0] if f else Q(0),fullc[0] if fullc else Q(0))
        direct=Q(0);infeasible=False
        for S,v in cap.items():
            if S.bit_count()>k:continue
            p=aggregate(lam,S);z=v-aggregate(off,S)
            if p:direct=max(direct,z/p)
            elif z>0:infeasible=True
        tilted=max([Q(0)]+[v for S,v in tiltvals.items() if S.bit_count()<=k]);reweighted=max([tilted]+[v for S,v in reevaluated.items() if S.bit_count()<=k]);infeasible|=not mass and gross>B
        lower=max(Q(0),gross-B,direct,reweighted,separated,hv) if mass else None
        rows.append(dict(k=k,binomial=b,reduced_binomial=reduced,product=prod,fixed=None if f is None else list(f[:2]),joint=None if j is None else list(j[:2]),full_joint=None if fullc is None else list(fullc[:2]),union=list(u[:2]),joint_mass=None if j is None else j[2],
                         coefficient=None if G==0 else gross/G,improved_gross=gross,separated=separated,harmonic=hv,allocation=alloc,direct=direct if mass else None,tilted=tilted if mass else None,reweighted=reweighted if mass else None,risk_coefficient=lower/(G-B) if mass and G>B else None,lower=lower,infeasible=infeasible))
    count+=len(local);exact+=sum(z[0]==z[1] for z in local)
    return dict(active=data['active'],table_exact=data['table_exact'],pass_index=data['pass_index'],effective_plans=keep,plan_values=[t[full] for t in ts],gross=G,prior=lam,offset=off,local_mass_bounds=local,fixed_mass=m,local_edges=[len(e) for e in E],fixed_columns=None if F is None else len(F['columns']),joint_columns=None if C is None else len(C['columns']),union_columns=len(U['columns']),levels=rows,optimization_certificates=count,optimization_exact=exact)


def summarize(o):
    from .verify import verify_job
    R=verify_job(o['robust']);spec,ts,a,n,q,r,base,err=family_setup(o['robust']);enabled=n<=8 and q<=MAX_PLANS and explicit_enabled(ts,a,n,q);Jset=family_selected(o['robust'],R,n) if enabled else []
    need(isinstance(o['tilt'],bool) and set(o['sources'])=={key(J) for J,i in Jset},'source coverage')
    low=[Q(0)]*n;inf=[False]*n;out=[];count=exact=0
    for J,i in Jset:
        z=evaluate_source(plan_tables(o['robust'],spec,ts,a,J,base,err,i),r,o['sources'][key(J)],o['tilt']);z['subset']=list(J);out.append(z);count+=z['optimization_certificates'];exact+=z['optimization_exact']
        for k,row in enumerate(z['levels']):
            if row['lower'] is not None:low[k]=max(low[k],row['lower'])
            inf[k]|=row['infeasible']
    raw=R.get('profile');raw=raw['levels'] if raw else None
    for k,v in enumerate(R.get('cardinal_lower',[])):low[k]=max(low[k],Q(v))
    # Prior-free old universal laws remain available if explicit construction exceeds limits.
    if q and spec['expected_budget'] is None:
        for ell in range(1,n+1):
            b=raw[ell-1]['bounds'] if raw else R['bounds'] if ell==n else None
            if b is None:continue
            for k in range(1,ell+1):low[k-1]=max(low[k-1],Q(b[0])*ratio(k,ell,min(q*(r+1),ell)),Q(b[0])*separated_ratio(k,ell,q,r))
    levels=[]
    for k in range(1,n+1):
        z=raw[k-1] if raw else None;b=z['bounds'] if z else R['bounds'];u=None if b is None or b[1] is None else Q(b[1]);known=(z is not None and z['status']=='infeasible') or (k==n and R['status']=='infeasible')
        if b is not None and (z or k==n):low[k-1]=max(low[k-1],Q(b[0]))
        if k>1:low[k-1]=max(low[k-1],low[k-2]);inf[k-1]|=inf[k-2]
        need(not(inf[k-1] and u is not None),'infeasibility contradicts policy');need(u is None or low[k-1]<=u,'coupling lower exceeds upper')
        levels.append(dict(k=k,lower=None if known or inf[k-1] else low[k-1],upper=u,infeasible=known or inf[k-1]))
    last=levels[-1];refined=None if last['infeasible'] else [last['lower'],last['upper']];rs='infeasible' if last['infeasible'] else 'optimal' if last['lower']==last['upper'] else 'interval' if last['upper'] is not None else 'unresolved'
    return dict(status=R['status'],bounds=R['bounds'],refined_status=rs,refined_bounds=refined,plan_count=q,scenario_count=n,loss_dimension=r,law_status='verified' if enabled else 'structural_infeasible' if not q else 'work_limit',sources=out,levels=levels,full_profile=raw is not None,optimization_certificates=count,optimization_exact=exact,certificates=R['certificates']+count,exact=R['exact']+exact)


def verify_coupling(o):
    need(set(o)=={'kind','robust','tilt','sources','summary'},'coupling fields');z=summarize(o);need(canonical(z)==canonical(o['summary']),'coupling summary mismatch');return z
