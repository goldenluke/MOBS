"""Rebuild all restrictions, verify policies, and aggregate interval profiles exactly."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .profile_contract import parameters,subsets,key,restrict

def parse(r, fixed=False):
    status=r['open_loop_status' if fixed else 'status'];b=r['open_loop_bounds' if fixed else 'bounds']
    if status=='infeasible':return (None,None,True)
    need(b is not None,'missing bounds');return (Q(b[0]),None if b[1] is None else Q(b[1]),False)

def classify(a,t):
    d,u,inf=a
    return 'reject' if inf or d>t else 'accept' if u is not None and u<=t else 'inconclusive'

def row(a):
    d,u,inf=a;return dict(status='infeasible' if inf else 'unresolved' if u is None else 'optimal' if d==u else 'interval',bounds=None if inf else [d,u])

def levels(raw,n,t,e):
    # Inclusion monotonicity on the extended reals. Propagate proven lower and upper bounds.
    tight={}
    for J,(d,u,inf) in raw.items():
        subs=[v for H,v in raw.items() if H<=J];sup=[v for H,v in raw.items() if H>=J]
        if any(v[2] for v in subs):
            need(all(v[1] is None for v in sup),'infeasible subset has feasible superset');tight[J]=(None,None,True);continue
        d=max(v[0] for v in subs if not v[2]);us=[v[1] for v in sup if v[1] is not None];u=min(us) if us else None
        need(u is None or d<=u,'inconsistent monotone bounds');tight[J]=(d,u,False)
    out=[];vals=[]
    for k in range(1,n+1):
        v={J:r for J,r in tight.items() if len(J)<=k};inf=any(a[2] for a in v.values())
        if inf:a=(None,None,True);w=[key(sorted(J)) for J,b in v.items() if b[2]]
        else:
            d=max(b[0] for b in v.values());u=None if any(b[1] is None for b in v.values()) else max(b[1] for b in v.values());a=(d,u,False);w=[key(sorted(J)) for J,b in v.items() if b[0]==d]
        vals.append(a);out.append(row(a)|dict(order=k,decision=classify(a,t),lower_witnesses=sorted(w)))
    dn,un,inf=vals[-1];critical=None;approx=None
    if not inf and un is not None:
        def order(e):
            lo=next(k for k,(d,u,f) in enumerate(vals,1) if f or u is None or u>=dn-e)
            hi=next((k for k,(d,u,f) in enumerate(vals,1) if d>=un-e),n)
            need(lo<=hi,'critical order bounds');return [lo,hi]
        critical=order(Q(0));approx=order(e)
    infeasible_order=None
    if inf:
        lo=next(k for k,a in enumerate(vals,1) if a[1] is None);hi=next(k for k,a in enumerate(vals,1) if a[2]);infeasible_order=[lo,hi]
    possible=next((k for k,a in enumerate(vals,1) if a[2] or a[1] is None or a[1]>t),n+1)
    guaranteed=next((k for k,a in enumerate(vals,1) if a[2] or a[0]>t),n+1)
    return dict(levels=out,critical_order=critical,approximate_critical_order=approx,infeasibility_order=infeasible_order,threshold_crossing_order=[possible,guaranteed]),vals,tight

def difference(a,b):
    # b - a; both optima ordered, a <= b. No subtraction of infinities.
    d,u,f=a;D,U,F=b
    if f or F:return None
    need(U is None or d<=U,'adaptivity/monotonicity contradiction')
    return [max(Q(0),D-u) if u is not None else Q(0),None if U is None else U-d]

def dual_support(sub,J,fixed=False):
    """A restricted witness preserves its lower bound on its nonzero dual support."""
    c=(sub.get('open_loop') or {}).get('certificate') if fixed else sub.get('certificate')
    if c is None:return None
    p=list(map(Q,c['prior']));mu=list(map(Q,c.get('multipliers',[0]*len(p))))
    return frozenset(i for i,x,y in zip(J,p,mu) if x>0 or y>0)

def transfer(raw,jobs,Js,fixed=False):
    records=[]
    for J in Js:
        H=frozenset(J);S=dual_support(jobs[key(J)],J,fixed)
        if S is None or S==H:continue
        need(bool(S) and S<H,'dual support invalid');d,u,inf=raw[H];d0,u0,f0=raw[S]
        if inf:
            # A verified dual infeasibility proof depends only on its nonzero multipliers.
            need(u0 is None,'infeasible dual support has feasible policy');raw[S]=(None,None,True)
        elif not f0:
            need(u0 is None or d<=u0,'dual support bound contradiction');raw[S]=(max(d,d0),u0,False)
        records.append(dict(source=key(J),support=key(sorted(S)),infeasible=inf,lower=d))
    return records

def summarize(o):
    from .verify import verify_job
    spec,t,e=parameters(o['model'],o['compare_open_loop'],o['threshold'],o['tol']);need(canonical(spec)==canonical(o['model']),'noncanonical profile model')
    n=len(spec['initial']);Js=subsets(n);jobs=o['subproblems'];need(isinstance(jobs,dict) and set(jobs)=={key(J) for J in Js},'incomplete or extraneous subfamilies')
    raw={};fixed={};count=exact=0
    for J in Js:
        sub=jobs[key(J)];need(canonical({k:v for k,v in sub.items() if k not in ('certificate','open_loop')})==canonical(restrict(spec,J)),'subfamily model mismatch')
        r=verify_job(sub);count+=r['certificates'];exact+=r['exact'];a=parse(r);raw[frozenset(J)]=a
        if o['compare_open_loop']:
            if a[2]:need('open_loop' not in sub,'infeasible model comparison');fixed[frozenset(J)]=(None,None,True)
            else:need('open_loop' in sub,'missing fixed comparison');fixed[frozenset(J)]=parse(r,True)
        else:need('open_loop' not in sub,'unexpected fixed comparison')
    transfers=transfer(raw,jobs,Js)
    ans,vals,tight=levels(raw,n,t,e);ans['subfamilies']=len(Js);ans['collective_gap']=([Q(0),Q(0)] if n<=2 and vals[-1][1] is not None else difference(vals[min(2,n)-1],vals[-1]));ans['scenario_count']=n
    ans['dual_support_transfers']=transfers
    a,b=vals[min(2,n)-1],vals[-1]
    ans['pair_global_discordance']='excluded' if n<=2 else 'certified' if classify(a,t)=='accept' and classify(b,t)=='reject' else 'excluded' if classify(a,t)=='reject' or classify(b,t)=='accept' else 'inconclusive'
    ans['singleton_gap']=([Q(0),Q(0)] if n==1 and vals[-1][1] is not None else difference(vals[0],vals[-1]))
    ans['subfamily_bounds']={key(sorted(J)):row(v) for J,v in tight.items()}
    if fixed:
        fixed_transfers=transfer(fixed,jobs,Js,True)
        z,fv,ft=levels(fixed,n,t,e);z['dual_support_transfers']=fixed_transfers;ans['open_loop']=z;ans['profile_gain']=[difference(a,b) for a,b in zip(vals,fv)]
        point={J:difference(tight[J],ft[J]) for J in tight};ans['subfamily_gain']={key(sorted(J)):v for J,v in point.items()}
        ans['max_subfamily_gain']=[]
        for k in range(1,n+1):
            rr=[v for J,v in point.items() if len(J)<=k];ans['max_subfamily_gain'].append(None if any(v is None for v in rr) else [max(v[0] for v in rr),None if any(v[1] is None for v in rr) else max(v[1] for v in rr)])
    return ans|dict(certificates=count,exact=exact)

def verify_profile(o):
    need(set(o)=={'kind','model','compare_open_loop','threshold','tol','subproblems','summary'},'profile job fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'profile summary mismatch');return r
