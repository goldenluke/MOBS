"""Rational decoder arrangement reconstruction and two-mass Bellman verification."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .vector_adaptive_contract import normalize,decoders,models,restrict,is_l1,maxpath
from .verify_expected import evaluate
from .profile_contract import subsets,key
from .verify_profile import levels,parse,difference,transfer
from .verify_cardinal_law import plan_count,ratio,separated_ratio,static_tree,remove_stops
from .vector_contract import rank,value


def check(model,c):
    if model is None:
        need(c is None,'unexpected certificate');return dict(status='infeasible',bounds=None,certificates=0,exact=0)
    v=evaluate(model,c);need(canonical(v)==canonical(c['evaluation']),'vector adaptive certificate mismatch')
    return v|dict(certificates=1,exact=int(v['status']=='optimal'))


def summarize(o):
    spec,t=normalize(**o['model']);need(canonical(spec)==canonical(o['model']),'vector model mismatch');a=decoders(spec['g'],spec['facets']);need(canonical(a)==canonical(o['decoders']),'decoder arrangement coverage')
    n=len(spec['initial']);need(n<=8,'vector profile scenario limit');Js=subsets(n);jobs=o['subproblems'];need(set(jobs)=={key(J) for J in Js},'vector subfamily coverage');compare=o['compare_open_loop'];need(type(compare)is bool,'comparison flag')
    tau,tol=rat(o['threshold']),rat(o['tol']);need(min(tau,tol)>=0,'threshold/tol');raw={};fixed={};count=exact=0
    for J in Js:
        j=key(J);s=restrict(spec,J);m,f,seq=models(s,t,a,compare);c=jobs[j];need(set(c)==({'certificate','open_loop'} if compare else {'certificate'}),'vector subproblem fields')
        v=check(m,c['certificate']);raw[frozenset(J)]=parse(v);count+=v['certificates'];exact+=v['exact']
        if compare:
            fc=c['open_loop'];need(set(fc)=={'schedules','certificate'} and fc['schedules']==seq,'schedule coverage');z=check(f,fc['certificate']);fixed[frozenset(J)]=parse(z);count+=z['certificates'];exact+=z['exact']
    # Transfer is valid because scenario restrictions keep the entire physical process and decoder menu.
    tr=transfer(raw,jobs,Js);out,vs,tight=levels(raw,n,tau,tol)
    out.update(dimension=len(spec['g'][0]),decoders=len(a),subfamilies=len(Js),certificates=count,exact=exact,dual_support_transfers=tr,subfamily_bounds={key(sorted(J)):dict(bounds=None if f else [d,u],status='infeasible' if f else 'unresolved' if u is None else 'optimal' if d==u else 'interval') for J,(d,u,f) in tight.items()})
    if compare:
        ft=transfer(fixed,jobs,Js,True);z,fv,_=levels(fixed,n,tau,tol);out.update(open_loop=z,profile_gain=[difference(x,y) for x,y in zip(vs,fv)],fixed_transfers=ft)
    # Analytic laws for common unconstrained policy space only. L1 terminal loss decomposes by coordinate.
    laws=[];q=plan_count(t) if t is not None else 0; reduced=(t is not None and spec['expected_budget'] is None and spec['gamma']==0 and static_tree(t));q_eff=plan_count(remove_stops(t)) if reduced else q;r=1 if is_l1(spec['g'],spec['facets']) else len(spec['g'][0]);out.update(plan_count=q,effective_plan_count=q_eff,local_support=r+1)
    if q and spec['expected_budget'] is None:
        M=max(value(x,g,F)/s for x in a for g,F,s in zip(spec['g'],spec['facets'],spec['s']))+spec['gamma']*maxpath(t)
        for ell in range(1,n+1):
            D=vs[ell-1][0]
            for k in range(1,ell+1):
                b=D*ratio(k,ell,q_eff*(r+1)) if k<ell else D
                sep=D*separated_ratio(k,ell,q_eff,r) if k<ell else D
                ad=max(Q(0),(ell*D-(ell-k)*M)/k);lower=max(b,sep,ad)
                need(vs[k-1][1] is None or lower<=vs[k-1][1],'vector cardinal law contradiction');laws.append(dict(k=k,ell=ell,binomial=b,separated=sep,additive=ad,lower=lower))
        h=rank(spec['initial'],len(spec['g']));out['rank_saturation']=h
        if out['critical_order'] is not None:
            lo,hi=out['critical_order'];need(lo<=h,'rank saturation contradiction');out['critical_order']=[lo,min(hi,h)]
    out['laws']=laws;return out


def verify_vector_adaptive(o):
    need(set(o)=={'kind','model','decoders','compare_open_loop','threshold','tol','subproblems','summary'},'vector adaptive profile fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'vector adaptive summary mismatch');return r
