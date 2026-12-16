"""Compile finite dynamic SCM estimands into real closed field sentences.
No rational feasible seed is required. Every prefix path is accounted for.
"""
from fractions import Fraction as Q
from .protocol import need,canonical
from .dynamic_causal_contract import Problem
from .exact_real_contract import (var,const,plus,scale,times,ser,atom,conj,disj,poly,verify as verify_real)

def compile_problem(raw,kind):
    P=Problem(raw,'audit' if kind in ('audit','feasibility') else 'game' if kind=='game' else 'bounds');base=P.M.D;extra=0 if kind=='feasibility' else len(P.scores) if kind=='game' else 1;d=max(1,base+extra);zero=(0,)*d;dom=[];offset=0
    for k in P.M.dims:
        row={}
        for i in range(offset,offset+k):v=var(d,i);dom.append(atom(v,'ge'));row=plus(row,v)
        dom.append(atom(plus(row,const(d,-1))));offset+=k
    if base+extra==0:dom.append(atom(var(d,0)))
    def moment(fun):
        r={}
        for e,f,z,k,c in P.bank:
            v=fun(f,z,k)
            if v:
                key=tuple(e)+(0,)*(d-base);r[key]=r.get(key,Q(0))+c*v
        return {k:v for k,v in r.items() if v}
    moments=[]
    for i,(typ,s,a,b) in enumerate(P.cs):
        if typ=='score':p=moment(lambda f,z,k:f[i][0])
        else:
            v=[moment(lambda f,z,k,j=j:f[i][j]) for j in range(4)];p=plus(times(v[0],v[1]),times(v[2],v[3]),-1)
        moments.append((p,a,b))
    if kind=='audit':
        t=var(d,base);dom.append(atom(t,'ge'))
        for p,a,b in moments:
            dom.extend([atom(plus(plus(p,const(d,-a)),t),'ge'),atom(plus(plus(scale(p,-1),const(d,b)),t),'ge')])
        return d,conj(*dom),ser(t),P
    for p,a,b in moments:dom.extend([atom(plus(p,const(d,-a)),'ge'),atom(plus(const(d,b),p,-1),'ge')])
    if kind=='feasibility':return d,conj(*dom),None,P
    if kind=='game':
        # Mechanism constraints have no dependence on learner weights.
        scores=[moment(lambda f,z,k,j=j:z[j]) for j in range(len(P.scores))];return d,conj(*dom),scores,P
    r=var(d,base);N=moment(lambda f,z,k:z if k else 0);D=moment(lambda f,z,k:int(k));o=P.objective
    if o['kind']=='conditional':
        dom.append(atom(plus(D,const(d,-P.floor)),'ge'));dom.append(atom(plus(times(r,D),N,-1)))
    elif o['kind']=='mean':dom.append(atom(plus(r,N,-1)))
    else:
        phis=[plus(const(d,t),scale(moment(lambda f,z,k,t=t:max(Q(0),z-t)),1/P.alpha)) for t in P.support]
        dom.extend(atom(plus(p,r,-1),'ge') for p in phis);dom.append(disj(*(atom(plus(p,r,-1)) for p in phis)))
    return d,conj(*dom),ser(r),P

def game_formula(raw):
    d,mechanism,scores,P=compile_problem(raw,'game');base=P.M.D;w=[var(d,base+i) for i in range(len(scores))];total={};loss={}
    for p,s in zip(w,scores):total=plus(total,p);loss=plus(loss,times(p,s))
    learner=conj(*(atom(x,'ge') for x in w),atom(plus(total,const(d,-1))))
    f=conj(learner,dict(op='implies',args=[mechanism,atom(plus(const(d,Q(raw['threshold'])),loss,-1),'ge')]))
    qs=[dict(kind='exists',variables=list(range(base,d)))];
    if base:qs.append(dict(kind='forall',variables=list(range(base))) )
    return d,f,qs

def summary(j):
    raw=j['model'];kind=raw['analysis'];need(kind in ('feasibility','audit','bounds','game'),'dynamic exact analysis');inner=j['inner'];t=raw['timeout_ms']
    if kind=='game':
        # Exclude vacuous robust feasibility over an empty mechanism family.
        d0,F0,_,_=compile_problem(raw,'game');fjob=j['feasibility'];need(fjob['kind']=='exact_real_decision' and canonical(fjob['model'])==canonical(dict(dimension=d0,formula=F0,quantifiers=None,timeout_ms=t)),'game feasibility binding');fr=verify_real(fjob);need(fr['truth'] is True,'game requires nonempty mechanism family');d,f,qs=game_formula(raw);m=dict(dimension=d,formula=f,quantifiers=qs,timeout_ms=t);need(inner['kind']=='exact_real_decision','game inner kind')
    else:
        d,f,obj,P=compile_problem(raw,kind)
        if kind=='feasibility':m=dict(dimension=d,formula=f,quantifiers=None,timeout_ms=t);need(inner['kind']=='exact_real_decision','feasibility inner kind')
        else:m=dict(dimension=d,domain=f,objective=obj,sense='min' if kind=='audit' else raw['sense'],timeout_ms=t);need(inner['kind']=='exact_real_optimize','optimization inner kind')
    need(canonical(inner['model'])==canonical(m),'compiled algebraic problem mismatch');r=verify_real(inner);return dict(r,analysis=kind,dimension=d,certificates=r['certificates']+(1 if kind=='game' else 0),exact=r['exact']+(1 if kind=='game' else 0))

def profile_summary(j):
    from itertools import combinations
    from .exact_real_backend import compare_values,subtract_values
    raw=j['model'];n=len(raw['constraints']);need(1<=n<=5,'dynamic exact profile size');checks=j['checks'];i=0;levels=[];count=exact=0;zero={'rational':Q(0)}
    for k in range(1,n+1):
        vals=[]
        for J in combinations(range(n),k):
            need(i<len(checks),'dynamic exact profile coverage');c=checks[i];i+=1;need(c['kind']=='exact_dynamic_causal' and canonical(c['model'])==canonical(raw|{'constraints':[raw['constraints'][j] for j in J]}),'dynamic profile subproblem');r=verify_real(c);count+=r['certificates'];exact+=r['exact'];vals.append(r['value'] if r['status']=='optimal' else None)
        if any(v is None for v in vals):levels.append(None)
        else:
            m=vals[0]
            for v in vals[1:]:
                if compare_values(v,m,raw['timeout_ms'])>0:m=v
            levels.append(m)
    need(i==len(checks),'extra dynamic profile checks');critical=None
    for i,v in enumerate(levels):
        if v is None:break
        if compare_values(v,zero,raw['timeout_ms'])>0:critical=i+1;break
    excess=subtract_values(levels[-1],levels[min(1,n-1)],raw['timeout_ms']) if levels[-1] is not None and levels[min(1,n-1)] is not None else None
    return dict(levels=levels,critical_order=critical,collective_excess=excess,certificates=count+1,exact=exact+int(all(x is not None for x in levels)))
