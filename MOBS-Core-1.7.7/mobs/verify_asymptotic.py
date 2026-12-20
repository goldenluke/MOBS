"""Solver-free average and infinite cardinal verification."""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need,canonical
from .adaptive_contract import rat
from .asymptotic_contract import (prepare_average,blind_phase_data,check_genie,check_robust_tail,fixed_tail,prefix_value,segment_menu_values)
from .robust_infinite_contract import stage_cap,validate_policy
from .infinite_contract import dot
from .verify_cardinal_law import ratio,compress
from .profile_contract import key


def probability(v,n):
    need(isinstance(v,list) and len(v)==n,'simplex dimension');v=list(map(rat,v));need(min(v)>=0 and sum(v)==1,'simplex');return v


def phase_values(data,policy,prior):
    L,T,R=data;need(isinstance(policy,list) and len(policy)==L,'phase coverage');p=[probability(w,len(T)) for w in policy];a=probability(prior,len(R))
    values=[sum(dot(w,v) for w,v in zip(p,row))/L for row in R]
    D=sum(min(sum(a[i]*R[i][j][d] for i in range(len(R))) for d in range(len(T))) for j in range(L))/L
    return D,values


def blind_witness_lower(spec,G,certs):
    need(isinstance(certs,list) and len(certs)<=len(G)+1,'blind witness count');D=Q(0)
    for c in certs:
        need(set(c)=={'models','prior'},'blind witness fields');J=c['models'];need(isinstance(J,list) and J and all(type(j)is int and 0<=j<len(G) for j in J) and sorted(set(J))==J,'blind witness indices');data=blind_phase_data(spec|{'ambiguity':'fixed'},[G[j] for j in J]);need(data is not None,'nonblind witness');L,T,R=data;a=probability(c['prior'],len(R));D=max(D,sum(min(sum(a[i]*R[i][j][d] for i in range(len(R))) for d in range(len(T))) for j in range(L))/L)
    return D


def summarize_average(o):
    need(set(o)=={'kind','model','certificate','summary'},'average job fields');spec,G,nodes,choices,C=prepare_average(**o['model']);need(canonical(spec)==canonical(o['model']),'average model normalization');c=o['certificate'];cap=stage_cap(spec);N=len(spec['initial']);a=spec['ambiguity'];phase=blind_phase_data(spec,G)
    if c.get('mode')=='phase':
        need(phase is not None and set(c)=={'mode','policy','prior'},'invalid phase certificate');D,values=phase_values(phase,c['policy'],c['prior']);U=max(values);phase_count=phase[0];tail_eq=None;bias=None;genie_bias=None;method='blind-phase reduction';scenario_lower=None
        scenario_upper=[max(values[i::N]) for i in range(N)]
    else:
        mode=c.get('mode');need(mode in ('controller','segment-menu') and set(c)=={'mode','policy','tails','genie','blind_witnesses'},'average controller certificate');need(isinstance(c['genie'],list) and len(c['genie'])==len(G),'genie model coverage')
        p=validate_policy(spec,nodes,choices,C,c['policy']) if mode=='controller' else probability(c['policy'],len(C))
        gs=[check_genie(spec,B,v) for B,v in zip(G,c['genie'])];scenario_lower=[max(dot(w,g) for g,h in gs) for w in spec['initial']];D=max(scenario_lower);genie_bias=max(h for g,h in gs);phase_count=None
        D=max(D,blind_witness_lower(spec,G,c['blind_witnesses']))
        if mode=='segment-menu':
            need(a=='segment' and c['tails'] is None,'segment menu only');tables=segment_menu_values(spec,C);scenario_upper=[max(dot(p,tab[i]) for tab in tables) for i in range(N)];bias=None;tail_eq=None;method='persistent segment support envelope'
        elif a=='fixed':
            need(c['tails'] is None,'fixed gains recomputed');tv=[[fixed_tail(spec,T,B) for T in C] for B in G];values=[prefix_value(spec,nodes,choices,p,[v for v,h in ts],B) for B,ts in zip(G,tv)];scenario_upper=[max(r[i] for r in values) for i in range(N)];bias=max(h for ts in tv for v,h in ts);tail_eq=len(G)*len(C);method='persistent finite controller'
        else:
            need(isinstance(c['tails'],list) and len(c['tails'])==len(C),'robust gain coverage');tv=[check_robust_tail(spec,T,t) for T,t in zip(C,c['tails'])];scenario_upper=prefix_value(spec,nodes,choices,p,[v for v,h,e in tv]);bias=max(h for v,h,e in tv);tail_eq=sum(e for v,h,e in tv);method='rectangular relaxation' if a=='segment' else 'rectangular disclosed-controller bound'
        U=max(scenario_upper)
    need(0<=D<=U<=cap,'average global bounds')
    uniform=[D,cap if method=='persistent segment support envelope' else U]
    time_allowance=None if bias is None else spec['horizon']*cap+bias
    return dict(status='optimal' if D==U else 'interval',bounds=[D,U],uniform_average_bounds=uniform,uniform_time_allowance=time_allowance,gap=U-D,certificates=1,exact=int(D==U),criterion='sup-model limsup expected Cesaro',method=method,scenario_upper=scenario_upper,scenario_lower=scenario_lower,phase_count=phase_count,tail_equalities=tail_eq,bias_span_upper=bias,genie_bias_span=genie_bias,stage_cap=cap,controllers=len(C),witness_models=len(G),nodes=len(nodes),ambiguity=a)


def verify_average(o):
    r=summarize_average(o);need(canonical(r)==canonical(o['summary']),'average summary mismatch');return r


def orders(n,full):return [J for k in range(1,n+1) for J in combinations(range(n),k)] if full else [tuple(range(n))]


def law_factor(k,l,q):
    if k==l:return Q(1)
    return ratio(k,l,2*q)


def discount_law(k,l,b,M,D,A):
    # Each truncated H-stage problem has q acquisition plans for H-1 informative steps.
    # With a single action q=1 for every H, so the tail limit gives an exact infinite law.
    if k==l:return D
    if len(A)==1:return ratio(k,l,2)*D
    q=1;out=Q(0)
    for H in range(1,65):
        if 2*q>k:break
        out=max(out,law_factor(k,l,q)*max(Q(0),D-M*b**H))
        q=sum(q**len(v['outcomes']) for v in A.values())
    return out


def transferred_prior(job,J):
    # A prior on model-scenario pairs may be compressed preserving each model's initial masses.
    c=job['certificate'];spec=job['model'];I=[list(map(rat,w)) for w in spec['initial']];n=len(I);p=c.get('prior')
    if p is None:return None
    p=list(map(Q,p));need(len(p)%n==0,'prior block size');S=set()
    for start in range(0,len(p),n):
        z=compress(p[start:start+n],I)
        S.update(J[i] for i,w in enumerate(z) if w)
    return tuple(sorted(S))


def bridge(spec,r,b):
    # Uniform finite-controller upper and genie lower; no exchange of limits.
    if r['bias_span_upper'] is None:return None
    M=stage_cap(spec);H=spec['horizon'];D=max(r['scenario_lower']);e=1-b
    return [b*max(Q(0),D-e*r['genie_bias_span']),min(M,M*(1-b**H)+b**H*(r['bounds'][1]+e*r['bias_span_upper']))]


def aggregate(raw,n,M,full,phase,A,b=None,transfers=()):
    """Use only lower witnesses and common-policy upper bounds. No assumed convergence."""
    L=[];U=[]
    for k in range(1,n+1):
        L.append(max([Q(0)]+[d for J,(d,u) in raw.items() if len(J)<=k]));U.append(max(u for J,(d,u) in raw.items() if len(J)<=k) if full or k==n else raw[tuple(range(n))][1])
    for J,d in transfers:
        for k in range(len(J),n+1):L[k-1]=max(L[k-1],d)
    base=L.copy();records=[]
    for k in range(1,n+1):
        for l in range(k,n+1):
            D=base[l-1];ad=max(Q(0),(l*D-(l-k)*M)/k)
            mult=ratio(k,l,2)*D if (phase or len(A)==1) and k>=2 else Q(0)
            if b is not None:mult=discount_law(k,l,b,M,D,A)
            if max(ad,mult)>L[k-1]:L[k-1]=max(ad,mult);records.append(dict(order=k,source=l,additive=ad,multiplicative=mult))
    for k in range(1,n):L[k]=max(L[k],L[k-1])
    for k in reversed(range(n-1)):U[k]=min(U[k],U[k+1])
    need(all(d<=u for d,u in zip(L,U)),'cardinal law contradicts upper bound');dn,un=L[-1],U[-1]
    lo=next(k for k in range(1,n+1) if U[k-1]>=dn);hi=next(k for k in range(1,n+1) if L[k-1]>=un) if dn==un else n
    return dict(levels=[dict(order=k,bounds=[d,u],status='optimal' if d==u else 'interval') for k,(d,u) in enumerate(zip(L,U),1)],bounds=[dn,un],status='optimal' if dn==un else 'interval',critical_order=[lo,hi],collective_gap=([Q(0),Q(0)] if n<=2 else [max(Q(0),dn-U[1]),un-L[1]]),law_transfers=records,dual_transfers=[dict(support=list(J),lower=d) for J,d in transfers],exact_levels=sum(d==u for d,u in zip(L,U)))


def summarize_profile(o):
    from .verify import verify_job
    need(set(o)=={'kind','model','discounts','full','subproblems','summary'},'asymptotic profile fields');spec,G,*_=prepare_average(**o['model']);need(canonical(spec)==canonical(o['model']),'profile model normalization');n=len(spec['initial']);full=o['full'];need(type(full)is bool and (not full or n<=8),'full profile limit');bs=list(map(rat,o['discounts']));need(len(bs)<=8 and len(set(bs))==len(bs) and all(0<=b<1 for b in bs),'discount list');Js=orders(n,full);sub=o['subproblems'];need(set(sub)=={key(J) for J in Js},'subfamily coverage');raw={};uniform_raw={};disc={b:{} for b in bs};tr=[];dt={b:[] for b in bs};bridges={b:[] for b in bs};cnt=exact=0;cap=stage_cap(spec)
    for J in Js:
        v=sub[key(J)];m=spec|{'initial':[spec['initial'][i] for i in J]};need(set(v)=={'average','discounted'} and len(v['discounted'])==len(bs),'regime coverage');job=v['average'];need(job['kind']=='robust_average' and canonical(job['model'])==canonical(m),'average subfamily mismatch');r=verify_job(job);raw[J]=tuple(map(Q,r['bounds']));uniform_raw[J]=tuple(map(Q,r['uniform_average_bounds']));cnt+=r['certificates'];exact+=r['exact'];avgr=r
        S=transferred_prior(job,J)
        if S and len(S)<len(J):tr.append((S,raw[J][0]))
        if r['scenario_lower'] is not None:
            tr.extend(((J[i],),Q(v)) for i,v in enumerate(r['scenario_lower']) if v)
        for b,job in zip(bs,v['discounted']):
            need(job['kind']=='robust_infinite' and canonical(job['model'])==canonical(m|{'discount':b}),'discount subfamily mismatch');r=verify_job(job);disc[b][J]=tuple((1-b)*Q(x) for x in r['bounds']);cnt+=r['certificates'];exact+=r['exact'];S=transferred_prior(job,J)
            if S and len(S)<len(J):dt[b].append((S,disc[b][J][0]))
            B=bridge(spec,avgr,b)
            if B is not None:
                d,u=disc[b][J];disc[b][J]=(max(d,B[0]),min(u,B[1]));need(disc[b][J][0]<=disc[b][J][1],'Abel bridge inconsistency');bridges[b].append(dict(subfamily=list(J),bounds=B))
    phase=blind_phase_data(spec,G) is not None;av=aggregate(raw,n,cap,full,phase,spec['models'][0],transfers=tr);uniform=aggregate(uniform_raw,n,cap,full,phase,spec['models'][0],transfers=tr);dr=[dict(discount=b,bridge=bridges[b],**aggregate(disc[b],n,cap,full,False,spec['models'][0],b,dt[b])) for b in bs]
    return dict(**av,average=av,uniform_average=uniform,discounted_normalized=dr,subfamilies=len(Js),scenario_count=n,stage_cap=cap,certificates=cnt,exact=exact,phase_law=phase,single_plan_law=phase or len(spec['models'][0])==1)


def verify_asymptotic_profile(o):
    r=summarize_profile(o);need(canonical(r)==canonical(o['summary']),'asymptotic profile summary mismatch');return r
