"""Rational kernels with explicit syntactic denominator guards, exact native CAD.
No floating-point decision; every reported result is replayed from the raw model.
"""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .exact_real_contract import poly,ser,const,var,plus,times,atom,conj,disj
from .polynomial_average_contract import (Algebra,validate,entry,settings,eval_poly,rational_truth,fixed as polynomial_fixed,combine,compare,endpoints,formula_size)
from .cad_contract import raw_eliminate,affine_reduce,run,endpoint
from .cad_core import CAD,CADLimit,encode
from .verify_infinite import linear_solve

KINDS={'rational_kernel_average','rational_kernel_discounted','rational_kernel_fixed','rational_kernel_synthesis','rational_kernel_guarantee'}

def fraction_entry(v,d):
    if isinstance(v,dict):
        need(set(v)=={'numerator','denominator'},'rational entry fields')
        n,den=entry(v['numerator'],d),entry(v['denominator'],d)
        need(bool(den),'identically zero denominator')
        return n,den
    return entry(v,d),const(d,1)

def validate_raw(raw):
    # Reuse shape and criterion validation without pretending rational entries are polynomials.
    d=raw['dimension'];need(type(d)is int and 1<=d<=6,'rational parameter dimension 1..6')
    need(raw['pole_policy'] in ('reject','exclude'),'pole policy')
    discount=raw.get('discount');need(discount is None or 0<=rat(discount)<1,'discount in [0,1)')
    need(discount is None or raw['criterion']=='average_stage','discounted route is expected stage payoff only')
    P,mu,R=raw['transitions'],raw['initial'],raw['rewards']
    validate(dict(raw,transitions=[[0 for v in r] for r in P],initial=[0 for v in mu],rewards=[[0 for v in r] for r in R]))
    return [[fraction_entry(v,d) for v in r] for r in P],[fraction_entry(v,d) for v in mu],[[fraction_entry(v,d) for v in r] for r in R]

def guards(P,mu,R):
    fs=[atom(den,'ne') for row in P+[mu]+R for n,den in row if any(any(e) for e in den)]
    return conj(*{canonical(f):f for f in fs}.values())

def prepare(raw):
    P,mu,R=validate_raw(raw);d=raw['dimension'];A=Algebra(d,raw['max_pieces'])
    defined=guards(P,mu,R)
    def e(x):return A.cancel(A.expr(x[0])/A.expr(x[1]))
    Pe=[[e(v) for v in r] for r in P];me=[e(v) for v in mu];Re=[[e(v) for v in r] for r in R]
    # Denominator signs may vary. sign(n/d) = sign(n*d) for d!=0.
    def signpoly(v):
        n,den=v.as_numer_denom();return A.sparse(n*den)
    proxy=[[signpoly(v) for v in r] for r in Pe]
    valid=conj(*(A.relation(v,'ge') for row in Pe+[me] for v in row),*(A.relation(sum(row)-1,'eq') for row in Pe+[me]))
    domain=conj(raw['domain'],defined) if raw['pole_policy']=='exclude' else raw['domain']
    return A,Pe,me,Re,proxy,defined,valid,domain

def support_partition(raw,P,defined,valid):
    d=raw['dimension'];C=CAD(d,list(range(d)),raw['limits']);edges=[(i,j) for i,r in enumerate(P) for j,p in enumerate(r) if i!=j and p]
    def compile(f):
        op=f['op']
        if op=='atom':
            e=C.expr(poly(f['poly'],d));C.add(e);return (op,e,f['relation'])
        if op in ('true','false'):return (op,)
        if op=='not':return (op,compile(f['arg']))
        return (op,tuple(compile(a) for a in f['args']))
    def truth(f,x):
        op=f[0]
        if op=='atom':
            z=C._sign(f[1],x);return {'eq':z==0,'ne':z!=0,'lt':z<0,'le':z<=0,'gt':z>0,'ge':z>=0}[f[2]]
        if op in ('true','false'):return op=='true'
        if op=='not':return not truth(f[1],x)
        if op=='and':return all(truth(a,x) for a in f[1])
        if op=='or':return any(truth(a,x) for a in f[1])
        return not truth(f[1][0],x) or truth(f[1][1],x)
    domain=compile(raw['domain']);defined=compile(defined);valid=compile(valid);es=[C.expr(P[i][j]) for i,j in edges]
    for e in es:C.add(e)
    levels=C.project();C.lift(levels,lambda x:truth(domain,x),[],d)
    cert=dict(projection=[[C.sparse(p,k+1) for p in row] for k,row in enumerate(levels)],cells=C.cells)
    groups={};bad=None;failure=None
    for _,ok,x in C.free_cells:
        if not ok:continue
        if not truth(defined,x):bad=[encode(v) for v in x];failure='undefined_kernel';break
        if not truth(valid,x):bad=[encode(v) for v in x];failure='invalid_kernel';break
        mask=tuple(C._sign(e,x)>0 for e in es)
        if mask not in groups:groups[mask]=[encode(v) for v in x]
        if len(groups)>raw['max_strata']:raise CADLimit('support stratum cap')
    return edges,groups,bad,failure,cert


def compile_pieces(raw):
    A,P,mu,R,proxy,defined,valid,domain=prepare(raw)
    edges,groups,bad,failure,support=support_partition(dict(raw,domain=domain),proxy,defined,valid)
    cert=dict(denominator_guards=defined,effective_domain=domain,stochasticity=valid,support=support,strata=[])
    if failure:return failure,[],cert,bad
    if not groups:return 'infeasible',[],cert,None
    varying=[len({mask[i] for mask in groups})>1 for i in range(len(edges))]
    output=[];d=raw['dimension'];beta=raw.get('discount')
    for mask,sample in sorted(groups.items()):
        fs=[atom(proxy[i][j],'gt' if on else 'eq') for (i,j),on,change in zip(edges,mask,varying) if change]
        fs=list({canonical(f):f for f in fs}.values());base=conj(domain,*fs)
        if beta is None:
            cs,pi,w,g=A.statistics(P,mu,R,edges,mask)
            if raw['criterion']=='average_stage':
                weights=[A.cancel(w[k]*pi[k][j]) for k,C in enumerate(cs) for j in range(len(C))]
                pieces=A.weighted(weights,[A.payoff(R[i],raw['objective']) for C in cs for i in C])
            else:pieces=A.risk(w,[A.payoff(v,raw['objective']) for v in g],raw['criterion'],A.rat(raw['alpha']),A.rat(raw['threshold']))
            stats=dict(classes=cs,stationary=[[A.rational_object(v) for v in row] for row in pi],absorption=[A.rational_object(v) for v in w],gains=[[A.rational_object(v) for v in row] for row in g])
        else:
            # (1-beta) mu^T (I-beta P)^(-1); solve transposed system.
            b=A.rat(beta);n=len(mu);M=[[int(i==j)-b*P[j][i] for j in range(n)] for i in range(n)]
            weights=list(A.solve(M,[[(1-b)*v] for v in mu]));pieces=A.weighted(weights,[A.payoff(row,raw['objective']) for row in R]);stats=dict(discounted_occupation=[A.rational_object(v) for v in weights])
        pieces=[([f for f in c if f['op']!='true'],v) for c,v in pieces if not any(f['op']=='false' for f in c)]
        item=dict(support=[list(e) for e,on in zip(edges,mask) if on],sample=sample,base=base,**stats,pieces=[dict(conditions=c,value=A.rational_object(v)) for c,v in pieces]);cert['strata'].append(item)
        output.append((base,pieces))
    return 'ready',output,cert,None

def compute(raw):
    validate_raw(raw);d=raw['dimension'];cert=None;summary=dict(status='unknown',minimum=None,maximum=None,states=len(raw['transitions']),parameters=d,strata=0,completed_strata=0,pole_policy=raw['pole_policy'],certificates=1,exact=0)
    try:
        status,regions,cert,bad=compile_pieces(raw);summary['strata']=len(regions)
        if status!='ready':return summary|dict(status=status,invalid_parameter=bad,exact=1),cert
        A=Algebra(d,raw['max_pieces']);mins=[];maxs=[]
        for item,(base,pieces) in zip(cert['strata'],regions):
            if len(pieces)==1 and not pieces[0][0] and pieces[0][1].is_Rational:
                v=pieces[0][1];lo=hi=dict(status='optimal',value={'rational':Q(int(v.p),int(v.q))},attainment='attained');item.update(range_method='constant',elimination=None,cad=None)
            else:
                f=A.value_formula(base,pieces);dd,ff,zz=affine_reduce(d+1,f,ser(var(d+1,d)),keep_coordinate=True)
                target=next(i for i in range(dd) if poly(zz,dd)==var(dd,i));q=raw_eliminate(dd,ff,free_variables=[target],limits=raw['limits']);lo,hi,r,c=endpoints(q);item.update(range_method='cad',elimination=r,cad=c)
                if lo is None:raise CADLimit('value CAD: '+r['reason'])
            item.update(minimum=lo,maximum=hi);mins.append(lo);maxs.append(hi);summary['completed_strata']+=1
        lo,hi=combine(mins,'min'),combine(maxs,'max');opt={}
        for key,e,es in [('minimum',lo,mins),('maximum',hi,maxs)]:
            try:opt[key]=[] if e['attainment']!='attained' else [dict(stratum=i,formula=A.optimum_region(*regions[i],e['value'])) for i,a in enumerate(es) if a['status']=='optimal' and a['attainment']=='attained' and compare(a['value'],e['value'])==0]
            except CADLimit:opt[key]=None
        return summary|dict(status='optimal',minimum=lo,maximum=hi,optimizer_regions=opt,exact=1),cert
    except CADLimit as e:return summary|dict(reason=str(e)),cert

def fixed(raw,point):
    P,mu,R=validate_raw(raw);x=list(map(rat,point));need(len(x)==raw['dimension'] and rational_truth(raw['domain'],x),'point outside domain')
    def value(pair):
        n,den=pair;z=eval_poly(den,x);need(z!=0,'undefined rational entry at point');return eval_poly(n,x)/z
    P=[[value(v) for v in r] for r in P];mu=[value(v) for v in mu];R=[[value(v) for v in r] for r in R]
    need(all(min(row)>=0 and sum(row)==1 for row in P+[mu]),'invalid stochastic point')
    if raw.get('discount') is None:
        return polynomial_fixed(dict(raw,transitions=P,initial=mu,rewards=R),point)
    n=len(mu);b=rat(raw['discount']);weights=linear_solve([[Q(int(i==j))-b*P[j][i] for j in range(n)] for i in range(n)],[(1-b)*v for v in mu]);obj=raw['objective']
    def payoff(v):return v[0] if obj=='stage' else v[0]-v[1] if obj=='difference' else max(v)-min(v) if obj=='spread' else max(Q(0),v[0]-min(v[1:]))
    return dict(value=sum(w*payoff(r) for w,r in zip(weights,R)),occupation=weights,certificates=1,exact=1)

def joint(raw,threshold=None):
    # Cartesian policy/nature domains only. Excluding poles could create policy-dependent
    # nature sets, which is a different game; never silently perform that operation.
    from .policy_parameter_contract import base_model,bound_formula,embed_formula,imply,simplify
    m,A,B=base_model(raw);m.update(pole_policy='reject',discount=raw.get('discount'));validate_raw(m);d=m['dimension'];a=raw['policy_dimension'];p=list(range(a));t=list(range(a,d));z=var(d+1,d)
    out=dict(status='unknown',values={},certificates=1,exact=0);cert=dict(partition=None,queries={})
    try:
        status,regions,cert['partition'],bad=compile_pieces(m)
        if status!='ready':return out|dict(status=status,invalid_parameter=bad,exact=1),cert
        alg=Algebra(d,m['max_pieces']);pieces=[(conj(base,*c),alg.rational_object(v)) for base,ps in regions for c,v in ps];need(bool(pieces),'empty value relation')
        AA=embed_formula(A,d,d+1,0);BB=embed_formula(B,d,d+1,0);upper=bound_formula(pieces,d,True);lower=bound_formula(pieces,d,False);q=lambda k,v:dict(kind=k,variables=v)
        if threshold is not None:
            # Rational threshold. Eliminate nature variables; leave policy coordinates free.
            from .policy_parameter_contract import restrict_formula
            f=conj(A,imply(B,restrict_formula(upper,d+1,list(range(d)),{d:rat(threshold)})))
            qe=raw_eliminate(d,simplify(f,d),[q('forall',t)],p,m['limits']);r,c,_=run(qe);cert['queries']['guarantee']=dict(query=qe,cad=c,summary=r)
            return dict(status=r['status'],formula=r['formula'],certificates=2,exact=1+r['exact']),cert
        for order in raw['orders']:
            if order=='cooperative':f=conj(AA,BB,upper);qs=[q('exists',p+t)];sense='min'
            elif order=='robust':f=conj(AA,imply(BB,upper));qs=[q('exists',p),q('forall',t)];sense='min'
            else:f=conj(BB,imply(AA,lower));qs=[q('exists',t),q('forall',p)];sense='max'
            qe=raw_eliminate(d+1,simplify(f,d+1),qs,[d],m['limits']);r,c,e=endpoint(qe,sense);cert['queries'][order]=dict(query=qe,cad=c,summary=e)
            if r['status']=='infeasible':r=dict(r,status='unbounded',direction='positive' if sense=='min' else 'negative',attainment='not_attained')
            elif r['status']=='unbounded':r=dict(r,direction='negative' if sense=='min' else 'positive')
            out['values'][order]=r;out['certificates']=1+len(out['values']);out['exact']=1+sum(v['exact'] for v in out['values'].values())
        return out|dict(status='optimal' if all(r['status'] in ('optimal','unbounded') for r in out['values'].values()) else 'unknown',certificates=1+len(out['values']),exact=1+sum(r['exact'] for r in out['values'].values())),cert
    except CADLimit as e:return out|dict(reason=str(e)),cert

def verify(job):
    k=job['kind'];need(k in KINDS,'rational kernel kind');raw=job['model']
    if k=='rational_kernel_fixed':r,c=fixed(raw,job['point']),None
    elif k=='rational_kernel_synthesis':r,c=joint(raw)
    elif k=='rational_kernel_guarantee':rat(raw['threshold']);r,c=joint(raw['base'],raw['threshold'])
    else:
        need((raw.get('discount') is None)==(k=='rational_kernel_average'),'criterion kind mismatch');r,c=compute(raw)
    need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'rational kernel replay mismatch');return r
