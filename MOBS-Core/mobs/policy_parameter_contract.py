"""Joint asymptotic policy/parameter synthesis by support-stratified real QE.
Nature chooses one fixed parameter, not a history-adaptive transition row.
All claimed endpoints are replayed by the native CAD, not Z3.
"""
from fractions import Fraction as Q
from .protocol import need, canonical
from .adaptive_contract import rat
from .exact_real_contract import poly, ser, const, var, plus, times, scale, atom, conj, disj, compile_formula
from .polynomial_average_contract import (Algebra, validate, support_partition, sum_poly, settings, entry, valid_formula, compare, fixed, formula_size)
from .cad_contract import raw_eliminate, run, endpoint
from .cad_core import CADLimit

KINDS={'policy_parameter_average','fsc_parameter_average','policy_parameter_profile'}
ORDERS=('cooperative','robust','informed')

def embed(p,d,offset):
    return {tuple([0]*offset+list(e)+[0]*(d-offset-len(e))):v for e,v in p.items()}

def embed_formula(f,old,d,offset):
    if f['op']=='atom':return dict(f,poly=ser(embed(poly(f['poly'],old),d,offset)))
    if f['op']=='not':return dict(f,arg=embed_formula(f['arg'],old,d,offset))
    if 'args' in f:return dict(f,args=[embed_formula(a,old,d,offset) for a in f['args']])
    return f

def imply(a,b):return dict(op='implies',args=[a,b])
def neg(a):return dict(op='not',arg=a)

def model(policy_dimension,parameter_dimension,policy_domain,parameter_domain,transitions,initial,rewards,objective='stage',criterion='average_stage',alpha='1/2',threshold=0,orders=None,limits=None,max_strata=64,max_pieces=256):
    return dict(policy_dimension=policy_dimension,parameter_dimension=parameter_dimension,policy_domain=policy_domain,parameter_domain=parameter_domain,transitions=transitions,initial=initial,rewards=rewards,objective=objective,criterion=criterion,alpha=alpha,threshold=threshold,orders=list(ORDERS) if orders is None else orders,**settings(limits,max_strata,max_pieces))

def base_model(raw):
    a,b=raw['policy_dimension'],raw['parameter_dimension'];need(type(a)is int and type(b)is int and a>=1 and b>=1 and a+b<=6,'policy/parameter dimensions (sum <= 6)')
    for f,k in [(raw['policy_domain'],a),(raw['parameter_domain'],b)]:compile_formula(f,[f'x{i}' for i in range(k)])
    orders=raw['orders'];need(isinstance(orders,list) and orders and len(set(orders))==len(orders) and set(orders)<=set(ORDERS),'synthesis orders')
    d=a+b;A=embed_formula(raw['policy_domain'],a,d,0);B=embed_formula(raw['parameter_domain'],b,d,a)
    m=dict(dimension=d,domain=conj(A,B),**{k:raw[k] for k in ('transitions','initial','rewards','objective','criterion','alpha','threshold','limits','max_strata','max_pieces')})
    return m,A,B

def pieces_of(raw):
    m,A,B=base_model(raw);P,mu,R=validate(m);d=m['dimension'];cert={'support':None,'strata':[]}
    edges,groups,bad,cert['support']=support_partition(m,P,mu)
    if bad is not None:return 'invalid_kernel',[],cert,bad
    if not groups:return 'infeasible',[],cert,None
    alg=Algebra(d,m['max_pieces']);Pe=[[alg.expr(p) for p in row] for row in P];me=[alg.expr(p) for p in mu];Re=[[alg.expr(p) for p in row] for row in R];out=[]
    varying=[len({mask[i] for mask in groups})>1 for i in range(len(edges))]
    for mask,sample in sorted(groups.items()):
        cs,pi,w,g=alg.statistics(Pe,me,Re,edges,mask)
        fs=[atom(P[i][j],'gt' if on else 'eq') for (i,j),on,change in zip(edges,mask,varying) if change];fs=list({canonical(f):f for f in fs}.values())
        if m['criterion']=='average_stage':
            weights=[alg.cancel(w[k]*pi[k][j]) for k,C in enumerate(cs) for j in range(len(C))];pieces=alg.weighted(weights,[alg.payoff(Re[i],m['objective']) for C in cs for i in C])
        else:pieces=alg.risk(w,[alg.payoff(v,m['objective']) for v in g],m['criterion'],alg.rat(m['alpha']),alg.rat(m['threshold']))
        item=dict(support=[list(e) for e,on in zip(edges,mask) if on],sample=sample,classes=cs,stationary=[[alg.rational_object(v) for v in row] for row in pi],absorption=[alg.rational_object(v) for v in w],gains=[[alg.rational_object(v) for v in row] for row in g],pieces=[])
        for cond,v in pieces:
            if any(f['op']=='false' for f in cond):continue
            c=conj(*fs,*(f for f in cond if f['op']!='true'));r=alg.rational_object(v);item['pieces'].append(dict(condition=c,value=r));out.append((c,r))
            if len(out)>m['max_pieces']:raise CADLimit('joint piece cap')
        cert['strata'].append(item)
    need(bool(out),'empty value relation on nonempty domain')
    return 'ready',out,cert,None

def bound_formula(pieces,d,upper):
    # Additional coordinate z at the end. Multiply by denominator squared;
    # sign of n/d-z is sign of (n-z*d)*d, including negative denominators.
    z=var(d+1,d);f=[]
    for c,r in pieces:
        n=embed(poly(r['numerator'],d),d+1,0);den=embed(poly(r['denominator'],d),d+1,0)
        v=times(plus(n,times(z,den),-1),den)
        f.append(conj(embed_formula(c,d,d+1,0),atom(den,'ne'),atom(v,'le' if upper else 'ge')))
    return disj(*f)

def substitute(p,keep,assign):
    out={}
    for e,c in p.items():
        for i,v in assign.items():c*=v**e[i]
        k=tuple(e[i] for i in keep);out[k]=out.get(k,Q(0))+c
    return {k:v for k,v in out.items() if v}

def restrict_formula(f,d,keep,assign):
    if f['op']=='atom':return atom(substitute(poly(f['poly'],d),keep,assign),f['relation'])
    if f['op']=='not':return neg(restrict_formula(f['arg'],d,keep,assign))
    if 'args' in f:return dict(f,args=[restrict_formula(v,d,keep,assign) for v in f['args']])
    return f

def simplify(f,d):
    op=f['op']
    if op=='atom':
        p=poly(f['poly'],d)
        if any(any(e) for e in p):return f
        v=p.get((0,)*d,Q(0));return {'op':'true' if {'eq':v==0,'ne':v!=0,'gt':v>0,'ge':v>=0,'lt':v<0,'le':v<=0}[f['relation']] else 'false'}
    if op in ('true','false'):return f
    if op=='not':
        a=simplify(f['arg'],d);return {'op':'false' if a['op']=='true' else 'true'} if a['op'] in ('true','false') else neg(a)
    if op=='implies':return simplify(disj(neg(f['args'][0]),f['args'][1]),d)
    args=[simplify(v,d) for v in f['args']];yes='true' if op=='and' else 'false';no='false' if op=='and' else 'true'
    if any(a['op']==no for a in args):return {'op':no}
    args=[a for a in args if a['op']!=yes];args=[b for a in args for b in (a['args'] if a['op']==op else [a])];args=list({canonical(a):a for a in args}.values())
    return {'op':yes} if not args else args[0] if len(args)==1 else dict(op=op,args=args)

def is_box(f,d):
    g=conj(*(atom(q,'ge') for i in range(d) for q in (var(d,i),plus(const(d,1),var(d,i),-1))))
    def parts(a):
        a=simplify(a,d);return set(map(canonical,a['args'])) if a['op']=='and' else {canonical(a)}
    return parts(f)==parts(g)

def finite_points(f,d,limits):
    # Use the exact one-dimensional CAD to detect finite rational domains.
    if d!=1:return None
    r,c,C=run(raw_eliminate(d,f,free_variables=[0],limits=limits))
    if C is None:return None
    pts=[]
    for i,(_,ok,x) in enumerate(C.free_cells):
        if not ok:continue
        if i%2==0 or not x[0].is_Rational:return None
        pts.append([Q(int(x[0].p),int(x[0].q))])
    return pts or None

def vertices_for(raw,pieces,group,order):
    # For a single polynomial, extrema over box coordinates can be reduced
    # to vertices by separate convexity (max) or separate concavity (min).
    # The derivative sign test is deliberately sufficient, not necessary.
    from itertools import product
    a,b=raw['policy_dimension'],raw['parameter_dimension'];d=a+b
    domain=raw['policy_domain'] if group=='policy' else raw['parameter_domain'];k=a if group=='policy' else b;offset=0 if group=='policy' else a
    pts=finite_points(domain,k,raw['limits']) if not is_box(domain,k) else None
    if pts is not None:return pts,'finite rational domain'
    if not is_box(domain,k) or 2**k>32:return None,None
    if len(pieces)!=1:return None,None
    c,r=pieces[0];den=poly(r['denominator'],d)
    if simplify(c,d)['op']!='true' or len(den)!=1 or (0,)*d not in den:return None,None
    p=scale(poly(r['numerator'],d),1/den[(0,)*d]);sign=1 if group=='parameter' and order=='robust' else -1
    # A coefficientwise nonnegative second derivative on the nonnegative box
    # is sufficient when the OTHER block is also contained in the box. If
    # derivative is identically zero the other block is unrestricted.
    other=raw['parameter_domain'] if group=='policy' else raw['policy_domain'];od=b if group=='policy' else a
    for i in range(offset,offset+k):
        der=[sign*c*e[i]*(e[i]-1) for e,c in p.items() if e[i]>=2]
        if der and (not is_box(other,od) or min(der)<0):return None,None
    return list(product([Q(0),Q(1)],repeat=k)),'separate convexity/concavity on box'

def dependencies(f,d):
    if f['op']=='atom':return {i for e in poly(f['poly'],d) for i,v in enumerate(e) if v}
    if f['op']=='not':return dependencies(f['arg'],d)
    return set().union(*(dependencies(v,d) for v in f.get('args',[])))

def query(raw,pieces,order):
    m,A,B=base_model(raw);d=m['dimension'];a=raw['policy_dimension'];p=list(range(a));t=list(range(a,d));A=embed_formula(A,d,d+1,0);B=embed_formula(B,d,d+1,0)
    q=lambda kind,vs:dict(kind=kind,variables=vs)
    if order=='cooperative':f=conj(A,B,bound_formula(pieces,d,True));qs=[q('exists',p+t)];sense='min'
    elif order=='robust':f=conj(A,imply(B,bound_formula(pieces,d,True)));qs=[q('exists',p),q('forall',t)];sense='min'
    else:f=conj(B,imply(A,bound_formula(pieces,d,False)));qs=[q('exists',t),q('forall',p)];sense='max'
    # The support CAD has proved BOTH domains nonempty. If the payoff
    # graph is independent of one entire block, omit that block exactly.
    dep=dependencies(simplify(bound_formula(pieces,d,True),d+1),d+1)
    if not dep.intersection(t):
        keep=p+[d];ff=conj(A,bound_formula(pieces,d,True));ff=simplify(restrict_formula(ff,d+1,keep,{i:Q(0) for i in t}),len(keep));qq=[q('exists',list(range(a)))];qe=raw_eliminate(len(keep),ff,qq,[len(keep)-1],m['limits'])
        # Informed sup of a constant inner inf has an attained outer value
        # even if the inner inf is not attained. Use the full query for that
        # order unless the ordinary min is known to be attained.
        if order!='informed':return qe,'min',dict(reason='parameter-independent payoff',removed=t)
    if not dep.intersection(p):
        keep=t+[d];upper=order=='cooperative';ff=conj(B,bound_formula(pieces,d,upper));ff=simplify(restrict_formula(ff,d+1,keep,{i:Q(0) for i in p}),len(keep));qq=[q('exists',list(range(len(t))))]
        if order!='robust':return raw_eliminate(len(keep),ff,qq,[len(keep)-1],m['limits']),'min' if upper else 'max',dict(reason='policy-independent payoff',removed=p)
    if order=='cooperative':
        pts=finite_points(raw['parameter_domain'],len(t),m['limits'])
        if pts is not None:
            keep=p+[d];ff=simplify(disj(*(restrict_formula(f,d+1,keep,dict(zip(t,v))) for v in pts)),len(keep));return raw_eliminate(len(keep),ff,[q('exists',list(range(a)))],[len(keep)-1],m['limits']),sense,dict(reason='finite rational nature domain',vertices=pts,removed=t)
    # Remove the inner block by exact finite-domain or box-vertex reduction.
    group='parameter' if order=='robust' else 'policy';block=t if group=='parameter' else p
    pts,reason=vertices_for(raw,pieces,group,order)
    if pts is not None:
        keep=[i for i in range(d+1) if i not in block];forms=[restrict_formula(f,d+1,keep,dict(zip(block,v))) for v in pts];ff=simplify((disj if order=='cooperative' else conj)(*forms),len(keep));qq=[q('exists',list(range(len(keep)-1)))];return raw_eliminate(len(keep),ff,qq,[len(keep)-1],m['limits']),sense,dict(reason=reason,vertices=pts,removed=block)
    f=simplify(f,d+1)
    if formula_size(f)>4096:raise CADLimit('joint threshold formula cap')
    return raw_eliminate(d+1,f,qs,[d],m['limits']),sense,None

def informed_finite(raw,pieces,pts):
    m,A,B=base_model(raw);d=m['dimension'];a=raw['policy_dimension'];keep=list(range(a))+[d];A=embed_formula(A,d,d+1,0)
    f=imply(A,bound_formula(pieces,d,False));entries=[];best=None
    for v in pts:
        ff=simplify(restrict_formula(f,d+1,keep,dict(zip(range(a,d),v))),a+1)
        q=raw_eliminate(a+1,ff,[dict(kind='forall',variables=list(range(a)))],[a],m['limits']);r,c,qe=endpoint(q,'max');entries.append(dict(parameter=v,query=q,cad=c,elimination=qe,result=r))
        if r['status']=='unknown':return r,dict(finite_nature=entries)
        if r['status']=='infeasible':continue # inner inf = -infinity; no finite guarantee
        if r['status']=='unbounded':return r,dict(finite_nature=entries)
        if best is None or compare(r['value'],best['value'])>0:best=r
    return (best if best is not None else dict(status='infeasible',value=None,attainment='undetermined',sense='max',certificates=1,exact=1)),dict(finite_nature=entries)

def compute(raw):
    m,A,B=base_model(raw);validate(m);cert=dict(partition=None,orders={});out=dict(status='unknown',values={},certificates=1,exact=0,policy_dimension=raw['policy_dimension'],parameter_dimension=raw['parameter_dimension'],states=len(m['transitions']),scope='fixed polynomial policy family; fixed nature parameter')
    try:status,pieces,cert['partition'],bad=pieces_of(raw)
    except CADLimit as e:return out|dict(reason=str(e)),cert
    if status!='ready':return out|dict(status=status,invalid_parameter=bad,exact=1),cert
    for order in raw['orders']:
        try:
            pts=finite_points(raw['parameter_domain'],raw['parameter_dimension'],m['limits']) if order=='informed' else None
            if pts is not None:r,cert['orders'][order]=informed_finite(raw,pieces,pts)
            else:
                q,sense,reduction=query(raw,pieces,order);r,c,qe=endpoint(q,sense);cert['orders'][order]=dict(query=q,cad=c,elimination=qe,reduction=reduction)
        except CADLimit as e:r=dict(status='unknown',value=None,attainment='undetermined',reason=str(e),certificates=1,exact=0);cert['orders'][order]=None
        # Attainment in an epigraph/hypograph means attainment of the OUTER optimum;
        # it does not assert that the adversary's inner supremum is attained.
        if r['status']=='infeasible':r=dict(r,status='unbounded',direction='positive' if order!='informed' else 'negative',attainment='not_attained')
        elif r['status']=='unbounded':r=dict(r,direction='negative' if order!='informed' else 'positive')
        out['values'][order]=r
    out['certificates']=1+len(out['values']);out['exact']=1+sum(r['exact'] for r in out['values'].values());out['status']='optimal' if all(r['status'] in ('optimal','unbounded') for r in out['values'].values()) else 'unknown'
    for l,u in [('cooperative','informed'),('informed','robust'),('cooperative','robust')]:
        v,w=out['values'].get(l,{}),out['values'].get(u,{})
        if v.get('status')==w.get('status')=='optimal':
            try:need(compare(v['value'],w['value'])<=0,'minimax order violated')
            except CADLimit:pass
    return out,cert

def simplex(d,start,k):
    r=[var(d,start+j) for j in range(k-1)];return r+[plus(const(d,1),sum_poly(r),-1)]

def fsc_compile(raw):
    """FSC observes deterministic state labels; scalar cost is not separately observed.
    Action row chosen using current memory and observation; memory update uses action
    and next observation. All unspecified rows are continuous simplex variables.
    Expected scalar stage costs preserve asymptotic gains a.s. by martingale SLLN.
    """
    b=raw['parameter_dimension'];need(type(b)is int and 1<=b<=5,'environment parameter dimension');compile_formula(raw['parameter_domain'],[f't{i}' for i in range(b)])
    P=raw['transitions'];n=len(P);need(1<=n<=12 and isinstance(P[0],list) and 1<=len(P[0])<=4,'environment state/action cap');k=len(P[0]);mu=raw['initial'];C=raw['costs'];obs=raw['observations'];m=raw['memory'];need(type(m)is int and 1<=m<=4 and n*m<=12,'FSC memory/product state cap')
    need(len(mu)==len(C)==len(obs)==n and all(type(v)is int and 0<=v<n for v in obs),'environment layout');o=max(obs)+1;need(set(obs)==set(range(o)),'contiguous observations')
    need(all(len(row)==k and all(len(r)==n for r in row) for row in P) and all(len(row)==k for row in C),'environment transition/cost shape')
    env=[[[entry(v,b) for v in row] for row in acts] for acts in P];em=[entry(v,b) for v in mu];cost=[[entry(v,b) for v in row] for row in C]
    act=raw['action_rows'];upd=raw['update_rows'];act=[[None]*o for _ in range(m)] if act is None else act;upd=[[[None]*o for _ in range(k)] for _ in range(m)] if upd is None else upd
    need(len(act)==len(upd)==m and all(len(row)==o for row in act) and all(len(row)==k and all(len(v)==o for v in row) for row in upd),'FSC rows shape')
    specs=[('action',i,j,None,k,act[i][j]) for i in range(m) for j in range(o)]+[('update',i,j,h,m,upd[i][j][h]) for i in range(m) for j in range(k) for h in range(o)]
    a=max(1,sum(size-1 for _,_,_,_,size,row in specs if row is None));need(a+b<=6,'FSC total parameter cap 6');d=a+b;pos=0;params=[];conditions=[];actions={};updates={};unrestricted=raw['policy_domain'] is None and all(row is None for kind,_,_,_,_,row in specs if kind=='action')
    for kind,i,j,h,size,row in specs:
        if row is None:
            rr=simplex(a,pos,size);params.append(dict(kind=kind,memory=i,index=j,observation=h,coordinates=list(range(pos,pos+size-1))));pos+=size-1;conditions.extend(atom(v,'ge') for v in rr)
        else:
            need(isinstance(row,list) and len(row)==size,'fixed policy row dimension');r=list(map(rat,row));need(min(r)>=0 and sum(r)==1,'fixed policy row stochasticity');rr=[const(a,v) for v in r]
        rr=[embed(v,d,0) for v in rr]
        if kind=='action':actions[i,j]=rr
        else:updates[i,j,h]=rr
    if pos==0:conditions.append(atom(var(a,0)))
    if raw['policy_domain'] is not None:conditions.append(raw['policy_domain'])
    init_mem=raw['initial_memory'];need(type(init_mem)is int and 0<=init_mem<m,'initial memory')
    E=lambda p:embed(p,d,a);states=[(x,i) for x in range(n) for i in range(m)];T=[];R=[];initial=[]
    for x,i in states:
        w=actions[i,obs[x]];T.append([ser(sum_poly(times(times(w[j],E(env[x][j][y])),updates[i,j,obs[y]][h]) for j in range(k))) for y,h in states]);R.append([ser(sum_poly(times(w[j],E(cost[x][j])) for j in range(k)))]);initial.append(ser(E(em[x])) if i==init_mem else 0)
    criterion=raw['criterion'];compiled=model(a,b,conj(*conditions),raw['parameter_domain'],T,initial,R,criterion=criterion,alpha=raw['alpha'],threshold=raw['threshold'],orders=raw['orders'],limits=raw['limits'],max_strata=raw['max_strata'],max_pieces=raw['max_pieces'])
    env_valid=valid_formula([r for acts in env for r in acts],em,b)
    layout=dict(states=states,policy_coordinates=params,fully_observed=o==n,unrestricted_action_rows=unrestricted,one_state_no_feedback=n==1,initial_memory=init_mem)
    return compiled,layout,env_valid

def fsc_compute(raw):
    m,layout,valid=fsc_compile(raw);q=raw_eliminate(raw['parameter_dimension'],conj(raw['parameter_domain'],neg(valid)),limits=raw['limits']);v,c,_=run(q);cert=dict(environment=dict(summary=v,certificate=c),compiled_model=m,synthesis=None)
    if v['truth'] is not False:return dict(status='invalid_kernel' if v['truth'] is True else 'unknown',values={},layout=layout,certificates=1,exact=v['exact']),cert
    r,c=compute(m);cert['synthesis']=c;r=dict(r,layout=layout,certificates=r['certificates']+1,exact=r['exact']+1)
    # No universal claims for constrained action rows, partial observations or nonlinear risks.
    if raw['criterion']=='average_stage' and layout['unrestricted_action_rows'] and layout['fully_observed']:
        vals=r['values'];lo=vals.get('informed',{});hi=vals.get('robust',{});r['unrestricted_history']=dict(criterion='sup_theta limsup_T E[average cost]',lower=lo.get('value') if lo.get('status')=='optimal' else None,upper=hi.get('value') if hi.get('status')=='optimal' else None,reason='known-parameter finite MDP stationary optimum; FSC feasible upper')
        if layout['one_state_no_feedback'] and hi.get('status')=='optimal':
            # With no observation feedback any policy has parameter-independent action frequencies.
            # Stationary action mixtures are all included in the FSC family.
            r['unrestricted_history'].update(lower=hi['value'],upper=hi['value'],reason='one-state observation-only action-frequency theorem')
    return r,cert

def profile_compute(raw):
    from itertools import combinations
    m=raw['base'];sets=raw['parameter_sets'];need(isinstance(sets,list) and 1<=len(sets)<=5,'profile subfamilies cap 5');results=[];levels=[];count=exact=0
    for size in range(1,len(sets)+1):
        vals=[];ok=True
        for J in combinations(range(len(sets)),size):
            sub=dict(m,parameter_domain=conj(m['parameter_domain'],disj(*(sets[j] for j in J))),orders=['robust']);r,c=compute(sub);results.append(dict(subset=list(J),summary=r,certificate=c));count+=r['certificates'];exact+=r['exact'];v=r['values'].get('robust',{})
            if v.get('status')!='optimal':ok=False
            else:vals.append(v['value'])
        best=None
        if ok:
            try:
                for v in vals:
                    if best is None or compare(v,best)>0:best=v
            except CADLimit:best=None
        levels.append(best)
    critical=None;excess=None
    if all(v is not None for v in levels):
        try:critical=next(i+1 for i,v in enumerate(levels) if compare(v,levels[-1])==0)
        except CADLimit:pass
        if len(levels)>=2:
            if all('rational' in v for v in (levels[1],levels[-1])):excess={'rational':rat(levels[-1]['rational'])-rat(levels[1]['rational'])}
            elif canonical(levels[1])==canonical(levels[-1]):excess={'rational':Q(0)}
    return dict(status='optimal' if all(v is not None for v in levels) else 'unknown',levels=levels,critical_order=critical,collective_excess=excess,certificates=count,exact=exact),results


def guarantee_compute(raw):
    m=raw['base'];mm,A,B=base_model(m);d=mm['dimension'];a=m['policy_dimension'];cert=dict(partition=None,guarantee=None);out=dict(status='unknown',formula=None,certificates=1,exact=0)
    try:
        status,pieces,cert['partition'],bad=pieces_of(m)
        if status!='ready':return out|dict(status=status,exact=1),cert
        from .exact_real_backend import isolate
        value=raw['threshold'];z=var(d+1,d)
        if not isinstance(value,dict):value={'rational':rat(value)}
        if 'rational' in value:
            need(set(value)=={'rational'},'rational threshold fields');root=atom(plus(z,const(d+1,rat(value['rational'])),-1))
        else:
            l,u=isolate(value,16);pol={}
            for v in reversed(value['polynomial']):pol=plus(times(pol,z),const(d+1,rat(v)))
            root=atom(plus(z,const(d+1,l),-1)) if l==u else conj(atom(pol),atom(plus(z,const(d+1,l),-1),'gt'),atom(plus(z,const(d+1,u),-1),'lt'))
        A=embed_formula(A,d,d+1,0);B=embed_formula(B,d,d+1,0);f=conj(A,root,imply(B,bound_formula(pieces,d,True)))
        pts,reason=vertices_for(m,pieces,'parameter','robust')
        if pts is not None:
            keep=list(range(a))+[d];f=simplify(conj(*(restrict_formula(f,d+1,keep,dict(zip(range(a,d),v))) for v in pts)),a+1);q=raw_eliminate(a+1,f,[dict(kind='exists',variables=[a])],list(range(a)),m['limits'])
        else:q=raw_eliminate(d+1,simplify(f,d+1),[dict(kind='exists',variables=[d]),dict(kind='forall',variables=list(range(a,d)))],list(range(a)),m['limits'])
        r,c,_=run(q);cert['guarantee']=dict(query=q,summary=r,cad=c,reduction=reason)
        return dict(status=r['status'],formula=r['formula'],policy_dimension=a,certificates=2,exact=1+r['exact']),cert
    except CADLimit as e:return out|dict(reason=str(e)),cert

def fixed_compute(raw):
    m,_,_=base_model(raw['base']);a=raw['base']['policy_dimension'];b=raw['base']['parameter_dimension'];need(len(raw['policy'])==a and len(raw['parameter'])==b,'joint point dimensions');return fixed(m,raw['policy']+raw['parameter']),None

KINDS.update({'policy_parameter_guarantee','policy_parameter_fixed'})
def verify(job):
    k=job['kind'];need(k in KINDS,'joint policy parameter kind');r,c=({'policy_parameter_average':compute,'fsc_parameter_average':fsc_compute,'policy_parameter_profile':profile_compute,'policy_parameter_guarantee':guarantee_compute,'policy_parameter_fixed':fixed_compute}[k])(job['model']);need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'joint policy parameter replay mismatch');return r
