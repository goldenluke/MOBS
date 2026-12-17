"""Own CAD contract, deterministic proof replay and quantified optimization."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .exact_real_contract import poly,ser,atom,conj,disj,var,const,plus,compile_formula
from .cad_core import CAD,CADLimit
KINDS={'cad_eliminate','cad_optimize','cad_quantified_optimum','cad_dynamic_causal','cad_dynamic_game','cad_profile'}
DEFAULTS=dict(max_cells=12000,max_projection=300,max_degree=24,max_terms=2048,max_matrix=24,max_work=1000000)
CAPS=dict(max_cells=100000,max_projection=2000,max_degree=128,max_terms=4096,max_matrix=64,max_work=10000000)

def options(limits):
    need(isinstance(limits,dict) and set(limits)<=set(DEFAULTS),'CAD limit keys');r=DEFAULTS|limits
    need(all(type(v)is int and 1<=v<=CAPS[k] for k,v in r.items()),'CAD limits');return r

def layout(raw):
    d=raw['dimension'];need(type(d)is int and 1<=d<=12,'CAD dimension 1..12');formula=raw['formula'];compile_formula(formula,[f'x{i}' for i in range(d)])
    free=raw['free_variables'];qs=raw['quantifiers'];need(isinstance(free,list) and all(type(i)is int and 0<=i<d for i in free) and len(set(free))==len(free),'free variables')
    need(isinstance(qs,list) and len(qs)<=d,'quantifier blocks');order=list(free);kinds=[]
    for q in qs:
        need(isinstance(q,dict) and set(q)=={'kind','variables'} and q['kind'] in ('exists','forall') and isinstance(q['variables'],list) and q['variables'] and all(type(i)is int for i in q['variables']),'quantifier block');order.extend(q['variables']);kinds.extend([q['kind']]*len(q['variables']))
    need(sorted(order)==list(range(d)),'free and bound variables must partition variables');return order,kinds

def raw_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None):
    need(type(dimension)is int and 1<=dimension<=12,'CAD dimension 1..12')
    free=[] if free_variables is None else list(free_variables);qs=([{'kind':'exists','variables':[i for i in range(dimension) if i not in free]}] if len(free)<dimension else []) if quantifiers is None else quantifiers
    raw=dict(dimension=dimension,formula=formula,quantifiers=qs,free_variables=free,limits=options(limits or {}));layout(raw);return raw

def run(raw,_factory=CAD):
    order,qs=layout(raw);limits=options(raw['limits']);d=raw['dimension'];f=raw['formula'];free=len(raw['free_variables']);cad=_factory(d,order,limits)
    def convert(node):
        op=node['op']
        if op=='atom':
            e=cad.expr(poly(node['poly'],d));cad.add(e);return ('atom',e,node['relation'])
        if op in ('true','false'):return (op,)
        if op=='not':return (op,convert(node['arg']))
        return (op,tuple(convert(a) for a in node['args']))
    def truth(node,base):
        o=node[0]
        if o=='atom':
            v=cad._sign(node[1],base);r=node[2];return {'eq':v==0,'ne':v!=0,'gt':v>0,'ge':v>=0,'lt':v<0,'le':v<=0}[r]
        if o in ('true','false'):return o=='true'
        if o=='not':return not truth(node[1],base)
        if o=='and':return all(truth(a,base) for a in node[1])
        if o=='or':return any(truth(a,base) for a in node[1])
        return not truth(node[1][0],base) or truth(node[1][1],base)
    try:
        tree=convert(f);levels=cad.project();ans=cad.lift(levels,lambda b:truth(tree,b),qs,free)
        projection=[[cad.sparse(p,k+1) for p in row] for k,row in enumerate(levels)]
        if free==0:qf={'op':'true' if ans else 'false'};fc=[]
        else:
            ps=[cad.sparse(p,free) for row in levels[:free] for p in row];fc=cad.free_cells
            need(len(set(s for s,_,_ in fc))==len(fc),'free CAD signatures not unique')
            selected=[s for s,t,_ in fc if t];qf={'op':'false'} if not selected else {'op':'true'} if len(selected)==len(fc) else disj(*(conj(*({'op':'atom','poly':p,'relation':{-1:'lt',0:'eq',1:'gt'}[v]} for p,v in zip(ps,sg))) for sg in selected))
        cert=dict(order=order,projection=projection,cells=cad.cells)
        summary=dict(status='eliminated',truth=ans if free==0 else None,formula=qf,free_variables=raw['free_variables'],projection_polynomials=sum(map(len,levels)),cells_per_level=cad.stack_count,nullifications=cad.nullifications,degree_drops=cad.degree_drops,true_free_cells=sum(t for _,t,_ in fc),certificates=1,exact=1)
        return summary,cert,cad
    except CADLimit as exc:
        return dict(status='unknown',reason=str(exc),truth=None,formula=None,free_variables=raw['free_variables'],certificates=1,exact=0),None,None

def symbolic(d):
    import sympy as sp
    xs=sp.symbols('v0:'+str(d))
    def expression(p):return sp.Add(*(sp.Rational(c.numerator,c.denominator)*sp.prod(x**j for x,j in zip(xs,e)) for e,c in poly(p,d).items()))
    return sp,xs,expression

def transform_formula(f,expression,rewrite):
    if f['op']=='atom':return dict(f,poly=rewrite(expression(f['poly'])))
    if f['op']=='not':return dict(f,arg=transform_formula(f['arg'],expression,rewrite))
    if 'args' in f:return dict(f,args=[transform_formula(a,expression,rewrite) for a in f['args']])
    return f

def affine_reduce(d,domain,objective,keep_coordinate=False):
    """Exact substitution of top-level affine equalities in an existential domain."""
    sp,xs,expression=symbolic(d);xs=list(xs);initial=xs[:]
    def flat(f):return [a for p in f['args'] for a in flat(p)] if f['op']=='and' else [f]
    # Build a symbolic tree, preserving arbitrary Boolean subformulas.
    def to_expr(f):
        if f['op']=='atom':return dict(f,poly=expression(f['poly']))
        if f['op']=='not':return dict(f,arg=to_expr(f['arg']))
        if 'args' in f:return dict(f,args=[to_expr(a) for a in f['args']])
        return f
    fs=[to_expr(f) for f in flat(domain)];obj=expression(objective)
    def sub(f,x,v):
        if f['op']=='atom':return dict(f,poly=sp.expand(f['poly'].subs(x,v)))
        if f['op']=='not':return dict(f,arg=sub(f['arg'],x,v))
        if 'args' in f:return dict(f,args=[sub(a,x,v) for a in f['args']])
        return f
    while xs:
        found=None
        for i,f in enumerate(fs):
            if f['op']=='atom' and f['relation']=='eq' and f['poly'].free_symbols and sp.Poly(f['poly'],*xs).total_degree()==1:
                # Prefer a coordinate other than an already isolated objective.
                choices=[x for x in reversed(xs) if f['poly'].coeff(x)!=0 and (not keep_coordinate or x!=obj)];
                if not choices:continue
                x=next((x for x in choices if obj!=x),choices[0]);a=f['poly'].coeff(x);v=sp.expand(x-f['poly']/a);found=(i,x,v);break
        if found is None:break
        i,x,v=found;fs.pop(i);xs.remove(x);fs=[sub(f,x,v) for f in fs];obj=sp.expand(obj.subs(x,v))
    if not xs:xs=[sp.Symbol('dummy')]
    def write(p):return [dict(powers=list(k),coefficient=Q(int(c.p),int(c.q))) for k,c in sorted(sp.Poly(p,*xs,domain=sp.QQ).terms()) if c]
    return len(xs),conj(*(transform_formula(f,lambda p:p,write) for f in fs)),write(obj)

def optimize_model(dimension,domain,objective,sense,limits):
    need(type(dimension)is int and 1<=dimension<=12 and sense in ('min','max'),'optimization dimension/sense');compile_formula(domain,[f'x{i}' for i in range(dimension)]);dimension,domain,objective=affine_reduce(dimension,domain,objective);p=poly(objective,dimension)
    for i in range(dimension):
        if p==var(dimension,i):return raw_eliminate(dimension,domain,free_variables=[i],limits=limits)
    # New free variable z at index d; quantifiers bind old x.
    def lift(f):
        if f['op']=='atom':return dict(f,poly=[dict(t,powers=t['powers']+[0]) for t in f['poly']])
        if f['op']=='not':return dict(f,arg=lift(f['arg']))
        if 'args' in f:return dict(f,args=[lift(a) for a in f['args']])
        return f
    f=conj(lift(domain),atom(plus({k+(0,):v for k,v in p.items()},var(dimension+1,dimension),-1)))
    dd,ff,zz=affine_reduce(dimension+1,f,ser(var(dimension+1,dimension)),keep_coordinate=True)
    target=next(i for i in range(dd) if poly(zz,dd)==var(dd,i))
    return raw_eliminate(dd,ff,free_variables=[target],limits=limits)

def endpoint(raw,sense):
    from .cad_core import encode
    need(sense in ('min','max') and len(raw['free_variables'])==1,'endpoint contract')
    r,c,C=run(raw)
    out=dict(status='unknown',sense=sense,value=None,attainment='undetermined',certificates=1,exact=0)
    if C is None:return out|{'reason':r['reason']},c,r
    need(len(raw['free_variables'])==1,'endpoint requires one free coordinate');fc=C.free_cells;indices=[i for i,(_,v,_) in enumerate(fc) if v];n=len(fc)
    if not indices:return out|{'status':'infeasible','exact':1},c,r
    i=indices[0] if sense=='min' else indices[-1];need(sense in ('min','max'),'optimization sense')
    if i%2==1:return out|dict(status='optimal',value=encode(fc[i][2][0]),attainment='attained',exact=1),c,r
    j=i-1 if sense=='min' else i+1
    if not 0<=j<n:return out|dict(status='unbounded',exact=1),c,r
    return out|dict(status='optimal',value=encode(fc[j][2][0]),attainment='not_attained',exact=1),c,r

def profile(raw):
    from itertools import combinations
    cs=raw['constraints'];need(1<=len(cs)<=7,'CAD profile size');checks=[];levels=[];count=exact=0
    for k in range(1,len(cs)+1):
        statuses=[]
        for J in combinations(range(len(cs)),k):
            m=raw_eliminate(raw['dimension'],conj(raw['domain'],*(cs[i] for i in J)),limits=raw['limits']);r,c,_=run(m);checks.append(dict(subset=list(J),summary=r,certificate=c));statuses.append(r['truth']);count+=1;exact+=r['exact']
        levels.append('incompatible' if False in statuses else 'compatible' if all(v is True for v in statuses) else 'unknown')
    return dict(levels=levels,critical_order=next((i+1 for i,v in enumerate(levels) if v=='incompatible' and all(w=='compatible' for w in levels[:i])),None),certificates=count,exact=exact),checks

def verify(job):
    k=job['kind'];m=job['model'];need(k in KINDS,'CAD kind')
    if k=='cad_eliminate':r,c,_=run(m)
    elif k=='cad_optimize':r,c,qe=endpoint(optimize_model(**m),m['sense']);r['elimination']=qe
    elif k=='cad_quantified_optimum':r,c,qe=endpoint(m['elimination'],m['sense']);r['elimination']=qe
    elif k=='cad_profile':r,c=profile(m)
    else:
        from .cad import dynamic_job
        r,c=dynamic_job(m,k)
    need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'CAD replay mismatch');return r
