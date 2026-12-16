"""Deterministic proof-replaying portfolio of the four MOBS CAD routes.
Selection and budget heuristics never supply a mathematical premise.
No learned model, external SMT solver, wall-clock race or numerical decision.
"""
from itertools import combinations
from .protocol import canonical, need
from .cad_contract import raw_eliminate, layout, options, optimize_model, run as integral, endpoint
from .partial_cad_contract import run as partial, settings as partial_settings
from .equational_cad_contract import run as equational, guards
from .local_cad_contract import run as local, support, settings as local_settings
from .exact_real_contract import poly, conj

ROUTES=('integral','partial','equational','local')
KINDS={'adaptive_cad_eliminate','adaptive_cad_optimize','adaptive_cad_quantified_optimum','adaptive_cad_profile'}


def settings(routes=None, budget_divisors=None, max_attempts=8, selection='adaptive', strategy='zero_first', ordering='input', local_options=None):
    routes=list(ROUTES) if routes is None else routes
    budget_divisors=[4,1] if budget_divisors is None else budget_divisors
    need(isinstance(routes,list) and 1<=len(routes)<=4 and all(isinstance(r,str) and r in ROUTES for r in routes) and len(set(routes))==len(routes),'CAD portfolio routes')
    need(isinstance(budget_divisors,list) and 1<=len(budget_divisors)<=8 and all(type(v) is int and 1<=v<=1024 for v in budget_divisors) and all(a>b for a,b in zip(budget_divisors,budget_divisors[1:])),'decreasing CAD budget divisors')
    need(type(max_attempts) is int and 1<=max_attempts<=32,'CAD attempt cap')
    need(selection in ('adaptive','ordered'),'CAD selection mode')
    partial_settings(strategy,True,ordering)
    need(local_options is None or isinstance(local_options,dict),'local options')
    lo=dict(local_options or {});need(lo.get('fallback',False) is False,'portfolio controls the top-level local fallback');lo['fallback']=False
    lo=local_settings(**lo)
    return dict(routes=list(routes),budget_divisors=list(budget_divisors),max_attempts=max_attempts,selection=selection,strategy=strategy,ordering=ordering,local_options=lo)


def features(raw, ordering='input'):
    from .partial_cad_contract import reorder
    order,qs=reorder(raw,ordering);d=raw['dimension'];free=set(raw['free_variables']);bound=set(order)-free
    atoms=[];disjunctions=0;conjunctions=0
    def visit(f):
        nonlocal disjunctions,conjunctions
        op=f['op']
        if op=='atom':atoms.append(poly(f['poly'],d));return
        disjunctions+=int(op in ('or','implies'));conjunctions+=int(op=='and')
        if op=='not':visit(f['arg'])
        else:
            for a in f.get('args',[]):visit(a)
    visit(raw['formula']);supports=[{i for e in p for i,k in enumerate(e) if k} for p in atoms]
    active=set().union(*supports) if supports else set();vertices=bound&active
    components=[]
    while vertices:
        c={min(vertices)}
        while True:
            new=c|set().union(*(s&bound for s in supports if s&c)) if supports else c
            if new==c:break
            c=new
        components.append(sorted(c));vertices-=c
    ec=[p for p in guards(raw['formula'],d,qs[-1]=='exists') if any(e[order[-1]] for e in p)] if qs else []
    return dict(dimension=d,free=len(free),bound=len(bound),active=len(active),atoms=len(atoms),terms=sum(map(len,atoms)),degree=max((sum(e) for p in atoms for e in p),default=0),disjunctions=disjunctions,conjunctions=conjunctions,free_atoms=sum(bool(s) and s<=free for s in supports),components=components,vacuous=len(bound-active),alternations=sum(a!=b for a,b in zip(qs,qs[1:])),equational=bool(ec),guard_degree=min((max(map(sum,p)) for p in ec),default=None))


def initial_order(f,opts):
    if opts['selection']=='ordered':return opts['routes'][:]
    if f['dimension']==1 or f['bound']==0 or f['atoms']==0:
        order=['integral','partial','equational','local']
    elif len(f['components'])>1 or f['vacuous'] or (f['disjunctions'] and (f['free_atoms'] or f['atoms']>2)):
        order=['local','equational','partial','integral'] if f['equational'] else ['local','partial','equational','integral']
    elif f['equational']:order=['equational','partial','local','integral']
    else:order=['partial','local','integral','equational']
    return [r for r in order if r in opts['routes']]


def feedback_order(remaining,reason,opts):
    if opts['selection']=='ordered':return remaining
    if any(w in reason for w in ('projection','matrix','degree','coefficient','norm')):preferred=['local','equational','partial','integral']
    elif 'cell' in reason or 'work' in reason:preferred=['equational','partial','local','integral']
    elif 'local' in reason or 'clause' in reason or 'region' in reason:preferred=['partial','equational','integral','local']
    elif 'EC' in reason or 'equation' in reason:preferred=['partial','local','integral','equational']
    else:return remaining
    return [r for r in preferred if r in remaining]


def stage_limits(limits,divisor):
    result=options(limits)
    for k in ('max_cells','max_projection','max_work'):result[k]=max(1,result[k]//divisor)
    return result


def execute(route,raw,opts):
    if route=='integral':return integral(raw)
    kwargs=dict(strategy=opts['strategy'],pruning=True,ordering=opts['ordering'])
    if route=='partial':return partial(raw,**kwargs)
    if route=='equational':return equational(raw,**kwargs,fallback=False)
    need(route=='local','route');return local(raw,**opts['local_options'])


def metrics(r):
    s=r.get('statistics',{})
    return dict(cells=sum(r.get('cells_per_level',[])) if 'cells_per_level' in r else s.get('cells'),projection=r.get('projection_polynomials',s.get('projection_polynomials')),work=r.get('work',s.get('work')))


def finish_endpoint(r,C,raw,sense):
    from .cad_core import encode
    out=dict(status='unknown',sense=sense,value=None,attainment='undetermined',certificates=1,exact=0)
    if C is None:
        final=raw_eliminate(1,r['formula'],free_variables=[0],limits=raw['limits'])
        res,proof,_=endpoint(final,sense);return res,proof
    fc=C.free_cells;ids=[i for i,(_,v,_) in enumerate(fc) if v]
    if not ids:return out|dict(status='infeasible',exact=1),None
    i=ids[0] if sense=='min' else ids[-1]
    if i%2:return out|dict(status='optimal',value=encode(fc[i][2][0]),attainment='attained',exact=1),None
    j=i-1 if sense=='min' else i+1
    if not 0<=j<len(fc):return out|dict(status='unbounded',exact=1),None
    return out|dict(status='optimal',value=encode(fc[j][2][0]),attainment='not_attained',exact=1),None


def portfolio(raw,opts,sense=None):
    layout(raw);opts=settings(**opts);need(sense is None or sense in ('min','max') and len(raw['free_variables'])==1,'portfolio endpoint')
    f=features(raw,opts['ordering']);order=initial_order(f,opts);attempts=[];proofs=[];seen=set()
    for divisor in opts['budget_divisors']:
        remaining=order[:];lim=stage_limits(raw['limits'],divisor)
        while remaining and len(attempts)<opts['max_attempts']:
            route=remaining.pop(0);key=canonical([route,lim])
            if key in seen:continue
            seen.add(key);sub=dict(raw,limits=lim);r,c,C=execute(route,sub,opts);reason=r.get('reason','');end=None;ep=None
            if r['status']=='eliminated' and sense is not None:
                end,ep=finish_endpoint(r,C,sub,sense);reason=end.get('reason','endpoint cap') if end['status']=='unknown' else ''
            decided=r['status']=='eliminated' and (end is None or end['status']!='unknown')
            attempts.append(dict(route=route,divisor=divisor,limits=lim,status='decided' if decided else 'unknown',reason=None if decided else reason,metrics=metrics(r)))
            proofs.append(dict(elimination=r,proof=c,endpoint=end,endpoint_proof=ep))
            if decided:
                need(r['exact']==1 and (end is None or end['exact']==1),'portfolio requires exact result')
                result=r if sense is None else end|dict(elimination=r)
                return result|dict(selected_route=route,features=f,initial_order=order,attempts=attempts),dict(attempts=proofs)
            remaining=feedback_order(remaining,reason,opts)
        if len(attempts)>=opts['max_attempts']:break
    result=dict(status='unknown',reason='portfolio resource limits exhausted',certificates=1,exact=0,selected_route=None,features=f,initial_order=order,attempts=attempts)
    if sense is None:result.update(truth=None,formula=None,free_variables=raw['free_variables'])
    else:result.update(sense=sense,value=None,attainment='undetermined')
    return result,dict(attempts=proofs)


def compute(k,m):
    need(k in KINDS,'adaptive CAD kind');opts=settings(**m['options'])
    if k=='adaptive_cad_eliminate':return portfolio(m['elimination'],opts)
    if k=='adaptive_cad_optimize':return portfolio(optimize_model(**m['optimization']),opts,m['optimization']['sense'])
    if k=='adaptive_cad_quantified_optimum':return portfolio(m['elimination'],opts,m['sense'])
    cs=m['constraints'];need(isinstance(cs,list) and 1<=len(cs)<=7,'portfolio profile size');checks=[];levels=[]
    for n in range(1,len(cs)+1):
        rows=[]
        for j in combinations(range(len(cs)),n):
            r,c=portfolio(raw_eliminate(m['dimension'],conj(m['domain'],*(cs[i] for i in j)),limits=m['limits']),opts)
            checks.append(dict(subset=list(j),summary=r,certificate=c));rows.append(r['truth'])
        levels.append('incompatible' if False in rows else 'compatible' if all(v is True for v in rows) else 'unknown')
    return dict(levels=levels,critical_order=next((i+1 for i,v in enumerate(levels) if v=='incompatible' and all(w=='compatible' for w in levels[:i])),None),selected_routes={route:sum(x['summary']['selected_route']==route for x in checks) for route in ROUTES},certificates=len(checks),exact=sum(x['summary']['exact'] for x in checks)),checks


def verify(job):
    # Replay the model-derived schedule and the proofs of all attempted routes.
    # A change in route, budget, result, trace, or proof cannot be trusted.
    r,c=compute(job['kind'],job['model'])
    need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'adaptive CAD replay mismatch')
    return r
