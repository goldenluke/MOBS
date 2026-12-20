"""Exact-replayed CAD scheduling with a deterministic empirical cost model.
Telemetry is not a mathematical premise. Resource caps are per attempt, not timeouts.
"""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from .protocol import canonical, need
from .cad_contract import layout, options, raw_eliminate, optimize_model
from .adaptive_cad_contract import (ROUTES, settings, features, initial_order,
    feedback_order, stage_limits, execute, metrics, finish_endpoint)
from .exact_real_contract import conj

KINDS={'learned_cad_eliminate','learned_cad_optimize','learned_cad_quantified_optimum','learned_cad_profile'}
COUNT_KEYS=('dimension','free','bound','active','atoms','terms','degree','disjunctions','conjunctions','free_atoms','vacuous','alternations')
LIMIT_KEYS=tuple(sorted(options({})))
WIDTH=len(COUNT_KEYS)+3
SCHEMA='mobs-cad-performance-1'
MAX_ROWS=1024


def fingerprint(obj):
    return sha256(canonical(obj).encode()).hexdigest()


def context(opts):
    # Runtime observations from a different configuration are not comparable by default.
    return fingerprint({k:opts[k] for k in ('strategy','ordering','local_options')})


def vector(raw,opts):
    layout(raw); f=features(raw,opts['ordering'])
    return [f[k] for k in COUNT_KEYS]+[len(f['components']),int(f['equational']),f['guard_degree'] or 0]


def telemetry(raw,opts,route,solved,cost,instance,group,metric='microseconds',origin='external',sense=None):
    return dict(instance=instance,group=group,route=route,solved=solved,cost=cost,
                vector=vector(raw,opts),limits=options(raw['limits']),context=context(opts),
                origin=origin,task='decision' if sense is None else 'endpoint',metric=metric)


def fit(rows=None, *, metric='microseconds', penalty=2000000, neighbors=5, min_neighbors=2,
        max_distance=24, shrinkage=2, prior=1):
    rows=[] if rows is None else rows
    need(metric in ('microseconds','work_proxy'),'telemetry metric')
    need(type(penalty)is int and 1<=penalty<=10**12,'failure penalty')
    need(type(neighbors)is int and 1<=neighbors<=64 and type(min_neighbors)is int and 1<=min_neighbors<=neighbors,'neighbor count')
    need(type(max_distance)is int and 0<=max_distance<=10000,'distance cap')
    need(type(shrinkage)is int and 0<=shrinkage<=100 and type(prior)is int and 1<=prior<=100,'regularization')
    need(isinstance(rows,list) and len(rows)<=MAX_ROWS,'telemetry size')
    seen=set(); normal=[];groups={}
    fields={'instance','group','route','solved','cost','vector','limits','context','origin','task','metric'}
    for r in rows:
        need(isinstance(r,dict) and set(r)==fields,'telemetry fields')
        need(all(isinstance(r[k],str) and 1<=len(r[k])<=256 for k in ('instance','group','context','origin')),'telemetry labels')
        need(r['route'] in ROUTES and type(r['solved'])is bool and type(r['cost'])is int and 1<=r['cost']<=10**12,'telemetry outcome')
        need(r['metric']==metric and r['task'] in ('decision','endpoint'),'telemetry task or metric mismatch')
        v=r['vector'];need(isinstance(v,list) and len(v)==WIDTH and all(type(x)is int and 0<=x<=10**7 for x in v),'telemetry features')
        lim=options(r['limits']);need(lim==r['limits'],'telemetry full limits required')
        need(groups.setdefault(r['instance'],r['group'])==r['group'],'inconsistent instance group')
        key=(r['instance'],r['route'],r['context'],r['task'],canonical(lim));need(key not in seen,'duplicate telemetry attempt');seen.add(key)
        normal.append(dict(r,vector=v[:],limits=lim))
    # Canonical ordering makes equal-distance ties independent of ingestion order.
    normal.sort(key=canonical)
    return dict(schema=SCHEMA,rows=normal,metric=metric,penalty=penalty,neighbors=neighbors,min_neighbors=min_neighbors,max_distance=max_distance,shrinkage=shrinkage,prior=prior)


def validate_model(model):
    need(isinstance(model,dict) and model.get('schema')==SCHEMA,'performance model schema')
    m=fit(**{k:v for k,v in model.items() if k!='schema'})
    need(canonical(m)==canonical(model),'noncanonical performance model')
    return m


def distance(a,b):
    # Log bins for large counts; exact differences for dimensions, logic and degree.
    return sum(abs((x+1).bit_length()-(y+1).bit_length()) if i in (4,5,7,8,9) else abs(x-y)*(3 if i==WIDTH-2 else 1) for i,(x,y) in enumerate(zip(a,b)))


def rank(raw,opts,model,sense=None):
    model=validate_model(model);v=vector(raw,opts);h=initial_order(features(raw,opts['ordering']),opts)
    ctx=context(opts);lim=options(raw['limits']);task='decision' if sense is None else 'endpoint'
    scores={};eligible=[];P=model['penalty'];k=model['neighbors'];a=model['shrinkage'];prior=model['prior']
    for route in h:
        # Strict budget/configuration matching: no claim that a full-budget run predicts a smaller cap.
        allrows=[r for r in model['rows'] if r['route']==route and r['context']==ctx and r['limits']==lim and r['task']==task]
        near=sorted(((distance(v,r['vector']),r) for r in allrows),key=lambda x:(x[0],canonical(x[1])))
        near=[(d,r) for d,r in near if d<=model['max_distance']][:k]
        loss=lambda r:r['cost']+(0 if r['solved'] else P)
        if allrows:
            global_loss=Q(sum(map(loss,allrows)),len(allrows));global_success=Q(sum(r['solved'] for r in allrows)+prior,len(allrows)+2*prior)
        else:global_loss=Q(P);global_success=Q(1,2)
        ws=[Q(1,1+d) for d,_ in near];W=sum(ws,Q(0))
        supported=len(near)>=model['min_neighbors'] and len({r['instance'] for _,r in near})>=model['min_neighbors']
        score=(sum(w*loss(r) for w,(_,r) in zip(ws,near))+a*global_loss)/(W+a) if W+a else global_loss
        success=(sum(w*int(r['solved']) for w,(_,r) in zip(ws,near))+a*global_success)/(W+a) if W+a else global_success
        scores[route]=dict(supported=supported,neighbors=[dict(instance=r['instance'],distance=d) for d,r in near],matching=len(allrows),predicted_loss=score,predicted_success=success)
        if supported:eligible.append(route)
    # All allowed routes remain in the queue. With insufficient coverage, use the old heuristic.
    learned=opts['selection']!='ordered' and len(eligible)==len(h) and bool(h)
    order=sorted(h,key=lambda r:(scores[r]['predicted_loss'],h.index(r))) if learned else h
    return dict(order=order,heuristic=h,learned=learned,scores=scores,vector=v,model_sha256=fingerprint(model))


def portfolio(raw,opts,model,sense=None):
    layout(raw);opts=settings(**opts);model=validate_model(model)
    need(sense is None or sense in ('min','max') and len(raw['free_variables'])==1,'learned endpoint')
    attempts=[];proofs=[];ranks=[];seen=set()
    for divisor in opts['budget_divisors']:
        lim=stage_limits(raw['limits'],divisor);sub=dict(raw,limits=lim)
        prediction=rank(sub,opts,model,sense);ranks.append(dict(divisor=divisor,**prediction));remaining=prediction['order'][:]
        while remaining and len(attempts)<opts['max_attempts']:
            route=remaining.pop(0);key=canonical([route,lim])
            if key in seen:continue
            seen.add(key);r,c,C=execute(route,sub,opts);reason=r.get('reason','');end=ep=None
            if r['status']=='eliminated' and sense is not None:
                end,ep=finish_endpoint(r,C,sub,sense);reason=end.get('reason','endpoint cap') if end['status']=='unknown' else ''
            decided=r['status']=='eliminated' and (end is None or end['status']!='unknown')
            attempts.append(dict(route=route,divisor=divisor,limits=lim,status='decided' if decided else 'unknown',reason=None if decided else reason,metrics=metrics(r)))
            proofs.append(dict(elimination=r,proof=c,endpoint=end,endpoint_proof=ep))
            if decided:
                need(r['exact']==1 and (end is None or end['exact']==1),'learned route requires exact decision')
                result=r if sense is None else end|dict(elimination=r)
                return result|dict(selected_route=route,rankings=ranks,attempts=attempts,model_sha256=fingerprint(model)),dict(attempts=proofs)
            # Same structural failure feedback as the previous portfolio. No failed run proves falsehood.
            remaining=feedback_order(remaining,reason,opts)
        if len(attempts)>=opts['max_attempts']:break
    result=dict(status='unknown',reason='learned portfolio resource limits exhausted',certificates=1,exact=0,selected_route=None,rankings=ranks,attempts=attempts,model_sha256=fingerprint(model))
    if sense is None:result.update(truth=None,formula=None,free_variables=raw['free_variables'])
    else:result.update(sense=sense,value=None,attainment='undetermined')
    return result,dict(attempts=proofs)


def raw_problem(k,m):
    if k=='learned_cad_eliminate':return m['elimination'],None
    if k=='learned_cad_optimize':return optimize_model(**m['optimization']),m['optimization']['sense']
    if k=='learned_cad_quantified_optimum':return m['elimination'],m['sense']
    raise ValueError('single learned CAD problem required')


def compute(k,m):
    need(k in KINDS,'learned CAD kind');opts=settings(**m['options']);model=validate_model(m['performance_model'])
    if k!='learned_cad_profile':
        raw,sense=raw_problem(k,m);return portfolio(raw,opts,model,sense)
    cs=m['constraints'];need(isinstance(cs,list) and 1<=len(cs)<=7,'learned profile size');checks=[];levels=[]
    for n in range(1,len(cs)+1):
        rows=[]
        for j in combinations(range(len(cs)),n):
            r,c=portfolio(raw_eliminate(m['dimension'],conj(m['domain'],*(cs[i] for i in j)),limits=m['limits']),opts,model)
            checks.append(dict(subset=list(j),summary=r,certificate=c));rows.append(r['truth'])
        levels.append('incompatible' if False in rows else 'compatible' if all(v is True for v in rows) else 'unknown')
    return dict(levels=levels,critical_order=next((i+1 for i,v in enumerate(levels) if v=='incompatible' and all(w=='compatible' for w in levels[:i])),None),selected_routes={route:sum(x['summary']['selected_route']==route for x in checks) for route in ROUTES},certificates=len(checks),exact=sum(x['summary']['exact'] for x in checks),model_sha256=fingerprint(model)),checks


def verify(job):
    r,c=compute(job['kind'],job['model'])
    need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'learned CAD replay mismatch')
    return r


def update(model,job,costs,instance,group):
    """Append observations only after replaying the single job. Costs are external telemetry.
    Returns a fresh model, never mutates the snapshot embedded in a certificate.
    """
    m=validate_model(model);r=verify(job);raw,sense=raw_problem(job['kind'],job['model']);opts=settings(**job['model']['options'])
    need(canonical(m)==canonical(job['model']['performance_model']),'update must use executed model snapshot')
    need(isinstance(costs,list) and len(costs)==len(r['attempts']),'one measured cost per attempt')
    rows=m['rows'][:]
    for a,c in zip(r['attempts'],costs):
        rows.append(telemetry(dict(raw,limits=a['limits']),opts,a['route'],a['status']=='decided',c,instance,group,m['metric'],'replayed_job_external_cost',sense))
    return fit(rows,**{k:v for k,v in m.items() if k not in ('schema','rows')})
