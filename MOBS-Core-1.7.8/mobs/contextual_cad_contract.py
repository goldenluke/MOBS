"""Frozen contextual scheduling and route replay. Per-attempt structural caps only."""
from itertools import combinations
from copy import deepcopy
from .protocol import canonical,need
from .cad_contract import layout,options,raw_eliminate,optimize_model
from .adaptive_cad_contract import (ROUTES,settings,features,initial_order,feedback_order,stage_limits,execute,metrics,finish_endpoint)
from .learned_cad_contract import vector,context,telemetry,fingerprint,fit as fit_baseline
from .exact_real_contract import conj
from .contextual_cad_models import fit,validate,select,reward

KINDS={'contextual_cad_'+s for s in ('eliminate','optimize','quantified_optimum','profile')}

def context_for(raw,opts,sense=None):
    return dict(vector=vector(raw,opts),context=context(opts),limits=options(raw['limits']),task='decision' if sense is None else 'endpoint')

def portfolio(raw,opts,agent,sense=None,episode_id='0'):
    layout(raw); opts=settings(**opts); agent=validate(agent)
    need(sense is None or sense in ('min','max') and len(raw['free_variables'])==1,'contextual endpoint')
    need(isinstance(episode_id,str) and 0<len(episode_id)<=256,'episode id')
    h=initial_order(features(raw,opts['ordering']),opts); attempts=[]; proofs=[]; seen=set()
    for divisor in opts['budget_divisors']:
        lim=stage_limits(raw['limits'],divisor);sub=dict(raw,limits=lim);ctx=context_for(sub,opts,sense)
        remaining=[r for r in h if canonical([r,lim]) not in seen]
        while remaining and len(attempts)<opts['max_attempts']:
            did=fingerprint([episode_id,raw,sense,len(attempts),divisor]);d=select(agent,ctx,remaining,remaining,did,opts['selection']=='ordered')
            route=d['action']; remaining.remove(route);seen.add(canonical([route,lim]));r,c,C=execute(route,sub,opts);reason=r.get('reason','');end=ep=None
            if r['status']=='eliminated' and sense is not None:
                end,ep=finish_endpoint(r,C,sub,sense);reason=end.get('reason','endpoint cap') if end['status']=='unknown' else ''
            decided=r['status']=='eliminated' and (end is None or end['status']!='unknown')
            proof=dict(elimination=r,proof=c,endpoint=end,endpoint_proof=ep); proofs.append(proof)
            attempts.append(dict(route=route,divisor=divisor,limits=lim,status='decided' if decided else 'unknown',reason=None if decided else reason,metrics=metrics(r),context=ctx,available_actions=list(d['probabilities']),decision=d,proof_sha256=fingerprint(proof)))
            if decided:
                need(r['exact']==1 and (end is None or end['exact']==1),'exact route required')
                result=r if sense is None else end|dict(elimination=r)
                return result|dict(selected_route=route,attempts=attempts,agent_sha256=fingerprint(agent)),dict(attempts=proofs)
            remaining=feedback_order(remaining,reason,opts)
        if len(attempts)>=opts['max_attempts']:break
    r=dict(status='unknown',reason='contextual portfolio resource limits exhausted',certificates=1,exact=0,selected_route=None,attempts=attempts,agent_sha256=fingerprint(agent))
    if sense is None:r.update(truth=None,formula=None,free_variables=raw['free_variables'])
    else:r.update(sense=sense,value=None,attainment='undetermined')
    return r,dict(attempts=proofs)

def raw_problem(k,m):
    if k=='contextual_cad_eliminate':return m['elimination'],None
    if k=='contextual_cad_optimize':return optimize_model(**m['optimization']),m['optimization']['sense']
    if k=='contextual_cad_quantified_optimum':return m['elimination'],m['sense']
    raise ValueError('single contextual job required')

def compute(k,m):
    need(k in KINDS,'contextual kind');opts=settings(**m['options']);agent=validate(m['agent']);eid=m['episode_id']
    if k!='contextual_cad_profile':
        raw,sense=raw_problem(k,m);return portfolio(raw,opts,agent,sense,eid)
    cs=m['constraints'];need(isinstance(cs,list) and 1<=len(cs)<=7,'contextual profile size');checks=[];levels=[]
    for n in range(1,len(cs)+1):
        rows=[]
        for j in combinations(range(len(cs)),n):
            r,c=portfolio(raw_eliminate(m['dimension'],conj(m['domain'],*(cs[i] for i in j)),limits=m['limits']),opts,agent,episode_id=fingerprint([eid,j]))
            checks.append(dict(subset=list(j),summary=r,certificate=c));rows.append(r['truth'])
        levels.append('incompatible' if False in rows else 'compatible' if all(v is True for v in rows) else 'unknown')
    return dict(levels=levels,critical_order=next((i+1 for i,v in enumerate(levels) if v=='incompatible' and all(w=='compatible' for w in levels[:i])),None),certificates=len(checks),exact=sum(x['summary']['exact'] for x in checks),agent_sha256=fingerprint(agent)),checks

def verify(job):
    r,c=compute(job['kind'],job['model']);need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'contextual CAD replay mismatch');return r

def update(agent,verified_job,costs,instance,group):
    """Replay before learning; timings are external, never certified facts."""
    m=validate(agent);job=verified_job;need(canonical(m)==canonical(job['model']['agent']),'executed snapshot required')
    raw,sense=raw_problem(job['kind'],job['model']); r=verify(job); opts=settings(**job['model']['options'])
    need(isinstance(costs,list) and len(costs)==len(r['attempts']),'one cost per executed attempt')
    b=m['baseline'];rows=deepcopy(b['rows']); records=[]
    for a,c in zip(r['attempts'],costs):
        row=telemetry(dict(raw,limits=a['limits']),opts,a['route'],a['status']=='decided',c,instance,group,b['metric'],'contextual_replay_external_cost',sense);rows.append(row)
        records.append(dict(schema='mobs-contextual-observation-1',instance=instance,group=group,context=a['context'],available_actions=a['available_actions'],selected_action=a['route'],selection_probability=a['decision']['selection_probability'],distribution=a['decision']['probabilities'],decision_id=a['decision']['decision_id'],model_sha256=fingerprint(m),certificate_sha256=a['proof_sha256'],status=a['status'],reason=a['reason'],metrics=a['metrics'],cost=c,metric=b['metric'],reward=str(reward(row,m)),reward_contract=dict(cost_cap=m['cost_cap'],penalty=b['penalty'])))
    new=deepcopy(m);new['baseline']=fit_baseline(rows,**{k:v for k,v in b.items() if k not in ('schema','rows')})
    return dict(agent=new,observations=records,job_sha256=fingerprint(job))

def verify_update(agent,job,receipt):
    """Checks internal consistency, not physical truth of external measurements."""
    rows=receipt['observations'];need(bool(rows),'empty observation receipt')
    expected=update(agent,job,[r['cost'] for r in rows],rows[0]['instance'],rows[0]['group'])
    need(canonical(expected)==canonical(receipt),'contextual update receipt mismatch');return expected
