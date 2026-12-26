"""Lazy feature queries at the CAD portfolio boundary; exact routing replay."""
from fractions import Fraction as Q
from hashlib import sha256
from .protocol import canonical
from .selection_obstruction import _require,verify_selection_job
from .cad_contract import raw_eliminate
from .adaptive_cad import adaptive_cad_eliminate
from .adaptive_cad_contract import verify,ROUTES,settings

FEATURES=('dimension','has_equality','has_disjunction','has_free_variables','multiple_quantifier_blocks')

def feature(raw,name):
    if name=='dimension':return raw['dimension']
    if name=='has_free_variables':return int(bool(raw['free_variables']))
    if name=='multiple_quantifier_blocks':return int(len(raw['quantifiers'])>1)
    _require(name in FEATURES,'unknown CAD feature')
    def visit(f):
        op=f['op']
        if name=='has_equality' and op=='atom' and f['relation']=='eq':return True
        if name=='has_disjunction' and op in ('or','implies'):return True
        return any(visit(x) for x in ([f['arg']] if op=='not' else f.get('args',[])))
    return int(visit(raw['formula']))

def decision(raw,model,feature_names,draw):
    _require(model['kind']=='selection_obstruction_noisy','acquisition model kind');verify_selection_job(model)
    params=model['params'];names=list(feature_names)
    _require(len(names)==len(params['costs']) and all(n in FEATURES for n in names),'feature names')
    _require(all(len(row)==len(ROUTES) for row in params['losses']),'route loss alignment')
    p=Q(draw);_require(0<=p<1,'draw outside [0,1)');s=Q(0); chosen=None
    for r in model['result']['support']:
        s+=Q(r['probability'])
        if p<s:chosen=r['tree'];break
    _require(chosen is not None,'missing policy mass');t=chosen;cost=Q(0);trace=[];seen=set();fallback=False
    while t[0]=='query':
        j=t[1];_require(j not in seen,'repeated slot');seen.add(j);value=feature(raw,names[j]);cost+=Q(params['costs'][j]);trace.append(dict(slot=j,feature=names[j],value=value,cost=cost))
        _require(cost<=Q(params['budget']),'acquisition budget exceeded')
        next_tree=next((child for label,child in t[2] if type(label)==type(value) and label==value),None)
        if next_tree is None:fallback=True;break
        t=next_tree
    order=list(ROUTES) if fallback else [ROUTES[t[1]]]+[r for r in ROUTES if r!=ROUTES[t[1]]]
    return dict(trace=trace,cost=cost,fallback=fallback,routes=order,model_sha256=sha256(canonical(model).encode()).hexdigest(),draw=p)

def acquisition_cad_eliminate(dimension,formula,model,feature_names,draw='0',quantifiers=None,free_variables=None,limits=None):
    raw=raw_eliminate(dimension,formula,quantifiers,free_variables,limits);d=decision(raw,model,feature_names,draw)
    cad=adaptive_cad_eliminate(**raw,routes=d['routes'],selection='adaptive' if d['fallback'] else 'ordered',budget_divisors=[1])
    return dict(kind='selection_acquisition_cad',raw=raw,model=model,feature_names=list(feature_names),draw=Q(draw),decision=d,cad=cad)

def verify_acquisition_cad(job):
    raw=job['raw'];d=decision(raw,job['model'],job['feature_names'],job['draw']);_require(canonical(d)==canonical(job['decision']),'acquisition trace mismatch')
    expected=dict(elimination=raw,options=settings(routes=d['routes'],selection='adaptive' if d['fallback'] else 'ordered',budget_divisors=[1]))
    cad=job['cad'];_require(cad['kind']=='adaptive_cad_eliminate' and canonical(cad['model'])==canonical(expected),'CAD input binding mismatch')
    return verify(cad)


def acquisition_cad_after_probe(dimension,formula,model,feature_names,probe_route='equational',probe_limits=None,draw='0',quantifiers=None,free_variables=None,limits=None):
    """Run one verified probe; only acquire information if it is inconclusive.
    Limits are per attempt, not a shared resource ceiling. No internal CAD hook.
    """
    raw=raw_eliminate(dimension,formula,quantifiers,free_variables,limits)
    probe_raw=dict(raw,limits=raw_eliminate(dimension,formula,quantifiers,free_variables,probe_limits)['limits'])
    probe=adaptive_cad_eliminate(**probe_raw,routes=[probe_route],selection='ordered',budget_divisors=[1],max_attempts=1)
    r=verify(probe); tail=None
    if r['status']=='unknown':tail=acquisition_cad_eliminate(**raw,model=model,feature_names=feature_names,draw=draw)
    return dict(kind='selection_acquisition_cad_probe',raw=raw,probe_raw=probe_raw,probe_route=probe_route,probe=probe,model=model,feature_names=list(feature_names),draw=Q(draw),tail=tail)


def verify_acquisition_cad_probe(job):
    raw=job['raw'];pr=job['probe_raw'];_require(canonical({k:v for k,v in raw.items() if k!='limits'})==canonical({k:v for k,v in pr.items() if k!='limits'}),'probe formula mismatch')
    p=job['probe'];expected=dict(elimination=pr,options=settings(routes=[job['probe_route']],selection='ordered',budget_divisors=[1],max_attempts=1))
    _require(p['kind']=='adaptive_cad_eliminate' and canonical(p['model'])==canonical(expected),'probe binding mismatch');r=verify(p)
    if r['status']!='unknown':
        _require(job['tail'] is None,'unexpected acquisition after conclusion');return r
    t=job['tail'];_require(isinstance(t,dict),'missing acquisition after inconclusive probe')
    for k in ('raw','model','feature_names','draw'):_require(canonical(t[k])==canonical(job[k]),'tail binding mismatch')
    u=verify_acquisition_cad(t)
    return dict(u,certificates=r['certificates']+u['certificates'],exact=r['exact']+u['exact'],probe_status=r['status'])
