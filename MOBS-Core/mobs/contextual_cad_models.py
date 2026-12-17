"""Contextual policies. Statistical scores never enter algebraic validity.
LinUCB uses floating point ridge solves; recorded policy replay is environment-bound.
"""
from fractions import Fraction as Q
from hashlib import sha256
from random import Random
from copy import deepcopy
from math import sqrt
import numpy as np
from .protocol import need, canonical
from .learned_cad_contract import fit as fit_baseline, validate_model, fingerprint, distance, WIDTH

SCHEMA='mobs-contextual-cad-1'

def fit(historical_telemetry=None, *, algorithm='linucb', epsilon='1/5', alpha='1/2', ridge='1', seed=0, cost_cap=2000000, penalty=2000000, metric='microseconds', baseline=None, cold_explore=False):
    need(algorithm in ('epsilon_greedy','linucb'),'contextual algorithm')
    need(all(isinstance(v,(str,int,Q)) and not isinstance(v,bool) and len(str(v))<=64 for v in (epsilon,alpha,ridge)),'rational policy parameters')
    e,a,l=map(Q,(epsilon,alpha,ridge))
    need(all(max(v.numerator.bit_length(),v.denominator.bit_length())<=64 for v in (e,a,l)),'policy precision')
    need(0<=e<=1 and 0<=a<=100 and Q(1,1000000)<=l<=1000000,'policy parameters')
    need(type(seed)is int and 0<=seed<2**64,'seed')
    need(type(cost_cap)is int and 1<=cost_cap<=10**12,'cost cap')
    need(type(cold_explore)is bool,'cold exploration flag')
    need(baseline is None or historical_telemetry is None,'provide rows or baseline, not both')
    b=fit_baseline(historical_telemetry,metric=metric,penalty=penalty) if baseline is None else validate_model(baseline)
    return dict(schema=SCHEMA,algorithm=algorithm,epsilon=str(e),alpha=str(a),ridge=str(l),seed=seed,cost_cap=cost_cap,cold_explore=cold_explore,baseline=deepcopy(b))

def validate(agent):
    need(isinstance(agent,dict) and agent.get('schema')==SCHEMA,'contextual schema')
    m=fit(**{k:v for k,v in agent.items() if k!='schema'})
    need(canonical(m)==canonical(agent),'noncanonical contextual snapshot')
    return m

def loss(row,agent):
    # Explicit clipped consumed cost, plus failure penalty. Not time-to-completion.
    p=agent['baseline']['penalty']; return min(row['cost'],agent['cost_cap'])+p*(not row['solved'])

def reward(row,agent):
    return Q(1)-Q(loss(row,agent),agent['cost_cap']+agent['baseline']['penalty'])

def embedding(vector):
    # Bounded, fixed transformation with intercept; no fitted normalization leakage.
    return np.array([1.]+[(v+1).bit_length()/24 for v in vector],dtype=float)

def distribution(agent,context,available,heuristic,ordered=False):
    m=validate(agent);b=m['baseline'];need(isinstance(available,list) and available and len(set(available))==len(available),'available routes')
    from .adaptive_cad_contract import ROUTES
    need(set(available)<=set(ROUTES) and set(heuristic)==set(available) and len(heuristic)==len(available),'heuristic routes')
    v=context['vector'];need(len(v)==WIDTH and all(type(i)is int and 0<=i<=10**7 for i in v),'context vector')
    matches=[r for r in b['rows'] if all(r[k]==context[k] for k in ('context','limits','task'))]
    scores={}; x=embedding(v)
    for route in heuristic:
        rows=[r for r in matches if r['route']==route]
        near=sorted(((distance(v,r['vector']),r) for r in rows),key=lambda z:(z[0],canonical(z[1])))
        near=[(d,r) for d,r in near if d<=b['max_distance']][:b['neighbors']]
        supported=len({r['instance'] for d,r in near})>=b['min_neighbors']
        ws=[Q(1,1+d) for d,r in near]; prior=Q(sum((reward(r,m) for r in rows),Q(0)),len(rows)) if rows else Q(1,2)
        denom=sum(ws)+b['shrinkage']; pred=(sum((w*reward(r,m) for w,(_,r) in zip(ws,near)),Q(0))+b['shrinkage']*prior)/denom if denom else prior
        uncertainty=0.; index=float(pred)
        if m['algorithm']=='linucb':
            A=float(Q(m['ridge']))*np.eye(len(x)); y=np.zeros(len(x))
            for r in rows:
                z=embedding(r['vector']); A+=np.outer(z,z); y+=float(reward(r,m))*z
            pred=float(x@np.linalg.solve(A,y)); uncertainty=sqrt(max(0.,float(x@np.linalg.solve(A,x))))
            index=pred+float(Q(m['alpha']))*uncertainty
        scores[route]=dict(supported=supported,matching=len(rows),prediction=round(float(pred),12),uncertainty=round(uncertainty,12),index=round(index,12))
    covered=all(s['supported'] for s in scores.values()); cold=not matches or any(distance(v,r['vector'])<=b['max_distance'] for r in matches)
    fallback=ordered or not covered and not (cold and m['cold_explore'])
    best=heuristic[0] if fallback else max(heuristic,key=lambda r:scores[r]['index'])
    e=Q(0) if fallback else Q(m['epsilon']); n=len(available)
    probs={r:str(e/n+(1-e if r==best else 0)) for r in heuristic}
    return dict(probabilities=probs,greedy=best,fallback=fallback,scores=scores,model_sha256=fingerprint(m))

def select(agent,context,available,heuristic,decision_id,ordered=False):
    d=distribution(agent,context,available,heuristic,ordered)
    # Uniform rational draw, rather than a floating point approximation to propensity.
    from math import lcm
    ps={r:Q(p) for r,p in d['probabilities'].items()}; den=lcm(*(p.denominator for p in ps.values()))
    seed=int(sha256(canonical([agent['seed'],decision_id,d['model_sha256']]).encode()).hexdigest(),16)
    draw=Random(seed).randrange(den); cumulative=0
    for r in heuristic:
        cumulative+=int(ps[r]*den)
        if draw<cumulative:
            return d|dict(action=r,selection_probability=str(ps[r]),draw=draw,denominator=den,decision_id=decision_id)
    raise AssertionError('probability mass')
