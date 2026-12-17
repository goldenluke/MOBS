"""Finite minimax synthesis of nonanticipative internal CAD schedules.
The algebraic motor is replayed, not replaced by a learned certificate.
"""
from fractions import Fraction as Q
from .protocol import need, canonical
from .internal_cad_acquisition import Controller, InstrumentedCAD, settings
from .internal_cad_learning import ACTIONS, context
from .partial_cad_contract import run
from .cad_contract import raw_eliminate
from .selection_obstruction import solve_game, verify_game

KIND = 'internal_cad_minimax'

def _policy(p):
    need(isinstance(p, dict), 'policy map')
    for k,a in p.items():
        need(isinstance(k,str) and k.split('|',1)[0] in ACTIONS and a in ACTIONS[k.split('|',1)[0]], 'inadmissible policy action')
    return dict(p)

class PolicyController(Controller):
    def __init__(self,c,p):
        super().__init__(c); self.policy=p
    def acquire(self,cad,phase,level,observe,choose):
        if not self.config[phase] or len(self.trace)>=self.config['max_queries']:
            self.fallback[phase]+=1;return None
        cad.tick(); f=observe(); k=context(phase,level,f); baseline=choose(f)
        a=self.policy.get(k,self.policy.get(phase+'|*',baseline))
        self.trace.append(dict(phase=phase,level=level,context=k,features=f,action=a,work=cad.work))
        return a

def _execute(raw,c,p):
    controller=PolicyController(c,p)
    s,cert,_=run(raw,_factory=lambda d,o,l:InstrumentedCAD(d,o,l,controller),_controller=controller)
    return dict(summary=s,certificate=cert,trace=controller.trace,fallback=controller.fallback)

def _model(instances, policies, exhaustive, max_queries, projection, lifting, max_runs, failure_penalty, regret):
    need(isinstance(instances,list) and 0<len(instances)<=64,'scenario limit')
    need(type(exhaustive) is bool and type(regret) is bool,'boolean settings')
    need(type(max_runs) is int and 1<=max_runs<=100000,'run limit')
    need(type(failure_penalty) is int and failure_penalty>0,'failure penalty')
    raws=[raw_eliminate(**r) for r in instances]
    if exhaustive:need(policies is None,'exhaustive mode takes no catalog')
    else:need(isinstance(policies,list) and 0<len(policies)<=1000,'finite catalog required')
    ps=None if exhaustive else [_policy(p) for p in policies]
    need(ps is None or len({canonical(p) for p in ps})==len(ps),'duplicate policies')
    return dict(instances=raws,policies=ps,exhaustive=exhaustive,config=settings(max_queries,projection,lifting),max_runs=max_runs,failure_penalty=failure_penalty,regret=regret)

def _enumerate(m):
    """Explore partial maps by first reachable unmapped context. A leaf has
    no missing context in any scenario, hence all extensions behave identically.
    Search cap raises, never returns a misleading optimum on a partial catalog.
    """
    c=m['config']; count=0; columns=[]; truths=[None]*len(m['instances'])
    def evaluate(p):
        nonlocal count
        need(count+len(m['instances'])<=m['max_runs'],'synthesis run budget exceeded')
        runs=[]
        for i,raw in enumerate(m['instances']):
            r=_execute(raw,c,p); count+=1; s=r['summary']
            if s['status']=='eliminated':
                # Different orderings must not change the truth on closed inputs.
                if raw.get('free_variables')==[]:
                    t=canonical(s['truth']); need(truths[i] is None or truths[i]==t,'conflicting closed results');truths[i]=t
            runs.append(r)
        return runs
    stack=[{}] if m['exhaustive'] else list(reversed(m['policies']))
    while stack:
        p=stack.pop(); runs=evaluate(p)
        missing=next((e for r in runs for e in r['trace'] if e['context'] not in p),None) if m['exhaustive'] else None
        if missing is not None:
            k=missing['context']; stack.extend(p|{k:a} for a in reversed(ACTIONS[missing['phase']]))
        else:columns.append(dict(policy=p,runs=runs))
    need(columns,'empty synthesis')
    losses=[[col['runs'][i]['summary']['work']+(0 if col['runs'][i]['summary']['status']=='eliminated' else m['failure_penalty']) for col in columns] for i in range(len(m['instances']))]
    need(all(len(row)==len(columns) for row in losses),'loss dimensions')
    return columns,losses,count

def _game(m,losses):
    return [[1] for _ in losses],[[row] for row in losses]

def _summary(m,cols,losses,count,g):
    return dict(lower=g['lower'],upper=g['upper'],exact=int(g['exact']),certificates=1,
                policies=len(cols),scenarios=len(losses),replayed_runs=count,
                scope='all reachable stationary context maps' if m['exhaustive'] else 'declared finite catalog',
                regret=m['regret'],best_pure=min(max(row[j]-(min(row) if m['regret'] else 0) for row in losses) for j in range(len(cols))),
                scenario_losses=g['scenario_losses'],conclusive_runs=sum(r['summary']['status']=='eliminated' for col in cols for r in col['runs']))

def internal_cad_minimax(instances,policies=None,exhaustive=False,max_queries=64,projection=True,lifting=True,max_runs=1000,failure_penalty=1000,regret=False):
    m=_model(instances,policies,exhaustive,max_queries,projection,lifting,max_runs,failure_penalty,regret)
    cols,L,count=_enumerate(m); K,T=_game(m,L);g=solve_game(K,T,regret=regret)
    return dict(kind=KIND,model=m,summary=_summary(m,cols,L,count,g),certificate=dict(columns=cols,losses=L,policy=g['policy'],prior=g['prior']))

def verify_internal_cad_minimax(job):
    need(job['kind']==KIND,'kind');m=job['model'];c=m['config']
    reconstructed=_model(m['instances'],m['policies'],m['exhaustive'],**c,max_runs=m['max_runs'],failure_penalty=m['failure_penalty'],regret=m['regret'])
    need(canonical(m)==canonical(reconstructed),'model mismatch')
    cols,L,count=_enumerate(m); cert=job['certificate'];need(set(cert)=={'columns','losses','policy','prior'},'certificate fields')
    need(canonical(cols)==canonical(cert['columns']) and canonical(L)==canonical(cert['losses']),'CAD replay/catalog coverage mismatch')
    K,T=_game(m,L);g=verify_game(K,T,cert['policy'],cert['prior'],regret=m['regret']);s=_summary(m,cols,L,count,g)
    need(canonical(s)==canonical(job['summary']),'minimax summary mismatch');return s

def execute_synthesized(job,instance,seed=0):
    """Replay synthesis, then draw one whole policy with exact rational weights.
    The new instance is outside the certified catalog unless explicitly included.
    """
    from random import Random
    from math import lcm
    verify_internal_cad_minimax(job);need(type(seed) is int,'seed')
    p=list(map(Q,job['certificate']['policy'][0]));den=lcm(*(v.denominator for v in p));u=Random(seed).randrange(den)
    for j,v in enumerate(p):
        u-=int(v*den)
        if u<0:break
    col=job['certificate']['columns'][j];raw=raw_eliminate(**instance)
    return dict(index=j,seed=seed,propensity=str(p[j]),run=_execute(raw,job['model']['config'],col['policy']))

def verify_synthesized_execution(job,instance,execution):
    expected=execute_synthesized(job,instance,execution['seed'])
    need(canonical(expected)==canonical(execution),'synthesized execution replay mismatch')
    return expected['run']['summary']
