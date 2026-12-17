"""Opt-in episodic contextual learning for sound CAD scheduling.
The learner controls ordering only. Terminal credit is assigned after CAD replay;
this is Monte Carlo contextual credit, not a proof of optimal RL or local causality.
"""
from fractions import Fraction as Q
from hashlib import sha256
from random import Random
from .protocol import need, canonical
from .internal_cad_acquisition import Controller, InstrumentedCAD, settings
from .partial_cad_contract import run
from .cad_contract import raw_eliminate

KIND='internal_cad_learning'
ACTIONS={'projection':('canonical','degree_first'),
         'lifting':('zero_first','sections_first','sectors_first')}
SCHEMA='mobs-internal-policy-1'

def ratio(x):
    need(type(x) in (str,int,Q),'rational setting');return Q(x)

def snapshot(model=None):
    if model is None:return {'schema':SCHEMA,'episodes':0,'table':{}}
    need(isinstance(model,dict) and set(model)=={'schema','episodes','table'} and model['schema']==SCHEMA,'policy schema')
    need(type(model['episodes']) is int and model['episodes']>=0,'episode count')
    need(isinstance(model['table'],dict),'policy table');table={}
    for key,row in model['table'].items():
        need(isinstance(key,str) and isinstance(row,dict),'context row')
        phase=key.split('|',1)[0];need(phase in ACTIONS and set(row)<=set(ACTIONS[phase]),'policy actions')
        table[key]={}
        for action,v in row.items():
            need(isinstance(v,dict) and set(v)=={'n','loss'},'policy observation')
            n=v['n'];loss=ratio(v['loss']);need(type(n) is int and n>0 and 0<=loss<=n,'policy loss')
            table[key][action]={'n':n,'loss':str(loss)}
    return {'schema':SCHEMA,'episodes':model['episodes'],'table':table}

def fingerprint(model):return sha256(canonical(model).encode()).hexdigest()

def context(phase,level,f):
    # Fixed, cheap features. Parent IDs are deliberately excluded; counts are
    # bucketed, so unrelated fibres may collide (no sufficiency claim).
    def bucket(n):return min(int(n),3)
    if phase=='projection':
        v=[level,bucket(f['polynomials']),bucket(f['degree_min']),bucket(f['degree_max']),bucket(f['lower_polynomials'])]
    else:
        prev=f['previous_decisive'];v=[level,bucket(f['roots']),int(f['zero_section']),f['quantifier'],bucket(f['polynomials']),int(f['nullifications']>0),int(f['degree_drops']>0),'-' if prev is None else int(prev['section'])]
    return phase+'|'+canonical(v)

def config(max_queries=64,projection=True,lifting=True,epsilon='1/5',seed=0,work_scale=1000):
    c=settings(max_queries,projection,lifting);e=ratio(epsilon)
    need(0<=e<=1 and e.denominator<=10**9,'epsilon');need(type(seed) is int and 0<=seed<2**64,'seed')
    need(type(work_scale) is int and 0<work_scale<=10**12,'work scale')
    return c|{'epsilon':str(e),'seed':seed,'work_scale':work_scale}

class LearnedController(Controller):
    def __init__(self,c,model):
        super().__init__(c);self.model=model;self.rng=Random(c['seed'])
    def acquire(self,cad,phase,level,observe,choose):
        if not self.config[phase] or len(self.trace)>=self.config['max_queries']:
            self.fallback[phase]+=1;return None
        cad.tick();f=observe();baseline=choose(f);key=context(phase,level,f);actions=ACTIONS[phase];row=self.model['table'].get(key,{})
        # Unseen actions have neutral prior loss 1/2; one pseudo-observation
        # regularizes estimates. Baseline wins exact ties, then fixed order.
        means={a:(ratio(row[a]['loss'])+Q(1,2))/(row[a]['n']+1) if a in row else Q(1,2) for a in actions}
        greedy=min(actions,key=lambda a:(means[a],a!=baseline,actions.index(a)))
        e=ratio(self.config['epsilon']);p={a:e/len(actions)+(1-e if a==greedy else 0) for a in actions}
        # Exact discrete epsilon-greedy sampling, not a rounded float test.
        explore=self.rng.randrange(e.denominator)<e.numerator
        action=actions[self.rng.randrange(len(actions))] if explore else greedy
        self.trace.append(dict(phase=phase,level=level,features=f,context=key,baseline=baseline,greedy=greedy,action=action,explore=explore,probabilities={a:str(p[a]) for a in actions},propensity=str(p[action]),means={a:str(means[a]) for a in actions},work=cad.work))
        return action

def _credit(model,trace,summary,c):
    # Copy-on-update, no unexecuted action receives observations. Unknown
    # episodes have loss 1; completed episodes have loss <= 1/2.
    out=snapshot(model);out['episodes']+=1;credits=[]
    for ev in trace:
        remaining=summary['work']-ev['work']+1;need(remaining>=1,'work chronology')
        loss=Q(1) if summary['status']!='eliminated' else min(Q(1,2),Q(remaining,2*c['work_scale']))
        row=out['table'].setdefault(ev['context'],{});rec=row.setdefault(ev['action'],{'n':0,'loss':'0'})
        rec['n']+=1;rec['loss']=str(ratio(rec['loss'])+loss);credits.append(str(loss))
    return out,credits

def compute(raw,c,model):
    need(set(c)=={'max_queries','projection','lifting','epsilon','seed','work_scale'},'learning config')
    c=config(**c);model=snapshot(model);controller=LearnedController(c,model)
    summary,cert,_=run(raw,_factory=lambda d,o,l:InstrumentedCAD(d,o,l,controller),_controller=controller)
    updated,credits=_credit(model,controller.trace,summary,c)
    summary=dict(summary,learning={'queries':len(controller.trace),'fallback':controller.fallback,'exploration_draws':sum(ev['explore'] for ev in controller.trace),'model_before':fingerprint(model),'model_after':fingerprint(updated)})
    return summary,{'cad':cert,'trace':controller.trace,'credits':credits,'updated_model':updated}

def learned_internal_cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None,model=None,max_queries=64,projection=True,lifting=True,epsilon='1/5',seed=0,work_scale=1000):
    raw=raw_eliminate(dimension,formula,quantifiers,free_variables,limits);c=config(max_queries,projection,lifting,epsilon,seed,work_scale);model=snapshot(model)
    summary,cert=compute(raw,c,model)
    return {'kind':KIND,'model':{'raw':raw,'config':c,'policy':model},'summary':summary,'certificate':cert}

def verify_learned_internal_cad(job):
    need(job['kind']==KIND and set(job['model'])=={'raw','config','policy'},'internal learning model')
    m=job['model'];s,c=compute(m['raw'],m['config'],m['policy'])
    need(canonical(s)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'internal learning replay mismatch')
    return s

def update_internal_policy(job):
    """Only export a new snapshot after mathematical and decision replay."""
    verify_learned_internal_cad(job)
    return snapshot(job['certificate']['updated_model'])
