"""Small replayable contextual controls, separate from timing experiments."""
from .contextual_cad import *
from .adaptive_cad_benchmark import cases as prior
from .learned_cad_training import ROWS

def cases():
    p=prior();out={}
    for n in ('square-root-qe','nullification','irrational-optimum','quantified-optimum','profile','budget'):
        for alg in ('epsilon_greedy','linucb'):
            s=p[n].copy();s['kind']=s['kind'].replace('adaptive_','contextual_');s.update(agent=contextual_cad_fit(ROWS,algorithm=alg,seed=7,cold_explore=True),episode_id=n+'-'+alg,budget_divisors=[1]);out[n+'-'+alg]=s
    return out

def jobs():return {'contextual-cad/'+n:globals()[s['kind']](**{k:v for k,v in s.items() if k!='kind'}) for n,s in cases().items()}
