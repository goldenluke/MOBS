"""Certified synthesis over bounded finite-state controller grids."""
from fractions import Fraction as Q
from .controller_synthesis_contract import (matrices,summary,switching_values,switching_summary,uniform_scores,uniform_summary,deterministic,profile_summary,cardinal_summary,scalar_gain,switching_rows,physical_rows)
from .endogenous_tail import propose_matrix
from .undiscounted import undiscounted_controller

def synthesize_controller(models,memory=1,denominator=1,max_controllers=4096,objective='average',discount='9/10',threshold=0,bad_states=None,mix=True):
    raw=dict(models=models,memory=memory,denominator=denominator,max_controllers=max_controllers,objective=objective,discount=discount,threshold=threshold,bad_states=bad_states,mix=mix)
    data=matrices(raw);cs=data[1];lower,upper=data[-2:];p=propose_matrix(lower);q=propose_matrix(upper);n=len(cs)
    j=min(range(n),key=lambda j:max(row[j] for row in upper));w=[Q(i==j) for i in range(n)]
    if mix:
        w=min([w,p['learner_weights'],q['learner_weights']],key=lambda w:max(sum(x*y for x,y in zip(w,row)) for row in upper))
    prior=[Q(0)]*len(models)
    for i,x in zip(p['rows'],p['adversary_weights']):prior[i]=x
    job=dict(kind='synthesize_controller',model=raw,weights=w,prior=prior);job['summary']=summary(job,data);return job

def synthesize_switching(models,memory=1,max_controllers=4096,objective='average',discount='9/10',bad_states=None):
    raw=dict(models=models,memory=memory,denominator=1,max_controllers=max_controllers,objective=objective,discount=discount,threshold=0,bad_states=bad_states,mix=False)
    data=switching_values(raw);j=min(range(len(data[1])),key=lambda i:data[4][i]);job=dict(kind='synthesize_switching',model=raw,controller_index=j);job['summary']=switching_summary(job,data);return job

def _short_potential(rows,n,gain,upper):
    # Secondary optimization: reduce oscillation at a fixed optimal scalar gain.
    # Rational recomputation below is the only certification.
    from scipy.optimize import linprog
    sign=1 if upper else -1
    A=[];B=[]
    for x,row in enumerate(rows):
        for p,c in row:
            A.append([sign*(float(v)-int(x==j)) for j,v in enumerate(p)]+[0]);B.append(sign*float(gain-c))
    for x in range(n):A.append([int(x==j) for j in range(n)]+[-1]);B.append(0)
    lp=linprog([0]*n+[1],A_ub=A,b_ub=B,bounds=[(0,None)]*(n+1),method='highs')
    if not lp.success:return None
    return [Q(float(x)).limit_denominator(10**8) for x in lp.x[:-1]]

def _improve_potentials(ms,c,cert):
    from .controller_synthesis_contract import dot
    groups=[list(range(len(ms)))] if cert['switching'] else [[i] for i in range(len(ms))]
    phys=[physical_rows(M) for M in ms];out=[]
    for G,old in zip(groups,cert['potentials']):
        cr,_=switching_rows([ms[i] for i in G],c)
        pr=[list(dict.fromkeys((tuple(p),v) for i in G for p,v in phys[i][x])) for x in range(ms[0]['n_states'])]
        vals=[]
        for rows,upper,key in ((cr,True,'controller_bias'),(pr,False,'oracle_bias')):
            ext=max if upper else min;gain=scalar_gain(rows,upper);v=_short_potential(rows,len(rows),gain,upper)
            def quality(h):
                drift=ext(c+dot(p,h)-h[x] for x,row in enumerate(rows) for p,c in row)
                return (drift if upper else -drift,max(h)-min(h))
            vals.append(min([old[key]]+([v] if v is not None else []),key=quality))
        out.append(dict(controller_bias=vals[0],oracle_bias=vals[1]))
    return undiscounted_controller(ms,cert['controller'],cert['horizons'],cert['alpha'],cert['switching'],out)

def synthesize_uniform(models,memory=1,max_controllers=4096,switching=False,horizons=None,alpha='1/20'):
    raw=dict(models=models,memory=memory,max_controllers=max_controllers,switching=switching);data=uniform_scores(**raw);j=min(range(len(data[1])),key=lambda i:data[4][i]);cert=undiscounted_controller(data[0],deterministic(data[1][j]),horizons or [100,10000,1000000],alpha,switching)
    cert=_improve_potentials(data[0],data[1][j],cert)
    job=dict(kind='synthesize_uniform',model=raw,controller_index=j,potential_certificate=cert);job['summary']=uniform_summary(job,data);return job

def controller_memory_profile(models,max_memory=2,denominator=1,max_controllers=4096,objective='average',discount='9/10',threshold=0,bad_states=None,mix=True):
    raw=dict(models=models,denominator=denominator,max_controllers=max_controllers,objective=objective,discount=discount,threshold=threshold,bad_states=bad_states,mix=mix)
    job=dict(kind='controller_memory_profile',model=raw,max_memory=max_memory,levels=[synthesize_controller(**raw,memory=m) for m in range(1,max_memory+1)]);job['summary']=profile_summary(job);return job


def controller_cardinal_profile(models,memory=1,denominator=1,max_controllers=4096,objective='average',discount='9/10',threshold=0,bad_states=None,mix=True):
    from itertools import combinations
    from .protocol import need
    n=len(models);need(1<=n<=6,'cardinal profile up to 6 models');raw=dict(models=models,memory=memory,denominator=denominator,max_controllers=max_controllers,objective=objective,discount=discount,threshold=threshold,bad_states=bad_states,mix=mix)
    subs={','.join(map(str,J)):synthesize_controller(**(raw|{'models':[models[j] for j in J]})) for k in range(1,n+1) for J in combinations(range(n),k)}
    job=dict(kind='controller_cardinal_profile',model=raw,subproblems=subs);job['summary']=cardinal_summary(job);return job
