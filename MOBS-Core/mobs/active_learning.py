"""Active hidden-kernel experiment design with exact verifier."""
from fractions import Fraction as Q
from .protocol import canonical,need
from .active_learning_contract import prepare_active,tree_model,design_data,design_summary
from .verify_active_learning import active_summary
from .profile_contract import key,subsets


def active_learn(models,initial,**kwargs):
    from .expected import propose
    spec,trace,keep,L,post=prepare_active(models,initial,**kwargs);jobs={}
    if keep:
        Js=[tuple(keep[i] for i in J) for J in subsets(len(keep))] if spec['profile'] else [tuple(keep)]
        for J in Js:
            row={}
            for fixed in ([False,True] if spec['compare_open_loop'] else [False]):
                model,_=tree_model(spec,keep,post,J,fixed)
                row['fixed' if fixed else 'adaptive']=propose({},model)['certificate']
            jobs[key(J)]=row
    out=dict(kind='active_learn',model=spec,subproblems=jobs,summary=None);out['summary']=active_summary(out);return out


def exploration_design(models,initial,words,alpha='1/20'):
    import numpy as np
    from scipy.optimize import linprog
    A,I,a,pairs,T=design_data(models,initial,words,alpha);n=len(words);m=len(T);V=np.array(T,dtype=float)
    # maximize min pair TV; minimizing opposite objective yields nonnegative dual pair weights
    r=linprog([0]*n+[-1],A_ub=np.c_[-V,np.ones(m)],b_ub=np.zeros(m),A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(0,1)]*n+[(0,None)],method='highs')
    def simplex(v):
        w=[Q(max(0,float(x))).limit_denominator(10**8) for x in v];return [x/sum(w) for x in w] if sum(w) else [Q(1,len(w))]*len(w)
    p=simplex(r.x[:-1]) if r.success else [Q(1,n)]*n;l=simplex(-r.ineqlin.marginals) if r.success else [Q(1,m)]*m
    out=dict(kind='exploration_design',model=dict(models=A,initial=I,words=words,alpha=a),weights=p,prior=l,summary=None);out['summary']=design_summary(out);return out


def policy_table(job,subset=None,*,fixed=False):
    """Read executable observable-history policy (including schedule commitment).
    No hidden model identity or hidden state is an argument of a policy decision.
    A zero-probability branch may have an arbitrary valid decision.
    """
    from .verify_active_learning import verify_active_learning
    verify_active_learning(job);need(job['kind']=='active_learn','active job required')
    spec,trace,keep,L,post=prepare_active(**job['model']);J=tuple(keep if subset is None else subset);need(key(J) in job['subproblems'],'uncertified subfamily')
    c=job['subproblems'][key(J)].get('fixed' if fixed else 'adaptive');need(c is not None and c['mode']=='risk','no feasible policy certificate');_,info=tree_model(spec,keep,post,J,fixed)
    from .adaptive_contract import rat
    return [dict(history=h['history'],decisions=[dict(choice=x,probability=rat(y)) for x,y in zip(h['choices'],p) if rat(y)]) for h,p in zip(info,c['policy'])]
