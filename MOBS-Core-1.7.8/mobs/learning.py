"""Learning-to-robust-planning pipeline."""
from .learning_contract import count_model,catalog,planning,count_events
from .verify_learning import summarize


def downstream(kind,kw):
    if kind=='conditional_robust':
        from .conditional import conditional_robust
        return conditional_robust(**kw)
    from .robust_infinite import robust_infinite
    return robust_infinite(**kw)


def learn_kernel(counts,g,s=None,*,alpha='1/20',anytime=True,plan=None):
    C,g,a,A,r,_=count_model(counts,g,alpha,anytime)
    kind,kw=planning(A,g,s,plan,r) if plan is not None else (None,None)
    out=dict(kind='learn_kernel',model=dict(counts=C,g=g,s=s,alpha=a,anytime=anytime,plan=plan),downstream=downstream(kind,kw) if kind else None,summary=None)
    out['summary']=summarize(out);return out


def learn_catalog(models,g,s=None,*,training_initial,episodes,alpha='1/20',plan=None):
    A,g,I,a,_,keep=catalog(models,g,s,training_initial,episodes,alpha)
    kind,kw=planning(A[keep[0]],g,s,plan,models=[A[j] for j in keep]) if plan is not None and keep else (None,None)
    out=dict(kind='learn_catalog',model=dict(models=A,g=g,s=s,training_initial=I,episodes=episodes,alpha=a,plan=plan),downstream=downstream(kind,kw) if kind else None,summary=None)
    out['summary']=summarize(out);return out
