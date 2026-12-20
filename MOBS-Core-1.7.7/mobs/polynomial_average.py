"""Public interfaces for polynomial-kernel asymptotic synthesis."""
from .polynomial_average_contract import settings,compute,fixed,dynamic_compile

def model(dimension,domain,transitions,initial,rewards,objective='stage',criterion='average_stage',alpha='1/2',threshold=0,limits=None,max_strata=64,max_pieces=256):
    return dict(dimension=dimension,domain=domain,transitions=transitions,initial=initial,rewards=rewards,objective=objective,criterion=criterion,alpha=alpha,threshold=threshold,**settings(limits,max_strata,max_pieces))

def polynomial_average(dimension,domain,transitions,initial,rewards,objective='stage',criterion='average_stage',alpha='1/2',threshold=0,limits=None,max_strata=64,max_pieces=256):
    m=model(dimension,domain,transitions,initial,rewards,objective,criterion,alpha,threshold,limits,max_strata,max_pieces);r,c=compute(m);return dict(kind='polynomial_average',model=m,summary=r,certificate=c)

def polynomial_average_fixed(dimension,domain,transitions,initial,rewards,point,objective='stage',criterion='average_stage',alpha='1/2',threshold=0,limits=None,max_strata=64,max_pieces=256):
    m=model(dimension,domain,transitions,initial,rewards,objective,criterion,alpha,threshold,limits,max_strata,max_pieces);return dict(kind='polynomial_average_fixed',model=m,point=point,summary=fixed(m,point),certificate=None)

def polynomial_dynamic_average(graph,worlds,scores,objective='stage',criterion='average_stage',alpha='1/2',threshold=0,parameter_domain=None,limits=None,max_strata=64,max_pieces=256):
    raw=dict(graph=graph,worlds=worlds,scores=scores,objective=objective,criterion=criterion,alpha=alpha,threshold=threshold,parameter_domain=parameter_domain,**settings(limits,max_strata,max_pieces));m,layout=dynamic_compile(raw);r,c=compute(m);return dict(kind='polynomial_dynamic_average',model=raw,summary=dict(r,layout=layout),certificate=dict(compiled_model=m,proof=c))
