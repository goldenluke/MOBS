"""Public interfaces for simultaneous asymptotic policy/parameter synthesis."""
from .policy_parameter_contract import model,compute,fsc_compute,profile_compute,settings,ORDERS

def policy_parameter_average(policy_dimension,parameter_dimension,policy_domain,parameter_domain,transitions,initial,rewards,objective='stage',criterion='average_stage',alpha='1/2',threshold=0,orders=None,limits=None,max_strata=64,max_pieces=256):
    m=model(policy_dimension,parameter_dimension,policy_domain,parameter_domain,transitions,initial,rewards,objective,criterion,alpha,threshold,orders,limits,max_strata,max_pieces);r,c=compute(m);return dict(kind='policy_parameter_average',model=m,summary=r,certificate=c)

def fsc_parameter_average(parameter_dimension,parameter_domain,transitions,initial,costs,observations,memory=1,initial_memory=0,action_rows=None,update_rows=None,policy_domain=None,criterion='average_stage',alpha='1/2',threshold=0,orders=None,limits=None,max_strata=64,max_pieces=256):
    m=dict(parameter_dimension=parameter_dimension,parameter_domain=parameter_domain,transitions=transitions,initial=initial,costs=costs,observations=observations,memory=memory,initial_memory=initial_memory,action_rows=action_rows,update_rows=update_rows,policy_domain=policy_domain,criterion=criterion,alpha=alpha,threshold=threshold,orders=list(ORDERS) if orders is None else orders,**settings(limits,max_strata,max_pieces));r,c=fsc_compute(m);return dict(kind='fsc_parameter_average',model=m,summary=r,certificate=c)

def policy_parameter_profile(base,parameter_sets):
    m=dict(base=base,parameter_sets=parameter_sets);r,c=profile_compute(m);return dict(kind='policy_parameter_profile',model=m,summary=r,certificate=c)

def policy_parameter_guarantee(base,threshold):
    from .policy_parameter_contract import guarantee_compute
    m=dict(base=base,threshold=threshold);r,c=guarantee_compute(m);return dict(kind='policy_parameter_guarantee',model=m,summary=r,certificate=c)

def policy_parameter_fixed(base,policy,parameter):
    from .policy_parameter_contract import fixed_compute
    m=dict(base=base,policy=policy,parameter=parameter);r,c=fixed_compute(m);return dict(kind='policy_parameter_fixed',model=m,summary=r,certificate=c)
