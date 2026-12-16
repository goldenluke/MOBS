"""Public rational-kernel optimization and verification interfaces."""
from .rational_kernel_contract import compute,fixed,joint,settings
from .policy_parameter_contract import model as joint_model
from .protocol import need
from .adaptive_contract import rat

def ratio(numerator,denominator):
    """Preserve the declared denominator even when factors cancel."""
    return dict(numerator=numerator,denominator=denominator)

def model(dimension,domain,transitions,initial,rewards,objective='stage',criterion='average_stage',alpha='1/2',threshold=0,pole_policy='reject',discount=None,limits=None,max_strata=64,max_pieces=256):
    return dict(dimension=dimension,domain=domain,transitions=transitions,initial=initial,rewards=rewards,objective=objective,criterion=criterion,alpha=alpha,threshold=threshold,pole_policy=pole_policy,discount=discount,**settings(limits,max_strata,max_pieces))

def rational_kernel_average(**kwargs):
    m=model(**kwargs);need(m['discount'] is None,'use discounted interface');r,c=compute(m);return dict(kind='rational_kernel_average',model=m,summary=r,certificate=c)

def rational_kernel_discounted(discount='1/2',**kwargs):
    need(discount is not None,'discount required');m=model(discount=discount,**kwargs);r,c=compute(m);return dict(kind='rational_kernel_discounted',model=m,summary=r,certificate=c)

def rational_kernel_fixed(point,**kwargs):
    m=model(**kwargs);return dict(kind='rational_kernel_fixed',model=m,point=point,summary=fixed(m,point),certificate=None)

def rational_kernel_synthesis(discount=None,**kwargs):
    m=joint_model(**kwargs);m['discount']=discount;r,c=joint(m);return dict(kind='rational_kernel_synthesis',model=m,summary=r,certificate=c)

def rational_kernel_guarantee(base,threshold):
    rat(threshold);m=dict(base=base,threshold=threshold);r,c=joint(base,threshold);return dict(kind='rational_kernel_guarantee',model=m,summary=r,certificate=c)
