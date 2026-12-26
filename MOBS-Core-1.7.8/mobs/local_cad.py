"""Public demand-driven CAD interfaces (opt-in)."""
from .cad_contract import raw_eliminate,options
from .local_cad_contract import compute,settings

def job(kind,m):
    r,c=compute(kind,m);return dict(kind=kind,model=m,summary=r,certificate=c)

def local_cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None,**local_options):
    return job('local_cad_eliminate',dict(elimination=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),options=settings(**local_options)))

def local_cad_fiber(dimension,formula,fixed,quantifiers=None,free_variables=None,limits=None,**local_options):
    return job('local_cad_fiber',dict(elimination=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),fixed=fixed,options=settings(**local_options)))

def local_cad_optimize(dimension,domain,objective,sense='min',limits=None,**local_options):
    return job('local_cad_optimize',dict(optimization=dict(dimension=dimension,domain=domain,objective=objective,sense=sense,limits=options(limits or {})),options=settings(**local_options)))

def local_cad_quantified_optimum(dimension,formula,quantifiers,sense='min',value_variable=0,limits=None,**local_options):
    return job('local_cad_quantified_optimum',dict(elimination=raw_eliminate(dimension,formula,quantifiers,[value_variable],limits),sense=sense,options=settings(**local_options)))

def local_cad_profile(dimension,domain,constraints,limits=None,**local_options):
    return job('local_cad_profile',dict(dimension=dimension,domain=domain,constraints=constraints,limits=options(limits or {}),options=settings(**local_options)))
