"""Adaptive, certified portfolio of integral, partial, equational and local CAD."""
from .cad_contract import raw_eliminate,options
from .adaptive_cad_contract import compute,settings


def job(k,m):
    r,c=compute(k,m);return dict(kind=k,model=m,summary=r,certificate=c)


def adaptive_cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None,**portfolio_options):
    return job('adaptive_cad_eliminate',dict(elimination=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),options=settings(**portfolio_options)))


def adaptive_cad_optimize(dimension,domain,objective,sense='min',limits=None,**portfolio_options):
    return job('adaptive_cad_optimize',dict(optimization=dict(dimension=dimension,domain=domain,objective=objective,sense=sense,limits=options(limits or {})),options=settings(**portfolio_options)))


def adaptive_cad_quantified_optimum(dimension,formula,quantifiers,sense='min',value_variable=0,limits=None,**portfolio_options):
    return job('adaptive_cad_quantified_optimum',dict(elimination=raw_eliminate(dimension,formula,quantifiers,[value_variable],limits),sense=sense,options=settings(**portfolio_options)))


def adaptive_cad_profile(dimension,domain,constraints,limits=None,**portfolio_options):
    return job('adaptive_cad_profile',dict(dimension=dimension,domain=domain,constraints=constraints,limits=options(limits or {}),options=settings(**portfolio_options)))
