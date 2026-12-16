"""Opt-in reduced EC CAD interfaces; historical CAD contracts unchanged."""
from .cad_contract import raw_eliminate,options
from .equational_cad_contract import compute,ec_options

def job(kind,m):
    r,c=compute(kind,m);return dict(kind=kind,model=m,summary=r,certificate=c)

def equational_cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None,strategy='zero_first',pruning=True,ordering='input',fallback=True):
    return job('equational_cad_eliminate',dict(elimination=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),options=ec_options(strategy,pruning,ordering,fallback)))

def equational_cad_optimize(dimension,domain,objective,sense='min',limits=None,strategy='zero_first',pruning=True,ordering='input',fallback=True):
    return job('equational_cad_optimize',dict(optimization=dict(dimension=dimension,domain=domain,objective=objective,sense=sense,limits=options(limits or {})),options=ec_options(strategy,pruning,ordering,fallback)))

def equational_cad_quantified_optimum(dimension,formula,quantifiers,sense='min',value_variable=0,limits=None,strategy='zero_first',pruning=True,ordering='input',fallback=True):
    return job('equational_cad_quantified_optimum',dict(elimination=raw_eliminate(dimension,formula,quantifiers,[value_variable],limits),sense=sense,options=ec_options(strategy,pruning,ordering,fallback)))

def equational_cad_profile(dimension,domain,constraints,limits=None,strategy='zero_first',pruning=True,ordering='input',fallback=True):
    return job('equational_cad_profile',dict(dimension=dimension,domain=domain,constraints=constraints,limits=options(limits or {}),options=ec_options(strategy,pruning,ordering,fallback)))
