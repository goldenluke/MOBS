"""Public interfaces for empirical CAD route scheduling."""
from .cad_contract import raw_eliminate,options
from .adaptive_cad_contract import settings
from .learned_cad_contract import compute,fit,rank,update,validate_model,telemetry

learned_cad_fit=fit
learned_cad_update=update
learned_cad_rank=rank


def _opts(performance_model,kwargs):
    return dict(options=settings(**kwargs),performance_model=fit() if performance_model is None else validate_model(performance_model))


def job(k,m):
    r,c=compute(k,m);return dict(kind=k,model=m,summary=r,certificate=c)


def learned_cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None,performance_model=None,**portfolio_options):
    return job('learned_cad_eliminate',dict(elimination=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),**_opts(performance_model,portfolio_options)))


def learned_cad_optimize(dimension,domain,objective,sense='min',limits=None,performance_model=None,**portfolio_options):
    return job('learned_cad_optimize',dict(optimization=dict(dimension=dimension,domain=domain,objective=objective,sense=sense,limits=options(limits or {})),**_opts(performance_model,portfolio_options)))


def learned_cad_quantified_optimum(dimension,formula,quantifiers,sense='min',value_variable=0,limits=None,performance_model=None,**portfolio_options):
    return job('learned_cad_quantified_optimum',dict(elimination=raw_eliminate(dimension,formula,quantifiers,[value_variable],limits),sense=sense,**_opts(performance_model,portfolio_options)))


def learned_cad_profile(dimension,domain,constraints,limits=None,performance_model=None,**portfolio_options):
    return job('learned_cad_profile',dict(dimension=dimension,domain=domain,constraints=constraints,limits=options(limits or {}),**_opts(performance_model,portfolio_options)))


def learned_cad_collect(dimension,formula,instance,group,quantifiers=None,free_variables=None,limits=None,**portfolio_options):
    """Measure each permitted route at the full declared caps, then replay its proof.
    Timing is the proposal time (including portfolio overhead), not certified or portable.
    Return observations and jobs, allowing the caller to retain full proof evidence.
    """
    from time import perf_counter_ns
    from .adaptive_cad import adaptive_cad_eliminate
    from .verify import verify_job
    opts=settings(**portfolio_options)
    raw=raw_eliminate(dimension,formula,quantifiers,free_variables,limits)
    observations=[];jobs={}
    for route in opts['routes']:
        subopts=dict(opts,routes=[route],budget_divisors=[1],max_attempts=1,selection='ordered')
        t=perf_counter_ns()
        j=adaptive_cad_eliminate(**raw,**subopts)
        cost=max(1,(perf_counter_ns()-t)//1000)
        r=verify_job(j);jobs[route]=j
        observations.append(telemetry(raw,opts,route,r['status']!='unknown',cost,instance,group,origin='measured_and_replayed'))
    return dict(observations=fit(observations)['rows'],jobs=jobs)
