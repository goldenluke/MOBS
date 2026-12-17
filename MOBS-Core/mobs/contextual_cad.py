"""Public contextual CAD API."""
from .cad_contract import raw_eliminate,options
from .adaptive_cad_contract import settings,features,initial_order
from .contextual_cad_contract import compute,update,verify,context_for
from .contextual_cad_models import fit,validate,select
contextual_cad_fit=fit
contextual_cad_update=update
contextual_cad_replay=verify

def _opts(agent,episode_id,kw):return dict(options=settings(**kw),agent=fit() if agent is None else validate(agent),episode_id=episode_id)
def job(k,m):
    r,c=compute(k,m);return dict(kind=k,model=m,summary=r,certificate=c)
def contextual_cad_select(raw,agent,decision_id='0',sense=None,**kw):
    opts=settings(**kw);h=initial_order(features(raw,opts['ordering']),opts)
    return select(agent,context_for(raw,opts,sense),h,h,decision_id,opts['selection']=='ordered')
def contextual_cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None,agent=None,episode_id='0',**kw):
    return job('contextual_cad_eliminate',dict(elimination=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),**_opts(agent,episode_id,kw)))
def contextual_cad_optimize(dimension,domain,objective,sense='min',limits=None,agent=None,episode_id='0',**kw):
    return job('contextual_cad_optimize',dict(optimization=dict(dimension=dimension,domain=domain,objective=objective,sense=sense,limits=options(limits or {})),**_opts(agent,episode_id,kw)))
def contextual_cad_quantified_optimum(dimension,formula,quantifiers,sense='min',value_variable=0,limits=None,agent=None,episode_id='0',**kw):
    return job('contextual_cad_quantified_optimum',dict(elimination=raw_eliminate(dimension,formula,quantifiers,[value_variable],limits),sense=sense,**_opts(agent,episode_id,kw)))
def contextual_cad_profile(dimension,domain,constraints,limits=None,agent=None,episode_id='0',**kw):
    return job('contextual_cad_profile',dict(dimension=dimension,domain=domain,constraints=constraints,limits=options(limits or {}),**_opts(agent,episode_id,kw)))
from .contextual_cad_evaluation import evaluate as contextual_cad_evaluate, regret as contextual_cad_regret
from .contextual_cad_contract import verify_update as contextual_cad_verify_update
