"""Public exact real algebraic decision interfaces."""
from itertools import combinations
from .protocol import need
from .exact_real_contract import decision_summary,optimum_summary,profile_summary,conj,interval_summary

def exact_real_decision(dimension,formula,quantifiers=None,timeout_ms=2000):
    raw=dict(dimension=dimension,formula=formula,quantifiers=quantifiers,timeout_ms=timeout_ms);r=decision_summary(raw,propose=True);return dict(kind='exact_real_decision',model=raw,witness=r['witness'],summary=r)

def exact_real_optimize(dimension,domain,objective,sense='min',candidate=None,timeout_ms=2000):
    raw=dict(dimension=dimension,domain=domain,objective=objective,sense=sense,timeout_ms=timeout_ms);r=optimum_summary(raw,candidate,propose=True);return dict(kind='exact_real_optimize',model=raw,candidate=r['value'],summary=r)

def exact_real_profile(dimension,domain,constraints,timeout_ms=2000):
    need(1<=len(constraints)<=8,'profile size');raw=dict(dimension=dimension,domain=domain,constraints=constraints,timeout_ms=timeout_ms);checks=[exact_real_decision(dimension,conj(domain,*(constraints[i] for i in J)),timeout_ms=timeout_ms) for k in range(1,len(constraints)+1) for J in combinations(range(len(constraints)),k)];j=dict(kind='exact_real_profile',model=raw,checks=checks);j['summary']=profile_summary(j);return j


def exact_real_interval(dimension,domain,objective,range,sense='min',steps=16,timeout_ms=2000):
    raw=dict(dimension=dimension,domain=domain,objective=objective,range=range,sense=sense,steps=steps,timeout_ms=timeout_ms);return dict(kind='exact_real_interval',model=raw,summary=interval_summary(raw))

def exact_dynamic_causal(graph,worlds,horizon,analysis='feasibility',constraints=None,objective=None,sense='min',candidate=None,timeout_ms=2000):
    from .exact_dynamic_contract import compile_problem,summary
    need(analysis in ('feasibility','audit','bounds'),'dynamic analysis');raw=dict(graph=graph,worlds=worlds,horizon=horizon,analysis=analysis,constraints=[] if constraints is None else constraints,objective=objective,sense=sense,timeout_ms=timeout_ms);d,f,obj,P=compile_problem(raw,analysis);inner=exact_real_decision(d,f,timeout_ms=timeout_ms) if analysis=='feasibility' else exact_real_optimize(d,f,obj,'min' if analysis=='audit' else sense,candidate,timeout_ms);j=dict(kind='exact_dynamic_causal',model=raw,inner=inner);j['summary']=summary(j);return j

def exact_dynamic_game(graph,worlds,horizon,scores,threshold,constraints=None,timeout_ms=2000):
    from .exact_dynamic_contract import compile_problem,game_formula,summary
    raw=dict(graph=graph,worlds=worlds,horizon=horizon,analysis='game',scores=scores,threshold=threshold,constraints=[] if constraints is None else constraints,timeout_ms=timeout_ms);d0,F0,_,_=compile_problem(raw,'game');feas=exact_real_decision(d0,F0,timeout_ms=timeout_ms);need(feas['summary']['truth'] is True,'game requires nonempty mechanism family');d,f,qs=game_formula(raw);inner=exact_real_decision(d,f,qs,timeout_ms);j=dict(kind='exact_dynamic_game',model=raw,feasibility=feas,inner=inner);j['summary']=summary(j);return j


def exact_real_isolate(value,bits=32):
    from .exact_real_contract import isolate_summary
    raw=dict(value=value,bits=bits);return dict(kind='exact_real_isolate',model=raw,summary=isolate_summary(raw))

def exact_dynamic_profile(graph,worlds,horizon,constraints,candidates=None,timeout_ms=2000):
    from .exact_dynamic_contract import profile_summary
    n=len(constraints);need(1<=n<=5,'dynamic exact profile size');candidates={} if candidates is None else candidates;need(isinstance(candidates,dict),'candidate map');keys={','.join(map(str,J)) for k in range(1,n+1) for J in combinations(range(n),k)};need(set(candidates)<=keys,'unknown candidate subset');raw=dict(graph=graph,worlds=worlds,horizon=horizon,analysis='audit',constraints=constraints,objective=None,sense='min',timeout_ms=timeout_ms);checks=[]
    for k in range(1,n+1):
        for J in combinations(range(n),k):
            cs=[constraints[i] for i in J];key=','.join(map(str,J));candidate=candidates.get(key)
            if candidate is None:
                feas=exact_dynamic_causal(graph,worlds,horizon,constraints=cs,timeout_ms=timeout_ms)
                if feas['summary']['truth'] is True:candidate={'rational':0}
            checks.append(exact_dynamic_causal(graph,worlds,horizon,analysis='audit',constraints=cs,candidate=candidate,timeout_ms=timeout_ms))
    j=dict(kind='exact_dynamic_profile',model=raw,checks=checks);j['summary']=profile_summary(j);return j
