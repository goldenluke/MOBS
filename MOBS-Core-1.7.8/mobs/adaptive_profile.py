"""Complete cardinal profiles for adaptive and dynamic decision problems."""
from .profile_contract import parameters,subsets,key,restrict

def adaptive_profile(model,*,compare_open_loop=False,threshold=0,tol=0):
    from .dynamic import dynamic
    from .infinite import infinite
    from .expected import expected_cost,expected_discounted_cost
    from .verify_profile import summarize
    spec,t,e=parameters(model,compare_open_loop,threshold,tol)
    run={'dynamic':dynamic,'infinite':infinite,'expected_cost':expected_cost,'expected_discounted_cost':expected_discounted_cost}[spec['kind']]
    jobs={}
    for J in subsets(len(spec['initial'])):
        p=restrict(spec,J);p.pop('kind')
        if compare_open_loop:p['compare_open_loop']=True
        jobs[key(J)]=run(**p)
    out=dict(kind='adaptive_profile',model=spec,compare_open_loop=compare_open_loop,threshold=t,tol=e,subproblems=jobs)
    out['summary']=summarize(out)
    return out
