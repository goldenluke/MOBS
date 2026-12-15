"""Full finite vector adaptive profiles, using the shared sequence-form LP."""
from .vector_adaptive_contract import normalize,decoders,models,restrict
from .profile_contract import subsets,key
from .adaptive_contract import rat
from .protocol import need
from .expected import propose
from .verify_vector_adaptive import summarize


def vector_adaptive_profile(tree,g,s=None,*,initial=None,path_budget=None,expected_budget=None,gamma=0,norm='l1',directions=None,facets=None,compare_open_loop=False,threshold=0,tol=0):
    spec,t=normalize(tree,g,s,initial=initial,path_budget=path_budget,expected_budget=expected_budget,gamma=gamma,norm=norm,directions=directions,facets=facets)
    need(len(spec['initial'])<=8,'vector profile scenario limit');a=decoders(spec['g'],spec['facets']);out=dict(kind='vector_adaptive_profile',model=spec,decoders=a,compare_open_loop=compare_open_loop,threshold=rat(threshold),tol=rat(tol),subproblems={})
    for J in subsets(len(spec['initial'])):
        m,f,seq=models(restrict(spec,J),t,a,compare_open_loop);c=dict(certificate=propose({},m)['certificate'])
        if compare_open_loop:c['open_loop']=dict(schedules=seq,certificate=propose({},f)['certificate'])
        out['subproblems'][key(J)]=c
    out['summary']=summarize(out);return out
