"""Rational verifier, independent of numerical master optimizer."""
from .protocol import need,canonical
from .adaptive_contract import rat
from .conditional_contract import master
from .multidimensional_contract import prepare_multi,mix,assess
from .verify_conditional import check_certificate
from .profile_contract import subsets,key
from .verify_profile import levels,parse,difference

def subreport(spec,ts,a,J,c):
    need(set(c) in ({'seed_master','parameters','master','policy'},{'seed_master','parameters','master','policy','positivity_proofs'}),'multidimensional subproblem fields')
    if ts[0] is None:
        need(c==dict(seed_master=None,parameters=[],master=None,policy=None),'structural infeasibility data');z=dict(status='infeasible',bounds=None);return z|dict(seed=z,certificates=0,exact=0)
    S=[tuple(x) for x in spec['seeds']];T=[tuple(map(rat,x)) for x in c['parameters']];need(len(set(T))==len(T) and T[:len(S)]==S,'seed coverage/duplicate parameter')
    seed=check_certificate(master(spec,[mix(spec,ts,x) for x in S],a,J),c['seed_master']);m=check_certificate(master(spec,[mix(spec,ts,x) for x in T],a,J),c['master']);p=c['policy']
    need(p is not None or c.get('positivity_proofs') is None,'orphan positivity proof')
    if m['status']=='infeasible':
        need(p is None,'infeasible policy');z=dict(status='infeasible',bounds=None,violation_lower=m.get('violation_lower'))
    else:
        need(seed['status']!='infeasible','infeasible seed master');D=max(m['bounds'][0],seed['bounds'][0])
        if p is None:z=dict(status='unresolved',bounds=[D,None])
        else:
            R,C=assess(spec,ts,a,p,J,c.get('positivity_proofs'));B=spec['expected_budget'];need(B is None or all(z['upper']<=B[i] for i,z in zip(J,C)),'uncertified continuous expected budget');U=max(z['upper'] for z in R);need(D<=U,'contradictory bounds');z=dict(status='optimal' if D==U else 'interval',bounds=[D,U],gap=U-D,risk_envelopes=R,cost_envelopes=C)
    return z|dict(seed=seed,parameters=T,certificates=2,exact=int(seed['status']=='optimal')+int(z['status']=='optimal'))

def summarize(o):
    spec,ts,a=prepare_multi(**o['model']);need(canonical(spec)==canonical(o['model']) and canonical(a)==canonical(o['decoders']),'model/decoder mismatch');n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];need(set(o['subproblems'])=={key(J) for J in Js},'subfamily coverage')
    R={key(J):subreport(spec,ts,a,J,o['subproblems'][key(J)]) for J in Js};full=R[key(range(n))];ans=dict(status=full['status'],bounds=full['bounds'],seed_bounds=full['seed']['bounds'],scenario_count=n,parameter_dimension=len(spec['degrees']),subfamilies=len(Js),subproblem_reports=R,certificates=sum(v['certificates'] for v in R.values()),exact=sum(v['exact'] for v in R.values()))
    if spec['profile']:
        r,rv,_=levels({frozenset(J):parse(R[key(J)]) for J in Js},n,spec['threshold'],spec['tol']);s,sv,_=levels({frozenset(J):parse(R[key(J)]['seed']) for J in Js},n,spec['threshold'],spec['tol']);ans.update(profile=r,seed_profile=s,ambiguity_price=[difference(x,y) for x,y in zip(sv,rv)])
    else:ans['ambiguity_price']=difference(parse(full['seed']),parse(full))
    return ans

def verify_multidimensional(o):
    need(set(o)=={'kind','model','decoders','subproblems','summary'},'multidimensional job fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'summary mismatch');return r
