"""Rational verification independent of numerical optimization and transcendental libraries."""
from .protocol import need,canonical
from .divergence_contract import prepare_divergence,witness,evaluate_policy
from .conditional_contract import master
from .verify_conditional import check_certificate
from .profile_contract import subsets,key
from .verify_profile import levels,parse,difference


def subreport(spec,ts,a,J,c):
    need(set(c)=={'nominal','witnesses','master','policy','proofs'},'divergence subproblem fields')
    if ts[0] is None:
        need(c==dict(nominal=None,witnesses=[],master=None,policy=None,proofs=None),'structural infeasibility');z=dict(status='infeasible',bounds=None);return z|dict(nominal=z,certificates=0,exact=0,witness_count=0)
    W=[ts[0]]+[witness(spec,ts,p) for p in c['witnesses']];need(len({canonical(t) for t in W})==len(W),'duplicate witness model')
    nom=check_certificate(master(spec,ts,a,J),c['nominal']);m=check_certificate(master(spec,W,a,J),c['master']);p=c['policy'];pr=c['proofs']
    if m['status']=='infeasible':
        need(p is None and pr is None,'infeasible policy');out=dict(status='infeasible',bounds=None,violation_lower=m['violation_lower'])
    else:
        D=m['bounds'][0]
        if nom['bounds'] is not None:D=max(D,nom['bounds'][0])
        if p is None:need(pr is None,'orphan row proofs');out=dict(status='unresolved',bounds=[D,None])
        else:
            need(isinstance(pr,list) and len(pr)==2,'risk and cost proof coverage');R,_=evaluate_policy(spec,ts,a,p,J,'risk',proof=pr[0]);C,_=evaluate_policy(spec,ts,a,p,J,'cost',proof=pr[1]);B=spec['expected_budget'];need(B is None or all(c<=B[i] for i,c in zip(J,C)),'robust expected budget');U=max(R);need(D<=U,'divergence bound contradiction');out=dict(status='optimal' if D==U else 'interval',bounds=[D,U],gap=U-D,risk_upper=R,cost_upper=C)
    return out|dict(nominal=nom,certificates=2,exact=int(nom['status']=='optimal')+int(out['status']=='optimal'),witness_count=len(W))


def summarize(o):
    spec,ts,a=prepare_divergence(**o['model']);need(canonical(spec)==canonical(o['model']) and canonical(a)==canonical(o['decoders']),'divergence model or decoder mismatch');n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];need(set(o['subproblems'])=={key(J) for J in Js},'subfamily coverage')
    reports={key(J):subreport(spec,ts,a,J,o['subproblems'][key(J)]) for J in Js};full=reports[key(range(n))];ans=dict(status=full['status'],bounds=full['bounds'],nominal_bounds=full['nominal']['bounds'],ambiguity=spec['ambiguity'],subfamilies=len(Js),subproblem_reports=reports,certificates=sum(v['certificates'] for v in reports.values()),exact=sum(v['exact'] for v in reports.values()))
    if spec['profile']:
        R={frozenset(J):parse(reports[key(J)]) for J in Js};N={frozenset(J):parse(reports[key(J)]['nominal']) for J in Js};r,rv,_=levels(R,n,spec['threshold'],spec['tol']);nom,nv,_=levels(N,n,spec['threshold'],spec['tol']);ans.update(profile=r,nominal_profile=nom,robustness_price=[difference(x,y) for x,y in zip(nv,rv)])
    else:ans['robustness_price']=difference(parse(full['nominal']),parse(full))
    return ans


def verify_divergence(o):
    need(set(o)=={'kind','model','decoders','subproblems','summary'},'divergence job fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'divergence summary mismatch');return r
