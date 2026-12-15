"""Verifier for persistent continuous ambiguity. Standard library only."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .conditional_contract import master
from .nonrectangular_contract import prepare_segment,mix,assess
from .verify_conditional import check_certificate
from .profile_contract import subsets,key
from .verify_profile import levels,parse,difference


def subreport(spec,ts,a,J,c):
    need(set(c)=={'endpoints','parameters','master','policy'},'segment subproblem fields')
    if ts[0] is None:
        need(c==dict(endpoints=None,parameters=[],master=None,policy=None),'structural infeasibility data')
        z=dict(status='infeasible',bounds=None);return z|dict(endpoints=z,certificates=0,exact=0)
    ep=check_certificate(master(spec,ts,a,J),c['endpoints']);T=list(map(rat,c['parameters']));need(len(T)==len(set(T)) and {Q(0),Q(1)}<=set(T) and all(0<=t<=1 for t in T),'parameter witness coverage')
    m=check_certificate(master(spec,[mix(ts,t) for t in T],a,J),c['master']);p=c['policy']
    if m['status']=='infeasible':
        need(p is None,'infeasible segment policy');z=dict(status='infeasible',bounds=None,violation_lower=m.get('violation_lower'))
    else:
        D=m['bounds'][0]
        if ep['bounds'] is not None:D=max(D,ep['bounds'][0])
        if p is None:z=dict(status='unresolved',bounds=[D,None])
        else:
            R,C=assess(spec,ts,a,p,J);B=spec['expected_budget'];need(B is None or all(v['upper']<=B[i] for i,v in zip(J,C)),'continuous worst cost not certified')
            U=max(v['upper'] for v in R);need(D<=U,'segment bound contradiction');z=dict(status='optimal' if D==U else 'interval',bounds=[D,U],gap=U-D,risk_envelopes=R,cost_envelopes=C)
    return z|dict(endpoints=ep,parameters=T,certificates=2,exact=int(ep['status']=='optimal')+int(z['status']=='optimal'))


def summarize(o):
    spec,ts,a=prepare_segment(**o['model']);need(canonical(spec)==canonical(o['model']) and canonical(a)==canonical(o['decoders']),'segment model/decoders mismatch')
    n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];need(set(o['subproblems'])=={key(J) for J in Js},'segment subfamily coverage')
    reports={key(J):subreport(spec,ts,a,J,o['subproblems'][key(J)]) for J in Js};full=reports[key(range(n))];ans=dict(status=full['status'],bounds=full['bounds'],endpoint_bounds=full['endpoints']['bounds'],scenario_count=n,subfamilies=len(Js),subproblem_reports=reports,certificates=sum(v['certificates'] for v in reports.values()),exact=sum(v['exact'] for v in reports.values()))
    if spec['profile']:
        R={frozenset(J):parse(reports[key(J)]) for J in Js};E={frozenset(J):parse(reports[key(J)]['endpoints']) for J in Js};r,rv,_=levels(R,n,spec['threshold'],spec['tol']);e,ev,_=levels(E,n,spec['threshold'],spec['tol']);ans.update(profile=r,endpoint_profile=e,continuum_price=[difference(x,y) for x,y in zip(ev,rv)])
    else:ans['continuum_price']=difference(parse(full['endpoints']),parse(full))
    return ans


def verify_nonrectangular(o):
    need(set(o)=={'kind','model','decoders','subproblems','summary'},'segment job fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'segment summary mismatch');return r
