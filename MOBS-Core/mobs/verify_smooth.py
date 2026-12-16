"""Reconstruct the grid, curvature, robust master certificates and continuous dual."""
from fractions import Fraction as Q
from .protocol import canonical,need
from .smooth_contract import prepare_smooth,continuous_dual,mean_evaluate,enriched_menu,effective_dimension
from .verify_conditional import subreport as conditional
from .verify_nonrectangular import subreport as segment
from .verify_multidimensional import subreport as multidimensional
from .verify_divergence import subreport as divergence
from .divergence_contract import KINDS
from .profile_contract import subsets,key
from .verify_profile import parse,levels,row
from .verify_cardinal_law import plan_count,ratio,separated_ratio


def pass_report(spec,base,ts,grid,err,J,sub):
    need(set(sub)=={'extra_actions','discrete','anchors','mean_proofs'},'smooth certificate fields')
    b,menu=enriched_menu(spec,base,ts,grid,sub['extra_actions']);kind=spec['ambiguity'];verify=multidimensional if kind=='multidimensional' else segment if kind=='segment' else divergence if kind in KINDS else conditional;c=sub['discrete'];m=verify(b,ts,menu,J,c);D,U,inf=parse(m);gross=offset=mean_upper=actions=None
    if c['policy'] is not None:
        R,C,actions,_=mean_evaluate(spec,b,ts,menu,J,c,proofs=sub['mean_proofs']);B=spec['expected_budget']
        if B is None or all(v<=B[i] for i,v in zip(J,C)):mean_upper=max(R);U=min(U,mean_upper)
    else:need(sub['mean_proofs'] is None,'orphan mean proofs')
    if inf:need(sub['anchors'] is None,'infeasible anchor data');z=row((None,None,True))
    else:
        gross,offset,_=continuous_dual(spec,b,ts,menu,J,c,anchors=sub['anchors']);a=max(Q(0),D-err,gross-offset);need(U is None or a<=U,'smooth lower exceeds upper');z=row((a,U,False));z.update(rounding_lower=max(Q(0),D-err),tangent_lower=max(Q(0),gross-offset),gap=None if U is None else U-a)
    return z|dict(menu_size=len(menu),grid_bounds=m['bounds'],grid_status=m['status'],continuous_gross_lower=gross,dual_budget_offset=offset,mean_upper=mean_upper,mean_decoders=actions)


def summarize(o):
    spec,base,ts,grid,L,errors=prepare_smooth(**o['model']);need(canonical(spec)==canonical(o['model']),'smooth model mismatch');n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];need(set(o['subproblems'])=={key(J) for J in Js},'smooth subfamily coverage')
    err=max(errors);reports={};q=0 if ts[0] is None else plan_count(ts[0]);r=effective_dimension(spec);d=q*(r+1);laws=[];lower=[Q(0)]*n
    for J in Js:
        k=key(J);subs=o['subproblems'][k];need(isinstance(subs,list) and 1<=len(subs)<=spec['refinement_rounds'],'smooth pass coverage');need(subs[0]['extra_actions']==[],'first pass must be regular grid');pr=[];previous=[]
        for sub in subs:
            ext=sub['extra_actions'];need(ext[:len(previous)]==previous,'nested extra actions required');previous=ext;pr.append(pass_report(spec,base,ts,grid,err,J,sub))
        inf=any(p['status']=='infeasible' for p in pr);upp=[p['bounds'][1] for p in pr if p['bounds'] is not None and p['bounds'][1] is not None]
        if inf:need(not upp,'infeasible/feasible pass contradiction');z=row((None,None,True))
        else:
            a=max(p['bounds'][0] for p in pr);u=min(upp) if upp else None;need(u is None or a<=u,'refinement lower exceeds upper');z=row((a,u,False));z['gap']=None if u is None else u-a;ell=len(J)
            for j in range(1,ell+1):
                f=ratio(j,ell,min(d,ell))
                if spec['expected_budget'] is None:b=max(f,separated_ratio(j,ell,q,r))*a
                else:b=max([Q(0)]+[f*p['continuous_gross_lower']-p['dual_budget_offset'] for p in pr])
                lower[j-1]=max(lower[j-1],b);laws.append(dict(source=k,order=j,lower=b))
        reports[k]=z|dict(passes=pr,refinement_count=len(pr))
    full=reports[key(range(n))];ans=dict(status=full['status'],bounds=full['bounds'],ambiguity=spec['ambiguity'],grid_size=len(grid),coordinate_curvature=L,rounding_errors=errors,uniform_rounding_error=err,plan_count=q,loss_dimension=r,support_limit=d,subfamily_reports=reports,certificates=len(reports),exact=sum(x['status']=='optimal' for x in reports.values()),laws=laws)
    if spec['profile']:
        raw={frozenset(J):parse(reports[key(J)]) for J in Js};p,_,_=levels(raw,n,spec['threshold'],spec['tol']);ans['profile']=p
    for j in range(n):
        if j:lower[j]=max(lower[j],lower[j-1])
        z=ans['profile']['levels'][j] if spec['profile'] else full;v=z['bounds'];need(v is None or v[1] is None or lower[j]<=v[1],'smooth cardinal contradiction')
    ans['cardinal_lower']=lower;return ans


def verify_smooth(o):
    need(set(o)=={'kind','model','subproblems','summary'},'smooth job fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'smooth summary mismatch');return r
