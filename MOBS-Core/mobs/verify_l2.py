"""Verify Euclidean losses via integer square roots, unit ball certificates and KKT."""
from fractions import Fraction as Q
from .protocol import canonical,need
from .l2_contract import prepare_l2,menu_for,dual,mean_evaluate,algebraic_check
from .verify_conditional import subreport as conditional
from .verify_nonrectangular import subreport as segment
from .verify_multidimensional import subreport as multidimensional
from .verify_divergence import subreport as divergence
from .divergence_contract import KINDS
from .profile_contract import subsets,key
from .verify_profile import parse,levels,row
from .verify_cardinal_law import plan_count,ratio,separated_ratio


def pass_report(spec,base,ts,grid,err,J,sub):
    need(set(sub)=={'extra_actions','discrete','dual','mean_proofs'},'L2 pass fields');b,menu=menu_for(spec,base,ts,grid,sub['extra_actions']);kind=spec['ambiguity'];verify=multidimensional if kind=='multidimensional' else segment if kind=='segment' else divergence if kind in KINDS else conditional;c=sub['discrete'];m=verify(b,ts,menu,J,c);D,U,inf=parse(m);gross=offset=mean_upper=actions=None
    if c['policy'] is not None:
        R,C,actions,_=mean_evaluate(spec,b,ts,menu,J,c,proofs=sub['mean_proofs']);B=spec['expected_budget']
        if B is None or all(v<=B[i] for i,v in zip(J,C)):mean_upper=max(R);U=min(U,mean_upper)
    else:need(sub['mean_proofs'] is None,'L2 orphan mean proofs')
    if inf:need(sub['dual'] is None,'L2 infeasible dual');z=row((None,None,True))
    else:
        gross,offset,_=dual(spec,b,ts,menu,J,c,proof=sub['dual']);a=max(Q(0),D-err,gross-offset);need(U is None or a<=U,'L2 lower exceeds upper');z=row((a,U,False));z.update(rounding_lower=max(Q(0),D-err),conic_lower=max(Q(0),gross-offset),gap=None if U is None else U-a)
    return z|dict(menu_size=len(menu),grid_bounds=m['bounds'],grid_status=m['status'],continuous_gross_lower=gross,dual_budget_offset=offset,mean_upper=mean_upper,mean_decoders=actions)


def summarize(o):
    spec,base,ts,grid,err=prepare_l2(**o['model']);need(canonical(spec)==canonical(o['model']),'L2 model mismatch');n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];need(set(o['subproblems'])=={key(J) for J in Js},'L2 subset coverage');q=0 if ts[0] is None else plan_count(ts[0]);r=len(spec['box']);d=q*(r+1);pair=all(all(l<=x<=h for x,(l,h) in zip(g,spec['box'])) for g in spec['g']);reports={};laws=[];lower=[Q(0)]*n
    for J in Js:
        k=key(J);sub=o['subproblems'][k];need(set(sub)=={'algebraic','passes'},'L2 subproblem fields');alg=sub['algebraic'];pr=[]
        if alg is not None:
            need(sub['passes']==[],'L2 algebraic pass conflict');a,u=algebraic_check(spec,ts,J,alg);z=row((a,u,False));z['exact_squared_value']=Q(alg['squared']);z['algebraic_exact']=True
        else:
            passes=sub['passes'];need(isinstance(passes,list) and 1<=len(passes)<=spec['refinement_rounds'] and passes[0]['extra_actions']==[],'L2 refinement coverage');prev=[]
            for rec in passes:
                ext=rec['extra_actions'];need(ext[:len(prev)]==prev,'L2 nested refinement');prev=ext;pr.append(pass_report(spec,base,ts,grid,err,J,rec))
            inf=any(p['status']=='infeasible' for p in pr);upp=[p['bounds'][1] for p in pr if p['bounds'] is not None and p['bounds'][1] is not None]
            if inf:need(not upp,'L2 contradictory feasibility');z=row((None,None,True))
            else:
                a=max(p['bounds'][0] for p in pr);u=min(upp) if upp else None;need(u is None or a<=u,'L2 refinement contradiction');z=row((a,u,False))
            z['algebraic_exact']=False;z['exact_squared_value']=None
        z['gap']=None if z['bounds'] is None or z['bounds'][1] is None else z['bounds'][1]-z['bounds'][0]
        if z['bounds'] is not None:
            a=z['bounds'][0];ell=len(J)
            for j in range(1,ell+1):
                f=ratio(j,ell,min(d,ell));p=Q(0)
                if spec['expected_budget'] is None:
                    # Dimension-free pair decomposition under containment of all targets.
                    p=ratio(j,ell,min(2*q,ell))*a/2 if pair else Q(0);b=max(f*a,separated_ratio(j,ell,q,r)*a,p)
                else:b=max([Q(0)]+[f*t['continuous_gross_lower']-t['dual_budget_offset'] for t in pr]) if pr else f*a # pure terminal, zero resource use
                lower[j-1]=max(lower[j-1],b);laws.append(dict(source=k,order=j,lower=b,metric_pair_lower=p))
        reports[k]=z|dict(passes=pr,refinement_count=len(pr))
    full=reports[key(range(n))];ans=dict(status=full['status'],bounds=full['bounds'],exact_squared_value=full['exact_squared_value'],algebraic_exact=full['algebraic_exact'],ambiguity=spec['ambiguity'],grid_size=len(grid),uniform_rounding_error=err,plan_count=q,loss_dimension=r,support_limit=d,metric_pair_support_limit=2*q if pair else None,subfamily_reports=reports,certificates=len(reports),exact=sum(x['status']=='optimal' for x in reports.values()),algebraic_certificates=sum(x['algebraic_exact'] for x in reports.values()),laws=laws)
    if spec['profile']:
        raw={frozenset(J):parse(reports[key(J)]) for J in Js};p,_,_=levels(raw,n,spec['threshold'],spec['tol']);ans['profile']=p
        if all(x['algebraic_exact'] for x in reports.values()):
            p['exact_squared_levels']=[max(reports[key(J)]['exact_squared_value'] for J in Js if len(J)<=k) for k in range(1,n+1)];p['algebraic_critical_order']=p['exact_squared_levels'].index(p['exact_squared_levels'][-1])+1
    for j in range(n):
        if j:lower[j]=max(lower[j],lower[j-1])
        z=ans['profile']['levels'][j] if spec['profile'] else full;v=z['bounds'];need(v is None or v[1] is None or lower[j]<=v[1],'L2 cardinal contradiction')
    ans['cardinal_lower']=lower;return ans


def verify_l2(o):
    need(set(o)=={'kind','model','subproblems','summary'},'L2 job fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'L2 summary mismatch');return r
