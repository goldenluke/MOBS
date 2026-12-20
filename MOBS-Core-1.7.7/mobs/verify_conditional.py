"""Exact robust policy evaluation and certificate checking; no solver imports."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .conditional_contract import terminal_losses,prepare,master,rows,row,max_tv,tv,rebuild,admissible
from .vector_adaptive_contract import maxpath
from .vector_contract import value
from .verify_expected import evaluate,policy_values,dot
from .verify_profile import levels,parse,row as profile_row,difference
from .profile_contract import subsets,key


def tv_upper(p,v,r):
    # Independent upper proof: positive moved mass has value at most max(v),
    # negative mass is bounded coordinatewise by p. Fractional knapsack.
    top=max(v);bound=dot(p,v)
    for gap,mass in sorted(zip([top-z for z in v],p),reverse=True):
        z=min(r,mass);bound+=z*gap;r-=z
        if not r:break
    return bound


def adversary(spec,ts,a,policy,J,objective):
    """Row-rectangular Bellman max, simultaneous for all initial distributions.
    Risk and cost use separate adversaries; each must satisfy its own worst-case bound.
    """
    need(objective in ('risk','cost'),'adversary objective')
    n=len(spec['g']);ss=rows(ts);base=ss[0];need(isinstance(policy,list) and len(policy)==len(base),'policy node coverage')
    V=[None]*len(base);assignment={}
    L0=terminal_losses(spec,a)
    for h in reversed(range(len(base))):
        L=terminal_losses(spec,a,h) if "node_loss_table" in spec else L0
        node=base[h];p=list(map(rat,policy[h]));k=len(a) if node['stop'] else 0
        need(len(p)==k+len(node['actions']) and min(p)>=0 and sum(p)==1,'robust policy simplex')
        z=[sum(p[j]*L[j][x] for j in range(k)) if objective=='risk' else Q(0) for x in range(n)]
        for j,(name,(c,ch)) in enumerate(node['actions'].items(),k):
            vals=[v for _,i in ch for v in V[i]]
            for x in range(n):
                options=[row(s,h,name,x) for s in ss]
                worst=max(options,key=lambda q:dot(q,vals)) if spec['ambiguity']=='rectangular' else max_tv(options[0],vals,spec['radius'][x])
                if spec['ambiguity']=='tv':
                    need(min(worst)>=0 and sum(worst)==1 and tv(worst,options[0])<=spec['radius'][x] and dot(worst,vals)==tv_upper(options[0],vals,spec['radius'][x]),'TV support certificate')
                assignment[h,name,x]=worst
                z[x]+=p[j]*(c*(spec['gamma'] if objective=='risk' else 1)+dot(worst,vals))
        V[h]=z
    return [dot(spec['initial'][i],V[0]) for i in J],rebuild(base,ss,assignment,n)


def robust_values(spec,ts,a,policy,J):
    if spec['ambiguity']=='fixed':
        R,C=policy_values(master(spec,list({canonical(t):t for t in ts}.values()),a,J),policy);n=len(J)
        return [max(R[i::n]) for i in range(n)],[max(C[i::n]) for i in range(n)],[]
    R,tr=adversary(spec,ts,a,policy,J,'risk');C,tc=adversary(spec,ts,a,policy,J,'cost')
    return R,C,[tr,tc]


def check_certificate(model,c):
    if model is None:
        need(c is None,'structural infeasibility');return dict(status='infeasible',bounds=None)
    v=evaluate(model,c);need(canonical(v)==canonical(c['evaluation']),'master certificate mismatch');return v


def subreport(spec,ts,a,J,c):
    need(set(c)=={'nominal','witnesses','master','policy'},'robust subproblem fields')
    if ts[0] is None:
        need(c['nominal'] is None and c['master'] is None and c['policy'] is None and c['witnesses']==[],'structural infeasibility data')
        z=dict(status='infeasible',bounds=None);return z|dict(nominal=z,certificates=0,exact=0,witness_count=0)
    nom=check_certificate(master(spec,[ts[0]],a,J),c['nominal']);W=c['witnesses'];need(isinstance(W,list) and len(W)>0,'missing adversarial witnesses')
    # The lower bound needs only a subset of admissible models. Require the input catalog too.
    keys=[canonical(w) for w in W];need(len(set(keys))==len(keys),'duplicate adversarial witnesses')
    need(all(canonical(t) in keys for t in ts),'input catalog coverage')
    if spec['ambiguity']=='fixed':need(len(W)==len({canonical(t) for t in ts}),'fixed catalog coverage')
    W=[admissible(spec,ts,w) for w in W];m=check_certificate(master(spec,W,a,J),c['master']);p=c['policy']
    if m['status']=='infeasible':
        need(p is None,'infeasible robust policy');out=dict(status='infeasible',bounds=None,violation_lower=m.get('violation_lower'))
    else:
        D=m['bounds'][0]
        if nom['bounds'] is not None:D=max(D,nom['bounds'][0])
        if p is None:out=dict(status='unresolved',bounds=[D,None])
        else:
            R,C,_=robust_values(spec,ts,a,p,J);B=spec['expected_budget'];need(B is None or all(c<=B[i] for i,c in zip(J,C)),'worst-case expected cost violated')
            U=max(R);need(D<=U,'robust lower exceeds upper');out=dict(status='optimal' if D==U else 'interval',bounds=[D,U],risk=R,expected_cost=C,gap=U-D)
    return out|dict(nominal=nom,witness_count=len(W),certificates=2,exact=int(nom['status']=='optimal')+int(out['status']=='optimal'))


def coupling(spec,ts,a):
    if ts[0] is None:return None
    n=len(spec['g']);ss=rows(ts);base=ss[0]
    rho=max([Q(0)]+[tv(row(z,h,name,x),row(base,h,name,x)) for z in ss for h,node in enumerate(base) for name in node['actions'] for x in range(n)]) if spec['ambiguity']!='tv' else max(spec['radius'])
    def depth(t):return max([0]+[1+depth(o['next']) for b in t['actions'].values() for o in b['outcomes']])
    H=depth(ts[0]);p=maxpath(ts[0]);M=max(value(d,g,F)/s for d in a for g,F,s in zip(spec['g'],spec['facets'],spec['s']))+spec['gamma']*p
    eta=1-(1-rho)**H
    return dict(max_row_tv=rho,depth=H,trajectory_tv=eta,risk_deviation=M*eta,cost_deviation=p*eta,applies_to='common finite decoder policies')


def summarize(o):
    spec,ts,a=prepare(**o['model']);need(canonical(spec)==canonical(o['model']),'robust model mismatch');need(canonical(a)==canonical(o['decoders']),'robust decoder coverage')
    n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))];need(set(o['subproblems'])=={key(J) for J in Js},'robust subfamily coverage')
    reports={key(J):subreport(spec,ts,a,J,o['subproblems'][key(J)]) for J in Js};full=reports[key(range(n))];eta=coupling(spec,ts,a)
    ans=dict(status=full['status'],bounds=full['bounds'],nominal_bounds=full['nominal']['bounds'],scenario_count=n,subfamilies=len(Js),ambiguity=spec['ambiguity'],coupling=eta,subproblem_reports=reports,certificates=sum(v['certificates'] for v in reports.values()),exact=sum(v['exact'] for v in reports.values()))
    if spec['profile']:
        R={frozenset(J):parse(reports[key(J)]) for J in Js};N={frozenset(J):parse(reports[key(J)]['nominal']) for J in Js};r,rv,_=levels(R,n,spec['threshold'],spec['tol']);nom,nv,_=levels(N,n,spec['threshold'],spec['tol']);ans.update(profile=r,nominal_profile=nom,robustness_price=[difference(x,y) for x,y in zip(nv,rv)])
    else:ans['robustness_price']=difference(parse(full['nominal']),parse(full))
    # Coupling gives an optimum deviation bound only without scenario-dependent budgets.
    if eta is not None and spec['expected_budget'] is None and full['bounds'] and full['nominal']['bounds']:
        need(full['nominal']['bounds'][1] is None or full['bounds'][0]<=full['nominal']['bounds'][1]+eta['risk_deviation'],'coupling contradiction')
    return ans


def verify_conditional(o):
    need(set(o)=={'kind','model','decoders','subproblems','summary'},'conditional job fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'conditional summary mismatch');return r
