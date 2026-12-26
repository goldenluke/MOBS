"""Exact conditional upper-tail risk. No numerical dependencies.
Risk filtration and decision filtration are separate contracts.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
from collections import defaultdict
from math import prod
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import prepare, feasible, simplex
from .cvar_contract import alpha_value,common_risk
from .nonstationary_contract import path_contract, lift
Z=Q(0); ONE=Q(1)
KINDS={'nested_cvar_tree','nested_cvar','nested_cvar_profile','nested_cvar_nonstationary','nested_cvar_mdp','nested_cvar_infinite','nested_cvar_average'}

def tail(p,z,a):
    """Local CVaR and maximizing distorted probability vector, exact greedy dual."""
    need(len(p)==len(z)>0 and sum(p)==1 and min(p)>=0 and 0<a<=1,'local risk law')
    a=Q(a);rem=a; q=[Z]*len(p); eta=None
    for j in sorted(range(len(p)),key=lambda j:(z[j],j),reverse=True):
        x=min(rem,p[j]);q[j]=x/a;rem-=x
        if x:eta=z[j]
        if not rem:break
    val=sum(x*y for x,y in zip(q,z))
    need(sum(q)==1 and all(0<=x<=y/a for x,y in zip(q,p)),'dual tail feasibility')
    need(val==eta+sum(x*max(Z,y-eta) for x,y in zip(p,z))/a,'CVaR primal-dual equality')
    return val,q,eta

def rho(p,z,a):return tail(p,z,a)[0]
def schedule(alpha,H):
    if isinstance(alpha,list):need(len(alpha)==H,'one alpha per stage');return tuple(map(alpha_value,alpha))
    return (alpha_value(alpha),)*H

def tree_summary(tree,alpha,discount=1):
    b=rat(discount);need(0<b<=1,'discount');count=0;law=defaultdict(Q);depth=0
    def walk(n,t,prob,cum):
        nonlocal count,depth
        count+=1;depth=max(depth,t);need(count<=4096 and t<=32,'tree work limit')
        need(isinstance(n,dict) and set(n)<={'loss','children'} and 'loss' in n,'tree node');c=rat(n['loss']);need(0<=c<=1,'loss [0,1]');cum+=b**t*c
        children=n.get('children',[]);need(isinstance(children,list),'children')
        if not children:law[cum]+=prob;return c,dict(loss=c,value=c)
        a=alpha_value(alpha[t] if isinstance(alpha,list) and t<len(alpha) else alpha if not isinstance(alpha,list) else 0)
        p=[rat(x['p']) for x in children];need(min(p)>=0 and sum(p)==1,'child probabilities')
        out=[walk(x['node'],t+1,prob*w,cum) for x,w in zip(children,p)];v,q,eta=tail(p,[x[0] for x in out],a)
        val=c+b*v;return val,dict(loss=c,value=val,distorted=q,threshold=eta,children=[x[1] for x in out])
    v,w=walk(tree,0,ONE,Z)
    if isinstance(alpha,list):need(len(alpha)==depth,'alpha schedule length = maximum edge depth')
    a=alpha_value(alpha[0] if isinstance(alpha,list) and alpha else alpha if not isinstance(alpha,list) else 1)
    p=list(law.values());z=list(law);static=rho(p,z,a)
    effective=prod(schedule(alpha,depth)); upper=rho(p,z,effective);mean=sum(x*y for x,y in zip(p,z));need(mean<=v<=upper,"nested density envelope");return dict(nested=v,static=static,static_alpha=a,mean=mean,product_alpha=effective,product_tail_upper=upper,law=sorted(law.items()),witness=w,certificates=1,exact=1)

def finite_spec(raw):
    s=prepare(raw['models'],raw['horizon'],raw.get('discount',1),raw.get('action_costs'),raw.get('budget'))
    H=s['horizon'];need(H>=1,'positive horizon');s['alpha']=schedule(raw['alpha'],H);s['latent_alpha']=alpha_value(raw.get('latent_alpha',1));s['lottery_alpha']=alpha_value(raw.get('lottery_alpha',1));s['filtration']=raw.get('filtration','physical');s['objective']=raw.get('objective','loss');s['mix']=raw.get('mix',False)
    need(s['filtration'] in ('physical','observable') and s['objective'] in ('loss','regret') and type(s['mix']) is bool,'risk contract')
    return s

def policy_catalog(s,open_loop=False):
    O=len(s['models'][0]['observations']);cost=s['action_costs']
    @lru_cache(None)
    def rec(h,b):
        if not h:return (None,)
        out=[]
        for a in feasible(s,h,b):
            c=rec(h-1,b-cost[a]);n=len(c) if open_loop else len(c)**O
            need(len(out)+n<=4096,'policy catalog exceeds 4096 (no truncation)')
            if open_loop:out.extend((a,(p,)*O) for p in c)
            else:out.extend((a,cs) for cs in product(c,repeat=O))
        return tuple(out)
    return rec(s['horizon'],s['budget'])

def physical_value(m,plan,s):
    n=m['n_states'];O=len(m['observations']);b=s['discount'];A=s['alpha'];H=s['horizon']
    @lru_cache(None)
    def rec(p,t):
        if t==H:return (Z,)*n
        a,children=p;v=[rec(k,t+1) for k in children];z=[u for row in v for u in row]
        return tuple(m['losses'][a][x]+b*rho(m['rows'][a*n+x],z,A[t]) for x in range(n))
    return rho(m['initial'],rec(plan,0),s['latent_alpha'])

def observable_value(m,plan,s,return_law=False):
    """Risk on public observation filtration, final conditional risk of unresolved total loss.
    Accumulated hidden losses never become inputs to policy.
    """
    n=m['n_states'];O=len(m['observations']);H=s['horizon'];b=s['discount'];A=s['alpha'];law=defaultdict(Q);work=0
    def rec(p,t,v):
        nonlocal work
        mass=sum(v.values());need(mass>0,'positive history mass');work+=len(v);need(work<=250000,'hidden cumulative loss work limit')
        if t==H:
            z=defaultdict(Q)
            for (x,c),w in v.items():z[c]+=w;law[c]+=w
            return rho([w/mass for w in z.values()],list(z),s['latent_alpha'])
        a,children=p;vv=[defaultdict(Q) for _ in range(O)]
        for (x,c),w in v.items():
            for j,u in enumerate(m['rows'][a*n+x]):
                if u:vv[j//n][j%n,c+b**t*m['losses'][a][x]]+=w*u
        pr=[];val=[]
        for child,row in zip(children,vv):
            if row:pr.append(sum(row.values())/mass);val.append(rec(child,t+1,row))
        return rho(pr,val,A[t])
    value=rec(plan,0,{(x,Z):w for x,w in enumerate(m['initial']) if w})
    return (value,sorted(law.items())) if return_law else value

def matrix_data(raw,open_loop=False):
    s=finite_spec(raw);P=policy_catalog(s,open_loop)
    need(len(P)*len(s['models'])*sum(len(s['models'][0]['observations'])**j for j in range(s['horizon']+1))*max(m['n_states']**2 for m in s['models'])<=4_000_000,'catalog evaluation work limit')
    fn=physical_value if s['filtration']=='physical' else observable_value
    M=[[fn(m,p,s) for p in P] for m in s['models']];base=[Z]*len(M)
    if s['objective']=='regret':
        if open_loop:
            _,_,_,base=matrix_data(raw,False)
        else:base=[min(row) for row in M]
    return s,P,[[v-c for v in row] for row,c in zip(M,base)],base

def thresholds(M,a):
    rows=[sorted(set(r)) if a<1 else [min(r)] for r in M];n=prod(map(len,rows));need(n<=4096 and n*len(M)*len(M[0])<=2_000_000,'lottery threshold coverage limit')
    return list(product(*rows))

def transformed(M,t,a):return [[u+max(Z,x-u)/a for x in r] for r,u in zip(M,t)]
def lottery_value(M,w,a):return [rho(w,r,a) for r in M]

def finite_certificate(raw,cert,open_loop=False,data=None):
    s,P,M,base=matrix_data(raw,open_loop) if data is None else data;n=len(P);a=s['lottery_alpha'];w=simplex(cert['weights'],n)
    if not s['mix']:
        need(sum(x>0 for x in w)==1,'deterministic policy only');D=min(max(r[j] for r in M) for j in range(n));need(cert['priors']==[],'unexpected priors')
    else:
        T=thresholds(M,a);priors=cert['priors'];need(len(priors)==len(T),'threshold coverage')
        D=min(min(sum(p_i*r[j] for p_i,r in zip(simplex(pr,len(M)),transformed(M,t,a))) for j in range(n)) for t,pr in zip(T,priors))
    values=lottery_value(M,w,a);U=max(values);need(D<=U,'primal dual order')
    # Static CVaR of selected mixture's actual accumulated losses (only diagnostic; no regret subtraction here).
    laws=[]
    for m in s['models']:
        out=defaultdict(Q)
        for j,p in enumerate(P):
            if w[j]:
                _,law=observable_value(m,p,s,True)
                for z,prob in law:out[z]+=w[j]*prob
        laws.append(rho(list(out.values()),list(out),s['alpha'][0]))
    return dict(bounds=[D,U],model_values=values,oracle_values=base,plan_count=n,threshold_count=len(cert['priors']),selected=[dict(weight=x,policy=P[j]) for j,x in enumerate(w) if x],static_loss_cvar=laws,filtration=s['filtration'],objective=s['objective'],certificates=1,exact=int(D==U))

def finite_summary(job):
    raw=job['model'];r=finite_certificate(raw,job['certificate']);
    if job['compare_open_loop']:
        q=finite_certificate(raw,job['open_loop_certificate'],True);r|=dict(open_loop_bounds=q['bounds'],open_loop_plan_count=q['plan_count'],certificates=r['certificates']+q['certificates'],exact=r['exact']+q['exact'])
    else:need('open_loop_certificate' not in job,'unexpected open-loop certificate')
    return r

def profile_summary(job):
    raw=job['model'];n=len(raw['models']);need(1<=n<=6,'profile model count');keys={','.join(map(str,J)):J for k in range(1,n+1) for J in combinations(range(n),k)};need(set(keys)==set(job['subproblems']),'profile coverage');rows={}
    for key,J in keys.items():
        j=job['subproblems'][key];need(j['kind']=='nested_cvar' and canonical(j['model'])==canonical(raw|{'models':[raw['models'][i] for i in J]}) and not j['compare_open_loop'],'profile subproblem');rows[key]=verify(j)
    levels=[[max(r['bounds'][i] for k,r in rows.items() if len(keys[k])<=l) for i in (0,1)] for l in range(1,n+1)];p=levels[min(1,n-1)];g=levels[-1];return dict(bounds=g,levels=levels,excess=[max(Z,g[0]-p[1]),g[1]-p[0]],certificates=sum(r['certificates'] for r in rows.values()),exact=sum(r['exact'] for r in rows.values()))

def nonstationary_summary(job):
    s,P,_=path_contract(**job['paths_model']);need(canonical(P)==canonical(job['paths']),'path coverage');inner=job['finite_job'];need(inner['kind']=='nested_cvar' and canonical(inner['model'])==canonical(job['decision']|{'models':[lift(s['models'],p) for p in P],'horizon':s['horizon']}),'clock lift');return verify(inner)|dict(path_count=len(P))

# Fully observed, row-rectangular Markov risk contract.
def mdp_spec(raw):
    rows=raw['rows'];costs=raw['costs'];n=len(rows);need(1<=n<=32 and len(costs)==n,'MDP states');R=[];C=[]
    for x in range(n):
        need(1<=len(rows[x])<=8 and len(costs[x])==len(rows[x]),'actions per state');rr=[];cc=[]
        for a,rs in enumerate(rows[x]):
            need(1<=len(rs)<=16 and len(costs[x][a])==len(rs),'row alternatives / losses');rr.append([simplex(p,n) for p in rs]);v=list(map(rat,costs[x][a]));need(all(0<=x<=1 for x in v),'cost [0,1]');cc.append(v)
        R.append(rr);C.append(cc)
    b=rat(raw.get('discount',1));need(0<b<=1,'discount');aggregation=raw.get('row_aggregation','finite');need(aggregation in ('finite','mixture'),'row aggregation');return R,C,b,alpha_value(raw['alpha']),aggregation

def bellman(s,v,policy=None,discount=None,alpha=None):
    R,C,b,a,aggregation=s;b=b if discount is None else discount;a=a if alpha is None else alpha;out=[];pol=[];wit=[]
    for x,row in enumerate(R):
        acts=[]
        for j,rs in enumerate(row):
            if aggregation=='finite':
                w=[tail(p,v,a) for p in rs];k=max(range(len(rs)),key=lambda k:C[x][j][k]+b*w[k][0]);val=C[x][j][k]+b*w[k][0];acts.append((val,j,dict(alternative=k,distorted=w[k][1],threshold=C[x][j][k]+b*w[k][2])))
            else:
                laws=[[(C[x][j][k]+b*z,p) for z,p in zip(v,row)] for k,row in enumerate(rs)];val,eta,prior=common_risk(laws,a);pp=[w*p for w,row in zip(prior,rs) for p in row];zz=[z for law in laws for z,p in law];val2,q,_=tail(pp,zz,a);need(val==val2,'mixture risk witness');acts.append((val,j,dict(mixture=prior,distorted=q,threshold=eta)))
        chosen=min(acts,key=lambda t:(t[0],t[1])) if policy is None else acts[policy[x]]
        out.append(chosen[0]);pol.append(chosen[1]);wit.append(chosen[2])
    return out,pol,wit

def mdp_summary(raw):
    s=mdp_spec(raw);R,C,b,a,_=s;H=raw['horizon'];need(type(H)is int and 0<=H<=128,'MDP horizon');A=schedule(raw.get('alpha_schedule',a),H);v=[Z]*len(R) if raw.get('terminal') is None else list(map(rat,raw['terminal']));need(len(v)==len(R) and min(v)>=0 and max(v)<=1,'terminal loss');steps=[]
    for t in reversed(range(H)):
        v,p,w=bellman(s,v,alpha=A[t]);steps.append(dict(time=t,value=v,policy=p,witnesses=w))
    return dict(values=v,steps=list(reversed(steps)),certificates=1,exact=1)

def infinite_summary(raw,v,policy):
    s=mdp_spec(raw);R,C,b,a,_=s;need(b<1,'discount < 1');n=len(R);v=list(map(rat,v));need(len(v)==n and len(policy)==n and all(type(j)is int and 0<=j<len(R[x]) for x,j in enumerate(policy)),'value/policy shape');T,p,w=bellman(s,v);F,_,pw=bellman(s,v,policy);d=min(Z,min(y-x for x,y in zip(v,T)));u=max(Z,max(y-x for x,y in zip(v,F)));lo=[max(Z,x+d/(1-b)) for x in v];hi=[min(ONE/(1-b),x+u/(1-b)) for x in v];need(all(x<=y for x,y in zip(lo,hi)),'residual interval');return dict(bounds=list(zip(lo,hi)),policy=policy,residual_lower=d,residual_upper=u,greedy=p,witnesses=pw,normalized_bounds=[[b0*(1-b),b1*(1-b)] for b0,b1 in zip(lo,hi)],certificates=1,exact=int(lo==hi))

def average_summary(raw,h,policy):
    s=mdp_spec(raw);R,C,b,a,_=s;need(b==1,'average risk requires no discount');n=len(R);h=list(map(rat,h));need(len(h)==n and len(policy)==n and all(type(j)is int and 0<=j<len(R[x]) for x,j in enumerate(policy)),'potential/policy shape');T,_,_=bellman(s,h);F,_,_=bellman(s,h,policy);lo=max(Z,min(y-x for x,y in zip(h,T)));hi=min(ONE,max(y-x for x,y in zip(h,F)));need(lo<=hi,'average interval');return dict(bounds=[lo,hi],bias_oscillation=max(h)-min(h),policy=policy,certificates=1,exact=int(lo==hi))

def verify(job):
    kind=job['kind'];need(kind in KINDS,'nested CVaR kind')
    if kind=='nested_cvar_tree':r=tree_summary(**job['model'])
    elif kind=='nested_cvar':r=finite_summary(job)
    elif kind=='nested_cvar_profile':r=profile_summary(job)
    elif kind=='nested_cvar_nonstationary':r=nonstationary_summary(job)
    elif kind=='nested_cvar_mdp':r=mdp_summary(job['model'])
    elif kind=='nested_cvar_infinite':r=infinite_summary(job['model'],job['value'],job['policy'])
    else:r=average_summary(job['model'],job['potential'],job['policy'])
    need(canonical(r)==canonical(job['summary']),'nested CVaR summary mismatch');return r
