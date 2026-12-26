"""Unrestricted-history reactive synthesis. Exact rational verification.
Nature knows its own regime choices, past actions/observations and optionally
physical states. It does not see the private plan seed. Losses are not feedback.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import defaultdict
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .endogenous_contract import Game, prepare, actions, allowed_modes, distances, paths
from .structural_multiworld_contract import dot
Z=Q(0); ONE=Q(1)
KINDS={'reactive_history','reactive_discounted','reactive_block_average','reactive_reset_discounted','reactive_password','reactive_history_profile','reactive_markov','reactive_polytope','reactive_joint','reactive_joint_discounted','reactive_joint_reset','reactive_quantile','reactive_discounted_tail'}

def is_open(p):
    return p is None or all(c==p[1][0] for c in p[1]) and is_open(p[1][0])

def spec(models,horizon,timing='post',state_information=False,objective='risk',discount=1,threshold=0,reference='adaptive',max_switches=None,variation=None,action_costs=None,budget=None):
    need(objective in ('risk','policy_regret','tail','excess'),'reactive objective')
    need(reference in ('adaptive','open_loop') and (objective=='policy_regret' or reference=='adaptive'),'reference contract')
    s=prepare(models,horizon,timing,state_information,'policy_regret' if objective=='policy_regret' else 'risk',max_switches,variation,discount,action_costs,budget)
    return s|dict(objective=objective,threshold=rat(threshold),reference=reference)

class HistoryGame(Game):
    def __init__(self,s,policy_catalog=None):
        self.raw=s;base={k:v for k,v in s.items() if k not in ('threshold','reference')}|{'objective':'policy_regret' if s['objective']=='policy_regret' else 'risk'}
        if policy_catalog is None:super().__init__(base)
        else:
            self.s=base;self.ms=base['models'];self.n=self.ms[0]['n_states'];self.A=len(self.ms[0]['actions']);self.O=len(self.ms[0]['observations']);self.D=distances(base);self.P=policy_catalog;self.paths=paths(base,self.D) if base['timing']=='oblivious' else None;self.costs=base['action_costs'];self.beta=base['discount'];self.I=self.ms[0]['initial'];self.cap=sum(self.beta**t for t in range(base['horizon']));self._cache={}
            need(1<=len(self.P)<=(256 if s['objective']=='policy_regret' else 2048),'joint policy cap')
        self.refs=[i for i,p in enumerate(self.P) if s['reference']=='adaptive' or is_open(p)];need(self.refs,'empty comparator class')
    def terminal(self,z):
        u=self.raw['threshold'];return Q(z>u) if self.raw['objective']=='tail' else max(Z,z-u)
    def payoff(self,tree):
        if self.raw['objective'] in ('tail','excess'):return self.terminal_vector(tree)
        v=self.cost_vector(tree);base=min(v[i] for i in self.refs) if self.raw['objective']=='policy_regret' else Z
        return [x-base for x in v]
    def terminal_vector(self,tree):
        self.validate(tree);out=[];work=0
        def visit(p,x,z,adv,t):
            nonlocal work
            work+=1;need(work<=2000000,'terminal evaluation work cap')
            if p is None:return self.terminal(z)
            a,cs=p
            if self.paths is not None:j=tree[t];kids=[None]*self.O
            else:
                group=adv[x if self.s['state_information'] else 0]
                if self.s['timing']=='pre':j=group[0];kids=group[1][a]
                else:j,kids=group[a]
            m=self.ms[j];zz=z+self.beta**t*m['losses'][a][x];return sum((v*visit(cs[o],y,zz,kids[o],t+1) for o in range(self.O) for y in range(self.n) if (v:=m['rows'][a*self.n+x][o*self.n+y])),Z)
        for p in self.P:out.append(sum((v*visit(p,x,Z,tree,0) for x,v in enumerate(self.I) if v),Z))
        return out
    def best_response(self,w):
        if self.raw['objective']=='risk':return self.optimize(w)
        if self.raw['objective']=='policy_regret':
            best=None
            for i in self.refs:
                v=w[:];v[i]-=1;r=self.optimize(v)
                if best is None or r[0]>best[0]:best=r
            return best
        return self.terminal_optimize(w)
    def terminal_optimize(self,w):
        if self.paths is not None:return max(((dot(w,self.terminal_vector(t)),t) for t in self.paths),key=lambda a:a[0])
        s=self.s;work=0;data={(p,x,Z):w[i]*v for i,p in enumerate(self.P) if w[i] for x,v in enumerate(self.I) if v}
        def rec(h,b,last,S,V,data):
            nonlocal work
            work+=1+len(data);need(work<=2000000,'terminal separation work cap')
            if not h:return sum((v*self.terminal(z) for (p,x,z),v in data.items()),Z),None
            acts=actions(s,h,b);modes=allowed_modes(s,self.D,last,S,V);t=s['horizon']-h
            def group(d):
                by={a:{k:v for k,v in d.items() if k[0][0]==a} for a in acts}
                def branch(a,j,ss,vv):
                    ns=[defaultdict(Q) for _ in range(self.O)];m=self.ms[j]
                    for (p,x,z),v in by[a].items():
                        zz=z+self.beta**t*m['losses'][a][x]
                        for o in range(self.O):
                            for y in range(self.n):
                                q=m['rows'][a*self.n+x][o*self.n+y]
                                if q:ns[o][p[1][o],y,zz]+=v*q
                    out=[rec(h-1,b-self.costs[a],j,ss,vv,row) for row in ns]
                    return sum(v for v,_ in out),[c for _,c in out]
                if s['timing']=='pre':
                    best=None
                    for j,ss,vv in modes if d else modes[:1]:
                        cs=[None]*self.A;z=Z
                        for a in acts:v,c=branch(a,j,ss,vv);z+=v;cs[a]=c
                        if best is None or z>best[0]:best=z,[j,cs]
                    return best
                cs=[None]*self.A;z=Z
                for a in acts:
                    v,c=max(((v,[j,c]) for j,ss,vv in (modes if by[a] else modes[:1]) for v,c in [branch(a,j,ss,vv)]),key=lambda r:r[0]);z+=v;cs[a]=c
                return z,cs
            parts=[{k:v for k,v in data.items() if k[1]==x} for x in range(self.n)] if s['state_information'] else [data];out=[group(d) for d in parts];return sum(v for v,_ in out),[c for _,c in out]
        return rec(s['horizon'],s['budget'],None,s['max_switches'],s['variation'],data)

def history_summary(job):
    s=spec(**job['model']);return game_certificate(HistoryGame(s),job['certificate'],job['compare_pure'])

def game_certificate(g,c,compare_pure):
    need(type(compare_pure)is bool,'compare pure');w=simplex(c['weights'],len(g.P));trees=c['rules'];need(1<=len(trees)<=128,'rule witnesses');lam=simplex(c['prior'],len(trees));rows=[g.payoff(t) for t in trees];D=min(sum(p*r[j] for p,r in zip(lam,rows)) for j in range(len(w)));U,t=g.best_response(w);need(U==dot(w,g.payoff(t)) and D<=U,'reactive separation mismatch');need(not compare_pure or len(w)<=64,'pure comparison cap');pure=[g.best_response([Q(i==j) for i in range(len(w))])[0] for j in range(len(w))] if compare_pure else None
    out=dict(bounds=[D,U],plan_count=len(w),reference_count=len(g.refs),worst_rule=t,policy=[dict(weight=p,tree=g.P[i]) for i,p in enumerate(w) if p],certificates=1,exact=int(D==U))
    if pure is not None:out['pure_minimax']=min(pure);out['private_randomization_advantage']=[min(pure)-U,min(pure)-D];out['certificates']+=1;out['exact']+=1
    return out

def unrestricted(s):
    need(s['max_switches']==s['horizon']-1 and s['variation']==s['horizon']-1 and all(x==0 for x in s['action_costs']) and s['budget']==0,'infinite contract requires no global resource restrictions')

def discounted_summary(job):
    inner=job['inner'];need(inner['kind']=='reactive_history','discounted prefix');s=spec(**inner['model']);unrestricted(s);b=s['discount'];need(b<1 and s['objective'] in ('risk','policy_regret'),'discounted objective');r=verify(inner);D,U=r['bounds'];H=s['horizon'];e=b**H;lo=(1-b)*D;hi=(1-b)*U+e
    if s['objective']=='policy_regret':lo-=e
    lo=max(-ONE if s['objective']=='policy_regret' and s['reference']=='open_loop' else Z,lo);hi=min(ONE,hi);need(lo<=hi,'discounted interval');return dict(bounds=[lo,hi],prefix_bounds=r['bounds'],tail=e,criterion=s['objective'],certificates=r['certificates']+1,exact=r['exact']+int(lo==hi))

def reset_check(s):
    # Every possible trajectory (any action/mode), starting at the point initial,
    # returns there after H transitions. No assumption on adversary memory.
    mu=s['models'][0]['initial'];need(ONE in mu,'deterministic initial state required for reset');x=mu.index(ONE);reach={x};n=len(mu)
    for _ in range(s['horizon']):reach={j%n for m in s['models'] for i in reach for a in range(len(m['actions'])) for j,p in enumerate(m['rows'][a*n+i]) if p}
    return reach=={x}

def block_data(raw):
    s=spec(**raw);unrestricted(s);need(s['discount']==1 and s['objective']=='risk','block data expected risk');gs=[];n=s['models'][0]['n_states']
    for x in range(n):gs.append(HistoryGame(s|{'models':[m|{'initial':[Q(x==i) for i in range(n)]} for m in s['models']]}))
    return s,gs

def block_summary(job):
    raw=job['model'];s=spec(**raw);unrestricted(s);need(s['discount']==1 and s['objective'] in ('risk','policy_regret'),'average expected objective');H=s['horizon'];reset=reset_check(s) if ONE in s['models'][0]['initial'] else False;scope=job['adversary_scope'];need(scope in ('unrestricted','block_local'),'adversary scope')
    if reset:
        inner=job['inner'];need(inner['kind']=='reactive_history' and canonical(spec(**inner['model']))==canonical(s),'reset prefix mismatch');r=verify(inner);D,U=[x/H for x in r['bounds']];count,ex=r['certificates'],r['exact']
        if s['objective']=='policy_regret' and scope=='unrestricted':U=ONE # no reset of adversarial memory
        return dict(bounds=[D,U],physical_reset=True,adversary_scope=scope,criterion=s['objective'],certificates=count+1,exact=ex+int(D==U))
    need(scope=='unrestricted' and s['objective']=='risk','nonregenerative block only for unrestricted expected risk');_,gs=block_data(raw);c=job['certificate'];N=len(gs[0].P);w=simplex(c['weights'],N);trees=c['rules'];need(1<=len(trees)<=128,'block witnesses');lam=simplex(c['prior'],len(trees));R=[[g.payoff(t) for g in gs] for t in trees];D=min(sum(p*r[x][j] for p,r in zip(lam,R)) for x in range(len(gs)) for j in range(N))/H;U=max(g.best_response(w)[0] for g in gs)/H;need(D<=U,'block bracket');return dict(bounds=[D,U],physical_reset=False,adversary_scope=scope,criterion='risk',plan_count=N,certificates=1,exact=int(D==U))

def reset_discounted_summary(job):
    inner=job['inner'];need(inner['kind']=='reactive_history','reset prefix');s=spec(**inner['model']);unrestricted(s);b=s['discount'];need(b<1 and reset_check(s),'discounted reset requires physical regeneration');need(s['objective'] in ('risk','policy_regret'),'reset objective');scope=job['adversary_scope'];need(scope in ('unrestricted','block_local') and (s['objective']=='risk' or scope=='block_local'),'regret requires block-local adversary');r=verify(inner);l,u=r['bounds'];factor=(1-b)/(1-b**s['horizon']);return dict(bounds=[l*factor,u*factor],physical_reset=True,adversary_scope=scope,certificates=r['certificates']+1,exact=r['exact']+int(l==u))

def password_summary(actions=2,horizon=8,discount='1/2',timing='post'):
    need(type(actions)is int and 2<=actions<=1000 and type(horizon)is int and 1<=horizon<=10000,'password dimensions');b=rat(discount);need(0<b<1 and timing in ('pre','post'),'password timing/discount');m=Q(actions);offset=1 if timing=='post' else 0;finite=ONE-sum(m**(-k) for k in range(offset,horizon+offset))/horizon;disc=ONE-(1-b)*m**(-offset)/(1-b/m);return dict(finite_average=[finite,finite],discounted=[disc,disc],asymptotic=[ONE,ONE],asymptotic_tail_probability=ONE,timing=timing,certificates=3,exact=3)

def profile_summary(job):
    s=spec(**job['model']);n=len(s['models']);need(1<=n<=4,'profile mode limit');subs=job['subproblems'];keys={','.join(map(str,J)):J for k in range(1,n+1) for J in combinations(range(n),k)};need(set(keys)==set(subs),'profile coverage');rs={}
    for key,J in keys.items():
        a=subs[key];need(a['kind']=='reactive_history' and canonical(spec(**a['model']))==canonical(s|{'models':[s['models'][j] for j in J]}),'profile alignment');rs[key]=verify(a)
    levels=[[max(r['bounds'][i] for k,r in rs.items() if len(keys[k])<=j) for i in (0,1)] for j in range(1,n+1)];p=levels[min(1,n-1)];g=levels[-1];return dict(bounds=g,levels=levels,collective_excess=[max(Z,g[0]-p[1]),g[1]-p[0]],certificates=sum(r['certificates'] for r in rs.values()),exact=sum(r['exact'] for r in rs.values()))

# Fully observable rectangular stochastic game. Per-state nature's menu consists
# of entire rows for each action; pre chooses one vertex without seeing action.
def markov_spec(raw):
    ms=raw['models'];from .nonstationary_contract import regimes
    ms=regimes(ms);n=ms[0]['n_states'];need(n<=16 and len(ms)<=8 and len(ms[0]['actions'])<=8,'Markov dimensions');tim=raw['timing'];need(tim in ('pre','post'),'Markov timing');b=rat(raw['discount']);need(0<b<=1,'Markov discount');need(all(m['initial']==ms[0]['initial'] for m in ms),'common initial');return ms,n,tim,b

def local_matrices(s,v):
    ms,n,tim,b=s;return [[[m['losses'][a][x]+b*sum(q*v[j%n] for j,q in enumerate(m['rows'][a*n+x])) for a in range(len(m['actions']))] for m in ms] for x in range(n)]

def local_bounds(M,timing,w,p):
    A=len(M[0]);K=len(M);w=simplex(w,A)
    if timing=='post':need(p==[],'post requires no prior');v=[max(row[a] for row in M) for a in range(A)];return min(v),dot(w,v)
    p=simplex(p,K);return min(sum(z*row[a] for z,row in zip(p,M)) for a in range(A)),max(dot(w,row) for row in M)

def markov_summary(job):
    s=markov_spec(job['model']);ms,n,tim,b=s;v=list(map(rat,job['potential']));need(len(v)==n,'potential size');M=local_matrices(s,v);cs=job['local'];need(len(cs)==n,'local coverage');B=[local_bounds(m,tim,c['weights'],c['prior']) for m,c in zip(M,cs)];d=min(l-x for (l,u),x in zip(B,v));u=max(u-x for (l,u),x in zip(B,v));need(d<=u,'residual bracket');
    if b==1:l=max(Z,d);h=min(ONE,u);out=dict(bounds=[l,h],bias_span=max(v)-min(v),criterion='average')
    else:
        mu=ms[0]['initial'];z=(1-b)*dot(mu,v);l=max(Z,z+d);h=min(ONE,z+u);out=dict(bounds=[l,h],state_bounds=[[max(Z,(1-b)*x+d),min(ONE,(1-b)*x+u)] for x in v],criterion='discounted')
    need(l<=h,'Markov bracket');return dict(out,lower_residual=d,upper_residual=u,policy=[c['weights'] for c in cs],certificates=1,exact=int(l==h))

def polytope_models(raw):
    # Convex mixture of complete kernels, with arbitrary linear equalities on
    # mixture weights. A chosen vertex is sampled as a latent regime BEFORE
    # observation, not revealed to learner. Its stage loss is deterministic
    # conditional on x,a (the convex average). Expected objectives only.
    from .nonstationary_contract import regimes
    from .global_average_contract import vertices
    ms=regimes(raw['generators']);K=len(ms);need(K<=8 and all(m['initial']==ms[0]['initial'] for m in ms),'generator count / initial');A=[[ONE]*K]+[list(map(rat,row)) for row in raw['equalities']];b=[ONE]+list(map(rat,raw['targets']));need(len(A)==len(b) and all(len(row)==K for row in A),'polytope equalities');V=vertices(A,b);need(1<=len(V)<=8,'vertex count');models=[]
    for p in V:
        m=ms[0].copy()
        for key in ('rows','losses'):m[key]=[[sum(w*r[i][j] for w,r in zip(p,[m0[key] for m0 in ms])) for j in range(len(ms[0][key][i]))] for i in range(len(ms[0][key]))]
        models.append(m)
    return V,models

def polytope_summary(job):
    V,M=polytope_models(job['model']);inner=job['inner'];need(inner['kind']=='reactive_history','polytope inner');s=spec(**inner['model']);need(s['objective'] in ('risk','policy_regret'),'only linear expectations');unrestricted(s);need(canonical(s['models'])==canonical(M),'vertex compilation');r=verify(inner);return dict(r,vertices=V,vertex_count=len(V))

def joint_game(raw):
    from .structural_multiworld_contract import spec as structural_spec, payoff
    from .global_average_contract import vertices
    from .joint_structural_contract import plans as local_plans
    from math import prod
    T,A,b,E,t,_=structural_spec(raw['marginals'],raw['constraints']);need(len(T)<=32,'joint structural types');V=vertices(A+E,b+t);worlds=raw['worlds'];need(2<=len(worlds)<=4,'worlds 2..4');dims=[];acts=[];obs=[];fixed=[];R=[];J=[];H=raw['horizon'];need(type(H)is int and 1<=H<=6,'joint horizon');need(type(raw['open_loop'])is bool,'open-loop flag')
    for w in worlds:
        need(set(w) in ({'contexts','next','losses','observations'},{'contexts','next','losses','observations','fixed_action'}),'world fields');n=len(w['contexts']);need(n>0,'world states');a=len(w['contexts'][0]);o=w['observations'];f=w.get('fixed_action');need(1<=a<=4 and type(o)is int and 1<=o<=4 and (f is None or type(f)is int and 0<=f<a),'world alphabet');need(len(w['next'])==len(w['losses'])==n and all(len(row)==a for row in w['contexts']+w['next']+w['losses']),'world shapes');r=[list(map(rat,row)) for row in w['losses']];need(all(0<=x<=1 for row in r for x in row),'world losses');tab=[]
        for i in range(n):
            row=[]
            for j in range(a):
                c=w['contexts'][i][j];need(type(c)is int and 0<=c<len(raw['marginals']),'context');d=w['next'][i][j];need(len(d)==len(raw['marginals'][c]) and all(isinstance(z,list) and len(z)==2 and type(z[0])is int and type(z[1])is int and 0<=z[0]<n and 0<=z[1]<o for z in d),'world transitions');row.append([d[f[c]] for f in T])
            tab.append(row)
        dims.append(n);acts.append(a);obs.append(o);fixed.append(f);R.append(r);J.append(tab)
    need(prod(dims)<=4 and prod(acts)<=4 and prod(obs)<=4,'joint state/action/observation cap 4');S=list(product(*(range(n) for n in dims)));AA=list(product(*(range(n) if f is None else [f] for n,f in zip(acts,fixed))));OO=list(product(*(range(n) for n in obs)));si={x:i for i,x in enumerate(S)};ai={x:i for i,x in enumerate(AA)};oi={x:i for i,x in enumerate(OO)};n=len(S);mu=simplex(raw['initial'],n);need(raw['stage_objective'] in ('spread','max_regret','table'),'stage objective');table=raw['cost_table'];
    if raw['stage_objective']=='table':
        need(isinstance(table,list) and len(table)==n and all(len(row)==len(AA) for row in table),'joint table');table=[list(map(rat,row)) for row in table];need(all(0<=x<=1 for row in table for x in row),'joint table losses')
    else:need(table is None,'unexpected table')
    losses=[[table[x][a] if table is not None else payoff([R[i][y][j] for i,(y,j) in enumerate(zip(s,act))],raw['stage_objective'],Z) for x,s in enumerate(S)] for a,act in enumerate(AA)];models=[]
    for p in V:
        rows=[]
        for a in AA:
            for s in S:
                row=[Z]*(n*len(OO))
                for f,mass in enumerate(p):
                    d=[J[i][x][j][f] for i,(x,j) in enumerate(zip(s,a))];row[oi[tuple(o for y,o in d)]*n+si[tuple(y for y,o in d)]]+=mass
                rows.append(row)
        models.append(dict(n_states=n,actions=[str(x) for x in AA],observations=[str(x) for x in OO],initial=mu,rows=rows,losses=losses))
    cats=[local_plans(a,o,H,raw['open_loop'],f) for a,o,f in zip(acts,obs,fixed)];need(prod(map(len,cats))<=2048,'joint plan count')
    def merge(ps):
        if ps[0] is None:return None
        return ai[tuple(p[0] for p in ps)],tuple(merge(tuple(p[1][o] for p,o in zip(ps,z))) for z in OO)
    P=list(dict.fromkeys(merge(ps) for ps in product(*cats)));s=spec(models,H,timing=raw['timing'],state_information=raw['state_information'],objective=raw['objective'],discount=raw['discount'],threshold=raw['threshold']);return HistoryGame(s,P),V

def joint_summary(job):
    g,V=joint_game(job['model']);r=game_certificate(g,job['certificate'],job['compare_pure']);return dict(r,structural_vertices=V,vertex_count=len(V),world_count=len(job['model']['worlds']))

def joint_infinite_summary(job):
    inner=job['inner'];need(inner['kind']=='reactive_joint','joint prefix');g,V=joint_game(inner['model']);s=g.raw;need(s['objective']=='risk','joint infinite expected stage risk only');r=verify(inner);l,u=r['bounds'];b=s['discount'];H=s['horizon'];kind=job['kind']
    if kind=='reactive_joint_discounted':need(b<1,'joint discount');e=b**H;l,u=(1-b)*l,min(ONE,(1-b)*u+e)
    else:need(b==1 and reset_check(s),'joint reset condition');e=Z;l,u=l/H,u/H
    return dict(bounds=[l,u],prefix_bounds=r['bounds'],tail=e,vertex_count=len(V),certificates=r['certificates']+1,exact=r['exact']+int(l==u))

def support(s):
    c={z for m in s['models'] for row in m['losses'] for z in row};pts={Z}
    for t in range(s['horizon']):
        need(len(pts)*len(c)<=100000,'support work limit');pts={x+s['discount']**t*z for x in pts for z in c};need(len(pts)<=64,'quantile support limit')
    return sorted(pts)

def quantile_summary(job):
    s=spec(**job['model']);a=rat(job['alpha']);need(s['objective']=='tail' and 0<=a<1,'quantile contract');pts=support(s);checks=job['checks'];need(len(checks)==len(pts),'quantile coverage');lo=0;hi=len(pts)-1;count=exact=0
    for i,(u,j) in enumerate(zip(pts,checks)):
        need(j['kind']=='reactive_history' and canonical(spec(**j['model']))==canonical(s|{'threshold':u}),'quantile subproblem');r=verify(j);l,h=r['bounds'];count+=r['certificates'];exact+=r['exact'];
        if l>a:lo=max(lo,i+1)
        if h<=a:hi=min(hi,i)
    need(lo<=hi,'quantile bracket');return dict(bounds=[pts[lo],pts[hi]],support=pts,alpha=a,certificates=count+1,exact=exact+int(lo==hi))

def discounted_tail_summary(job):
    l,h=job['lower'],job['upper'];need(l['kind']==h['kind']=='reactive_history','tail prefixes');s=spec(**l['model']);unrestricted(s);b=s['discount'];u=rat(job['threshold']);need(b<1 and s['objective']=='tail','discounted tail contract');e=b**s['horizon'];need(s['threshold']==u/(1-b) and canonical(spec(**h['model']))==canonical(s|{'threshold':(u-e)/(1-b)}),'threshold alignment');a,z=verify(l),verify(h);D=a['bounds'][0];U=z['bounds'][1];need(D<=U,'discounted tail interval');return dict(bounds=[D,U],tail=e,certificates=a['certificates']+z['certificates']+1,exact=a['exact']+z['exact']+int(D==U))

def verify(job):
    kind=job['kind'];need(kind in KINDS,'reactive history kind');f={'reactive_history':history_summary,'reactive_discounted':discounted_summary,'reactive_block_average':block_summary,'reactive_reset_discounted':reset_discounted_summary,'reactive_history_profile':profile_summary,'reactive_markov':markov_summary,'reactive_polytope':polytope_summary,'reactive_joint':joint_summary,'reactive_joint_discounted':joint_infinite_summary,'reactive_joint_reset':joint_infinite_summary,'reactive_quantile':quantile_summary,'reactive_discounted_tail':discounted_tail_summary};r=password_summary(**job['model']) if kind=='reactive_password' else f[kind](job);need(canonical(r)==canonical(job['summary']),'reactive summary mismatch');return r
