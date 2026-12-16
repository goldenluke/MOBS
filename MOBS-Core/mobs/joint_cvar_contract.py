"""Static minimax upper-tail risk of coherent joint trajectories.
Rational verifier: no numerical solver imports. A single structural law is
selected per nature information node, not independently for each world.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from collections import defaultdict
from math import prod
from .protocol import need,canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .reactive_history_contract import joint_game,HistoryGame,reset_check,unrestricted
from .endogenous_contract import actions,allowed_modes
from .endogenous_tail_contract import CausalTailGame
from .cvar_contract import alpha_value,cvar_law,phi
from .structural_multiworld_contract import payoff,dot
Z=Q(0); ONE=Q(1)
KINDS={'joint_trajectory_cvar','joint_trajectory_discounted_cvar','joint_trajectory_average_cvar','joint_trajectory_cvar_profile'}
AGG=('stage_sum','trajectory_spread','trajectory_max_regret','trajectory_difference')

class TrajectoryGame(HistoryGame):
    def __init__(self,raw,aggregation,alpha=1):
        g,V=joint_game(raw);self.__dict__.update(g.__dict__);self.vertices=V;self.aggregation=aggregation;self.alpha=alpha_value(alpha);need(aggregation in AGG,'trajectory aggregation');need(raw['objective']=='risk' and rat(raw['threshold'])==0,'joint CVaR base contract');W=raw['worlds'];need(aggregation!='trajectory_difference' or len(W)==2,'signed difference needs two worlds')
        need(aggregation=='stage_sum' or raw['stage_objective']!='table','table is stage-only');self.dim=1 if aggregation=='stage_sum' else len(W);self.zero=(Z,)*self.dim;self.lower=-self.cap if aggregation=='trajectory_difference' else Z;self.upper=self.cap
        S=list(product(*(range(len(w['contexts'])) for w in W)));AA=list(product(*(range(len(w['contexts'][0])) if w.get('fixed_action') is None else [w['fixed_action']] for w in W)))
        self.rewards=[[((self.ms[0]['losses'][a][x],) if aggregation=='stage_sum' else tuple(rat(w['losses'][s[i]][act[i]]) for i,w in enumerate(W))) for x,s in enumerate(S)] for a,act in enumerate(AA)]
        self.interval=(self.lower,self.lower)
    def loss(self,z):return z[0] if self.aggregation=='stage_sum' else payoff(z,self.aggregation.removeprefix('trajectory_'),Z)
    def accumulate(self,z,a,x,t):return tuple(v+self.beta**t*r for v,r in zip(z,self.rewards[a][x]))
    def terminal(self,z):
        l,u=self.interval;v=self.loss(z);return phi(v,min(u,max(l,v)),self.alpha)
    def laws(self,tree):
        self.validate(tree);out=[];work=0
        def visit(p,x,z,adv,t,mass,d):
            nonlocal work
            work+=1;need(work<=2000000,'joint law work cap')
            if p is None:d[self.loss(z)]+=mass;return
            a,cs=p
            if self.paths is not None:j=tree[t];kids=[None]*self.O
            else:
                group=adv[x if self.s['state_information'] else 0]
                if self.s['timing']=='pre':j=group[0];kids=group[1][a]
                else:j,kids=group[a]
            zz=self.accumulate(z,a,x,t);m=self.ms[j]
            for o in range(self.O):
                for y in range(self.n):
                    q=m['rows'][a*self.n+x][o*self.n+y]
                    if q:visit(cs[o],y,zz,kids[o],t+1,mass*q,d)
        for p in self.P:
            d=defaultdict(Q)
            for x,v in enumerate(self.I):
                if v:visit(p,x,self.zero,tree,0,v,d)
            need(sum(d.values())==1,'joint law normalization');out.append(tuple(sorted(d.items())))
        return out
    def payoff(self,tree):
        l,u=self.interval;return [sum((p*phi(z,min(u,max(l,z)),self.alpha) for z,p in law),Z) for law in self.laws(tree)]
    def best_response(self,w):
        if self.paths is not None:return max(((dot(w,self.payoff(t)),t) for t in self.paths),key=lambda a:a[0])
        s=self.s;work=0;data={(p,x,self.zero):w[i]*v for i,p in enumerate(self.P) if w[i] for x,v in enumerate(self.I) if v}
        def rec(h,b,last,S,V,data):
            nonlocal work
            work+=1+len(data);need(work<=2000000,'joint CVaR separation work cap')
            if not h:return sum((v*self.terminal(z) for (p,x,z),v in data.items()),Z),None
            acts=actions(s,h,b);modes=allowed_modes(s,self.D,last,S,V);t=s['horizon']-h
            def group(d):
                by={a:{k:v for k,v in d.items() if k[0][0]==a} for a in acts}
                def branch(a,j,ss,vv):
                    ns=[defaultdict(Q) for _ in range(self.O)];m=self.ms[j]
                    for (p,x,z),v in by[a].items():
                        zz=self.accumulate(z,a,x,t)
                        for o in range(self.O):
                            for y in range(self.n):
                                q=m['rows'][a*self.n+x][o*self.n+y]
                                if q:ns[o][p[1][o],y,zz]+=v*q
                    out=[rec(h-1,b-self.costs[a],j,ss,vv,row) for row in ns];return sum(v for v,_ in out),[c for _,c in out]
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
    def bank(self,cap):
        need(type(cap)is int and 1<=cap<=128,'scenario rule cap');self.limit=cap;self.next_support=lambda supp,j,a,o:CausalTailGame.next_support(self,supp,j,a,o)
        ts=CausalTailGame.effective_trees(self);need(len(ts)<=cap,'scenario enumeration incomplete');out=[];seen=set()
        for t in ts:
            laws=self.laws(t);k=canonical(laws)
            if k not in seen:seen.add(k);out.append(laws)
        return out,len(ts)

def lower(g,c):
    rules=c['rules'];need(1<=len(rules)<=128,'lower bank');p=simplex(c['prior'],len(rules));R=[g.payoff(t) for t in rules];return min(sum(x*r[j] for x,r in zip(p,R)) for j in range(len(g.P)))

def mix_law(laws,w):
    d=defaultdict(Q)
    for a,law in zip(w,laws):
        if a:
            for z,p in law:d[z]+=a*p
    return sorted((z,p) for z,p in d.items() if p)

def law_bank(g,rules):
    need(1<=len(rules)<=64,'CVaR mixture bank size');laws=[g.laws(t) for t in rules];pts=sorted({z for r in laws for law in r for z,p in law});need(len(pts)<=64 and len(pts)*len(g.P)*len(rules)<=300000,'mixture bank work cap');return laws,pts

def mixture_lower(g,c):
    laws,pts=law_bank(g,c['rules']);p=simplex(c['prior'],len(laws));return min(cvar_law(mix_law([r[j] for r in laws],p),g.alpha)['value'] for j in range(len(g.P)))

def scenario_data(g,cap):
    laws,n=g.bank(cap);pts=[sorted({z for law in r for z,p in law}) for r in laws];need(prod(map(len,pts))<=4096,'scenario threshold product cap');return laws,pts,n

def scenario_matrix(laws,etas,a):return [[sum(p*phi(z,t,a) for z,p in law) for law in row] for row,t in zip(laws,etas)]

def finite_summary(job):
    raw=job['model'];g=TrajectoryGame(raw,job['aggregation'],job['alpha']);c=job['certificate'];w=simplex(c['weights'],len(g.P));mode=job['nature_risk'];need(mode in ('mixture','scenario'),'nature risk contract')
    if mode=='mixture':
        eta=rat(c['eta']);need(g.lower<=eta<=g.upper,'upper threshold');g.interval=(eta,eta);U,t=g.best_response(w);need(U==dot(w,g.payoff(t)),'separation mismatch');nodes=0
        def rec(node,l,u):
            nonlocal nodes
            nodes+=1;need(nodes<=255,'CVaR partition cap');g.interval=(l,u);D=lower(g,node);need(set(node) in ({'rules','prior'},{'rules','prior','children'}),'partition fields')
            if 'children' in node:
                need(l<u and len(node['children'])==2,'partition children');m=(l+u)/2;D=max(D,min(rec(node['children'][0],l,m),rec(node['children'][1],m,u)))
            return D
        D=rec(c['partition'],g.lower,g.upper);md=None
        if 'mixture_witness' in c:md=mixture_lower(g,c['mixture_witness']);D=max(D,md)
        extra=dict(threshold=eta,worst_stoploss_rule=t,partition_nodes=nodes,mixture_lower=md)
    else:
        laws,pts,n=scenario_data(g,job['max_rules']);priors=c['priors'];need(len(priors)==prod(map(len,pts)),'scenario threshold coverage');D=None
        for etas,prior in zip(product(*pts),priors):
            M=scenario_matrix(laws,etas,g.alpha);p=simplex(prior,len(M));d=min(sum(x*r[j] for x,r in zip(p,M)) for j in range(len(w)));D=d if D is None else min(D,d)
        risks=[cvar_law(mix_law(r,w),g.alpha)['value'] for r in laws];U=max(risks);extra=dict(rule_count=n,distinct_law_rows=len(laws),threshold_combinations=len(priors),scenario_cvars=risks)
    D=max(g.lower,D);U=min(g.upper,U);need(D<=U,'joint CVaR interval');return dict(bounds=[D,U],alpha=g.alpha,nature_risk=mode,aggregation=g.aggregation,plan_count=len(w),vertex_count=len(g.vertices),policy=[dict(weight=x,tree=p) for x,p in zip(w,g.P) if x],certificates=1,exact=int(D==U),**extra)

def autonomous(g):
    # Exact when actions and all admissible mechanisms leave both realized
    # reward vectors and physical transition marginals invariant.
    def P(m,a):return [[sum(m['rows'][a*g.n+x][o*g.n+y] for o in range(g.O)) for y in range(g.n)] for x in range(g.n)]
    base=P(g.ms[0],0);r=g.rewards[0]
    if all(row==r for row in g.rewards) and all(P(m,a)==base for m in g.ms for a in range(g.A)):return base,r
    return None

def autonomous_risk(g,discount=None):
    from .asymptotic_contract import recurrent,markov_gain_bias
    from .controller_synthesis_contract import hit
    from .verify_infinite import linear_solve
    au=autonomous(g)
    if au is None:return None
    P,r=au;d=defaultdict(Q)
    if discount is None:
        G=[markov_gain_bias(P,[v[j] for v in r])[0] for j in range(g.dim)]
        for C in recurrent(P):d[g.loss(tuple(v[C[0]] for v in G))]+=dot(g.I,hit(P,C))
    else:
        if not all(ONE in row for row in P):return None
        b=discount;G=[linear_solve([[Q(i==k)-b*p for k,p in enumerate(row)] for i,row in enumerate(P)],[v[j] for v in r]) for j in range(g.dim)]
        for x,p in enumerate(g.I):d[(1-b)*g.loss(tuple(v[x] for v in G))]+=p
    return cvar_law([(z,p) for z,p in d.items() if p],g.alpha)['value']

def discounted_summary(job):
    inner=job['inner'];need(inner['kind']=='joint_trajectory_cvar','CVaR prefix');r=verify(inner);raw=inner['model'];b=rat(raw['discount']);need(0<b<1,'infinite discount');g=TrajectoryGame(raw,inner['aggregation'],inner['alpha']);unrestricted(g.s);e=b**raw['horizon'];l,u=[(1-b)*v for v in r['bounds']];agg=inner['aggregation'];l-=e if agg!='stage_sum' else Z;u+=e;l=max(-ONE if agg=='trajectory_difference' else Z,l);u=min(ONE,u);v=autonomous_risk(g,b)
    if v is not None:need(l<=v<=u,'autonomous discounted consistency');l=u=v
    need(l<=u,'discounted CVaR bounds');return dict(bounds=[l,u],prefix_bounds=r['bounds'],tail=e,autonomous_exact=v is not None,aggregation=agg,nature_risk=inner['nature_risk'],certificates=r['certificates']+1,exact=r['exact']+int(l==u))

def average_games(raw):
    need(rat(raw['discount'])==1 and raw['objective']=='risk' and rat(raw['threshold'])==0,'average expected stage cost only');g,_=joint_game(raw);unrestricted(g.s);reset=ONE in g.I and reset_check(g.s);gs=[g] if reset else [joint_game(raw|{'initial':[Q(x==i) for i in range(g.n)]})[0] for x in range(g.n)];return reset,gs

def average_setup(raw,agg,alpha):
    need(rat(raw['discount'])==1,'average no discount');g=TrajectoryGame(raw,agg,alpha);unrestricted(g.s);v=autonomous_risk(g)
    if v is not None:return v,ONE in g.I and reset_check(g.s),[]
    if agg!='stage_sum':
        table=[[g.loss(g.rewards[a][x]) for a in range(g.A)] for x in range(g.n)]
        if agg=='trajectory_difference':table=[[(z+1)/2 for z in row] for row in table]
        raw=raw|dict(stage_objective='table',cost_table=table)
    reset,gs=average_games(raw);return None,reset,gs

def average_summary(job):
    from math import isqrt
    raw=job['model'];a=alpha_value(job['alpha']);agg=job['aggregation'];v,reset,gs=average_setup(raw,agg,a);c=job['certificate'];H=raw['horizon'];queries=job['blocks'];need(isinstance(queries,list) and len(queries)<=32 and all(type(n)is int and 1<=n<=10**12 for n in queries),'block queries');finite=[]
    if v is not None:
        need(c is None,'autonomous certificate');D=U=v;policy=[];states=0
        # Asymptotic class gain need not bound finite-horizon averages.
        finite=[[(-ONE if agg=='trajectory_difference' else Z),ONE] for n in queries]
    else:
        N=len(gs[0].P);w=simplex(c['weights'],N);rules=c['rules'];need(1<=len(rules)<=128,'block bank');p=simplex(c['prior'],len(rules));R=[sum([g.payoff(t) for g in gs],[]) for t in rules];D=min(sum(x*r[j] for x,r in zip(p,R)) for j in range(len(R[0])))/H;U=max(g.best_response(w)[0] for g in gs)/H;need(0<=D<=U<=1,'average interval');policy=[dict(weight=x,tree=t) for x,t in zip(w,gs[0].P) if x];states=len(gs)
        for n in queries:finite.append([D,min(ONE,U+Q(1,2*isqrt(n))/a)])
        if agg=='trajectory_difference':D,U=2*D-1,2*U-1;finite=[[2*l-1,2*u-1] for l,u in finite]
        elif agg!='stage_sum':D=Z;finite=[[Z,u] for l,u in finite]
    return dict(bounds=[D,U],alpha=a,aggregation=agg,autonomous_exact=v is not None,physical_reset=reset,block_horizon=H,states_tested=states,criterion='CVaR of limsup Cesaro trajectory functional and limsup finite-average CVaRs',policy=policy,blocks=queries,finite_horizon_bounds=finite,certificates=1,exact=int(D==U))

def profile_summary(job):
    raw=job['model'];alphas=list(map(alpha_value,job['alphas']));need(1<=len(alphas)<=12 and len(set(alphas))==len(alphas),'risk curve size');checks=job['checks'];need(len(checks)==len(alphas),'risk curve coverage');R=[];count=exact=0
    for a,j in zip(alphas,checks):
        need(j['kind']=='joint_trajectory_cvar' and canonical(j['model'])==canonical(raw) and rat(j['alpha'])==a and j['aggregation']==job['aggregation'] and j['nature_risk']==job['nature_risk'],'risk curve subproblem');r=verify(j);R.append(r['bounds']);count+=r['certificates'];exact+=r['exact']
    # CVaR is decreasing in tail mass; tighten across independently verified bounds.
    levels=[[max(R[j][0] for j,b in enumerate(alphas) if b>=a),min(R[j][1] for j,b in enumerate(alphas) if b<=a)] for a in alphas];need(all(l<=u for l,u in levels),'risk curve ordering');return dict(alphas=alphas,levels=levels,certificates=count,exact=exact)

def verify(job):
    f={'joint_trajectory_cvar':finite_summary,'joint_trajectory_discounted_cvar':discounted_summary,'joint_trajectory_average_cvar':average_summary,'joint_trajectory_cvar_profile':profile_summary}[job['kind']];r=f(job);need(canonical(r)==canonical(job['summary']),'joint CVaR summary mismatch');return r
