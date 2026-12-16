"""Finite causal policy-regret laws and exact certificates (standard library).
The adversarial row is a complete deterministic causal rule, fixed before
private learner randomization. All counterfactuals replay that same rule.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, islice, combinations
from bisect import bisect_right
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .endogenous_contract import Game, prepare, actions, allowed_modes, thaw

Z=Q(0); ONE=Q(1)
REFERENCES=('expected_oracle','independent_oracle','independent_worst_optimal')
OBJECTIVES=('tail','excess','mean')


def spec(models,horizon,timing='pre',state_information=False,max_switches=None,
         variation=None,discount=1,action_costs=None,budget=None,
         reference='expected_oracle',max_adversaries=1024):
    need(reference in REFERENCES,'probabilistic oracle reference')
    need(type(max_adversaries)is int and 1<=max_adversaries<=4096,'adversary scan limit 1..4096')
    s=prepare(models,horizon,timing,state_information,'policy_regret',max_switches,variation,discount,action_costs,budget)
    s.pop('objective')
    return s|dict(reference=reference,max_adversaries=max_adversaries)


def mutable(t):
    return [mutable(x) for x in t] if isinstance(t,tuple) else t


class CausalTailGame(Game):
    def __init__(self,s):
        self.reference=s['reference'];self.requested=s['max_adversaries']
        super().__init__({k:v for k,v in s.items() if k not in ('reference','max_adversaries')}|{'objective':'policy_regret'})
        # Conservative forward traversal and row-law cross-product work caps.
        # Complete coverage is certified only when the bounded generator exhausts.
        step=max(1,self.n*self.O)
        unit=len(self.P)*self.n*sum(step**t for t in range(self.s['horizon']))
        need(unit<=2_000_000,'single causal law vector work limit')
        self.limit=min(self.requested,max(1,2_000_000//unit))
        self.floor=self.cap*min(c for m in self.ms for a in m['losses'] for c in a)
        self.ceiling=self.cap*max(c for m in self.ms for a in m['losses'] for c in a)
        self.span=self.ceiling-self.floor
        self.rows=[];self.descriptors=[];self.trees=[];self.complete=False
        self._matrices={}
        self.build_rows()

    def next_support(self,support,j,a,o):
        return tuple(y for y in range(self.n) if any(self.ms[j]['rows'][a*self.n+x][o*self.n+y]>0 for x in support))

    def effective_trees(self):
        """One representative per choice on reachable nature information nodes.
        Unreachable means zero probability under EVERY feasible pure learner plan.
        Full legal completions are retained. Capped Cartesian products preserve
        their deterministic prefix and distinguish exhaustion from interruption.
        """
        if self.paths is not None:
            return self.paths[:self.limit+1]
        s=self.s;cap=self.limit+1
        def take(it):return tuple(islice(it,cap))
        @lru_cache(None)
        def rec(h,b,last,S,V,support):
            if not h:return (None,)
            acts=actions(s,h,b);modes=allowed_modes(s,self.D,last,S,V)
            def group(supp):
                options=modes if supp else modes[:1]
                def branch(a,j,ss,vv):
                    return take(product(*(rec(h-1,b-self.costs[a],j,ss,vv,self.next_support(supp,j,a,o)) for o in range(self.O))))
                def slots(vals):
                    row=[None]*self.A
                    for a,v in zip(acts,vals):row[a]=v
                    return tuple(row)
                if s['timing']=='pre':
                    def generate():
                        for j,ss,vv in options:
                            for cs in product(*(branch(a,j,ss,vv) for a in acts)):
                                yield (j,slots(cs))
                    return take(generate())
                def choices(a):
                    return take((j,cs) for j,ss,vv in options for cs in branch(a,j,ss,vv))
                return take(slots(cs) for cs in product(*(choices(a) for a in acts)))
            groups=[(x,) if x in support else () for x in range(self.n)] if s['state_information'] else [support]
            return take(product(*(group(v) for v in groups)))
        return [mutable(t) for t in rec(s['horizon'],s['budget'],None,s['max_switches'],s['variation'],tuple(x for x,p in enumerate(self.I) if p))]

    def law_vector(self,tree):
        """Independent forward evaluation. Every plan sees only its observation
        history; nature may see states but not the plan or hidden cumulative loss.
        """
        self.validate(tree);s=self.s;n=self.n;H=s['horizon']
        def eval_plan(p):
            out=defaultdict(Q)
            def visit(t,x,z,adv,mass,depth):
                if t is None:out[z]+=mass;return
                a,children=t
                if self.paths is not None:j=tree[depth];kids=[None]*self.O
                else:
                    group=adv[x if s['state_information'] else 0]
                    if s['timing']=='pre':j=group[0];kids=group[1][a]
                    else:j,kids=group[a]
                m=self.ms[j];zz=z+self.beta**depth*m['losses'][a][x]
                if depth==H-1:out[zz]+=mass;return
                for o,c in enumerate(children):
                    for y,q in enumerate(m['rows'][a*n+x][o*n:(o+1)*n]):
                        if q:visit(c,y,zz,kids[o],mass*q,depth+1)
            for x,p0 in enumerate(self.I):
                if p0:visit(p,x,Z,tree,p0,0)
            need(sum(out.values())==1 and len(out)<=4096,'causal loss law normalization/support')
            return tuple(sorted(out.items()))
        return tuple(eval_plan(p) for p in self.P)

    def build_rows(self):
        trees=self.effective_trees();self.complete=len(trees)<=self.limit
        self.trees=trees[:self.limit];seen=set();work=0
        for i,t in enumerate(self.trees):
            laws=self.law_vector(t);means=[sum(z*p for z,p in law) for law in laws];c=min(means)
            optimal=[j for j,m in enumerate(means) if m==c]
            refs=[None] if self.reference=='expected_oracle' else optimal[:1] if self.reference=='independent_oracle' else optimal
            seen_ref=set()
            for j in refs:
                ref=((c,ONE),) if j is None else laws[j]
                if ref in seen_ref:continue
                seen_ref.add(ref);out=[]
                for law in laws:
                    d=defaultdict(Q);work+=len(law)*len(ref)
                    need(work<=3_000_000,'counterfactual law convolution work limit')
                    for z,p in law:
                        for v,q in ref:d[z-v]+=p*q
                    need(len(d)<=4096,'regret law support limit')
                    out.append(tuple(sorted(d.items())))
                row=tuple(out)
                if row not in seen:
                    seen.add(row);self.rows.append(row);self.descriptors.append((i,j,c))
                    need(len(self.rows)*len(self.P)<=500_000,'causal law row matrix limit')
        need(bool(self.rows),'empty causal law bank')

    def points(self):
        pts=sorted({z for row in self.rows for law in row for z,p in law})
        need(len(pts)<=4096,'causal quantile support limit');return pts

    @staticmethod
    def payoff(law,u,objective):
        if objective=='mean':return sum((p*z for z,p in law),Z)
        if objective=='tail':return sum((p for z,p in law if z>u),Z)
        return sum((p*max(Z,z-u) for z,p in law),Z)

    def matrix(self,u,objective):
        need(objective in OBJECTIVES,'probabilistic objective');u=rat(u);k=(u,objective)
        if k not in self._matrices:
            self._matrices[k]=[tuple(self.payoff(law,u,objective) for law in row) for row in self.rows]
        return self._matrices[k]

    def loss_envelope(self,w,u,objective):
        """Exact upper relaxation: every oracle loss and expected oracle cost is
        at least floor. Replace it by floor, then maximize actual loss payoff
        over the full causal class. Same information partitions as original.
        If the exact recursion exceeds a fixed work limit, return range bound.
        """
        def f(z):return int(z-self.floor>u) if objective=='tail' else max(Z,z-self.floor-u) if objective=='excess' else z-self.floor
        cap=f(self.ceiling)
        if cap==0:return Z,'range'
        if self.paths is not None:
            # All oblivious paths were validated by the inherited path contract.
            # A deterministic work budget applies also to the relaxation.
            unit=len(self.P)*self.n*sum((self.n*self.O)**t for t in range(self.s['horizon']))
            if unit*len(self.paths)>2_000_000:return cap,'range'
            return max(sum(p*sum(q*f(z) for z,q in law) for p,law in zip(w,self.law_vector(t)) if p) for t in self.paths),'loss_envelope'
        s=self.s;work=0
        class WorkLimit(Exception):pass
        def tick(k=1):
            nonlocal work
            work+=k
            if work>1_000_000:raise WorkLimit
        start={(p,x,Z):w[i]*v for i,p in enumerate(self.P) if w[i] for x,v in enumerate(self.I) if v}
        def rec(h,b,last,S,V,data):
            tick(1+len(data))
            if not data:return Z
            if not h:return sum(m*f(z) for (p,x,z),m in data.items())
            acts=actions(s,h,b);modes=allowed_modes(s,self.D,last,S,V);depth=s['horizon']-h
            def group(d):
                if not d:return Z
                by={a:{k:v for k,v in d.items() if k[0][0]==a} for a in acts}
                def branch(a,j,ss,vv):
                    if not by[a]:return Z
                    m=self.ms[j];nexts=[defaultdict(Q) for _ in range(self.O)]
                    for (p,x,z),mass in by[a].items():
                        zz=z+self.beta**depth*m['losses'][a][x]
                        if h==1:nexts[0][None,0,zz]+=mass;continue
                        tick(self.n*self.O)
                        for o in range(self.O):
                            for y,q in enumerate(m['rows'][a*self.n+x][o*self.n:(o+1)*self.n]):
                                if q:nexts[o][p[1][o],y,zz]+=mass*q
                    return sum(rec(h-1,b-self.costs[a],j,ss,vv,v) for v in nexts)
                if s['timing']=='pre':return max(sum(branch(a,j,ss,vv) for a in acts) for j,ss,vv in modes)
                return sum(max(branch(a,j,ss,vv) for j,ss,vv in modes) for a in acts)
            if s['state_information']:return sum(group({k:v for k,v in data.items() if k[1]==x}) for x in range(self.n))
            return group(data)
        try:return rec(s['horizon'],s['budget'],None,s['max_switches'],s['variation'],start),'loss_envelope'
        except WorkLimit:return cap,'range'

    def certificate(self,c,u,objective):
        u=rat(u);M=self.matrix(u,objective);w=simplex(c['learner_weights'],len(self.P));idx=c['rows']
        need(isinstance(idx,list) and bool(idx) and len(idx)==len(set(idx)) and all(type(i)is int and 0<=i<len(M) for i in idx),'dual row indices')
        lam=simplex(c['adversary_weights'],len(idx))
        D=min(sum(a*M[i][j] for i,a in zip(idx,lam)) for j in range(len(self.P)))
        vals=[sum(a*v for a,v in zip(w,row)) for row in M];i=max(range(len(M)),key=lambda j:vals[j]);scanned=vals[i]
        U,method=(scanned,'complete_enumeration') if self.complete else self.loss_envelope(w,u,objective)
        need(0<=D<=scanned<=U,'causal tail certificate bounds')
        k,j,base=self.descriptors[i]
        law=defaultdict(Q)
        for a,l in zip(w,self.rows[i]):
            if a:
                for z,p in l:law[z]+=a*p
        need(self.payoff(law.items(),u,objective)==scanned,'mixture law consistency')
        return dict(bounds=[D,U],scanned_upper=scanned,upper_method=method,
                    complete=self.complete,strategies_scanned=len(self.trees),scan_limit=self.limit,
                    distinct_law_rows=len(self.rows),learner_plans=len(self.P),
                    worst_scanned_adversary=self.trees[k],worst_scanned_oracle_plan=j,
                    worst_scanned_oracle_cost=base,worst_scanned_regret_law=sorted(law.items()),
                    objective=objective,reference=self.reference,certificates=1,exact=int(D==U))


def verify_tail(job):
    s=spec(**job['model']);g=CausalTailGame(s);r=g.certificate(job['certificate'],job['threshold'],job['objective'])
    need(canonical(r)==canonical(job['summary']),'endogenous tail summary');return r


def quantile_summary(job,g=None):
    s=spec(**job['model']);g=CausalTailGame(s) if g is None else g
    a=rat(job['alpha']);need(0<=a<1,'quantile failure probability');pts=g.points();need(job['points']==len(pts),'quantile support count')
    lo=pts[0];hi=pts[-1] if g.complete else g.span;seen=set();checks=[];exact=0
    need(isinstance(job['checks'],list) and len(job['checks'])<=128,'quantile checks')
    for q in job['checks']:
        j=q['index'];need(type(j)is int and 0<=j<len(pts) and j not in seen,'quantile index');seen.add(j)
        r=g.certificate(q['certificate'],pts[j],'tail');D,U=r['bounds'];exact+=r['exact']
        if D>a:
            need(j+1<len(pts),'impossible restricted quantile exclusion');lo=max(lo,pts[j+1])
        if U<=a:hi=min(hi,pts[j])
        checks.append(dict(index=j,threshold=pts[j],bounds=[D,U]))
    need(lo<=hi,'quantile interval')
    return dict(bounds=[lo,hi],alpha=a,complete=g.complete,strategies_scanned=len(g.trees),distinct_law_rows=len(g.rows),learner_plans=len(g.P),checks=checks,certificates=len(checks)+1,exact=exact+int(lo==hi))


def profile_summary(job):
    s=spec(**job['model']);n=len(s['models']);need(n<=4,'causal tail profile up to four regimes')
    keys=[','.join(map(str,J)) for k in range(1,n+1) for J in combinations(range(n),k)];need(set(job['subproblems'])==set(keys),'profile coverage')
    out={}
    for k in keys:
        sub=job['subproblems'][k];ss=s|{'models':[s['models'][int(i)] for i in k.split(',')]}
        need(sub['kind']=='endogenous_tail_regret' and canonical(spec(**sub['model']))==canonical(ss) and rat(sub['threshold'])==rat(job['threshold']) and sub['objective']==job['objective'],'profile alignment')
        out[k]=verify_tail(sub)
    levels=[[max(r['bounds'][j] for k,r in out.items() if len(k.split(','))<=i) for j in (0,1)] for i in range(1,n+1)]
    # Superset monotonicity only when the comparator class stays fixed (it does).
    # Every restricted causal rule embeds in the larger regime class.
    levels=[[max(levels[j][0] for j in range(i+1)),min(levels[j][1] for j in range(i,n))] for i in range(n)]
    need(all(d<=u for d,u in levels),'cardinal interval')
    return dict(bounds=levels[-1],levels=levels,subsets={k:r['bounds'] for k,r in out.items()},certificates=sum(r['certificates'] for r in out.values()),exact=sum(r['exact'] for r in out.values()))


def lockin_summary(horizon,actions=2,discount=1,timing='post',threshold=0,alpha='1/20'):
    need(type(horizon)is int and 1<=horizon<=10000 and type(actions)is int and 2<=actions<=1000,'lock-in size')
    b=rat(discount);u=rat(threshold);a=rat(alpha);need(0<b<=1 and 0<a<1 and timing in ('oblivious','pre','post'),'lock-in settings')
    cap=Q(horizon) if b==1 else (1-b**horizon)/(1-b);q=Q(actions-1,actions) if timing=='post' else Z
    law=[(Z,1-q),(cap,q)] if q else [(Z,ONE)]
    v=CausalTailGame.payoff(law,u,'tail');ex=CausalTailGame.payoff(law,u,'excess');mean=q*cap
    quant=cap if q>a else Z;cvar=cap*min(ONE,q/a)
    return dict(bounds=[v,v],quantile_bounds=[quant,quant],excess_bounds=[ex,ex],mean_bounds=[mean,mean],cvar_bounds=[cvar,cvar],worst_law=law,uniform_first_action=[Q(1,actions)]*actions,certificates=1,exact=1)


def verify(job):
    kind=job['kind']
    if kind=='endogenous_tail_regret':return verify_tail(job)
    if kind=='endogenous_quantile_regret':r=quantile_summary(job)
    elif kind=='endogenous_tail_profile':r=profile_summary(job)
    elif kind=='endogenous_tail_lockin':r=lockin_summary(**job['model'])
    elif kind in ('endogenous_discounted_quantile','endogenous_discounted_tail'):r=discounted_summary(job)
    else:raise ValueError('unknown endogenous probabilistic regret job')
    need(canonical(r)==canonical(job['summary']),'endogenous probabilistic summary');return r


def discounted_summary(job):
    """Infinite discounted, expected-oracle only. Fixed global nature budgets,
    free learner actions; every finite rule extends by holding its last mode."""
    kind=job['kind'];inner=job['finite_job'] if kind=='endogenous_discounted_quantile' else job['lower_job']
    s=spec(**inner['model']);b=s['discount'];need(b<1 and not any(s['action_costs']) and s['reference']=='expected_oracle','discounted causal extension contract')
    tail=b**s['horizon']/(1-b);cap=ONE/(1-b)
    if kind=='endogenous_discounted_quantile':
        need(inner['kind']=='endogenous_quantile_regret','quantile prefix');r=verify(inner);D,U=r['bounds'];bounds=[max(-cap,D-tail),min(cap,U+tail)]
        return dict(bounds=bounds,normalized_bounds=[(1-b)*x for x in bounds],finite_bounds=r['bounds'],tail=tail,certificates=r['certificates']+1,exact=r['exact']+int(bounds[0]==bounds[1]))
    other=job['upper_job'];u=rat(job['threshold']);need(inner['kind']==other['kind']=='endogenous_tail_regret' and inner['objective']==other['objective']=='tail' and canonical(spec(**other['model']))==canonical(s),'tail prefix alignment')
    need(rat(inner['threshold'])==u+tail and rat(other['threshold'])==u-tail,'tail shift')
    l,r=verify(inner),verify(other);bounds=[l['bounds'][0],r['bounds'][1]];need(bounds[0]<=bounds[1],'discounted tail bounds')
    return dict(bounds=bounds,tail=tail,lower_prefix_bounds=l['bounds'],upper_prefix_bounds=r['bounds'],certificates=l['certificates']+r['certificates']+1,exact=l['exact']+r['exact']+int(bounds[0]==bounds[1]))
