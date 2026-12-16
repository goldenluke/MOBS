"""Exact finite causal adversary contracts. No numerical solver dependencies.
Nature has perfect recall of its own choices and public histories; optionally
of physical states. It never sees the private initial draw of a learner plan.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
from .protocol import need, canonical
from .adaptive_contract import rat
from .nonstationary_contract import regimes, metric
from .regret_contract import simplex

Z=Q(0); ONE=Q(1)

def prepare(models,horizon,timing='pre',state_information=False,objective='risk',
            max_switches=None,variation=None,discount=1,action_costs=None,budget=None):
    ms=regimes(models); n=ms[0]['n_states']; A=len(ms[0]['actions']); O=len(ms[0]['observations']); m=len(ms)
    need(1<=m<=8 and n<=4 and A<=4 and O<=4,'endogenous dimensions')
    need(all(x['initial']==ms[0]['initial'] for x in ms),'common initial distribution required')
    need(type(horizon)is int and 1<=horizon<=6,'horizon 1..6')
    need(timing in ('oblivious','pre','post') and type(state_information)is bool and (timing!='oblivious' or not state_information),'nature timing / information')
    need(objective in ('risk','policy_regret'),'objective')
    S=horizon-1 if max_switches is None else max_switches
    V=Q(horizon-1) if variation is None else rat(variation)
    need(type(S)is int and 0<=S<horizon and 0<=V<=horizon-1,'nature budgets')
    beta=rat(discount);need(0<beta<=1,'discount')
    costs=[Z]*A if action_costs is None else list(map(rat,action_costs))
    need(len(costs)==A and min(costs)>=0,'action costs')
    B=horizon*max(costs) if budget is None else rat(budget)
    need(B>=horizon*min(costs),'infeasible learner path budget')
    # Conservative bound on one full adversary best response. Includes zero-probability branches.
    branching=A*O*(n if state_information else 1)*m
    need(timing=='oblivious' or sum(branching**t for t in range(horizon+1))<=300000,'adversary recursion size limit')
    return dict(models=ms,horizon=horizon,timing=timing,state_information=state_information,objective=objective,max_switches=S,variation=V,discount=beta,action_costs=costs,budget=B)

def freeze(t):
    if t is None:return None
    return (t[0],tuple(freeze(c) for c in t[1]))

def thaw(t):
    return None if t is None else [t[0],[thaw(c) for c in t[1]]]

def actions(s,h,b):return [a for a,c in enumerate(s['action_costs']) if c+(h-1)*min(s['action_costs'])<=b]

def plans(s):
    O=len(s['models'][0]['observations']); costs=s['action_costs']; limit=256 if s['objective']=='policy_regret' else 2048
    @lru_cache(None)
    def build(h,b):
        if not h:return (None,)
        out=[]
        for a in actions(s,h,b):
            c=build(h-1,b-costs[a]);need(len(out)+len(c)**O<=limit,'learner pure-plan count limit (no truncation)')
            out.extend((a,cs) for cs in product(c,repeat=O))
        return tuple(out)
    return build(s['horizon'],s['budget'])

def distances(s):return [[metric(a,b) for b in s['models']] for a in s['models']]

def allowed_modes(s,D,last,S,V):
    return [(j,S-int(last is not None and last!=j),V-(D[last][j] if last is not None else Z)) for j in range(len(D)) if last is None or (int(last!=j)<=S and D[last][j]<=V)]

def paths(s,D):
    out=[]
    def visit(p,S,V):
        if len(p)==s['horizon']:
            out.append(p);need(len(out)<=4096,'oblivious path count limit');return
        for j,ss,vv in allowed_modes(s,D,p[-1] if p else None,S,V):visit(p+[j],ss,vv)
    visit([],s['max_switches'],s['variation']);return out

class Game:
    def __init__(self,s):
        self.s=s;self.ms=s['models'];self.n=self.ms[0]['n_states'];self.A=len(self.ms[0]['actions']);self.O=len(self.ms[0]['observations']);self.D=distances(s);self.P=plans(s)
        self.paths=paths(s,self.D) if s['timing']=='oblivious' else None
        self.costs=s['action_costs'];self.beta=s['discount'];self.I=self.ms[0]['initial'];self.cap=sum(self.beta**t for t in range(s['horizon']))
        self._cache={}
    def step(self,data,j,a,o):
        m=self.ms[j];n=self.n;out={}
        for t,v in data.items():
            w=tuple(sum(v[x]*m['rows'][a*n+x][o*n+y] for x in range(n)) for y in range(n))
            if any(w):
                c=t[1][o];old=out.get(c,(Z,)*n);out[c]=tuple(x+y for x,y in zip(old,w))
        return out
    def immediate(self,data,j,a):return sum((x*y for v in data.values() for x,y in zip(v,self.ms[j]['losses'][a])),Z)
    def start(self,weights):return {t:tuple(w*x for x in self.I) for t,w in zip(self.P,weights) if w}
    def split(self,data,x):return {t:tuple(v[y] if y==x else Z for y in range(self.n)) for t,v in data.items() if v[x]}
    def optimize(self,weights):
        """Maximize a signed linear combination of policy costs. No probability
        interpretation for negative masses; linearity suffices. Full causal tree
        returned, including histories with zero signed mass."""
        s=self.s;data=self.start(weights)
        if self.paths is not None:
            best=None
            for p in self.paths:
                val=sum(w*v for w,v in zip(weights,self.cost_vector(p)))
                if best is None or val>best[0]:best=(val,p)
            return best
        def rec(h,b,last,S,V,data):
            if not h:return Z,None
            acts=actions(s,h,b); modes=allowed_modes(s,self.D,last,S,V)
            def group(data):
                by={a:{t:v for t,v in data.items() if t[0]==a} for a in acts}
                def branch(a,j,ss,vv):
                    z=self.immediate(by[a],j,a);children=[]
                    for o in range(self.O):
                        v,t=rec(h-1,b-self.costs[a],j,ss,vv,self.step(by[a],j,a,o));z+=self.beta*v;children.append(t)
                    return z,children
                options=modes if data else modes[:1]
                if s['timing']=='pre':
                    best=None
                    for j,ss,vv in options:
                        z=Z;children=[None]*self.A
                        for a in acts:
                            v,t=branch(a,j,ss,vv);z+=v;children[a]=t
                        if best is None or z>best[0]:best=(z,[j,children])
                    return best
                z=Z;children=[None]*self.A
                for a in acts:
                    best=None
                    for j,ss,vv in (options if by[a] else modes[:1]):
                        v,t=branch(a,j,ss,vv)
                        if best is None or v>best[0]:best=(v,[j,t])
                    z+=best[0];children[a]=best[1]
                return z,children
            z=Z;tree=[]
            for d in ([self.split(data,x) for x in range(self.n)] if s['state_information'] else [data]):
                v,t=group(d);z+=v;tree.append(t)
            return z,tree
        return rec(s['horizon'],s['budget'],None,s['max_switches'],s['variation'],data)
    def validate(self,tree):
        s=self.s
        if self.paths is not None:
            need(isinstance(tree,list) and all(type(j)is int for j in tree) and tree in self.paths,'invalid oblivious trajectory');return
        def rec(h,b,last,S,V,t):
            if not h:need(t is None,'terminal nature tree');return
            acts=actions(s,h,b);modes={j:(ss,vv) for j,ss,vv in allowed_modes(s,self.D,last,S,V)}
            need(isinstance(t,list) and len(t)==(self.n if s['state_information'] else 1),'nature information partition')
            def children(j,a,cs):
                need(type(j)is int and j in modes,'nature mode/budget');need(isinstance(cs,list) and len(cs)==self.O,'nature observation branches')
                ss,vv=modes[j]
                for c in cs:rec(h-1,b-self.costs[a],j,ss,vv,c)
            for group in t:
                if s['timing']=='pre':
                    need(isinstance(group,list) and len(group)==2,'pre-action nature node');j,ar=group
                    need(type(j)is int and j in modes,'nature mode/budget')
                else:ar=group
                need(isinstance(ar,list) and len(ar)==self.A,'nature action branches')
                for a,cs in enumerate(ar):
                    if a not in acts:need(cs is None,'infeasible learner action branch');continue
                    if s['timing']=='post':need(isinstance(cs,list) and len(cs)==2,'post-action nature node');j,cs=cs
                    children(j,a,cs)
        rec(s['horizon'],s['budget'],None,s['max_switches'],s['variation'],tree)
    def cost_vector(self,tree):
        """Independent forward evaluation of every deterministic learner plan.
        Validate full adversary strategy, including counterfactual histories."""
        k=canonical(tree)
        if k in self._cache:return self._cache[k]
        self.validate(tree);s=self.s;n=self.n
        def evaluate(p):
            def visit(t,v,adv,depth):
                if t is None:return Z
                a,cs=t;z=Z
                for x,mass in enumerate(v):
                    if not mass:continue
                    if self.paths is not None:j=tree[depth];kids=[None]*self.O
                    else:
                        group=adv[x if s['state_information'] else 0]
                        if s['timing']=='pre':j=group[0];kids=group[1][a]
                        else:j,kids=group[a]
                    model=self.ms[j];z+=mass*model['losses'][a][x]
                    for o,c in enumerate(cs):
                        vv=tuple(mass*q for q in model['rows'][a*n+x][o*n:(o+1)*n])
                        if any(vv):z+=self.beta*visit(c,vv,kids[o],depth+1)
                return z
            return visit(p,self.I,tree,0)
        result=[evaluate(p) for p in self.P];need(all(0<=x<=self.cap for x in result),'invalid cost vector')
        self._cache[k]=result;return result
    def payoff(self,tree):
        v=self.cost_vector(tree);base=min(v) if self.s['objective']=='policy_regret' else Z
        return [x-base for x in v]
    def best_response(self,weights):
        if self.s['objective']=='risk':return self.optimize(weights)
        # sup_sigma (J(w,sigma) - min_p J(p,sigma)) = max_p sup_sigma signed cost.
        best=None
        for j in range(len(self.P)):
            v=weights[:];v[j]-=1;val,tree=self.optimize(v)
            if best is None or val>best[0]:best=(val,tree)
        return best

def certificate(s,c):
    g=Game(s);w=simplex(c['learner_weights'],len(g.P));trees=c['adversaries'];need(isinstance(trees,list) and 1<=len(trees)<=128,'adversarial witness count')
    lam=simplex(c['adversary_weights'],len(trees));rows=[g.payoff(t) for t in trees]
    D=min(sum(p*r[j] for p,r in zip(lam,rows)) for j in range(len(g.P)))
    U,t=g.best_response(w)
    # Evaluate the maximizing witness by an independent forward calculation.
    need(U==sum(p*v for p,v in zip(w,g.payoff(t))),'adversary oracle mismatch')
    need(0<=D<=U<=g.cap,'endogenous certificate bounds')
    return dict(bounds=[D,U],learner_plans=len(g.P),adversary_witnesses=len(trees),worst_adversary=t,objective=s['objective'],timing=s['timing'],state_information=s['state_information'],certificates=1,exact=int(D==U))

def verify_game(job):
    s=prepare(**job['model']);r=certificate(s,job['certificate']);need(canonical(r)==canonical(job['summary']),'endogenous summary');return r

def profile_summary(job):
    s=prepare(**job['model']);n=len(s['models']);need(n<=4,'profile mode count');keys=[','.join(map(str,J)) for k in range(1,n+1) for J in combinations(range(n),k)]
    need(set(job['subproblems'])==set(keys),'mode subset coverage');R={}
    for k in keys:
        sub=job['subproblems'][k];ss=s|{'models':[s['models'][int(j)] for j in k.split(',')]}
        need(sub['kind']=='endogenous_game' and canonical(prepare(**sub['model']))==canonical(ss),'profile subset alignment');R[k]=verify_game(sub)
    levels=[[max(r['bounds'][j] for k,r in R.items() if len(k.split(','))<=i) for j in (0,1)] for i in range(1,n+1)]
    # Monotonicity gives a global lower bound from every subset.
    return dict(bounds=levels[-1],levels=levels,subsets=R,certificates=sum(r['certificates'] for r in R.values()),exact=sum(r['exact'] for r in R.values()))

def lockin_summary(horizon,actions,discount=1,timing='post'):
    """Class: 2 modes with losses identically 0 and 1, no switches; initial
    action selects a branch of the causal response. No other effects."""
    need(type(horizon)is int and 1<=horizon<=10000 and type(actions)is int and 2<=actions<=1000,'lock-in dimensions')
    beta=rat(discount);need(0<beta<=1 and timing in ('oblivious','pre','post'),'lock-in settings')
    cap=Q(horizon) if beta==1 else (1-beta**horizon)/(1-beta)
    value=cap*Q(actions-1,actions) if timing=='post' else Z
    return dict(bounds=[value,value],uniform_first_action=[Q(1,actions)]*actions,max_loss=cap,certificates=1,exact=1)

def verify_endogenous(job):
    if job['kind']=='endogenous_game':return verify_game(job)
    if job['kind']=='endogenous_profile':r=profile_summary(job)
    elif job['kind']=='endogenous_lockin':r=lockin_summary(**job['model'])
    else:raise ValueError('unknown endogenous job')
    need(canonical(r)==canonical(job['summary']),'endogenous summary');return r
