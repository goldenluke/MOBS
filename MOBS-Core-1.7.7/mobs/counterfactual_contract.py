"""Exact finite counterfactual transports. Only standard library.
Pairwise rectangular couplings, not a jointly coherent unknown SCM.
"""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from .adaptive_contract import rat
from .protocol import need,canonical
from .regret_contract import simplex
from .endogenous_contract import Game,prepare
from .endogenous_tail_contract import CausalTailGame

Z=Q(0); ONE=Q(1)
MODES=('terminal','causal','shared_uniform','independent')
OBJECTIVES=('tail','excess','mean')
KINDS=('counterfactual_transport','counterfactual_process','counterfactual_regret','counterfactual_quantile','counterfactual_profile','counterfactual_cvar_transport')

def prob(p):
    need(isinstance(p,(tuple,list)) and 1<=len(p)<=64,'probability dimension')
    return tuple(simplex(p,len(p)))

def payoff(z,u,objective):
    if objective=='tail':return Q(int(z>u))
    if objective=='excess':return max(Z,z-u)
    need(objective=='mean','counterfactual objective');return z

def transport_check(p,q,c,plan,dual,sense):
    """Verify a rational transport primal and dual (no optimizer)."""
    n,m=len(p),len(q);sgn=1 if sense=='min' else -1
    need(sense in ('min','max'),'transport sense')
    need(len(plan)==n and all(len(r)==m for r in plan),'transport shape')
    f=[[rat(v) for v in r] for r in plan];a,b=map(lambda r:list(map(rat,r)),dual)
    need(len(a)==n and len(b)==m,'dual shape')
    need(all(v>=0 for r in f for v in r) and all(sum(r)==p[i] for i,r in enumerate(f)) and all(sum(f[i][j] for i in range(n))==q[j] for j in range(m)),'transport marginals')
    need(all(a[i]+b[j]<=sgn*c[i][j] for i in range(n) for j in range(m)),'transport dual infeasible')
    v=sum(f[i][j]*c[i][j] for i in range(n) for j in range(m));d=sum(x*y for x,y in zip(p,a))+sum(x*y for x,y in zip(q,b))
    need(sgn*v==d,'transport duality gap');return v

def transport(p,q,c,sense='max'):
    """Successive shortest augmenting paths with rational residual costs.
    Dual potentials reconstructed on the final residual graph and checked.
    """
    n,m=len(p),len(q);need(n*m<=4096,'transport cells');sgn=1 if sense=='min' else -1
    cost=[[sgn*v for v in r] for r in c];f=[[Z]*m for _ in p];r=list(p);s=list(q);N=n+m;steps=0
    def edges():
        for i in range(n):
            for j in range(m):
                yield i,n+j,cost[i][j],i,j,1
                if f[i][j]:yield n+j,i,-cost[i][j],i,j,-1
    while any(r):
        steps+=1;need(steps<=4096,'transport augmentation limit')
        E=list(edges());d=[Z if r[i]>0 else None for i in range(n)]+[None]*m;prev=[None]*N
        for _ in range(N-1):
            changed=False
            for e in E:
                a,b,v,*_=e
                if d[a] is not None and (d[b] is None or d[a]+v<d[b]):d[b]=d[a]+v;prev[b]=e;changed=True
            if not changed:break
        j=min((j for j in range(m) if s[j]),key=lambda j:d[n+j]);v=n+j;path=[];visited=set()
        while prev[v] is not None:
            need(v not in visited,'residual path cycle');visited.add(v);e=prev[v];path.append(e);v=e[0]
        need(v<n and r[v]>0,'residual supply');a=min([r[v],s[j]]+[f[i][k] for _,_,_,i,k,sg in path if sg<0]);need(a>0,'augmentation')
        for _,_,_,i,k,sg in path:f[i][k]+=sg*a
        r[v]-=a;s[j]-=a
    d=[Z]*N;E=list(edges())
    for _ in range(N-1):
        changed=False
        for a,b,v,*_ in E:
            if d[a]+v<d[b]:d[b]=d[a]+v;changed=True
        if not changed:break
    dual=[[-d[i] for i in range(n)],[d[n+j] for j in range(m)]]
    v=transport_check(p,q,c,f,dual,sense)
    return dict(value=v,plan=f,dual=dual)

def fixed_joint(p,q,mode):
    if mode=='independent':return [[a*b for b in q] for a in p]
    need(mode=='shared_uniform','fixed coupling mode');out=[];a=Z
    for x in p:
        b=Z;row=[]
        for y in q:row.append(max(Z,min(a+x,b+y)-max(a,b)));b+=y
        out.append(row);a+=x
    return out

def law_data(law):
    need(isinstance(law,(list,tuple)) and 1<=len(law)<=64,'loss law size');d=defaultdict(Q)
    for z,p in law:
        z,p=rat(z),rat(p);need(p>=0,'negative mass');d[z]+=p
    need(sum(d.values())==1,'law normalization');return tuple(sorted((z,p) for z,p in d.items() if p))

def law_problem(left,right,threshold=0,objective='tail'):
    l,r=law_data(left),law_data(right);u=rat(threshold);need(objective in OBJECTIVES,'objective')
    p,q=tuple(v for _,v in l),tuple(v for _,v in r);c=[[payoff(x-y,u,objective) for y,_ in r] for x,_ in l]
    return l,r,p,q,c

def tail_cuts(l,r,u):
    # Ordered bipartite max-flow cuts for the strict exceedance relation.
    low=max([Z]+[sum(p for v,p in l if v>=x)-sum(q for y,q in r if y>=x-u) for x,_ in l])
    high=1-max([Z]+[sum(p for v,p in l if v<=x)-sum(q for y,q in r if y<x-u) for x,_ in l])
    return [low,high]

def transport_summary(job):
    l,r,p,q,c=law_problem(**job['model']);cert=job['certificate'];vs=[]
    for sense in ('min','max'):
        t=cert[sense];v=transport_check(p,q,c,t['plan'],t['dual'],sense);need(rat(t['value'])==v,'transport value');vs.append(v)
    fixed={k:sum(f*c[i][j] for i,row in enumerate(fixed_joint(p,q,k)) for j,f in enumerate(row)) for k in ('independent','shared_uniform')}
    need(vs[0]<=min(fixed.values())<=max(fixed.values())<=vs[1],'coupling hierarchy')
    if job['model']['objective']=='tail':need(vs==tail_cuts(l,r,rat(job['model']['threshold'])),'ordered cut bound mismatch')
    return dict(bounds=vs,independent=fixed['independent'],comonotone=fixed['shared_uniform'],mean_difference=sum(z*p for z,p in l)-sum(z*p for z,p in r),certificates=2,exact=2)

# A reward tree is (immediate rational loss, tuple of (probability, child)).
# Zero entries may be omitted without changing inverse-CDF intervals.
@lru_cache(maxsize=32768)
def tree_law(t):
    c,k=t
    if not k:return ((c,ONE),)
    out=defaultdict(Q)
    for p,v in k:
        for z,q in tree_law(v):out[z+c]+=p*q
    need(len(out)<=64,'counterfactual terminal support limit');return tuple(sorted(out.items()))

class PairEvaluator:
    def __init__(self,threshold=0,objective='tail',max_cells=500000):
        self.u=rat(threshold);need(objective in OBJECTIVES,'objective');self.objective=objective;self.work=0;self.max_cells=max_cells;self.memo={};self.calls=0
    def f(self,z):return payoff(z,self.u,self.objective)
    def joint(self,p,q,c,mode,sense):
        self.work+=len(p)*len(q);need(self.work<=self.max_cells,'counterfactual transport work limit')
        if len(p)==1:return sum(q[j]*c[0][j] for j in range(len(q)))
        if len(q)==1:return sum(p[i]*c[i][0] for i in range(len(p)))
        if mode in ('terminal','causal'):return transport(p,q,c,sense)['value']
        return sum(v*c[i][j] for i,row in enumerate(fixed_joint(p,q,mode)) for j,v in enumerate(row))
    def terminal(self,l,r,z,sense):
        a,b=tree_law(l),tree_law(r);return self.joint(tuple(p for _,p in a),tuple(p for _,p in b),[[self.f(z+x-y) for y,_ in b] for x,_ in a],'terminal',sense)
    def rec(self,l,r,z,mode,sense):
        self.calls+=1;need(self.calls<=1000000,'pair recursion limit')
        k=(l,r,z,mode,sense)
        if k in self.memo:return self.memo[k]
        if mode=='terminal':v=self.terminal(l,r,z,sense)
        else:
            a,L=l;b,R=r;zz=z+a-b;need(bool(L)==bool(R),'trajectory horizons differ')
            if not L:v=self.f(zz)
            else:v=self.joint(tuple(p for p,_ in L),tuple(q for q,_ in R),[[self.rec(x,y,zz,mode,sense) for _,y in R] for _,x in L],mode,sense)
        self.memo[k]=v;return v
    def pair(self,l,r,mode,sense='max',initial='shared'):
        need(mode in MODES and sense in ('min','max') and initial in ('shared','free'),'coupling contract')
        if initial=='free':return self.rec(l,r,Z,mode,sense)
        L,R=l[1],r[1];need(l[0]==r[0]==0 and tuple(p for p,_ in L)==tuple(p for p,_ in R),'shared initial law')
        return sum(p*self.rec(x,y,Z,mode,sense) for (p,x),(_,y) in zip(L,R))

def chain(model):
    """Layered finite Markov reward process, with ordered outcomes."""
    need(set(model)=={'initial','losses','transitions'},'chain fields');I=prob(model['initial']);ls=model['losses'];ts=model['transitions'];H=len(ls)
    need(1<=H<=12 and len(ts)==H-1 and len(ls[0])==len(I),'chain horizon')
    losses=[tuple(map(rat,row)) for row in ls];need(all(1<=len(r)<=16 for r in losses),'chain states')
    layer=[(z,()) for z in losses[-1]];sizes=[1]*len(layer)
    for t in range(H-2,-1,-1):
        need(len(ts[t])==len(losses[t]),'chain rows');nxt=[];counts=[]
        for z,row in zip(losses[t],ts[t]):
            p=prob(row);need(len(p)==len(layer),'chain destinations');nxt.append((z,tuple((q,v) for q,v in zip(p,layer) if q)));counts.append(1+sum(v for q,v in zip(p,sizes) if q))
        need(sum(counts)<=100000,'expanded chain size limit');layer=nxt;sizes=counts
    return Z,tuple((p,v) for p,v in zip(I,layer) if p)

def process_summary(left,right,threshold=0,objective='tail',initial='free'):
    need(len(left['losses'])==len(right['losses']),'equal horizons');l,r=chain(left),chain(right)
    if initial=='shared':need(prob(left['initial'])==prob(right['initial']),'shared initial distribution')
    e=PairEvaluator(threshold,objective);out={}
    for mode in MODES:
        out[mode]=[e.pair(l,r,mode,s,initial) for s in ('min','max')] if mode in ('terminal','causal') else [e.pair(l,r,mode,'max',initial)]*2
    a,b=out['terminal'],out['causal'];need(a[0]<=b[0]<=b[1]<=a[1] and all(b[0]<=out[m][0]<=b[1] for m in ('shared_uniform','independent')),'process coupling hierarchy')
    return dict(couplings=out,transport_cells=e.work,certificates=6,exact=6)

class CoupledGame(Game):
    def __init__(self,s):
        self.coupling=s['coupling'];self.initial=s['initial_coupling'];self.reference=s['reference'];self.requested=s['max_adversaries']
        need(self.coupling in MODES and self.initial in ('shared','free') and self.reference in ('first_optimal','worst_optimal'),'coupled game specification')
        need(type(self.requested)is int and 1<=self.requested<=4096,'causal enumeration limit')
        core={k:v for k,v in s.items() if k not in ('coupling','initial_coupling','reference','max_adversaries')};super().__init__(core|{'objective':'policy_regret'})
        unit=len(self.P)*self.n*sum((self.n*self.O)**t for t in range(self.s['horizon']));need(unit<=300000,'counterfactual forward work limit')
        self.limit=min(self.requested,max(1,300000//unit));trees=CausalTailGame.effective_trees(self);self.complete=len(trees)<=self.limit;self.trees=trees[:self.limit]
        self.floor=self.cap*min(c for m in self.ms for a in m['losses'] for c in a);self.ceiling=self.cap*max(c for m in self.ms for a in m['losses'] for c in a);self.span=self.ceiling-self.floor
        self.bank=[];self.descriptors=[];self._matrices={};work=0
        for k,tree in enumerate(self.trees):
            self.validate(tree);means=self.cost_vector(tree);best=min(means);js=[j for j,c in enumerate(means) if c==best]
            if self.reference=='first_optimal':js=js[:1]
            roots=tuple(self.reward_tree(tree,p) for p in self.P)
            for j in js:
                work+=len(roots);need(work<=100000,'counterfactual pair count limit');self.bank.append((roots,roots[j]));self.descriptors.append((k,j,best))
        need(self.bank,'empty counterfactual game')
    # inherited reachability generator calls this helper
    next_support=CausalTailGame.next_support
    def reward_tree(self,tree,p):
        H=self.s['horizon'];s=self.s;n=self.n
        def rec(t,x,adv,depth):
            a,children=t
            if self.paths is not None:j=tree[depth];kids=[None]*self.O
            else:
                g=adv[x if s['state_information'] else 0]
                if s['timing']=='pre':j=g[0];kids=g[1][a]
                else:j,kids=g[a]
            m=self.ms[j];loss=self.beta**depth*m['losses'][a][x]
            if depth==H-1:return loss,()
            return loss,tuple((q,rec(children[o],y,kids[o],depth+1)) for o in range(self.O) for y,q in enumerate(m['rows'][a*n+x][o*n:(o+1)*n]) if q)
        return Z,tuple((p0,rec(p,x,tree,0)) for x,p0 in enumerate(self.I) if p0)
    def matrix(self,u,objective):
        key=(rat(u),objective)
        if key not in self._matrices:
            e=PairEvaluator(*key);M=[]
            for roots,ref in self.bank:M.append(tuple(e.pair(t,ref,self.coupling,'max',self.initial) for t in roots))
            self._matrices[key]=(M,e.work)
        return self._matrices[key]
    def points(self):
        out={-self.span,self.span}
        for roots,ref in self.bank:
            b=tree_law(ref)
            for t in roots:
                out.update(x-y for x,_ in tree_law(t) for y,_ in b);need(len(out)<=4096,'quantile support limit')
        return sorted(out)
    def certificate(self,c,u,objective):
        M,work=self.matrix(u,objective);w=simplex(c['learner_weights'],len(self.P));ids=c['rows'];need(isinstance(ids,list) and ids and len(ids)==len(set(ids)) and all(type(i)is int and 0<=i<len(M) for i in ids),'dual row indices');p=simplex(c['adversary_weights'],len(ids))
        D=min(sum(a*M[i][j] for i,a in zip(ids,p)) for j in range(len(self.P)));vals=[sum(a*v for a,v in zip(w,row)) for row in M];i=max(range(len(vals)),key=vals.__getitem__);scanned=vals[i]
        U=scanned if self.complete else payoff(self.span,rat(u),objective)
        need(0<=D<=scanned<=U,'coupled game bounds');k,j,b=self.descriptors[i]
        return dict(bounds=[D,U],scanned_upper=scanned,complete=self.complete,strategies_scanned=len(self.trees),rows=len(M),learner_plans=len(self.P),transport_cells=work,worst_scanned_adversary=self.trees[k],worst_scanned_oracle=j,oracle_mean=b,certificates=1,exact=int(D==U))

def game_spec(models,horizon,timing='pre',state_information=False,max_switches=None,variation=None,discount=1,action_costs=None,budget=None,coupling='causal',initial_coupling='shared',reference='worst_optimal',max_adversaries=1024):
    s=prepare(models,horizon,timing,state_information,'policy_regret',max_switches,variation,discount,action_costs,budget);s.pop('objective')
    need(coupling in MODES and initial_coupling in ('shared','free') and reference in ('first_optimal','worst_optimal'),'counterfactual specification')
    return s|dict(coupling=coupling,initial_coupling=initial_coupling,reference=reference,max_adversaries=max_adversaries)

def quantile_summary(job,g):
    a=rat(job['alpha']);need(0<=a<1,'quantile alpha');pts=g.points();need(job['points']==len(pts),'quantile points');seen=set();lo=-g.span;hi=g.span;count=exact=0
    for item in job['checks']:
        j=item['index'];need(type(j)is int and 0<=j<len(pts) and j not in seen,'quantile check index');seen.add(j);r=g.certificate(item['certificate'],pts[j],'tail');d,u=r['bounds'];count+=1;exact+=r['exact']
        if d>a:lo=max(lo,pts[j+1] if g.complete and j+1<len(pts) else pts[j])
        if u<=a:hi=min(hi,pts[j])
    need(seen and lo<=hi,'quantile bounds');return dict(bounds=[lo,hi],complete=g.complete,checked=len(seen),certificates=count+1,exact=exact+int(lo==hi))

def profile_summary(job):
    s=game_spec(**job['model']);n=len(s['models']);need(n<=4,'profile dimension');u=rat(job['threshold']);obj=job['objective'];keys={','.join(map(str,J)):J for k in range(1,n+1) for J in combinations(range(n),k)};need(set(job['subproblems'])==set(keys),'profile coverage');B={};count=exact=0
    for key,J in keys.items():
        j=job['subproblems'][key];need(j['kind']=='counterfactual_regret' and canonical(j['model'])==canonical(s|{'models':[s['models'][i] for i in J]}) and rat(j['threshold'])==u and j['objective']==obj,'profile subproblem alignment');r=verify(j);B[key]=r['bounds'];count+=r['certificates'];exact+=r['exact']
    levels=[[max(B[key][a] for key,J in keys.items() if len(J)<=k) for a in (0,1)] for k in range(1,n+1)];pair=levels[min(2,n)-1];glob=levels[-1]
    return dict(bounds=glob,levels=levels,collective_excess=[max(Z,glob[0]-pair[1]),glob[1]-pair[0]],certificates=count,exact=exact)

def cvar_law(law,alpha):
    remain=alpha;v=Z
    for z,p in sorted(law,reverse=True):
        mass=min(p,remain);v+=mass*z;remain-=mass
        if not remain:break
    need(remain==0,'CVaR mass');return v/alpha

def cvar_transport_summary(left,right,alpha):
    l,r=law_data(left),law_data(right);a=rat(alpha);need(0<a<=1,'CVaR mass')
    p,q=tuple(v for _,v in l),tuple(v for _,v in r)
    def evaluate(right,q,mode):
        out=defaultdict(Q)
        for i,row in enumerate(fixed_joint(p,q,mode)):
            for j,v in enumerate(row):
                if v:out[l[i][0]-right[j][0]]+=v
        return cvar_law(list(out.items()),a)
    lo=evaluate(r,q,'shared_uniform');hi=evaluate(tuple(reversed(r)),tuple(reversed(q)),'shared_uniform');ind=evaluate(r,q,'independent')
    need(lo<=ind<=hi,'CVaR convex order');return dict(bounds=[lo,hi],independent=ind,certificates=2,exact=2)

def verify(job):
    kind=job['kind'];need(kind in KINDS,'counterfactual job kind')
    if kind=='counterfactual_transport':r=transport_summary(job)
    elif kind=='counterfactual_process':r=process_summary(**job['model'])
    elif kind=='counterfactual_cvar_transport':r=cvar_transport_summary(**job['model'])
    elif kind=='counterfactual_profile':r=profile_summary(job)
    else:
        g=CoupledGame(game_spec(**job['model']))
        if kind=='counterfactual_regret':r=g.certificate(job['certificate'],job['threshold'],job['objective'])
        else:r=quantile_summary(job,g)
    need(canonical(r)==canonical(job['summary']),'counterfactual summary mismatch');return r
