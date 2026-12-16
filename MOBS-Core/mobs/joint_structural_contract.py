"""Joint history-policy and coherent structural-source synthesis.
Rational verification; no numerical dependencies. Nature precommits to a law,
not to the realization of the private policy seed. Losses are costs.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
from math import prod
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .structural_multiworld_contract import spec, payoff, dot, lpcheck
from .temporal_structural_contract import block_lp
from .global_average_contract import vertices
from .causal_factor_contract import split, meanpoint, unit
Z=Q(0); ONE=Q(1)
KINDS={'joint_structural','joint_structural_discounted','joint_structural_reset_average','joint_structural_profile','joint_structural_average_bounds','joint_structural_reset_discounted'}
MODES=('marginal','conditional','stationary','iid','factored_iid')

def plans(A,O,H,open_loop,fixed):
    @lru_cache(None)
    def rec(h):
        if not h:return (None,)
        if fixed is not None:return ((fixed,(rec(h-1)[0],)*O),)
        C=rec(h-1);need(A*(len(C) if open_loop else len(C)**O)<=4096,'policy tree cap')
        return tuple((a,(p,)*O) for a in range(A) for p in C) if open_loop else tuple((a,cs) for a in range(A) for cs in product(C,repeat=O))
    return rec(H)

class Game:
    def __init__(self,raw):
        self.raw=raw;self.H=H=raw['horizon'];need(type(H)is int and 1<=H<=12,'prefix horizon 1..12');self.mode=raw['mode'];need(self.mode in MODES,'source contract');self.beta=rat(raw['discount']);need(0<self.beta<1,'discount');self.criterion=raw['criterion'];need(self.criterion in ('average_stage','discounted_stage','gain_risk'),'criterion');self.objective=raw['objective'];self.u=rat(raw['threshold']);need(-1<=self.u<=1,'threshold');self.open=raw['open_loop'];need(type(self.open)is bool,'open_loop')
        self.T,A,b,E,t,_=spec(raw['marginals'],raw['constraints']);self.A=A+E;self.b=b+t;self.K=len(self.T);need(self.K<=16 and self.K**H<=4096,'structural prefix cap');self.words=list(product(range(self.K),repeat=H));self.worlds=raw['worlds'];need(isinstance(self.worlds,list) and 2<=len(self.worlds)<=4,'world count');self.dims=[];self.acts=[];self.obs=[];self.fixed=[];self.R=[];self.J=[]
        for w in self.worlds:
            need(set(w) in ({'contexts','next','losses','observations'},{'contexts','next','losses','observations','fixed_action'}),'controlled world fields');c=w['contexts'];n=len(c);need(1<=n<=16 and len(w['next'])==len(w['losses'])==n,'world dimension');a=len(c[0]);o=w['observations'];f=w.get('fixed_action');need(1<=a<=4 and type(o)is int and 1<=o<=4 and (f is None or type(f)is int and 0<=f<a),'world actions/observations');need(all(len(x)==a for x in c+w['next']+w['losses']),'world action dimensions');r=[list(map(rat,row)) for row in w['losses']];need(all(0<=v<=1 for row in r for v in row),'stage losses');J=[]
            for x in range(n):
                row=[]
                for j in range(a):
                    i=c[x][j];need(type(i)is int and 0<=i<len(raw['marginals']),'context index');d=w['next'][x][j];need(len(d)==len(raw['marginals'][i]) and all(isinstance(z,list) and len(z)==2 and type(z[0])is int and type(z[1])is int and 0<=z[0]<n and 0<=z[1]<o for z in d),'transition/observation table');row.append(tuple(tuple(d[t[i]]) for t in self.T))
                J.append(row)
            self.dims.append(n);self.acts.append(a);self.obs.append(o);self.fixed.append(f);self.R.append(r);self.J.append(J)
        need(prod(self.dims)<=64,'joint physical state cap');self.S=list(product(*(range(n) for n in self.dims)));self.mu=simplex(raw['initial'],len(self.S));self.active=[(s,p) for s,p in zip(self.S,self.mu) if p];cats=[plans(a,o,H,self.open,f) for a,o,f in zip(self.acts,self.obs,self.fixed)];need(prod(map(len,cats))<=4096,'joint policy cap');self.P=list(product(*cats));need(len(self.P)*len(self.words)*len(self.active)*H*len(self.worlds)<=3000000,'prefix evaluation work cap');self.table=None;self.cost_range=(-ONE,ONE) if self.objective=='difference' else (Z,max(Z,ONE-self.u) if self.objective=='excess' else ONE);
        if self.objective=='table':
            need(self.criterion!='gain_risk','table is a stage criterion');a=list(product(*(range(n) for n in self.acts)));r=self.raw['cost_table'];need(isinstance(r,list) and len(r)==len(self.S) and all(len(v)==len(a) for v in r),'cost table shape');r=[list(map(rat,row)) for row in r];need(all(-1<=x<=1 for row in r for x in row),'table costs [-1,1]');self.table={(s,act):r[i][j] for i,s in enumerate(self.S) for j,act in enumerate(a)};self.cost_range=(min(map(min,r)),max(map(max,r)))
        else:need(self.raw['cost_table'] is None,'unexpected cost table');payoff([Z]*len(self.worlds),self.objective,self.u)
        self.G=[[self.word_cost(p,w) for w in self.words] for p in self.P]
        self.lo=min(min(r) for r in self.G);self.hi=max(max(r) for r in self.G)
        if self.mode in ('iid','factored_iid'):
            need(not raw['events'],'iid source: no block constraints');self.setup_factors()
        else:
            need(raw['groups'] is None,'groups only for factored_iid');self.words,self.A,self.b=block_lp((self.T,self.A,self.b,None,None,None,None),H,self.mode,raw['events'])
    def word_cost(self,p,w,active=None):
        ans=Z
        for s,mu in self.active if active is None else active:
            plans0=p;tot=[Z]*len(s);v=Z
            for t,f in enumerate(w):
                a=[x[0] for x in plans0];r=[self.R[i][x][j] for i,(x,j) in enumerate(zip(s,a))];tot=[x+y for x,y in zip(tot,r)];c=self.table[s,tuple(a)] if self.table is not None else payoff(r,self.objective,self.u);v+=((1-self.beta)*self.beta**t if self.criterion=='discounted_stage' else ONE/self.H)*c
                dest=[self.J[i][x][j][f] for i,(x,j) in enumerate(zip(s,a))];s=tuple(x for x,o in dest);plans0=tuple(p[1][o] for p,(x,o) in zip(plans0,dest))
            ans+=mu*(payoff([x/self.H for x in tot],self.objective,self.u) if self.criterion=='gain_risk' else v)
        return ans
    def setup_factors(self):
        n=len(self.raw['marginals']);g=self.raw['groups'];need(g is None if self.mode=='iid' else isinstance(g,list) and 1<=len(g)<=4,'factor groups');g=[list(range(n))] if g is None else g
        need(all(isinstance(x,list) and x and all(type(i)is int for i in x) for x in g) and sorted(i for x in g for i in x)==list(range(n)),'groups partition contexts');self.groups=g;self.V=[];self.ids=[]
        for group in g:
            cs=[]
            for e in self.raw['constraints'] or []:
                if set(e['scope'])<=set(group):cs.append(dict(e,scope=[group.index(i) for i in e['scope']]))
                else:need(not set(e['scope'])&set(group),'cross-factor equality unsupported')
            T,A,b,E,t,_=spec([self.raw['marginals'][i] for i in group],cs);self.V.append(vertices(A+E,b+t));idx={x:i for i,x in enumerate(T)};self.ids.append([idx[tuple(t[i] for i in group)] for t in self.T])
        self.root=tuple(tuple(unit(len(v),i) for i in range(len(v))) for v in self.V);self.cache={};self.work=0;self.bern=None
        if len(self.V)==1 and len(self.V[0])==2:
            from math import comb
            from .verify_infinite import linear_solve
            xs=[Q(i,self.H) for i in range(self.H+1)];B=[[Q(comb(self.H,k))*x**k*(1-x)**(self.H-k) for k in range(self.H+1)] for x in xs];Y=[self.values(((1-x,x),)) for x in xs];self.bern=[linear_solve(B,[r[j] for r in Y]) for j in range(len(self.P))]
    def point(self,p):
        need(len(p)==len(self.V),'factor point length');return tuple(tuple(simplex(list(w),len(v))) for w,v in zip(p,self.V))
    def law(self,p):
        laws=[[sum(w*r[j] for w,r in zip(x,V)) for j in range(len(V[0]))] for x,V in zip(p,self.V)];return tuple(prod(law[idx[k]] for law,idx in zip(laws,self.ids)) for k in range(self.K))
    def values(self,p):
        if p not in self.cache:
            self.work+=len(self.P)*len(self.words);need(self.work<=8000000,'iid cover work limit');q=self.law(p);z=[prod(q[f] for f in w) for w in self.words];self.cache[p]=tuple(dot(r,z) for r in self.G)
        return self.cache[p]
    def center_radius(self,cell):
        p=tuple(meanpoint(V) for V in cell);e=ONE
        for i,(c,V) in enumerate(zip(p,cell)):
            def law(w):return [sum(a*r[j] for a,r in zip(w,self.V[i])) for j in range(len(self.V[i][0]))]
            q=law(c);d=max(sum(abs(x-y) for x,y in zip(q,law(v)))/2 for v in V);e*=ONE-d
        # Couple each factor independently, and each time independently.
        eps=(self.hi-self.lo)*(ONE-e**self.H);return p,eps
    def cell_ranges(self,cell,w):
        p,e=self.center_radius(cell);r=self.values(p)
        if self.bern is None:return [max(self.lo,x-e) for x in r],[min(self.hi,x+e) for x in r],min(self.hi,dot(w,r)+e)
        # de Casteljau restricts the degree-H Bernstein polynomial to [a,b].
        a,b=sorted(x[1] for x in cell[0]);
        def cut(c,t):
            left=[c[0]];right=[c[-1]]
            while len(c)>1:
                c=[(1-t)*x+t*y for x,y in zip(c,c[1:])];left.append(c[0]);right.append(c[-1])
            return left,list(reversed(right))
        rows=[]
        for c in self.bern:
            c=cut(c,b)[0]
            if a:c=cut(c,a/b)[1]
            rows.append(c)
        return [max(self.lo,min(x)) for x in rows],[min(self.hi,max(x)) for x in rows],min(self.hi,max(sum(q*r[j] for q,r in zip(w,rows)) for j in range(self.H+1)))
    def cells(self,paths):
        need(isinstance(paths,list) and len(paths)<=2047 and len(set(paths))==len(paths) and all(isinstance(k,str) and len(k)<=20 and set(k)<={'0','1'} for k in paths),'cover paths');todo=set(paths);out=[];stack=[('',self.root)]
        while stack:
            k,c=stack.pop()
            if k in todo:
                todo.remove(k);ch=split(c);need(ch is not None,'invalid subdivision');stack.extend([(k+'0',ch[0]),(k+'1',ch[1])])
            else:out.append(c)
        need(not todo,'unreachable subdivision');return out
    def advance(self,S):
        return {tuple(self.J[i][x][a][f][0] for i,(x,a) in enumerate(zip(s,acts))) for s in S for acts in product(*(range(n) if a is None else [a] for n,a in zip(self.acts,self.fixed))) for f in range(self.K)}
    def block_matrices(self):
        # All possible block-boundary states, including the initial support.
        S={s for s,p in self.active};done=set()
        while S-done:
            new=S-done;done|=new
            for _ in range(self.H):new=self.advance(new)
            S|=new
        need(len(S)*len(self.P)*len(self.words)*self.H*len(self.worlds)<=4000000,'block state work cap');S=sorted(S);L=[];U=[]
        for p in self.P:
            l=[];u=[]
            for w in self.words:
                r=[self.word_cost(p,w,[(s,ONE)]) for s in S];l.append(min(r));u.append(max(r))
            L.append(l);U.append(u)
        return S,L,U
    def reset(self):
        need(len(self.active)==1 and self.active[0][1]==1,'reset requires deterministic initial state');start=self.active[0][0];S={start}
        for _ in range(self.H):S=self.advance(S)
        need(S=={start},'not a universal physical reset')

def lp_summary(g,c):
    A,b,G=g.A,g.b,g.G;n=len(G);N=len(g.words);w=simplex(c['weights'],n);p=simplex(c['prior'],N);need(all(dot(a,p)==v for a,v in zip(A,b)),'adversary prior law');need(len(c['minimum'])==len(c['maximum'])==n,'per-policy coverage');mins=[lpcheck((r,A,b,[],[]),v) for r,v in zip(G,c['minimum'])];maxs=[]
    for r,v in zip(G,c['maximum']):
        l,h=lpcheck(([-x for x in r],A,b,[],[]),v);maxs.append([-h,-l])
    c0=[-sum(wi*r[j] for wi,r in zip(w,G)) for j in range(N)];l,h=lpcheck((c0,A,b,[],[]),c['upper']);D=min(dot(p,r) for r in G);U=-l;need(D<=U,'minimax order');j=min(range(n),key=lambda j:mins[j][1]);return dict(cooperative=[min(x[0] for x in mins),mins[j][1]],pure_minimax=[min(x[0] for x in maxs),min(x[1] for x in maxs)],bounds=[D,U],informed=[D,U],weights=w,adversary_law=p,cooperative_policy=j,cooperative_law=c['minimum'][j]['x'],cover_cells=0)

def iid_summary(g,c):
    cells=g.cells(c['splits']);w=simplex(c['weights'],len(g.P));samples=[g.point(p) for p in c['samples']];need(1<=len(samples)<=4096,'sample count');prior=simplex(c['prior'],len(samples));V=[g.values(p) for p in samples];D=min(sum(q*r[j] for q,r in zip(prior,V)) for j in range(len(g.P)));U=g.lo;co=g.hi;pure=[g.lo]*len(g.P);inf=g.lo
    for cell in cells:
        l,h,u=g.cell_ranges(cell,w);U=max(U,u);co=min(co,min(l));inf=max(inf,min(h));pure=[max(x,y) for x,y in zip(pure,h)]
    j,k=min(((j,k) for j in range(len(V)) for k in range(len(g.P))),key=lambda t:V[t[0]][t[1]]);need(D<=U,'cover minimax order');return dict(cooperative=[co,V[j][k]],pure_minimax=[min(max(r[j] for r in V) for j in range(len(g.P))),min(pure)],bounds=[D,U],informed=[max(min(r) for r in V),inf],weights=w,adversary_points=[dict(point=p,weight=q) for p,q in zip(samples,prior) if q],cooperative_policy=k,cooperative_law=g.law(samples[j]),cover_cells=len(cells))

def block_summary(job):
    from copy import copy
    g=Game(job['model']);need(g.mode in ('marginal','conditional') and g.criterion=='average_stage' and not g.open,'block average contract');S,L,U=g.block_matrices();a=copy(g);a.G=L;b=copy(g);b.G=U;l=lp_summary(a,job['lower']);u=lp_summary(b,job['upper']);D=l['bounds'][0];V=u['bounds'][1];need(D<=V,'average block bounds');return dict(bounds=[D,V],lower_block=l['bounds'],upper_block=u['bounds'],boundary_states=S,policy_count=len(g.P),word_count=len(g.words),selected=[dict(weight=w,policies=g.P[i]) for i,w in enumerate(u['weights']) if w],adversary_law=l['adversary_law'],certificates=1,exact=int(D==V))

def summary(job):
    raw=job['model'];g=Game(raw);r=iid_summary(g,job['certificate']) if g.mode in ('iid','factored_iid') else lp_summary(g,job['certificate']);kind=job['kind'];r.update(policy_count=len(g.P),word_count=len(g.words),mode=g.mode,selected=[dict(weight=w,policies=g.P[i]) for i,w in enumerate(r['weights']) if w],cooperative_plan=g.P[r['cooperative_policy']]);r['prefix_bounds']=r['bounds'][:]
    if kind=='joint_structural_discounted':
        need(g.criterion=='discounted_stage' and not g.open,'unrestricted discounted prefix contract');e=g.beta**g.H;a,b=g.cost_range
        for k in ('bounds','cooperative','pure_minimax','informed'):r[k]=[r[k][0]+e*a,r[k][1]+e*b]
        r['tail_mass']=e
    if kind in ('joint_structural_reset_average','joint_structural_reset_discounted'):
        need(g.mode in ('marginal','conditional') and g.criterion==('average_stage' if kind=='joint_structural_reset_average' else 'discounted_stage') and not g.open,'reset contract');g.reset();r['block_reset']=True
        if kind=='joint_structural_reset_discounted':r['bounds']=[x/(1-g.beta**g.H) for x in r['bounds']]
        # Only the randomized minimax value is asserted for arbitrary infinite policies.
        r['cooperative_prefix']=r.pop('cooperative');r['pure_minimax_prefix']=r.pop('pure_minimax');r['informed_prefix']=r.pop('informed')
    keys=('bounds','cooperative','pure_minimax','informed') if kind not in ('joint_structural_reset_average','joint_structural_reset_discounted') else ('bounds',)
    need(all(r[k][0]<=r[k][1] for k in keys),'joint synthesis interval');r['certificates']=len(keys);r['exact']=sum(r[k][0]==r[k][1] for k in keys);return r

def profile_summary(job):
    # Profiles of structural restrictions: adding constraints shrinks nature,
    # so obstruction is measured as cooperative loss (increasing).
    raw=job['model'];cs=raw['constraints'];need(isinstance(cs,list) and 1<=len(cs)<=5,'profile constraints 1..5');sub=job['subproblems'];seen=set();levels=[];count=exact=0
    for k in range(1,len(cs)+1):
        vals=[]
        for J in combinations(range(len(cs)),k):
            key=','.join(map(str,J));seen.add(key);j=sub[key];need(j['kind']=='joint_structural' and canonical(j['model'])==canonical(raw|{'constraints':[cs[i] for i in J]}),'profile model');s=verify(j);vals.append(s['cooperative']);count+=s['certificates'];exact+=s['exact']
        levels.append([max(v[0] for v in vals),max(v[1] for v in vals)])
    need(set(sub)==seen,'profile coverage');p=levels[min(1,len(levels)-1)];a=levels[-1];return dict(levels=levels,bounds=a,collective_excess=[max(Z,a[0]-p[1]),a[1]-p[0]],certificates=count,exact=exact)

def verify(job):
    need(job['kind'] in KINDS,'joint structural kind');r=profile_summary(job) if job['kind']=='joint_structural_profile' else block_summary(job) if job['kind']=='joint_structural_average_bounds' else summary(job);need(canonical(r)==canonical(job['summary']),'joint structural summary mismatch');return r
