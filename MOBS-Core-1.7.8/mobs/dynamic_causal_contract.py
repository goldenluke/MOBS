"""Dynamic discrete SCMs with independent primitive source processes.
Exact rational replay; positive Bernstein laws for shared parameters.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from collections import defaultdict
from math import prod, comb, factorial
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .causal_factor_contract import split, meanpoint, interval, dist_to, unit
from .asymptotic_contract import markov_gain_bias, recurrent
from .controller_synthesis_contract import hit, dot
from .verify_infinite import linear_solve
Z=Q(0); O=Q(1)
KINDS={'dynamic_causal_evaluate','dynamic_causal_bounds','dynamic_causal_audit','dynamic_causal_profile','dynamic_causal_discounted','dynamic_causal_fixed','dynamic_causal_separation','dynamic_causal_game','dynamic_causal_coupling','dynamic_causal_global_average'}

def cvar(L,a):
    need(0<a<=1,'tail mass');left=a;s=Z
    for v,p in sorted(L.items(),reverse=True):
        m=min(left,p);s+=v*m;left-=m
        if not left:break
    need(left==0,'risk law mass');return s/a

def mul(A,B):
    C=defaultdict(Q)
    for e,a in A.items():
        for f,b in B.items():C[tuple(x+y for x,y in zip(e,f))]+=a*b
    return {e:v for e,v in C.items() if v}

def tv(a,b):return sum(abs(x-y) for x,y in zip(a,b))/2

def score_range(s):
    ws=[rat(t['weight']) for t in s['terms']];c=rat(s.get('constant',0));return c+sum(min(Z,v) for v in ws),c+sum(max(Z,v) for v in ws)

class Model:
    def __init__(self,graph,worlds):
        need(set(graph)=={'period','parameters','sources','nodes'},'dynamic graph fields');self.period=graph['period'];need(type(self.period)is int and 1<=self.period<=8,'period 1..8');params=graph['parameters'];need(isinstance(params,dict) and len(params)<=12,'parameter blocks');self.pnames=tuple(sorted(params));self.dims=[];self.root=[];self.offset={};d=0
        for name in self.pnames:
            n=params[name];need(isinstance(name,str) and name and type(n)is int and 2<=n<=8,'parameter dimension');self.dims.append(n);self.root.append(tuple(unit(n,i) for i in range(n)));self.offset[name]=d;d+=n
        self.root=tuple(self.root);need(prod(self.dims)<=4096,'parameter vertex product cap');self.D=d;self.zero=(0,)*d;self.dom={};self.sources=[];self.nodes=[];self.used=set()
        def row(r,n):
            if isinstance(r,str):need(r in params and params[r]==n,'parameter row dimension');self.used.add(r);return r
            return tuple(simplex(r,n))
        def name(s):
            n=s['name'];d=s['size'];need(isinstance(n,str) and n and n not in self.dom and type(d)is int and 1<=d<=64,'variable name/size');return n,d
        need(1<=len(graph['sources'])<=8 and 1<=len(graph['nodes'])<=16,'graph dimensions')
        for s in graph['sources']:
            need(set(s)=={'name','size','initial','transitions'},'source fields');n,d=name(s);P=s['transitions'];need(len(P)==self.period and all(len(A)==d for A in P),'source transition dimensions');self.sources.append((n,d,row(s['initial'],d),tuple(tuple(row(r,d) for r in A) for A in P)));self.dom[n]=d
        self.latent=set(self.dom);self.node_names=[s['name'] for s in graph['nodes']];need(len(set(self.node_names))==len(self.node_names) and not self.latent.intersection(self.node_names),'duplicate node');future={s['name']:s['size'] for s in graph['nodes']}
        for s in graph['nodes']:
            need(set(s)=={'name','size','initial','parents','tables'},'node fields');n,d=name(s);need(d<=8 and type(s['initial'])is int and 0<=s['initial']<d,'node boundary value');ps=s['parents'];need(isinstance(ps,list) and len(ps)<=12,'parent list');ps=[tuple(x) for x in ps];need(len(set(ps))==len(ps) and all(len(x)==2 and type(x[1])is int and x[1] in (0,1) and (x[0] in self.dom if x[1]==0 else x[0] in future) for x in ps),'within-slice DAG / lagged endogenous parents');dims=[self.dom[x] if l==0 else future[x] for x,l in ps];tables=s['tables'];need(len(tables)==self.period and prod(dims)<=4096 and all(len(t)==prod(dims) and all(type(v)is int and 0<=v<d for v in t) for t in tables),'structural table dimensions');self.nodes.append((n,d,s['initial'],ps,tuple(dict(zip(product(*(range(k) for k in dims)),t)) for t in tables)));self.dom[n]=d
        need(self.used==set(self.pnames),'unused parameter');need(isinstance(worlds,dict) and 1<=len(worlds)<=8,'world count');self.worlds=tuple(sorted(worlds));self.do={};self.policy_parents={}
        for w in self.worlds:
            need(isinstance(w,str) and w and isinstance(worlds[w],list) and len(worlds[w])==self.period,'world schedule');out=[]
            for ph,dct in enumerate(worlds[w]):
                need(isinstance(dct,dict) and set(dct)<=set(self.node_names),'intervention nodes');dd={}
                for n,v in dct.items():
                    if type(v)is int:need(0<=v<self.dom[n],'intervention value');dd[n]=v
                    else:
                        need(isinstance(v,dict) and set(v)=={'parents','table'},'policy intervention');ps=tuple(tuple(x) for x in v['parents']);need(len(set(ps))==len(ps) and all(len(x)==2 and type(x[1])is int and x[0] in self.node_names and (x[1]==1 or x[1]==0 and self.node_names.index(x[0])<self.node_names.index(n)) for x in ps),'policy uses earlier local endogenous nodes only');dims=[self.dom[x] for x,l in ps];need(len(v['table'])==prod(dims)<=4096 and all(type(x)is int and 0<=x<self.dom[n] for x in v['table']),'policy table');dd[n]=(ps,dict(zip(product(*(range(k) for k in dims)),v['table'])))
                out.append(dd)
            self.do[w]=out
        self.base=tuple(tuple(s[2] for s in self.nodes) for w in self.worlds)
    def point(self,p):
        need(isinstance(p,(list,tuple)) and len(p)==len(self.dims),'parameter point');return tuple(tuple(simplex(list(x),d)) for x,d in zip(p,self.dims))
    def center(self):return tuple(meanpoint(v) for v in self.root)
    def row(self,r,p):return p[self.pnames.index(r)] if isinstance(r,str) else r
    def step(self,u,prev,ph):
        cur=[];latent={s[0]:x for s,x in zip(self.sources,u)}
        for w,old in zip(self.worlds,prev):
            v=dict(latent);lag=dict(zip(self.node_names,old));dd=self.do[w][ph]
            for n,d,i,ps,T in self.nodes:
                f=dd.get(n,None)
                if type(f)is int:v[n]=f
                else:
                    parents,table=(ps,T[ph]) if f is None else f
                    v[n]=table[tuple(lag[x] if l else v[x] for x,l in parents)]
            cur.append(tuple(v[n] for n in self.node_names))
        return tuple(cur)
    def snapshot(self,u,cur):return dict(zip(self.worlds,[dict(zip(self.node_names,c))|dict((s[0],x) for s,x in zip(self.sources,u)) for c in cur]))
    def validate_event(self,e,H):
        need(isinstance(e,list) and len(e)<=64,'event list');seen={}
        for a in e:
            need(isinstance(a,list) and len(a)==4,'event [time,world,node,value]');t,w,n,v=a;need(type(t)is int and 0<=t<H and w in self.worlds and n in self.dom and type(v)is int and 0<=v<self.dom[n],'event scope');key=(t,'' if n in self.latent else w,n);need(key not in seen or seen[key]==v,'contradictory event');seen[key]=v
        return e
    def score(self,s,H):
        need(isinstance(s,dict) and set(s)<={'constant','terms'} and 'terms'in s and isinstance(s['terms'],list) and len(s['terms'])<=128 and all(set(t)=={'weight','event'} for t in s['terms']),'score fields');return rat(s.get('constant',0)),[(rat(t['weight']),self.validate_event(t['event'],H)) for t in s['terms']]
    def paths(self,H):
        need(type(H)is int and 1<=H<=16,'prefix horizon 1..16');work=0
        def choices(r,d):
            if isinstance(r,str):
                off=self.offset[r];return [(i,O,off+i) for i in range(d)]
            return [(i,v,None) for i,v in enumerate(r) if v]
        def go(t,prev,u,coef,exp,hist):
            nonlocal work
            if t==H:yield coef,exp,hist;return
            rows=[choices(s[2] if t==0 else s[3][(t-1)%self.period][u[i]],s[1]) for i,s in enumerate(self.sources)]
            for a in product(*rows):
                work+=1;need(work<=150000,'prefix path work cap');v=tuple(x[0] for x in a);c=coef*prod(x[1] for x in a);e=list(exp)
                for _,_,j in a:
                    if j is not None:e[j]+=1
                cur=self.step(v,prev,t%self.period);yield from go(t+1,cur,v,c,tuple(e),hist+(self.snapshot(v,cur),))
        yield from go(0,self.base,None,O,self.zero,())
    def chain(self,p,stage_scores):
        p=self.point(p);need(len(stage_scores)>=1 and len(stage_scores)<=8,'stage score count');scores=[self.score(s,1) for s in stage_scores]
        def draws(rows):return [(v,prod(m)) for v,m in ((tuple(x[0] for x in a),tuple(x[1] for x in a)) for a in product(*[[(i,w) for i,w in enumerate(self.row(r,p)) if w] for r in rows]))]
        initial=defaultdict(Q)
        for u,m in draws([s[2] for s in self.sources]):initial[(0,u,self.step(u,self.base,0))]+=m
        states=list(initial);seen=set(states);rr=[];rows=[];work=0
        for ph,u,cur in states:
            need(len(states)<=64,'reachable dynamic chain <=64');rr.append([eval_score(s,(self.snapshot(u,cur),)) for s in scores]);dd=defaultdict(Q);ph1=(ph+1)%self.period
            for v,m in draws([s[3][ph][u[i]] for i,s in enumerate(self.sources)]):
                work+=1;need(work<=100000,'chain work limit');q=(ph1,v,self.step(v,cur,ph1));dd[q]+=m
                if q not in seen:states.append(q);seen.add(q);need(len(states)<=64,'reachable dynamic chain <=64')
            rows.append(dd)
        return [[r.get(s,Z) for s in states] for r in rows],[initial[s] for s in states],rr

def event(e,h):return all(h[t][w][n]==v for t,w,n,v in e)
def eval_score(s,h):return s[0]+sum(v for v,e in s[1] if event(e,h))

def comps(n,d):
    if n==1:yield (d,);return
    for j in range(d+1):
        for e in comps(n-1,d-j):yield (j,)+e

def multinomial(e):return factorial(sum(e))//prod(factorial(x) for x in e)

class Problem:
    def __init__(self,raw,kind):
        self.M=Model(raw['graph'],raw['worlds']);self.H=raw['horizon'];self.kind=kind;self.cs=[];self.objective=raw.get('objective');self.scores=[];self.work=0;self.methods=set();self.cache={}
        need(type(self.H)is int and 1<=self.H<=16,'horizon');need(isinstance(raw['constraints'],list) and len(raw['constraints'])<=32,'constraint count')
        for c in raw['constraints']:
            a,b=interval(c['target'])
            if set(c)=={'score','target'}:self.cs.append(('score',self.M.score(c['score'],self.H),a,b))
            else:
                need(set(c)=={'independence','target'} and set(c['independence'])=={'left','right','given'},'CI fields');e=[self.M.validate_event(c['independence'][k],self.H) for k in ('left','right','given')];self.cs.append(('ci',e,a,b))
        if kind=='game':
            self.scores=[self.M.score(s,self.H) for s in raw['scores']];need(1<=len(self.scores)<=32,'game decisions')
        elif kind!='audit':
            o=self.objective;need(o['kind'] in ('mean','conditional','cvar'),'objective kind');self.stage=o.get('stage',False);need(type(self.stage)is bool,'stage flag');self.s=self.M.score(o['score'],1 if self.stage else self.H);self.beta=rat(o.get('discount',1));need(0<self.beta<=1,'discount');self.alpha=rat(o.get('alpha',1));need(0<self.alpha<=1,'tail mass');self.evidence=self.M.validate_event(o['evidence'],self.H) if o['kind']=='conditional' else [];self.floor=rat(o.get('minimum_evidence',0));need(o['kind']!='conditional' or 0<self.floor<=1,'evidence floor')
        bank=defaultdict(Q);self.degree=[0]*len(self.M.dims);self.slices=[];off=0
        for d in self.M.dims:self.slices.append(slice(off,off+d));off+=d
        for c,e,h in self.M.paths(self.H):
            self.work+=1;need(self.work<=100000,'prefix leaf cap');features=[]
            for k,s,a,b in self.cs:
                if k=='score':features.append((eval_score(s,h),))
                else:
                    l,r,g=(event(v,h) for v in s);features.append(tuple(Q(x) for x in (l and r and g,g,l and g,r and g)))
            if kind=='game':z=tuple(eval_score(s,h) for s in self.scores);ok=True
            elif kind=='audit':z=Z;ok=True
            else:
                z=(sum(self.beta**t*eval_score(self.s,(v,)) for t,v in enumerate(h))*(1-self.beta if self.beta<1 else Q(1,self.H)) if self.stage else eval_score(self.s,h));ok=event(self.evidence,h)
            bank[(e,tuple(features),z,ok)]+=c
            for i,sl in enumerate(self.slices):self.degree[i]=max(self.degree[i],sum(e[sl]))
        self.bank=[(e,f,z,k,c) for (e,f,z,k),c in bank.items()];need(self.bank,'empty paths');self.support=sorted(set(z for e,f,z,k,c in self.bank)) if kind not in ('game','audit') else [];need(len(self.support)<=256,'score support cap');self.operations=0
    def law(self,p):
        p=self.M.point(p);flat=sum(p,());d=defaultdict(Q)
        for e,f,z,k,c in self.bank:
            w=c*prod(x**n for x,n in zip(flat,e) if n);d[(f,z,k)]+=w
        need(sum(d.values())==1,'path law mass');return d
    def stats(self,L):
        v=[]
        for i,(typ,s,a,b) in enumerate(self.cs):v.append(tuple(sum(w*f[i][j] for (f,z,k),w in L.items()) for j in range(1 if typ=='score' else 4)))
        if self.kind=='game':o=tuple(sum(w*z[j] for (f,z,k),w in L.items()) for j in range(len(self.scores)));den=O;extra=[]
        elif self.kind=='audit':o=Z;den=O;extra=[]
        else:
            law=defaultdict(Q)
            for (f,z,k),w in L.items():
                if k:law[z]+=w
            den=sum(law.values());extra=[]
            if self.objective['kind']=='cvar':o=cvar(law,self.alpha);extra=[t+sum(w*max(Z,z-t) for z,w in law.items())/self.alpha for t in self.support]
            else:o=sum(z*w for z,w in law.items())/den if den else None
        return v,o,den,extra
    def val(self,p):
        if p not in self.cache:self.cache[p]=self.stats(self.law(p))
        v,o,d,e=self.cache[p];m=[a[0] if len(a)==1 else a[0]*a[1]-a[2]*a[3] for a in v];res=max([Z]+[dist_to(x,c[2],c[3]) for x,c in zip(m,self.cs)]);return m,res if self.kind=='audit' else o,d, res==0 and (self.kind in ('audit','game') or self.objective['kind']!='conditional' or d>=self.floor)
    def bernstein(self,cell):
        # Each path polynomial is homogenized in every row, then expanded in
        # barycentric coordinates. Normalized coefficients are probability laws.
        counts=prod(comb(n+d-1,d-1) for n,d in zip(self.degree,self.M.dims));
        if counts*len(self.bank)>160000 or counts>512:return None
        laws=defaultdict(lambda:defaultdict(Q));cache={}
        for e,f,z,k,c in self.bank:
            if e not in cache:
                pols=[]
                for i,(sl,V,n,d) in enumerate(zip(self.slices,cell,self.degree,self.M.dims)):
                    q={(0,)*d:O};powers=e[sl]
                    for j,m in enumerate(powers):
                        for _ in range(m):q=mul(q,{tuple(int(l==a) for l in range(d)):v[j] for a,v in enumerate(V) if v[j]})
                    for _ in range(n-sum(powers)):q=mul(q,{tuple(int(l==a) for l in range(d)):O for a in range(d)})
                    pols.append([(b,x/multinomial(b)) for b,x in q.items()])
                cache[e]=[(tuple(b for b,x in a),prod(x for b,x in a)) for a in product(*pols)]
            for key,w in cache[e]:laws[key][(f,z,k)]+=c*w
        need(len(laws)==counts and all(sum(L.values())==1 for L in laws.values()),'Bernstein law normalization');return list(laws.values())
    def cell(self,cell,weights=None):
        L=self.bernstein(cell);self.operations+=len(self.bank)*(len(L) if L is not None else 1);need(self.operations<=20000000,'cover work cap')
        if L is not None:
            self.methods.add('bernstein');V=[self.stats(l) for l in L];ranges=[]
            for i,(typ,s,a,b) in enumerate(self.cs):
                lo=[min(v[0][i][j] for v in V) for j in range(len(V[0][0][i]))];hi=[max(v[0][i][j] for v in V) for j in range(len(lo))];ranges.append((lo[0],hi[0]) if typ=='score' else (lo[0]*lo[1]-hi[2]*hi[3],hi[0]*hi[1]-lo[2]*lo[3]))
            if self.kind=='audit':return max([Z]+[max(Z,a-h,l-b) for (l,h),(_,_,a,b) in zip(ranges,self.cs)]),max([Z]+[max(dist_to(l,a,b),dist_to(h,a,b)) for (l,h),(_,_,a,b) in zip(ranges,self.cs)])
            if any(h<a or l>b for (l,h),(_,_,a,b) in zip(ranges,self.cs)):return None
            if self.kind=='game':v=[dot(weights,x[1]) for x in V];return min(v),max(v)
            if self.objective['kind']=='conditional' and max(x[2] for x in V)<self.floor:return None
            v=[x[1] for x in V if x[1] is not None];need(v,'positive evidence possible');return (min(v),min(max(x[3][j] for x in V) for j in range(len(self.support)))) if self.objective['kind']=='cvar' else (min(v),max(v))
        # TV fallback: independent coupling of every conditional draw until a mismatch.
        self.methods.add('tv');p=tuple(meanpoint(v) for v in cell);L0=self.law(p);v,o,d,extra=self.stats(L0);eps=O-prod((1-max(tv(x,y) for y in V))**n for x,V,n in zip(p,cell,self.degree));ranges=[]
        for i,(typ,s,a,b) in enumerate(self.cs):
            if typ=='score':lo,hi=score_range({'constant':s[0],'terms':[{'weight':w} for w,_ in s[1]]});ranges.append((max(lo,v[i][0]-eps*(hi-lo)),min(hi,v[i][0]+eps*(hi-lo))))
            else:
                lo=[max(Z,x-eps) for x in v[i]];hi=[min(O,x+eps) for x in v[i]];ranges.append((lo[0]*lo[1]-hi[2]*hi[3],hi[0]*hi[1]-lo[2]*lo[3]))
        if self.kind=='audit':return max([Z]+[max(Z,a-h,l-b) for (l,h),(_,_,a,b) in zip(ranges,self.cs)]),max([Z]+[max(dist_to(l,a,b),dist_to(h,a,b)) for (l,h),(_,_,a,b) in zip(ranges,self.cs)])
        if any(h<a or l>b for (l,h),(_,_,a,b) in zip(ranges,self.cs)):return None
        if self.kind=='game':
            vals=[dot(weights,z) for e,f,z,k,c in self.bank];lo,hi=min(vals),max(vals);s=dot(weights,o);return max(lo,s-eps*(hi-lo)),min(hi,s+eps*(hi-lo))
        lo,hi=min(self.support),max(self.support);span=hi-lo
        if self.objective['kind']=='conditional':
            if d+eps<self.floor:return None
            if d==0:return lo,hi
            err=min(span,2*span*eps/self.floor)
        else:err=span*eps/(self.alpha if self.objective['kind']=='cvar' else 1)
        return max(lo,o-err),min(hi,o+err)

def cover(P,splits,weights=None):
    need(isinstance(splits,list) and len(splits)<=2047 and len(set(splits))==len(splits) and all(isinstance(x,str) and len(x)<=12 and set(x)<={'0','1'} for x in splits),'coverage keys');todo=set(splits);stack=[('',P.M.root)];out=[]
    while stack:
        k,c=stack.pop()
        if k in todo:
            todo.remove(k);s=split(c);need(s is not None,'invalid split');stack.extend([(k+'1',s[1]),(k+'0',s[0])])
        else:
            r=P.cell(c,weights)
            if r is not None:out.append(r)
    need(not todo,'orphan split');return out

def prefix_summary(j):
    k=j['kind'];kind='audit' if k=='dynamic_causal_audit' else 'game' if k=='dynamic_causal_game' else 'bounds';P=Problem(j['model'],kind)
    if k=='dynamic_causal_evaluate':
        m,v,d,f=P.val(P.M.point(j['point']));need(v is not None,'undefined evidence');return dict(value=v,moments=m,evidence=d,feasible=f,certificates=1,exact=1)
    pts=[P.M.point(x) for x in j['points']];need(len(pts)<=256,'witness count');v=[P.val(x) for x in pts];need(kind=='audit' or all(x[3] for x in v),'infeasible witness');w=None
    if kind=='game':w=simplex(j['weights'],len(P.scores))
    L=cover(P,j['splits'],w);meta=dict(leaves=len(L),methods=sorted(P.methods),degrees=P.degree)
    if kind=='audit':
        need(L and v,'audit coverage');a=min(x[0] for x in L);b=min(x[1] for x in v);need(a<=b,'audit bracket');return dict(meta,bounds=[a,b],status='compatible' if b==0 else 'incompatible' if a>0 else 'undetermined',certificates=1,exact=int(a==b))
    if not L:need(not pts,'empty cover witness');return dict(meta,status='infeasible',minimum=None,maximum=None,certificates=1,exact=1)
    a=min(x[0] for x in L);b=max(x[1] for x in L)
    if kind=='game':
        need(v,'game needs feasible witness');prior=simplex(j['prior'],len(v));l=min(sum(q*x[1][i] for q,x in zip(prior,v)) for i in range(len(w)));need(l<=b,'game bracket');return dict(meta,bounds=[l,b],weights=w,certificates=1,exact=int(l==b))
    vals=[x[1] for x in v];need(all(a<=x<=b for x in vals),'witness bracket');out=dict(meta,status='feasible' if vals else 'undetermined',minimum=[a,min(vals) if vals else None],maximum=[max(vals) if vals else None,b],certificates=2,exact=int(bool(vals) and a==min(vals))+int(bool(vals) and b==max(vals)))
    if k=='dynamic_causal_discounted':
        o=j['model']['objective'];need(o.get('stage') and o['kind'] in ('mean','cvar') and 0<rat(o['discount'])<1,'discounted objective');lo,hi=score_range(o['score']);e=rat(o['discount'])**P.H;out['minimum']=[a+e*lo,min(vals)+e*hi if vals else None];out['maximum']=[max(vals)+e*lo if vals else None,b+e*hi];out['truncation_mass']=e;out['exact']=sum(l is not None and l==h for l,h in (out['minimum'],out['maximum']))
    return out

def fixed_summary(j):
    raw=j['model'];M=Model(raw['graph'],raw['worlds']);P,mu,R=M.chain(j['point'],raw['scores']);kind=raw['criterion'];a=rat(raw['alpha']);need(0<a<=1,'alpha');C=recurrent(P);Gs=[markov_gain_bias(P,[r[i] for r in R])[0] for i in range(len(R[0]))];L=defaultdict(Q)
    for c in C:
        g=[v[c[0]] for v in Gs];z=g[0] if kind=='stage' else max(g)-min(g) if kind=='spread' else g[0]-g[1];L[z]+=dot(mu,hit(P,c))
    need(kind in ('stage','spread','difference') and (kind!='stage' or len(R[0])==1) and (kind!='difference' or len(R[0])==2),'gain criterion');need(sum(L.values())==1,'gain law mass');b=raw['discount'];out=dict(states=len(P),classes=len(C),gain_law=sorted(L.items()),mean=sum(z*w for z,w in L.items()),cvar=cvar(L,a),certificates=2,exact=2)
    if b is not None:
        beta=rat(b);need(kind=='stage' and 0<beta<1,'discounted fixed mean');v=linear_solve([[Q(i==k)-beta*x for k,x in enumerate(r)] for i,r in enumerate(P)],[r[0] for r in R]);out['discounted_mean']=(1-beta)*dot(mu,v);out['certificates']+=1;out['exact']+=1
    return out

def separation_summary(raw):
    M=Model(raw['graph'],raw['worlds']);H=raw['horizon'];need(type(H)is int and 1<=H<=16,'graph horizon');P={}
    def key(t,w,n):return (t,'' if n in M.latent else w,n)
    for t in range(H):
        for n,d,r,T in M.sources:
            P[key(t,'',n)]={key(t-1,'',n)} if t and len(set(T[(t-1)%M.period]))>1 else set()
        for w in M.worlds:
            for n,d,i,ps,T in M.nodes:
                f=M.do[w][t%M.period].get(n);parents=[] if type(f)is int else ps if f is None else f[0];P[key(t,w,n)]={key(t-l,w,x) for x,l in parents if t>=l}
    groups=[]
    for g in ('left','right','given'):
        s=set()
        for t,w,n in raw[g]:need(type(t)is int and 0<=t<H and w in M.worlds and n in M.dom,'separation reference');s.add(key(t,w,n))
        groups.append(s)
    A,B,C=groups;need(A and B and not(A&B or A&C or B&C),'disjoint separation sets');anc=set(A|B|C);stack=list(anc)
    while stack:
        n=stack.pop()
        for p in P[n]-anc:anc.add(p);stack.append(p)
    adj={n:set() for n in anc}
    for n in anc:
        ps=P[n]&anc
        for p in ps:adj[n].add(p);adj[p].add(n)
        for p,q in combinations(ps,2):adj[p].add(q);adj[q].add(p)
    seen=set(A);stack=list(A)
    while stack:
        n=stack.pop()
        for p in adj[n]-seen-C:seen.add(p);stack.append(p)
    return dict(separated=not bool(seen&B),ancestral_nodes=len(anc),certificates=1,exact=1)

def profile_summary(j):
    raw=j['model'];n=len(raw['constraints']);need(1<=n<=5,'profile size');sub=[J for k in range(1,n+1) for J in combinations(range(n),k)];need(len(sub)==len(j['checks']),'profile coverage');R=[]
    for J,c in zip(sub,j['checks']):need(c['kind']=='dynamic_causal_audit' and canonical(c['model'])==canonical(raw|{'constraints':[raw['constraints'][i] for i in J]}),'profile binding');R.append(verify(c))
    L=[[max(r['bounds'][i] for J,r in zip(sub,R) if len(J)<=k) for i in (0,1)] for k in range(1,n+1)];a,b=L[-1];c,d=L[min(1,n-1)];return dict(levels=L,bounds=L[-1],collective_excess=[max(Z,a-d),b-c],certificates=len(R)+n,exact=sum(r['exact'] for r in R)+sum(l==h for l,h in L))

def verify(j):
    k=j['kind'];need(k in KINDS,'dynamic causal kind');r=coupling_summary(j) if k=='dynamic_causal_coupling' else global_summary(j) if k=='dynamic_causal_global_average' else fixed_summary(j) if k=='dynamic_causal_fixed' else separation_summary(j['model']) if k=='dynamic_causal_separation' else profile_summary(j) if k=='dynamic_causal_profile' else prefix_summary(j);need(canonical(r)==canonical(j['summary']),'dynamic causal summary mismatch');return r

def coupling_data(raw,point):
    """Relax cross-source independence, keep complete path marginals fixed."""
    M=Model(raw['graph'],raw['worlds']);p=M.point(point);H=raw['horizon'];need(type(H)is int and 1<=H<=16,'coupling horizon');laws=[];score=M.score(raw['score'],H)
    for n,d,r,T in M.sources:
        L={ (i,):v for i,v in enumerate(M.row(r,p)) if v }
        for t in range(1,H):
            L={h+(i,):v*w for h,v in L.items() for i,w in enumerate(M.row(T[(t-1)%M.period][h[-1]],p)) if w};need(len(L)<=4096,'source path limit')
        laws.append(L)
    need(prod(len(L) for L in laws)<=4096,'joint path limit');W=list(product(*[list(L) for L in laws]));c=[];base=[]
    for words in W:
        prev=M.base;hist=[]
        for t in range(H):
            u=tuple(w[t] for w in words);prev=M.step(u,prev,t%M.period);hist.append(M.snapshot(u,prev))
        c.append(eval_score(score,hist));base.append(prod(L[w] for L,w in zip(laws,words)))
    A=[[O]*len(W)];b=[O]
    for i,L in enumerate(laws):
        for w,v in L.items():A.append([Q(x[i]==w) for x in W]);b.append(v)
    need(len(A)*len(W)<=2000000,'coupling LP work limit');return (c,A,b,[],[]),dot(c,base)

def coupling_summary(j):
    from .structural_multiworld_contract import lpcheck
    P,v=coupling_data(j['model'],j['point']);c,A,b,B,d=P;lo=lpcheck(P,j['minimum']);hi=lpcheck(([-x for x in c],A,b,B,d),j['maximum']);need(lo[0]<=v<=-hi[0],'relaxation hierarchy');return dict(factored=v,minimum=lo,maximum=[-hi[1],-hi[0]],paths=len(c),certificates=3,exact=1+int(lo[0]==lo[1])+int(hi[0]==hi[1]))

def affine_chain_data(raw):
    """One uncertain probability row, used at most once per time slice.
    Common reachable state set plus dummy initial state embeds affine initialization.
    """
    M=Model(raw['graph'],raw['worlds']);need(len(M.dims)==1 and M.dims[0]<=6,'average: exactly one parameter block <=6');d=M.dims[0];name=M.pnames[0];need(sum(s[2]==name for s in M.sources)<=1 and all(sum(any(row==name for row in s[3][t]) for s in M.sources)<=1 for t in range(M.period)),'average: at most one parameter draw per phase');scores=[M.score(s,1) for s in raw['scores']];need(1<=len(scores)<=6,'average score count');
    def draws(rows,p):return [(tuple(x[0] for x in a),prod(x[1] for x in a)) for a in product(*[[(i,w) for i,w in enumerate(M.row(r,p)) if w] for r in rows])]
    def nexts(state,p):
        if state is None:ph=0;prev=M.base;rows=[s[2] for s in M.sources]
        else:
            old,u,prev=state;ph=(old+1)%M.period;rows=[s[3][old][u[i]] for i,s in enumerate(M.sources)]
        out=defaultdict(Q)
        for u,w in draws(rows,p):out[(ph,u,M.step(u,prev,ph))]+=w
        return out
    states=[None];seen={None};R=[];center=M.center()
    for s in states:
        need(len(states)<=12,'average reachable state cap 12 including initial');R.append([Z]*len(scores) if s is None else [eval_score(v,(M.snapshot(s[1],s[2]),)) for v in scores]);
        for q in nexts(s,center):
            if q not in seen:states.append(q);seen.add(q);need(len(states)<=12,'average reachable state cap 12 including initial')
    need(all(0<=x<=1 for r in R for x in r),'average scores in [0,1]');obj=raw['objective'];criterion=raw['criterion'];need(obj in ('stage','spread','difference','max_regret'),'average objective');need((obj=='stage' and len(scores)==1) or (obj=='difference' and len(scores)==2) or (obj in ('spread','max_regret') and len(scores)>=2),'average score dimension');need(criterion in ('average_stage','limit','limit_cvar'),'average criterion')
    if obj=='stage':R=[[r[0],Z] for r in R];obj='difference'
    Ps=[]
    for v in M.root[0]:
        rows=[nexts(s,(v,)) for s in states];Ps.append([[r.get(s,Z) for s in states] for r in rows])
    return dict(transitions=Ps,rewards=R,initial=[O]+[Z]*(len(states)-1)),obj

def global_summary(j):
    from .global_average_contract import verify as verify_average
    raw=j['model'];D,obj=affine_chain_data(raw);inner=j['inner'];need(inner['kind']=='parametric_global_average' and canonical(inner['model'])==canonical(D) and inner['objective']==obj and inner['criterion']==raw['criterion'] and rat(inner['alpha'])==rat(raw['alpha']) and rat(inner['threshold'])==0,'average inner binding');v=verify_average(inner);return dict(v,parameter=next(iter(raw['graph']['parameters'])))
