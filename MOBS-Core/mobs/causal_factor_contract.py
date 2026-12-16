"""Finite causal DAGs with independent latent response factors.
Rational, replayable product-simplex subdivision; no numerical dependencies.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from collections import defaultdict
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .structural_multiworld_contract import lpcheck, dot
Z=Q(0); ONE=Q(1)
KINDS={'causal_factor_audit','causal_factor_bounds','causal_factor_profile','causal_factor_relaxation','causal_factor_game','causal_factor_evaluate','causal_factor_separation','causal_factor_linear'}

def interval(x):
    if isinstance(x,list):
        need(len(x)==2,'interval length');a,b=map(rat,x)
    else:a=b=rat(x)
    need(a<=b,'interval order');return a,b

def dist_to(v,a,b):return max(Z,a-v,v-b)
def unit(n,i):return tuple(Q(j==i) for j in range(n))
def meanpoint(V):return tuple(sum(row[j] for row in V)/len(V) for j in range(len(V[0])))

class Model:
    def __init__(self,graph,worlds):
        need(isinstance(graph,dict) and set(graph)=={'sources','nodes'},'graph fields');src=graph['sources'];nodes=graph['nodes'];need(isinstance(src,list) and 1<=len(src)<=8 and isinstance(nodes,list) and 1<=len(nodes)<=16,'graph dimensions')
        self.names={};self.sources=[];self.nodes=[];self.dom={};self.fixed=[]
        for s in src:
            need(set(s)=={'name','size','law'},'source fields');n=s['name'];d=s['size'];need(isinstance(n,str) and n and n not in self.dom and type(d)is int and 1<=d<=8,'source name / size');self.dom[n]=d;self.sources.append(n);self.fixed.append(None if s['law'] is None else tuple(simplex(s['law'],d)))
        for s in nodes:
            need(set(s)=={'name','size','parents','table'},'node fields');n=s['name'];d=s['size'];p=s['parents'];t=s['table'];need(isinstance(n,str) and n and n not in self.dom and type(d)is int and 1<=d<=8 and isinstance(p,list) and len(set(p))==len(p) and all(x in self.dom for x in p),'DAG topological order / parent names');dims=tuple(self.dom[x] for x in p);need(isinstance(t,list) and len(t)==prod(dims) and len(t)<=4096 and all(type(i)is int and 0<=i<d for i in t),'mechanism table');self.nodes.append((n,p,dict(zip(product(*(range(k) for k in dims)),t))));self.dom[n]=d
        self.dims=tuple(self.dom[x] for x in self.sources);need(prod(self.dims)<=1024,'latent assignment limit');self.types=tuple(product(*(range(k) for k in self.dims)));self.endogenous=set(n for n,_,_ in self.nodes)
        need(isinstance(worlds,dict) and 1<=len(worlds)<=16,'world count');self.worlds=worlds
        for w,do in worlds.items():
            need(isinstance(w,str) and w and isinstance(do,dict) and all(n in self.endogenous and type(v)is int and 0<=v<self.dom[n] for n,v in do.items()),'intervention')
        self.out=[]
        for u in self.types:
            worlds_out={}
            for w,do in worlds.items():
                v=dict(zip(self.sources,u))
                for n,p,t in self.nodes:v[n]=do[n] if n in do else t[tuple(v[k] for k in p)]
                worlds_out[w]=v
            self.out.append(worlds_out)
        self.root=tuple((f,) if f is not None else tuple(unit(d,i) for i in range(d)) for d,f in zip(self.dims,self.fixed))
    def event(self,e):
        need(isinstance(e,dict),'event conjunction');
        for w,a in e.items():need(w in self.worlds and isinstance(a,dict) and all(n in self.dom and type(v)is int and 0<=v<self.dom[n] for n,v in a.items()),'event scope / value')
        return tuple(Q(all(o[w][n]==v for w,a in e.items() for n,v in a.items())) for o in self.out)
    def score(self,q):
        need(isinstance(q,dict) and set(q)<={'constant','terms'} and 'terms' in q and isinstance(q['terms'],list) and len(q['terms'])<=128,'score fields');z=[rat(q.get('constant',0))]*len(self.types)
        for t in q['terms']:
            need(set(t)=={'weight','event'},'term fields');v=rat(t['weight']);z=[a+v*b for a,b in zip(z,self.event(t['event']))]
        return tuple(z)
    def point(self,p):
        need(isinstance(p,(list,tuple)) and len(p)==len(self.dims),'factor point dimension');v=tuple(tuple(simplex(list(x),d)) for x,d in zip(p,self.dims));need(all(f is None or x==f for x,f in zip(v,self.fixed)),'fixed source law');return v
    def law(self,p):return tuple(prod(p[i][u[i]] for i in range(len(p))) for u in self.types)
    def moment_constraints(self,cs):
        need(isinstance(cs,list) and len(cs)<=32,'constraint count');out=[]
        for c in cs:
            need(set(c) in ({'score','target'},{'independence','target'}),'constraint fields');a,b=interval(c['target'])
            if 'score' in c:v=self.score(c['score'])
            else:
                e=c['independence'];need(isinstance(e,dict) and set(e)=={'left','right','given'},'CI event fields');l=self.event(e['left']);r=self.event(e['right']);g=self.event(e['given']);v=dict(ci=(tuple(x*y*z for x,y,z in zip(l,r,g)),g,tuple(x*z for x,z in zip(l,g)),tuple(y*z for y,z in zip(r,g))))
            out.append((v,a,b))
        return out

def split(cell):
    edges=[(sum((x-y)**2 for x,y in zip(a,b)),i,j,k) for i,V in enumerate(cell) for j,a in enumerate(V) for k,b in enumerate(V) if j<k]
    if not edges:return None
    d,i,j,k=max(edges);need(d>0,'nondegenerate simplex');V=cell[i];mid=tuple((x+y)/2 for x,y in zip(V[j],V[k]));a=list(V);b=list(V);a[j]=mid;b[k]=mid;left=list(cell);right=list(cell);left[i]=tuple(a);right[i]=tuple(b);return tuple(left),tuple(right)

class Problem:
    def __init__(self,raw,kind):
        self.model=Model(raw['graph'],raw['worlds']);self.kind=kind;self.cs=self.model.moment_constraints(raw['constraints']);self.cache={};self.components={};self.work=0;self.obj=None;self.evidence=None;self.alpha=None
        if kind in ('bounds','evaluate'):
            o=raw['objective'];need(isinstance(o,dict) and o.get('kind') in ('mean','conditional','cvar'),'objective');self.obj=self.model.score(o['score']);self.type=o['kind']
            if self.type=='conditional':
                self.evidence=self.model.event(o['evidence']);a=rat(o['minimum_evidence']);need(0<a<=1,'positive evidence floor');self.cs.append((self.evidence,a,ONE));self.obj=tuple(x*y for x,y in zip(self.obj,self.evidence))
            if self.type=='cvar':
                self.alpha=rat(o['alpha']);need(0<self.alpha<=1,'CVaR tail mass');self.support=tuple(sorted(set(self.obj)));need(len(self.support)<=64,'CVaR support limit')
        if kind=='game':self.scores=[self.model.score(s) for s in raw['scores']];need(1<=len(self.scores)<=32,'game decision count')
    def values(self,p):
        if p in self.cache:return self.cache[p]
        self.work+=len(self.model.types);need(self.work<=12000000,'factor evaluation work limit');law=self.model.law(p);parts=tuple(tuple(dot(x,law) for x in v['ci']) if isinstance(v,dict) else (dot(v,law),) for v,a,b in self.cs);self.components[p]=parts;m=tuple(v[0] if len(v)==1 else v[0]*v[1]-v[2]*v[3] for v in parts)
        if self.kind=='audit':o=max((dist_to(v,a,b) for v,(_,a,b) in zip(m,self.cs)),default=Z);extra=None
        elif self.kind=='game':o=tuple(dot(v,law) for v in self.scores);extra=None
        elif self.type=='conditional':
            d=dot(self.evidence,law);n=dot(self.obj,law);o=n/d if d else None;extra=None
        elif self.type=='cvar':
            e=tuple(t+sum(p*max(Z,z-t) for p,z in zip(law,self.obj))/self.alpha for t in self.support);o=min(e);extra=e
        else:o=dot(self.obj,law);extra=None
        self.cache[p]=(m,o,extra);return self.cache[p]
    def feasible(self,p):return all(a<=v<=b for v,(_,a,b) in zip(self.values(p)[0],self.cs))
    def cell(self,cell,weights=None):
        pts=list(product(*cell));v=[self.values(p) for p in pts];ranges=[]
        for i,(c,a,b) in enumerate(self.cs):
            if isinstance(c,dict):
                L=[min(self.components[p][i][j] for p in pts) for j in range(4)];H=[max(self.components[p][i][j] for p in pts) for j in range(4)];ranges.append((L[0]*L[1]-H[2]*H[3],H[0]*H[1]-L[2]*L[3]))
            else:ranges.append((min(r[0][i] for r in v),max(r[0][i] for r in v)))
        if self.kind=='audit':return (max((max(Z,a-h,l-b) for (l,h),(_,a,b) in zip(ranges,self.cs)),default=Z),max((max(dist_to(l,a,b),dist_to(h,a,b)) for (l,h),(_,a,b) in zip(ranges,self.cs)),default=Z))
        if any(h<a or l>b for (l,h),(_,a,b) in zip(ranges,self.cs)):return None
        if self.kind=='game':z=[dot(weights,r[1]) for r in v];return min(z),max(z)
        if self.type=='cvar':return min(r[1] for r in v),min(max(r[2][j] for r in v) for j in range(len(self.support)))
        z=[r[1] for r in v if r[1] is not None];need(z,'positive evidence possible');return min(z),max(z)

def cover(P,splits,weights=None):
    need(isinstance(splits,list) and len(splits)<=2047 and len(set(splits))==len(splits) and all(isinstance(s,str) and len(s)<=20 and set(s)<={'0','1'} for s in splits),'subdivision tree');todo=set(splits);leaves=[];stack=[('',P.model.root)]
    while stack:
        key,cell=stack.pop()
        if key in todo:
            todo.remove(key);ch=split(cell);need(ch is not None,'split point');stack.extend([(key+'1',ch[1]),(key+'0',ch[0])])
        else:
            v=P.cell(cell,weights)
            if v is not None:leaves.append(v)
    need(not todo,'unreachable split');return leaves

def summary(job):
    k=job['kind'];kind=k.removeprefix('causal_factor_');raw=job['model'];P=Problem(raw,kind);M=P.model
    if kind=='evaluate':
        p=M.point(job['point']);m,o,_=P.values(p);need(o is not None,'undefined conditional');return dict(value=o,moments=m,feasible=P.feasible(p),certificates=1,exact=1)
    if kind=='game':
        w=simplex(job['weights'],len(P.scores));leaves=cover(P,job['splits'],w);pts=[M.point(x) for x in job['points']];need(1<=len(pts)<=256 and all(P.feasible(p) for p in pts),'game feasible laws');prior=simplex(job['prior'],len(pts));need(leaves,'game cover empty');lo=min(sum(q*P.values(p)[1][i] for p,q in zip(pts,prior)) for i in range(len(w)));hi=max(h for l,h in leaves);need(lo<=hi,'game bracket');return dict(bounds=[lo,hi],weights=w,leaves=len(leaves),certificates=1,exact=int(lo==hi))
    leaves=cover(P,job['splits']);pts=[M.point(x) for x in job['points']];need(len(pts)<=2,'witness count');need(all(kind=='audit' or P.feasible(p) for p in pts),'infeasible witness');v=[P.values(p)[1] for p in pts]
    if kind=='audit':
        need(leaves and v,'audit witness');l=min(a for a,b in leaves);u=min(v);need(l<=u,'audit bracket');return dict(bounds=[l,u],status='compatible' if u==0 else 'incompatible' if l>0 else 'undetermined',leaves=len(leaves),certificates=1,exact=int(l==u))
    if not leaves:
        need(not pts,'empty cover with witness');return dict(status='infeasible',minimum=None,maximum=None,leaves=0,certificates=1,exact=1)
    l=min(a for a,b in leaves);h=max(b for a,b in leaves);need(not v or all(l<=x<=h for x in v),'bound witness');return dict(status='feasible' if v else 'undetermined',minimum=[l,min(v) if v else None],maximum=[max(v) if v else None,h],leaves=len(leaves),certificates=2,exact=int(bool(v) and l==min(v))+int(bool(v) and h==max(v)))

def profile_summary(job):
    raw=job['model'];n=len(raw['constraints']);need(1<=n<=6,'profile constraint count');checks=job['checks'];J=[s for k in range(1,n+1) for s in combinations(range(n),k)];need(len(J)==len(checks),'profile coverage');r=[]
    for s,c in zip(J,checks):
        need(c['kind']=='causal_factor_audit' and canonical(c['model'])==canonical(raw|{'constraints':[raw['constraints'][i] for i in s]}),'profile binding');r.append(verify(c))
    levels=[[max(v['bounds'][i] for s,v in zip(J,r) if len(s)<=k) for i in (0,1)] for k in range(1,n+1)];a,b=levels[-1];c,d=levels[min(1,n-1)];return dict(levels=levels,bounds=[a,b],collective_excess=[max(Z,a-d),b-c],certificates=len(r)+len(levels),exact=sum(v['exact'] for v in r)+sum(a==b for a,b in levels))

def relaxation_lp(raw):
    M=Model(raw['graph'],raw['worlds']);cs=M.moment_constraints(raw['constraints']);need(all(not isinstance(v,dict) for v,a,b in cs),'joint LP relaxation accepts linear moments only');n=len(M.types);A=[[ONE]*n];b=[ONE]
    for i,f in enumerate(M.fixed):
        if f is not None:
            for j,p in enumerate(f):A.append([Q(u[i]==j) for u in M.types]);b.append(p)
    # Scale slack to [0,1], preserving arbitrary signed moments and targets.
    scale=max([ONE]+[max(abs(a-min(v)),abs(b-max(v)),abs(a-max(v)),abs(b-min(v))) for v,a,b in cs]);B=[];d=[]
    for v,a,b0 in cs:B.extend([list(v)+[-scale],[-x for x in v]+[-scale]]);d.extend([b0,-a])
    return ([Z]*n+[scale],[r+[Z] for r in A],b,B,d)

def separation_summary(raw):
    M=Model(raw['graph'],raw['worlds']);# root nodes shared, endogenous nodes copied per world
    def key(w,n):return ('',n) if n in M.sources else (w,n)
    parents={('',n):set() for n in M.sources}
    for w,do in M.worlds.items():
        for n,p,_ in M.nodes:parents[w,n]=set() if n in do else {key(w,x) for x in p}
    def parse_refs(R):
        need(isinstance(R,list) and all(isinstance(x,list) and len(x)==2 and x[0] in M.worlds and x[1] in M.dom for x in R),'separation references');return {key(w,n) for w,n in R}
    A,B,C=map(parse_refs,(raw['left'],raw['right'],raw['given']));need(A and B and not (A&B or A&C or B&C),'disjoint separation sets');anc=A|B|C;stack=list(anc)
    while stack:
        for p in parents[stack.pop()]:
            if p not in anc:anc.add(p);stack.append(p)
    G={x:set() for x in anc}
    for x in anc:
        p=parents[x]
        for y in p:G[x].add(y);G[y].add(x)
        for y,z in combinations(sorted(p),2):G[y].add(z);G[z].add(y)
    seen=set(A);front=list(A);prev={x:None for x in A};end=None
    while front:
        x=front.pop(0)
        if x in B:end=x;break
        for y in sorted(G[x]-seen-C):seen.add(y);prev[y]=x;front.append(y)
    path=[]
    while end is not None:path.append(end);end=prev[end]
    return dict(d_separated=not path,ancestral_moral_path=list(reversed(path)),certificates=1,exact=1)

def linear_lp(raw):
    M=Model(raw['graph'],raw['worlds']);C=M.moment_constraints(raw['constraints']);need(all(not isinstance(v,dict) for v,a,b in C),'linear reduction requires linear moments');pts=list(product(*M.root));laws=[M.law(p) for p in pts];need(len(laws)*len(M.types)<=1048576,'linear work limit');v=M.score(raw['score']);c=[dot(v,p) for p in laws];n=len(c);B=[];d=[]
    for v,a,b in C:
        row=[dot(v,p) for p in laws];B.extend([row,[-x for x in row]]);d.extend([b,-a])
    return (c,[[ONE]*n],[ONE],B,d),sum(f is None and d>1 for f,d in zip(M.fixed,M.dims))<=1 or not C

def linear_summary(job):
    P,isexact=linear_lp(job['model']);c,A,b,B,d=P;lo=lpcheck(P,job['minimum']);hi=lpcheck(([-x for x in c],A,b,B,d),job['maximum']);return dict(minimum=lo,maximum=[-hi[1],-hi[0]],factor_exact=isexact,interpretation='exact_reduction' if isexact else 'convex_outer_relaxation',certificates=2,exact=(int(lo[0]==lo[1])+int(hi[0]==hi[1])) if isexact else 0,relaxation_exact=int(lo[0]==lo[1])+int(hi[0]==hi[1]))

def verify(job):
    need(job['kind'] in KINDS,'causal factor kind')
    if job['kind']=='causal_factor_linear':r=linear_summary(job)
    elif job['kind']=='causal_factor_separation':r=separation_summary(job['model'])
    elif job['kind']=='causal_factor_profile':r=profile_summary(job)
    elif job['kind']=='causal_factor_relaxation':
        l,u=lpcheck(relaxation_lp(job['model']),job['certificate']);l=max(Z,l);r=dict(bounds=[l,u],status='compatible' if u==0 else 'incompatible' if l>0 else 'undetermined',certificates=1,exact=int(l==u))
    else:r=summary(job)
    need(canonical(r)==canonical(job['summary']),'causal factor summary mismatch');return r
