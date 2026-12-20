"""Pure rational model and bounded McCormick LP; no numerical dependencies.
All inequalities A x <= b; all variables have finite rational bounds.
"""
from fractions import Fraction as Q
from .common import model, encode, need


def specification(phases, functions, states, scales, objective, alpha, beta):
    need(type(states) is int and 1<=states<=8, 'state budget 1..8')
    need(objective in ('risk','obstruction'), 'objective')
    need(1<=len(phases)<=4 and 1<=len(functions)<=4,'phase/function limit')
    if scales is None: scales=[[1]*len(g) for g in functions]
    need(len(scales)==len(functions),'scale alignment')
    P,G,S=[],[],[]
    for g,s in zip(functions,scales):
        k,g,s=model(phases[0],g,s);G.append(g);S.append(s)
    for p in phases:P.append(model(p,G[0],S[0])[0])
    n,m=len(P[0]),len(P[0][0]);need(n<=12 and m<=12 and all(len(k[0])==m for k in P),'global dimension limit')
    need(n*len(P)*len(G)*states<=512,'global LP size limit')
    A=None if alpha is None else Q(alpha);B=None if beta is None else Q(beta)
    need((A is None or A>=0) and (B is None or B>=0),'negative cap')
    return P,G,S,states,A,B


def root_box(m,r):return [(Q(0),Q(1))]*(m*r)

def split_box(box,j,mid):
    need(type(j) is int and 0<=j<len(box),'split index');l,u=box[j];mid=Q(mid);need(l<mid<u,'split interior')
    a=list(box);b=list(box);a[j]=(l,mid);b[j]=(mid,u);return a,b

def simplex_empty(box,r):
    return any(sum(l for l,u in box[j:j+r])>1 or sum(u for l,u in box[j:j+r])<1 for j in range(0,len(box),r))

def center(box,r,proposal=None):
    need(not simplex_empty(box,r),'empty encoder box');E=[]
    for v in range(len(box)//r):
        row=box[v*r:(v+1)*r];a=[(l+u)/2 if proposal is None else min(u,max(l,Q(proposal[v*r+j]))) for j,(l,u) in enumerate(row)]
        d=1-sum(a)
        for j,(l,u) in enumerate(row):
            z=min(d,u-a[j]) if d>=0 else max(d,l-a[j]);a[j]+=z;d-=z
        need(d==0,'projection');E.append(a)
    return E

def qbounds(P,box,r):
    # tight coordinate bounds within each independent row simplex
    m=len(box)//r;lo=[];hi=[]
    for v in range(m):
        row=box[v*r:(v+1)*r];lo.append([max(l,1-sum(u1 for h,(l1,u1) in enumerate(row) if h!=j)) for j,(l,u) in enumerate(row)]);hi.append([min(u,1-sum(l1 for h,(l1,u1) in enumerate(row) if h!=j)) for j,(l,u) in enumerate(row)])
    return [[[(sum(k[v]*lo[v][j] for v in range(m)),sum(k[v]*hi[v][j] for v in range(m))) for j in range(r)] for k in p] for p in P]

def constant(g,s):
    z=max((abs(g[i]-g[j])/(s[i]+s[j]) for i in range(len(g)) for j in range(len(g))),default=Q(0));a=max(x-z*y for x,y in zip(g,s));return a,z

def local_bounds(G,S,caps,qb,actions,r):
    """Upper on optimal local risk of each task throughout box (cap only on admissible encoders)."""
    R=[]
    for f,(g,s) in enumerate(zip(G,S)):
        row=[];_,C=constant(g,s)
        for t,b in enumerate(qb):
            a=list(map(Q,actions[f][t]));need(len(a)==r and all(min(g)<=x<=max(g) for x in a),'local bound action')
            # for any probability row with q_j<=u_j, risk <= sum u_j loss;
            # also bounded by maximum loss of that fixed action.
            W=max(min(sum(u*abs(x-y)/z for (l,u),x in zip(B,a)),max(abs(x-y)/z for x in a)) for B,y,z in zip(b,g,s))
            row.append(min(C,W) if caps[f][t] is None else min(C,W,caps[f][t]))
        R.append(row)
    return R

class LP:
    def __init__(self):self.bounds=[];self.rows=[];self.c=[]
    def var(self,l=0,u=1,c=0):
        i=len(self.bounds);self.bounds.append((Q(l),Q(u)));self.c.append(Q(c));return i
    def le(self,terms,b):
        row={}
        for j,x in terms:row[j]=row.get(j,Q(0))+Q(x)
        self.rows.append(({j:x for j,x in row.items() if x},Q(b)))
    def eq(self,terms,b):
        self.le(terms,b);self.le([(j,-x) for j,x in terms],-b)
    def lower(self,y):
        y=list(map(Q,y));need(len(y)==len(self.rows) and all(x>=0 for x in y),'LP multiplier contract');v=list(self.c);z=Q(0)
        for w,(row,b) in zip(y,self.rows):
            if w:
                z-=w*b
                for j,a in row.items():v[j]+=w*a
        return z+sum(min(c*l,c*u) for c,(l,u) in zip(v,self.bounds))
    def phase_one(self):
        p=LP();p.bounds=list(self.bounds);p.c=[Q(0)]*len(self.c)
        # All original variables have finite bounds: one common slack suffices.
        W=max([Q(0)]+[sum(max(a*self.bounds[j][0],a*self.bounds[j][1]) for j,a in row.items())-b for row,b in self.rows]);z=p.var(0,W,1)
        for row,b in self.rows:p.le(list(row.items())+[(z,-1)],b)
        return p

def relaxation(P,G,S,r,caps,objective,box,actions):
    n,m=len(P[0]),len(P[0][0]);L=LP();E=[[L.var(*box[v*r+j]) for j in range(r)] for v in range(m)]
    for row in E:L.eq([(j,1) for j in row],1)
    qb=qbounds(P,box,r);q=[]
    for t,K in enumerate(P):
        q.append([])
        for i,k in enumerate(K):
            row=[]
            for j in range(r):
                z=L.var(*qb[t][i][j]);L.eq([(z,1)]+[(E[v][j],-k[v]) for v in range(m)],0);row.append(z)
            q[t].append(row)
    M=max((max(g)-min(g))/s for g,ss in zip(G,S) for s in ss);z=L.var(0,M,1)
    upper=local_bounds(G,S,caps,qb,actions,r) if objective=='obstruction' else [[Q(0)]*len(P) for g in G]
    def group(f,ts,local):
        g,s=G[f],S[f];span=max(g)-min(g);a=[L.var() for j in range(r)]
        for t in ts:
            for i in range(n):
                terms=[];h=(g[i]-min(g))/span if span else Q(0)
                for j in range(r):
                    l,u=qb[t][i][j];p=q[t][i][j];x=a[j];w=L.var(0,u);d=L.var()
                    # McCormick for w=p*x, p in [l,u], x in [0,1].
                    L.le([(x,l),(w,-1)],0)
                    L.le([(p,1),(x,u),(w,-1)],u)
                    L.le([(w,1),(x,-u)],0)
                    L.le([(w,1),(p,-1),(x,-l)],-l)
                    L.le([(w,1),(p,-h),(d,-1)],0);L.le([(w,-1),(p,h),(d,-1)],0)
                    terms.append((d,span/s[i]))
                if local:L.le(terms,caps[f][t])
                else:L.le(terms+[(z,-1)],upper[f][t])
    for f in range(len(G)):
        group(f,range(len(P)),False)
        for t in range(len(P)):
            if caps[f][t] is not None:group(f,[t],True)
    return L,upper

def derive_caps(G,S,base,alpha,beta):
    caps=[]
    for f,g in enumerate(G):
        row=[]
        for D,U in base[f]['local']:
            if alpha is not None:need(D==U,'alpha requires exact original local optima')
            a= D+alpha if alpha is not None else None
            row.append(beta if a is None else a if beta is None else min(a,beta))
        caps.append(row)
    return caps

def conservation(base,upper,objective):
    if objective=='risk':return max(x['joint'][0] for x in base)
    return max([Q(0)]+[b['joint'][0]-max(u-d for u,(d,v) in zip(row,b['local'])) for b,row in zip(base,upper)])

def feasible_upper(reports,caps):
    if any(c is not None and U>c for b,row in zip(reports,caps) for (D,U),c in zip(b['local'],row)):return None
    return max(x['joint'][1] for x in reports)

def dense(lp,sparse):
    y=[Q(0)]*len(lp.rows);seen=set()
    for i,v in sparse:
        need(type(i) is int and 0<=i<len(y) and i not in seen and Q(v)>0,'sparse LP multipliers');seen.add(i);y[i]=Q(v)
    return y


def zero_conflict_groups(P,G,caps):
    """Return complete multipartite partition of zero-cap conflicts, or None.
    None also covers a symbol with intrinsic ambiguity; LP handles it.
    """
    m=len(P[0][0]);edges=[set() for v in range(m)]
    for f,g in enumerate(G):
        for t,K in enumerate(P):
            if caps[f][t]!=0:continue
            T=[{g[i] for i,row in enumerate(K) if row[v]>0} for v in range(m)]
            if any(len(a)>1 for a in T):return None
            for v in range(m):
                for w in range(v):
                    if T[v] and T[w] and T[v]!=T[w]:edges[v].add(w);edges[w].add(v)
    # Nonadjacency classes must have identical open neighborhoods.
    groups={}
    for v,e in enumerate(edges):groups.setdefault(tuple(sorted(e)),[]).append(v)
    parts=list(groups.values())
    for a in range(len(parts)):
        for b in range(a):
            if any(w not in edges[v] for v in parts[a] for w in parts[b]):return None
    return parts

def group_encoder(groups,m,r):
    need(len(groups)==r,'group encoder states');return [[Q(int(v in group)) for group in groups] for v in range(m)]

def excluded(I,caps):return any(c is not None and d>c for f,row in zip(I,caps) for (d,u),c in zip(f['local'],row))

def deterministic_summary(C,I,caps,m,r):
    from itertools import product
    seen={};lo=[];hi=[]
    for j,x in enumerate(C):
        E=[list(map(Q,row)) for row in x['E']]
        if all(all(v in (0,1) for v in row) for row in E):
            key=tuple(row.index(1) for row in E);seen[key]=j
            if not excluded(I[j],caps):lo.append(max(f['joint'][0] for f in I[j]))
            U=feasible_upper(I[j],caps)
            if U is not None:hi.append(U)
    need(r**m<=256 and set(seen)==set(product(range(r),repeat=m)),'deterministic reference coverage')
    return [min(lo,default=None),min(hi,default=None)]

def binary_triangle_bound(G,S,r,objective):
    """Two-state shared decoder: three corners of the binary square force >= 1/3.
    The proof in ITERACAO_4 applies to any stochastic input kernel.
    """
    if objective!='risk' or r!=2:return Q(0)
    for f in range(len(G)):
        for h in range(f):
            if not (set(G[f])<={0,1} and set(G[h])<={0,1}):continue
            patterns={(a,b) for a,b,s,t in zip(G[f],G[h],S[f],S[h]) if s==t==1}
            if len(patterns)>=3:return Q(1,3)
    return Q(0)
