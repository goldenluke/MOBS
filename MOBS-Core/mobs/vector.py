"""LP proposals and exact balanced decomposition for polyhedral convex losses."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb,prod
from .protocol import need
from .vector_contract import model,dot,losses,nullvector

def solve(K,g,s=None,norm='l1',directions=None,facets=None):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    K,g,s,F=model(K,g,s,norm,directions,facets);n,m,r=len(g),len(K[0]),len(g[0]);edges=[(i,v) for i in range(n) for v in range(m) if K[i][v]];N=m*r+len(edges)+1
    rr=[];cc=[];vv=[];rhs=[];pos={}
    def add(j,c,x):
        if x:rr.append(j);cc.append(c);vv.append(float(x))
    for e,(i,v) in enumerate(edges):
        for h,(u,b) in enumerate(F[i]):
            j=len(rhs);pos[i,v,h]=j;rhs.append(float(dot(u,g[i])-b));add(j,m*r+e,-1)
            for d,x in enumerate(u):add(j,v*r+d,x)
    start=len(rhs);rhs.extend([0]*n)
    for e,(i,v) in enumerate(edges):add(start+i,m*r+e,K[i][v]/s[i])
    for i in range(n):add(start+i,N-1,-1)
    c=np.zeros(N);c[-1]=1
    opt=linprog(c,A_ub=coo_matrix((vv,(rr,cc)),shape=(len(rhs),N)).tocsr(),b_ub=rhs,bounds=[(None,None)]*(N-1)+[(None,None)],method='highs',options={'time_limit':60.})
    if not opt.success:raise RuntimeError(opt.message)
    best=None
    for den in (1000,1000000,100000000,10000000000):
        rat=lambda x:Q(float(x)).limit_denominator(den)
        a=[[rat(x) for x in opt.x[v*r:(v+1)*r]] for v in range(m)];p=[rat(max(0.,-x)) for x in opt.ineqlin.marginals[start:]]
        Z=[(i,v,h,rat(max(0.,-opt.ineqlin.marginals[j]))) for (i,v,h),j in pos.items()];Z=[z for z in Z if z[-1]]
        if not sum(p):continue
        mass=sum(p);p=[x/mass for x in p];Z=[(i,v,h,z/mass) for i,v,h,z in Z]
        from .verify_vector import dual_value
        try:D=dual_value(K,g,s,F,p,Z)
        except ValueError:continue
        U=max(losses(K,g,s,F,a));need(D<=U,'duality')
        if best is None or U-D<best['U']-best['D']:best=dict(a=a,p=p,z=Z,D=D,U=U)
        if D==U:break
    if best is None:
        a=[[Q(float(x)).limit_denominator(1000000) for x in opt.x[v*r:(v+1)*r]] for v in range(m)];p=[Q(1,n)]*n;Z=[(i,v,next(h for h,(u,b) in enumerate(F[i]) if not any(u) and b==0),p[i]*K[i][v]/s[i]) for i,v in edges];best=dict(a=a,p=p,z=Z,D=Q(0),U=max(losses(K,g,s,F,a)))
    return best

def decompose(K,g,s,F,cert):
    """Conformal decomposition of each column's facet measure. Only exact certificates."""
    need(cert['D']==cert['U'],'exact certificate required');r=len(g[0]);out=[]
    for v in range(len(K[0])):
        rows={}
        for i,w,h,z in cert['z']:
            if w==v:rows.setdefault(i,[]).append((h,z))
        I=sorted(rows);mass={i:sum(z for h,z in rows[i]) for i in I};grad={i:[sum(z*F[i][h][0][d] for h,z in rows[i])/mass[i] for d in range(r)] for i in I};rem=mass.copy()
        while any(rem.values()):
            active=[i for i in I if rem[i]];y={i:rem[i] for i in active}
            while len(active)>1:
                z=nullvector([[Q(1)]+grad[i] for i in active])
                if z is None:break
                step=min(y[i]/d for i,d in zip(active,z) if d>0)
                for i,d in zip(active,z):y[i]-=step*d
                active=[i for i in active if y[i]]
            factor=min(rem[i]/y[i] for i in active);Z=[]
            for i in active:
                take=factor*y[i];rem[i]-=take
                Z.extend((i,h,z*take/mass[i]) for h,z in rows[i])
            c=sum(z*(F[i][h][1]-dot(F[i][h][0],g[i])) for i,h,z in Z);need(c>=0,'negative component');out.append(dict(v=v,z=Z,weight=c))
    return out

def audit(K,g,s=None,norm='l1',directions=None,facets=None,mode='full',threshold=0):
    K,g,s,F=model(K,g,s,norm,directions,facets);n=len(g);need(mode in ('global','full') and (mode!='full' or n<=10),'vector mode/full limit');J=[tuple(range(n))] if mode=='global' else [j for k in range(1,n+1) for j in combinations(range(n),k)];C={}
    for j in J:
        C[','.join(map(str,j))]=solve([K[i] for i in j],[g[i] for i in j],[s[i] for i in j],facets=[F[i] for i in j])
    graphs=[]
    if mode=='full' and all(x['D']==x['U'] for x in C.values()):
        for k in range(1,n+1):
            key=max((','.join(map(str,j)) for j in J if len(j)<=k),key=lambda key:(C[key]['D'],key));j=tuple(map(int,key.split(',')));graphs.append(dict(k=k,subset=key,components=decompose([K[i] for i in j],[g[i] for i in j],[s[i] for i in j],[F[i] for i in j],C[key])))
    return dict(kind='vector',K=K,g=g,s=s,facets=F,mode=mode,threshold=Q(threshold),certs=C,graphs=graphs)

def hypergraph(n,r,edges,vertex_weights=None):
    """Realize weighted (r+1)-uniform hypergraph via polynomial evaluation losses."""
    need(type(n)is int and type(r)is int and 1<=r< n<=10 and r<=8,'hypergraph dimensions');W=[Q(1)]*n if vertex_weights is None else list(map(Q,vertex_weights));need(len(W)==n and min(W)>0,'vertex weights');E=[];seen=set()
    for T,c in edges:
        T=tuple(T);c=Q(c);need(len(T)==r+1 and tuple(sorted(set(T)))==T and min(T)>=0 and max(T)<n and c>=0 and T not in seen,'hyperedge');seen.add(T);E.append((T,c))
    g=[[Q(i**r)]+[Q(0)]*(r-1) for i in range(n)];F=[]
    for i in range(n):
        u=[Q(i**d) for d in range(r)];F.append([(u,0),([-x for x in u],0),([0]*r,0)])
    K=[[Q(0)]*(len(E)+n) for _ in range(n)]
    for v,(T,c) in enumerate(E):
        for i in T:K[i][v]=c/abs(prod(i-j for j in T if j!=i))
    B=max([Q(1)]+[sum(row) for row in K]);s=[w/B for w in W]
    for i,row in enumerate(K):
        K[i]=[x/B for x in row];K[i][len(E)+i]=1-sum(K[i])
    return dict(kind='hypergraph',n=n,r=r,edges=E,vertex_weights=W,audit=audit(K,g,s,facets=F))
