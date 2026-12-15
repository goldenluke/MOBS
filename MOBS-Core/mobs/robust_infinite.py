"""Certified discounted robust prefix optimization and infinite controller tails."""
from fractions import Fraction as Q
from .protocol import need
from .infinite_contract import dot,losses,multiply
from .verify_infinite import linear_solve,tail_values
from .robust_infinite_contract import prepare,flat,row_choice,row_max,stage_cap,genie
from .verify_robust_infinite import summarize,check_tails,lower


def robust_tails(spec,C):
    A=spec['models'][0];g,s=spec['g'],spec['s'];n=len(g);b=spec['discount'];gam=spec['gamma'];cap=stage_cap(spec)/(1-b);out=[]
    for T in C:
        mem=T['memory'];N=len(mem)*n;r=[];dest=[];keys=[]
        for z in mem:
            a=z['action'];L=losses(g,s,z['estimate']);ds=[z['next'][o]*n+k for o in A[a]['outcomes'] for k in range(n)]
            for x in range(n):r.append(L[x]+gam*A[a]['cost']);dest.append(ds);keys.append((a,x))
        v=[Q(0)]*N
        for _ in range(32):
            P=[[Q(0)]*N for _ in range(N)]
            for i,(a,x) in enumerate(keys):
                for k,p in zip(dest[i],row_choice(spec,a,x,[v[j] for j in dest[i]])):P[i][k]+=p
            v=linear_solve([[Q(int(i==j))-b*P[i][j] for j in range(N)] for i in range(N)],r)
            gap=max(r[i]+b*row_max(spec,a,x,[v[j] for j in dest[i]])-v[i] for i,(a,x) in enumerate(keys))
            if gap<=0:break
        else:v=[min(cap,x+max(Q(0),gap)/(1-b)) for x in v]
        out.append(v)
    check_tails(spec,C,out)
    return out


class LP:
    def __init__(self):self.bounds=[];self.eq=[];self.ub=[]
    def var(self,hi=None):i=len(self.bounds);self.bounds.append((0,hi));return i
    def add(self,items,rhs=0,equality=False):
        row={}
        for i,v in items:row[i]=row.get(i,0)+v
        (self.eq if equality else self.ub).append((row,rhs))
    def run(self,obj):
        import numpy as np
        from scipy.optimize import linprog
        from scipy.sparse import coo_matrix
        n=len(self.bounds)
        need(n<=250000 and len(self.eq)+len(self.ub)<=2000000,'robust LP size')
        def mat(rows):
            rr=[];cc=[];vv=[]
            for i,(r,_) in enumerate(rows):
                for j,v in r.items():
                    if v:rr.append(i);cc.append(j);vv.append(float(v))
            return coo_matrix((vv,(rr,cc)),shape=(len(rows),n)).tocsr(),np.array([float(b) for _,b in rows])
        E,e=mat(self.eq);U,u=mat(self.ub);c=np.zeros(n);c[obj]=1
        r=linprog(c,A_ub=U,b_ub=u,A_eq=E,b_eq=e,bounds=self.bounds,method='highs');need(r.success,'robust infinite LP failed: '+r.message);return r


def flow(nodes,choices,C,H):
    lp=LP();ids=[[lp.var(1) for _ in range(len(C) if z['depth']==H else len(choices))] for z in nodes];U=lp.var()
    for h,z in enumerate(nodes):
        row=[(i,1) for i in ids[h]]
        if z['parent'] is not None:
            par,a=z['parent'];row += [(i,-1) for i,(act,d) in zip(ids[par],choices) if act==a]
        lp.add(row,int(h==0),True)
    return lp,ids,U


def fixed_lp(spec,G,nodes,choices,C,tail):
    H=spec['horizon'];b=spec['discount'];g,s=spec['g'],spec['s'];gam=spec['gamma'];I=spec['initial'];N=len(I);lp,ids,U=flow(nodes,choices,C,H)
    for B in G:
        tv=tail_values(B,g,s,b,gam,C) if tail else None
        q=[None]*len(nodes);q[0]=I;rows=[[(U,-1)] for _ in I]
        for h,z in enumerate(nodes):
            t=z['depth']
            for i,w in enumerate(q[h]):
                if t==H:
                    if tail:rows[i]+=[(j,b**t*dot(w,v)) for j,v in zip(ids[h],tv)]
                else:rows[i]+=[(j,b**t*(dot(w,losses(g,s,d))+gam*B[a]['cost']*sum(w))) for j,(a,d) in zip(ids[h],choices)]
            for a,ch in z['children'].items():
                for o,j in ch.items():q[j]=[multiply(w,B[a]['outcomes'][o]) for w in q[h]]
        floor=Q(0) if tail else b**H*genie(spec,B)/(1-b)
        for r in rows:lp.add(r,-floor)
    return lp.run(U),ids


def rectangular_lp(spec,nodes,choices,C,tails):
    H=spec['horizon'];b=spec['discount'];g,s=spec['g'],spec['s'];gam=spec['gamma'];I=spec['initial'];n=len(g);A=spec['models'][0];lp,ids,U=flow(nodes,choices,C,H)
    W=[[lp.var() for x in g] for z in nodes]
    for h,z in enumerate(nodes):
        for x in range(n):
            row=[(W[h][x],-1)]
            if z['depth']==H:row += [(j,v[x]) for j,v in zip(ids[h],tails)]
            else:
                row += [(j,losses(g,s,d)[x]+gam*A[a]['cost']) for j,(a,d) in zip(ids[h],choices)]
                for a,ch in z['children'].items():
                    v=[W[j][k] for j in ch.values() for k in range(n)];zmax=lp.var();row.append((zmax,b))
                    if spec['ambiguity']=='tv':
                        # Kantorovich LP dual for moving at most epsilon mass off diagonal.
                        p=flat(A,a,x);t=lp.var();u=[lp.var() for _ in p]
                        for i,m in enumerate(p):
                            if m:
                                for k,j in enumerate(v):lp.add([(j,1),(u[i],-1),(t,-int(i!=k))])
                        lp.add([(zmax,-1),(t,spec['radius'][x])]+[(j,m) for j,m in zip(u,p)])
                    else:
                        for B in spec['models']:lp.add([(zmax,-1)]+list(zip(v,flat(B,a,x))))
            lp.add(row)
    for w in I:lp.add([(U,-1)]+list(zip(W[0],w)))
    return lp.run(U),ids


def simplex(v,den):
    q=[Q(max(0.,float(x))).limit_denominator(den) for x in v];z=sum(q);return [x/z for x in q] if z else [Q(1)]+[Q(0)]*(len(v)-1)


def robust_infinite(models,g,s=None,**kwargs):
    spec,G,nodes,choices,C=prepare(models,g,s,**kwargs);r0,_=fixed_lp(spec,G,nodes,choices,C,False);tails=None
    if spec['ambiguity'] in ('tv','rectangular'):
        tails=robust_tails(spec,C);tv,_=check_tails(spec,C,tails);r,ids=rectangular_lp(spec,nodes,choices,C,tv)
    else:r,ids=fixed_lp(spec,G,nodes,choices,C,True)
    best=None
    for den in (10000,1000000,100000000):
        p=[simplex([r.x[j] for j in ix],den) for ix in ids];prior=simplex([-x for x in r0.ineqlin.marginals],den)
        # Also test the uniform scenario prior on each witness, useful for blind-tail relaxation.
        N=len(spec['initial']);ps=[prior]+[[Q(1,N) if j//N==i else Q(0) for j in range(len(G)*N)] for i in range(len(G))]
        prior=max(ps,key=lambda p:sum(lower(spec,G,nodes,p)))
        out=dict(kind='robust_infinite',model=spec,certificate=dict(policy=p,prior=prior,tails=tails),summary=None);out['summary']=summarize(out)
        if best is None or out['summary']['gap']<best['summary']['gap']:best=out
        if out['summary']['gap']==0:break
    return best
