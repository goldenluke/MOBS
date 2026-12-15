"""Discounted minimax controlled hidden-state process with certified infinite tails."""
from fractions import Fraction as Q
from .protocol import need
from .infinite_contract import contract,tree,multiply,dot,losses
from .verify_infinite import tail_values,evaluate

def infinite(actions,g,s=None,*,initial=None,discount='1/2',gamma=0,horizon=2,controllers=None):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    A,g,s,I,b,gamma,H,custom,C=contract(actions,g,s,initial,discount,gamma,horizon,controllers);nodes=tree(A,H);targets=sorted(set(g));choices=[(a,d) for a in A for d in targets];n=len(g);N=len(I);tv=tail_values(A,g,s,b,gamma,C)
    ids=[];size=0
    for node in nodes:
        k=len(C) if node['depth']==H else len(choices);ids.append(list(range(size,size+k)));size+=k
    rr=[];cc=[];vv=[];L=np.zeros((N,size+1));tail=np.zeros_like(L);q=[None]*len(nodes);q[0]=I
    for h,node in enumerate(nodes):
        t=node['depth'];ix=ids[h]
        for j in ix:rr.append(h);cc.append(j);vv.append(1)
        if node['parent'] is not None:
            par,a=node['parent']
            for j,(act,d) in zip(ids[par],choices):
                if act==a:rr.append(h);cc.append(j);vv.append(-1)
        for i,w in enumerate(q[h]):
            if t==H:
                for j,v in zip(ix,tv):tail[i,j]=float(b**t*dot(w,v))
            else:
                for j,(a,d) in zip(ix,choices):L[i,j]=float(b**t*(dot(w,losses(g,s,d))+gamma*A[a]['cost']*sum(w)))
        for a,ch in node['children'].items():
            for o,j in ch.items():q[j]=[multiply(w,A[a]['outcomes'][o]) for w in q[h]]
    L[:,-1]=-1;E=coo_matrix((vv,(rr,cc)),shape=(len(nodes),size+1)).tocsr();rhs=np.zeros(len(nodes));rhs[0]=1;c=np.zeros(size+1);c[-1]=1
    def solve(mat):
        r=linprog(c,A_ub=mat,b_ub=np.zeros(N),A_eq=E,b_eq=rhs,bounds=[(0,1)]*size+[(0,None)],method='highs');need(r.success,'infinite LP failed: '+r.message);return r
    r0=solve(L);r=solve(L+tail);best=None
    for den in (10000,1000000,100000000):
        pol=[]
        for ix in ids:
            w=[Q(max(0.,float(r.x[j]))).limit_denominator(den) for j in ix];total=sum(w);pol.append([x/total for x in w] if total else [Q(1)]+[Q(0)]*(len(w)-1))
        p=[Q(max(0.,float(-x))).limit_denominator(den) for x in r0.ineqlin.marginals];p=[x/sum(p) for x in p] if sum(p) else [Q(1,N)]*N
        ev=evaluate(A,g,s,I,b,gamma,H,C,pol,p);candidate=dict(policy=pol,prior=p,evaluation=ev)
        if best is None or ev['U']-ev['D']<best['evaluation']['U']-best['evaluation']['D']:best=candidate
        if ev['U']==ev['D']:break
    return dict(kind='infinite',actions=A,g=g,s=s,initial=I,discount=b,gamma=gamma,horizon=H,controllers=custom,certificate=best)
