"""Sequence-form proposals for expected-cost constrained finite and discounted problems."""
from fractions import Fraction as Q
from .expected_contract import finite_model,discounted_model
from .verify_expected import evaluate,policy_values,lower,move,dot
from .protocol import need

def matrices(model):
    nodes,I,B,b,H,_,_=model;N=len(I);ids=[];size=0
    for choices in nodes:ids.append(list(range(size,size+len(choices))));size+=len(choices)
    E=[{} for _ in nodes];R=[{} for _ in I];C=[{} for _ in I];q=[None]*len(nodes);q[0]=I;depth=[0]*len(nodes)
    for h,choices in enumerate(nodes):
        for k,(r,c,children) in zip(ids[h],choices):
            E[h][k]=Q(1)
            for i,w in enumerate(q[h]):
                a=b**depth[h]*dot(w,r);v=b**depth[h]*dot(w,c)
                if a:R[i][k]=a
                if v:C[i][k]=v
            for M,j in children:
                E[j][k]=Q(-1);q[j]=[move(w,M) for w in q[h]];depth[j]=depth[h]+1
    return ids,E,R,C,size

def exact_active(x,E,A,rhs,size):
    # Recover a rational vertex from active rows of the floating-point proposal.
    # Only a proposal: exact policy evaluation remains the authority.
    support={j for j in range(size) if x[j]>1e-10}|{size}
    if len(support)>900:return None
    rows=[(r,Q(int(i==0))) for i,r in enumerate(E)]
    rows += [(r,v) for r,v in zip(A,rhs) if abs(sum(float(a)*x[j] for j,a in r.items())-float(v))<1e-7]
    piv={}
    for row,val in rows:
        z={j:a for j,a in row.items() if j in support and a};v=val
        while z:
            k=min(z)
            if k not in piv:
                a=z[k];piv[k]=({j:w/a for j,w in z.items()},v/a);break
            old,c=piv[k];a=z[k];v-=a*c
            for j,w in old.items():
                new=z.get(j,Q(0))-a*w
                if new:z[j]=new
                else:z.pop(j,None)
        else:
            if v:return None
    y=[Q(0)]*(size+1)
    for j in support-set(piv):y[j]=Q(float(x[j])).limit_denominator(1000000)
    for k,(r,v) in sorted(piv.items(),reverse=True):y[k]=v-sum(a*y[j] for j,a in r.items() if j!=k)
    if min(y[:size])<0:return None
    return y

def propose(spec,model):
    if model is None:return spec|{'certificate':None}
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    nodes,I,B,*_=model;N=len(I);ids,E,R,C,size=matrices(model)
    def sparse(rows):
        rr=[];cc=[];vv=[]
        for i,row in enumerate(rows):
            for j,v in row.items():rr.append(i);cc.append(j);vv.append(float(v))
        return coo_matrix((vv,(rr,cc)),shape=(len(rows),size+1)).tocsr()
    def run(A,rhs,phase):
        eq=[1]+[0]*(len(E)-1);obj=np.zeros(size+1);obj[-1]=1
        return linprog(obj,A_ub=sparse(A),b_ub=np.array(list(map(float,rhs))),A_eq=sparse(E),b_eq=eq,bounds=[(0,1)]*size+([(None,None)] if phase else [(0,None)]),method='highs',options={'time_limit':60})
    def pol(x):
        ans=[]
        for ix in ids:
            z=[max(Q(0),x[j]) for j in ix];s=sum(z);ans.append([v/s for v in z] if s else [Q(1)]+[Q(0)]*(len(ix)-1))
        return ans
    def candidates(r,A,rhs):
        if not r.success:return
        for den in (10000,1000000,100000000,10000000000):
            yield pol([Q(float(v)).limit_denominator(den) for v in r.x])
        y=exact_active(r.x,E,A,rhs,size)
        if y is not None:yield pol(y)
    def cert(mode,policy,p,u):
        c=dict(mode=mode,policy=policy,prior=p,multipliers=u,evaluation=None);c['evaluation']=evaluate(model,c);return c
    def dual(r,phase):
        if not r.success:return
        for den in (10000,1000000,100000000,10000000000):
            v=[Q(max(0.,-float(z))).limit_denominator(den) for z in r.ineqlin.marginals]
            if phase:
                a=sum(v)
                if a:yield [Q(0)]*N,[x/a for x in v]
            else:
                a=sum(v[:N])
                if a:yield [x/a for x in v[:N]],[x/a for x in v[N:]]
    A0=[r|{size:Q(-1)} for r in C];r0=run(A0,B,True)
    for p,u in dual(r0,True):
        if lower(model,p,u)>0:return spec|{'certificate':cert('infeasible',None,p,u)}
    A=[r|{size:Q(-1)} for r in R]+C;rhs=[Q(0)]*N+B;r=run(A,rhs,False)
    ds=[([Q(1,N)]*N,[Q(0)]*N)]+list(dual(r,False));p,u=max(ds,key=lambda x:lower(model,*x))
    best=None
    for pp in list(candidates(r,A,rhs))+list(candidates(r0,A0,B)):
        risk,cost=policy_values(model,pp)
        if all(x<=y for x,y in zip(cost,B)):
            if best is None or max(risk)<best[0]:best=(max(risk),pp)
    return spec|{'certificate':cert('risk',best[1],p,u) if best is not None else cert('unresolved',None,p,u)}

def expected_cost(tree,g,s=None,*,initial=None,expected_budget,path_budget=None):
    """Minimize worst terminal risk subject to expected costs per initial scenario."""
    return propose(*finite_model(tree,g,s,initial,expected_budget,path_budget))

def expected_discounted_cost(actions,g,s=None,*,initial=None,discount='1/2',horizon=2,controllers=None,expected_budget):
    """Minimize discounted cumulative risk under discounted expected cost ceilings."""
    return propose(*discounted_model(actions,g,s,initial,discount,horizon,controllers,expected_budget))
