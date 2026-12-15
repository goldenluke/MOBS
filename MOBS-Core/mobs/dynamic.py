"""Controlled hidden-state acquisition: exact verification of a sequence-form LP proposal."""
from fractions import Fraction as Q
from .protocol import need
from .dynamic_contract import contract,structure,fixed_schedules,fixed_tree
from .verify_dynamic import evaluate

def propose(nodes,g,s,I,gamma):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    n=len(g);N=len(I);targets=sorted(set(g));idx=[];size=0
    for node in nodes:
        z=list(range(size,size+(len(targets) if node['stop'] else 0)));size+=len(z);y={k:size+i for i,k in enumerate(node['actions'])};size+=len(y);idx.append((z,y))
    # q[h][i][x] = unnormalized probability of current hidden state x for initial scenario i,
    # with all observed actions forced; excludes realization probabilities of the policy.
    q=[None]*len(nodes);q[0]=I
    rr=[];cc=[];vv=[];ar=[];ac=[];av=[]
    for h,node in enumerate(nodes):
        z,y=idx[h]
        for k in z+list(y.values()):rr.append(h);cc.append(k);vv.append(1)
        if node['parent'] is not None:
            parent,a=node['parent'];rr.append(h);cc.append(idx[parent][1][a]);vv.append(-1)
        for i,row in enumerate(q[h]):
            for k,t in zip(z,targets):
                loss=sum(w*abs(t-x)/scale for w,x,scale in zip(row,g,s))
                if loss:ar.append(i);ac.append(k);av.append(float(loss))
            for a,k in y.items():
                loss=gamma*node['actions'][a][0]*sum(row)
                if loss:ar.append(i);ac.append(k);av.append(float(loss))
        for _,children in node['actions'].values():
            for M,j in children:q[j]=[[sum(row[x]*M[x][k] for x in range(n)) for k in range(n)] for row in q[h]]
    for i in range(N):ar.append(i);ac.append(size);av.append(-1)
    A=coo_matrix((av,(ar,ac)),shape=(N,size+1)).tocsr();E=coo_matrix((vv,(rr,cc)),shape=(len(nodes),size+1)).tocsr();c=np.zeros(size+1);c[-1]=1;b=np.zeros(len(nodes));b[0]=1
    r=linprog(c,A_ub=A,b_ub=np.zeros(N),A_eq=E,b_eq=b,bounds=[(0,1)]*size+[(0,None)],method='highs',options={'time_limit':60.0});need(r.success,'dynamic LP failed: '+r.message)
    best=None
    for den in (10000,1000000,100000000,10000000000):
        policy=[]
        for z,y in idx:
            ids=z+list(y.values());a=[Q(max(0.,float(r.x[k]))).limit_denominator(den) for k in ids];mass=sum(a);a=[v/mass for v in a] if mass else [Q(1)]+[Q(0)]*(len(ids)-1);policy.append({'stop':a[:len(z)],'act':dict(zip(y,a[len(z):]))})
        p=[Q(max(0.,float(-x))).limit_denominator(den) for x in r.ineqlin.marginals];p=[v/sum(p) for v in p] if sum(p) else [Q(1,N)]*N
        v=evaluate(nodes,g,s,I,gamma,policy,p);cand=dict(policy=policy,prior=p,evaluation=v)
        if best is None or v['U']-v['D']<best['evaluation']['U']-best['evaluation']['D']:best=cand
        if v['D']==v['U']:break
    return best

def dynamic(tree,g,s=None,*,initial=None,budget=0,gamma=0,compare_open_loop=False):
    raw,t,g,s,I,b,gamma=contract(tree,g,s,initial,budget,gamma);result=dict(kind='dynamic',tree=raw,g=g,s=s,initial=I,budget=b,gamma=gamma,certificate=None)
    if t is None:return result
    result['certificate']=propose(structure(t),g,s,I,gamma)
    if compare_open_loop:
        seq=fixed_schedules(t);result['open_loop']=dict(schedules=seq,certificate=propose(structure(fixed_tree(t,seq,len(g))),g,s,I,gamma) if seq else None)
    return result
