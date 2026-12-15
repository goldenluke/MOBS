"""Sequence-form sparse LP proposer for adaptive minimax policies."""
from fractions import Fraction as Q
from .adaptive_contract import contract,flatten,fixed_schedules,fixed_tree,MAX_FIXED_NODES
from .verify_adaptive import evaluate
from .protocol import need

def propose(nodes,g,s,gamma):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    n=len(g);targets=sorted(set(g));indices=[];N=0
    for node in nodes:
        stop=list(range(N,N+(len(targets) if node['stop'] else 0)));N+=len(stop);act={k:N+i for i,k in enumerate(node['actions'])};N+=len(act);indices.append((stop,act))
    # realization weights omit observation likelihood; child flow equals parent action flow
    rr=[];cc=[];vv=[];ar=[];ac=[];av=[]
    for j,node in enumerate(nodes):
        z,y=indices[j]
        for k in z+list(y.values()):rr.append(j);cc.append(k);vv.append(1)
        if node['parent'] is not None:
            h,a=node['parent'];rr.append(j);cc.append(indices[h][1][a]);vv.append(-1)
        for i,l in enumerate(node['likelihood']):
            if not l:continue
            for k,t in zip(z,targets):
                q=l*abs(t-g[i])/s[i]
                if q:ar.append(i);ac.append(k);av.append(float(q))
            for a,k in y.items():
                q=l*gamma*node['actions'][a][0]
                if q:ar.append(i);ac.append(k);av.append(float(q))
    for i in range(n):ar.append(i);ac.append(N);av.append(-1)
    A=coo_matrix((av,(ar,ac)),shape=(n,N+1)).tocsr();E=coo_matrix((vv,(rr,cc)),shape=(len(nodes),N+1)).tocsr();c=np.zeros(N+1);c[-1]=1;b=np.zeros(len(nodes));b[0]=1
    r=linprog(c,A_ub=A,b_ub=np.zeros(n),A_eq=E,b_eq=b,bounds=[(0,1)]*N+[(0,None)],method='highs',options={'time_limit':60.0});need(r.success,'adaptive LP failed: '+r.message)
    best=None
    for den in (10000,1000000,100000000,10000000000):
        policy=[]
        for z,y in indices:
            ids=z+list(y.values());a=[Q(max(0.,float(r.x[k]))).limit_denominator(den) for k in ids];mass=sum(a);a=[v/mass for v in a] if mass else [Q(1)]+[Q(0)]*(len(ids)-1);policy.append({'stop':a[:len(z)],'act':dict(zip(y,a[len(z):]))})
        p=[Q(max(0.,float(-x))).limit_denominator(den) for x in r.ineqlin.marginals];p=[v/sum(p) for v in p] if sum(p) else [Q(1,n)]*n
        v=evaluate(nodes,g,s,gamma,policy,p);candidate=dict(policy=policy,prior=p,evaluation=v)
        if best is None or v['U']-v['D']<best['evaluation']['U']-best['evaluation']['D']:best=candidate
        if v['D']==v['U']:break
    return best

def adaptive(tree,g,s=None,*,budget=0,gamma=0,compare_open_loop=False):
    raw,t,g,s,b,gamma=contract(tree,g,s,budget,gamma);result=dict(kind='adaptive',tree=raw,g=g,s=s,budget=b,gamma=gamma,certificate=propose(flatten(t,len(g)),g,s,gamma))
    if compare_open_loop:
        seq=fixed_schedules(t);ft=fixed_tree(t,seq,len(g));result['open_loop']=dict(schedules=seq,certificate=propose(flatten(ft,len(g),MAX_FIXED_NODES),g,s,gamma))
    return result
