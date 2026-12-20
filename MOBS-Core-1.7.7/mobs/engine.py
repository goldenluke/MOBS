"""Propose rational certificates. Every aggregate is recomputed by verify.py."""
from fractions import Fraction as Q
from .core import solve,bayes
from .common import *

def audit(K,g,s=None,mode='global',threshold=0,epsilon=0,tol=Q(1,100)):
    K,g,s=model(K,g,s);n=len(g);certs={}
    for J in subset_keys(n,mode):certs[key(J)]=solve([K[i] for i in J],[g[i] for i in J],[s[i] for i in J])
    return dict(kind='audit',K=K,g=g,s=s,mode=mode,threshold=Q(threshold),epsilon=Q(epsilon),tol=Q(tol),certs=certs,summary=summary(n,mode,{j:(r['D'],r['U']) for j,r in certs.items()},threshold,epsilon,tol))

def offset_solve(K,g,s,offset):
    """min_a max_i (loss_i(a)-offset_i), rational primal/dual bounds."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    K,g,s=model(K,g,s);offset=list(map(Q,offset));n,m=len(g),len(K[0]);need(len(offset)==n,'offset length')
    edges=[(i,v) for i in range(n) for v in range(m) if K[i][v]];E=len(edges);N=m+E+1;rr=[];cc=[];vv=[];b=np.zeros(2*E+n)
    def add(r,c,x):rr.append(r);cc.append(c);vv.append(x)
    for j,(i,v) in enumerate(edges):
        add(2*j,v,1);add(2*j,m+j,-1);b[2*j]=float(g[i]);add(2*j+1,v,-1);add(2*j+1,m+j,-1);b[2*j+1]=-float(g[i]);add(2*E+i,m+j,float(K[i][v]/s[i]))
    for i in range(n):add(2*E+i,N-1,-1);b[2*E+i]=float(offset[i])
    c=np.zeros(N);c[-1]=1;r=linprog(c,A_ub=coo_matrix((vv,(rr,cc)),shape=(len(b),N)).tocsr(),b_ub=b,bounds=[(float(min(g)),float(max(g)))]*m+[(0,None)]*E+[(None,None)],method='highs')
    if not r.success:raise RuntimeError(r.message)
    best=None
    for den in (10**4,10**6,10**8,10**10):
        a=[Q(float(x)).limit_denominator(den) for x in r.x[:m]];p=[Q(max(0.,float(-x))).limit_denominator(den) for x in r.ineqlin.marginals[-n:]];p=[x/sum(p) for x in p] if sum(p) else [Q(1,n)]*n
        D=bayes(K,g,s,p)-sum(x*y for x,y in zip(p,offset));U=max(x-y for x,y in zip(loss(K,g,s,a),offset));need(D<=U,'offset bounds')
        if best is None or U-D<best['U']-best['D']:best=dict(a=a,p=p,D=D,U=U)
        if D==U:break
    return best

def temporal(phases,g,s=None):
    need(bool(phases),'empty phases');phases=[model(K,g,s)[0] for K in phases];K,g,s=model(phases[0],g,s);need(all(len(P[0])==len(K[0]) for P in phases),'phase alphabet mismatch')
    local=[solve(P,g,s) for P in phases];Kflat=[r for P in phases for r in P];G=g*len(phases);S=s*len(phases)
    upper_offsets=[r['U'] for r in local for _ in g];lower_offsets=[r['D'] for r in local for _ in g]
    low=offset_solve(Kflat,G,S,upper_offsets);up=offset_solve(Kflat,G,S,lower_offsets)
    return dict(kind='temporal',phases=phases,g=g,s=s,local=local,low=low,up=up,obstruction=[max(Q(0),low['D']),up['U']])

def capacity(phases,functions,encoders,alpha=0,beta=1):
    """Finite candidate catalog only, no global stochastic encoder optimum claim."""
    alpha,beta=Q(alpha),Q(beta);need(min(alpha,beta)>=0,'capacity constraints');need(bool(functions) and bool(encoders),'empty catalog')
    original=[temporal(phases,g) for g in functions];items=[]
    for name,E in encoders.items():
        coded=[encode(P,E) for P in original[0]['phases']];reports=[temporal(coded,g) for g in functions];items.append(dict(name=name,E=E,reports=reports))
    return dict(kind='capacity',alpha=alpha,beta=beta,original=original,items=items)

def sampling(counts,g,s=None,alpha=Q(1,20),mode='pairs',threshold=0):
    need(bool(counts) and bool(counts[0]) and all(len(r)==len(counts[0]) and all(type(x)is int and x>=0 for x in r) and sum(r)>0 for r in counts),'counts')
    K=[[Q(x,sum(r)) for x in r] for r in counts];K,g,s=model(K,g,s);radii=[tv_radius(sum(r),len(r),len(counts),alpha) for r in counts];eta=max((max(g)-min(g))*r/s_i for r,s_i in zip(radii,s));return dict(kind='sampling',counts=counts,alpha=Q(alpha),radii=radii,audit=audit(K,g,s,mode,threshold,eta))

def catalog(development,test):
    """Same candidate names/alphabet, separate development and test families."""
    need(bool(development) and set(development)==set(test),'catalog alignment')
    dev={name:audit(*spec) for name,spec in development.items()};hold={name:audit(*spec) for name,spec in test.items()}
    return dict(kind='catalog',development=dev,test=hold)


def screen(candidates,g,s=None):
    """Actually screen on a fixed ordered catalog, then solve discarded candidates for benchmark audit."""
    need(bool(candidates),'empty candidate list');names=list(candidates);bank=[];inc=None;steps=[];g=list(map(Q,g))
    for name in names:
        K,g,s=model(candidates[name],g,s);D=max((bayes(K,g,s,p) for p in bank),default=None);cut=inc is not None and D is not None and D>=inc;step=dict(name=name,K=K,lower=D,before=inc,cut=cut)
        if not cut:
            r=solve(K,g,s);bank.append(r['p']);inc=r['U'] if inc is None else min(inc,r['U']);step['online']=r
        steps.append(step)
    for step in steps:step['reference']=solve(step['K'],g,s)
    return dict(kind='screen',g=g,s=s,steps=steps)
