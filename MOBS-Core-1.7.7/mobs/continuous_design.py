"""Maximin separation of a continuous parameter family under reset experiments.
The verifier works in rational arithmetic; optimization only proposes weights.
"""
from fractions import Fraction as Q
from itertools import product,combinations
from math import prod
from .protocol import need,canonical
from .adaptive_contract import rat
from .hidden_parametric import prepare,sum_poly
from .multidimensional_contract import (const,add,mul,basis,evaluate,degree,serialize,feasible,envelope,tensor_bernstein,tensor_split,MAX_TENSOR)


def prepare_design(models,initial,degrees,words,epsilon,*,constraints=None,seeds=None,pair_seeds=None,alpha='1/20',rounds=8,splits=64,tol='1/1000000',gram_order=1):
    s,G,S,_=prepare(models,initial,degrees,constraints=constraints,seeds=seeds,alpha=alpha,splits=splits,tol=tol);d=len(degrees);eps=rat(epsilon);need(1<=d<=2 and 0<eps and eps*eps<=d,'pair design dimension/separation');need(type(rounds)is int and 1<=rounds<=16 and type(gram_order)is int and 0<=gram_order<=2,'design iteration limits');base=s['models'][0];need(isinstance(words,list) and 1<=len(words)<=32 and all(isinstance(w,list) and 1<=len(w)<=4 and all(a in base for a in w) for w in words),'experiment words');need(len(set(map(tuple,words)))==len(words),'duplicate words');need(sum(prod(len(base[a]['outcomes']) for a in w) for w in words)<=512,'joint observable alphabet limit');need(prod((2*max(map(len,words))*v+1)**2 for v in degrees)<=MAX_TENSOR,'pair tensor limit')
    def lift(p,side):return {(k+(0,)*d if side==0 else (0,)*d+k):v for k,v in p.items()}
    pairG=[lift(g,i) for g in G for i in (0,1)];sep=const(2*d,-eps*eps)
    for j in range(d):
        a=tuple(int(i==j) for i in range(2*d));b=tuple(int(i==d+j) for i in range(2*d));diff={a:Q(1),b:Q(-1)};add(sep,mul(diff,diff))
    pairG.append(sep)
    if pair_seeds is None:pair_seeds=[list(x+y) for x,y in combinations(S,2) if feasible(x+y,pairG)][:64]
    need(isinstance(pair_seeds,list) and 1<=len(pair_seeds)<=64,'rational separated pair seed required (not a proof of no pairs)');T=[tuple(map(rat,x)) for x in pair_seeds];need(len(set(T))==len(T) and all(len(x)==2*d and feasible(x,pairG) for x in T),'separated pair feasibility')
    B=basis(degrees);A=s['models'];n=len(initial);P={(a,o):[[sum_poly([(b,M[a]['outcomes'][o][x][y]) for b,M in zip(B,A)]) for y in range(n)] for x in range(n)] for a in base for o in base[a]['outcomes']};laws=[];scores=[];labels=[]
    for word in words:
        w={():[const(d,x) for x in s['initial']]}
        for a in word:w={h+(o,):[sum_poly([(mul(v[x],P[a,o][x][y]),1) for x in range(n)]) for y in range(n)] for h,v in w.items() for o in base[a]['outcomes']}
        law=[sum_poly([(z,1) for z in v]) for v in w.values()];laws.append(law);labels.append([list(h) for h in w]);p={}
        for f in law:
            delta=add(lift(f,0),lift(f,1),Q(-1));add(p,mul(delta,delta))
        scores.append(p)
    spec=dict(models=A,initial=s['initial'],degrees=degrees,words=words,epsilon=eps,constraints=s['constraints'],seeds=s['seeds'],pair_seeds=[list(x) for x in T],alpha=s['alpha'],rounds=rounds,splits=splits,tol=s['tol'],gram_order=gram_order)
    return spec,dict(G=G,pairG=pairG,S=S,T=T,laws=laws,scores=scores,labels=labels)


def simplex(v,n):
    need(isinstance(v,list) and len(v)==n,'simplex dimensions');p=list(map(rat,v));need(min(p)>=0 and sum(p)==1,'probability simplex');return p


def bound(spec,data,T,w,proof=None):
    p=sum_poly(list(zip(data['scores'],w)));neg={k:-v for k,v in p.items()};G=data['pairG'];z=envelope(neg,G,T,spec['splits'],spec['tol']);L=max(Q(0),-z['upper']);U=-z['lower']
    if proof is not None:
        need(isinstance(proof,dict) and set(proof)=={'upper','terms'},'design positivity fields');from .algebraic_certificate import verify_algebraic_upper
        _,v=verify_algebraic_upper(neg,G,T+[tuple(z['theta'])],proof['upper'],proof['terms']);L=max(L,-v)
    need(L<=U,'separation bounds contradiction');return dict(bounds=[L,U],theta=z['theta'],splits=z['splits'],polynomial=serialize(p),positivity_proof=proof is not None)


def sample_size(D,K,alpha):
    if D<=0:return None
    t=D/8;b=0
    while Q(1,2**b)>alpha:b+=1
    N=Q(K+b)/(2*t*t);return (N.numerator+N.denominator-1)//N.denominator


def design_summary(o):
    need(set(o)=={'kind','model','points','weights','prior','proof','summary'},'continuous design fields');spec,data=prepare_design(**o['model']);need(canonical(spec)==canonical(o['model']),'continuous design normalization');T=[tuple(map(rat,x)) for x in o['points']];need(len(data['T'])<=len(T)<=128 and T[:len(data['T'])]==data['T'] and len(T)==len(set(T)) and all(len(x)==2*len(spec['degrees']) and feasible(x,data['pairG']) for x in T),'adversarial pair points');w=simplex(o['weights'],len(spec['words']));p=simplex(o['prior'],len(T));r=bound(spec,data,T,w,o['proof']);L=r['bounds'][0];U=max(sum(a*evaluate(f,x) for a,x in zip(p,T)) for f in data['scores']);need(L<=U,'design primal dual contradiction');K=sum(len(z) for z in data['labels']);return dict(status='optimal' if L==U else 'interval',bounds=[L,U],gap=U-L,design_separation=r,parameter_distance=spec['epsilon'],joint_tv_lower=L/2,empirical_tv_tolerance=L/8,approximate_fit_tolerance=L/8,sufficient_iid_episodes=sample_size(L,K,spec['alpha']),confidence=1-spec['alpha'],alphabet_size=K,outcomes=data['labels'],certificates=1,exact=int(L==U))


def continuous_experiment_design(models,initial,degrees,words,epsilon,**kwargs):
    import numpy as np
    from scipy.optimize import linprog
    from .algebraic_propose import propose_upper
    spec,data=prepare_design(models,initial,degrees,words,epsilon,**kwargs);T=data['T'][:];n=len(words);best=None;bestL=Q(-1);bestU=None;bestp=None;oldT=None
    def norm(a):
        p=[Q(max(0.,float(x))).limit_denominator(10**8) for x in a];return [v/sum(p) for v in p] if sum(p) else [Q(1,len(p))]*len(p)
    for it in range(spec['rounds']):
        A=[[evaluate(f,x) for f in data['scores']] for x in T];V=np.array(A,dtype=float);r=linprog([0]*n+[-1],A_ub=np.c_[-V,np.ones(len(T))],b_ub=np.zeros(len(T)),A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(0,1)]*n+[(0,None)],method='highs');w=norm(r.x[:-1]) if r.success else [Q(1,n)]*n;p=norm(-r.ineqlin.marginals) if r.success else [Q(1,len(T))]*len(T);U=max(sum(a*b[j] for a,b in zip(p,A)) for j in range(n));z=bound(spec,data,T,w);proof=None
        if spec['gram_order'] and z['bounds'][0]<z['bounds'][1]:
            f=sum_poly(list(zip(data['scores'],w)));neg={k:-v for k,v in f.items()};proof=propose_upper(neg,data['pairG'],z['theta'],-z['bounds'][1],spec['gram_order']);
            if proof is not None:z=bound(spec,data,T,w,proof)
        L=z['bounds'][0]
        if L>bestL:bestL,best=L,(w,proof)
        if bestU is None or U<bestU:bestU,bestp,oldT=U,p,T[:]
        x=tuple(z['theta'])
        if bestU-bestL<=spec['tol'] or x in T or it+1==spec['rounds'] or len(T)==128:break
        T.append(x)
    w,proof=best;out=dict(kind='continuous_experiment_design',model=spec,points=[list(x) for x in T],weights=w,prior=bestp+[Q(0)]*(len(T)-len(oldT)),proof=proof,summary=None);out['summary']=design_summary(out);return out


def verify_continuous_design(o):
    r=design_summary(o);need(canonical(r)==canonical(o['summary']),'continuous design summary mismatch');return r


def empirical_fit(spec,data,weights,counts,splits):
    """Minimize empirical TV on the compact parameter domain by certified subdivision."""
    d=len(spec['degrees']);G=data['G'];S=data['S'];need(isinstance(counts,list) and len(counts)==len(data['laws']) and all(isinstance(row,list) and len(row)==len(law) and all(type(x)is int and x>=0 for x in row) for row,law in zip(counts,data['laws'])),'empirical counts shape');N=sum(map(sum,counts));need(N>0,'empty experiment log');P=[add(const(d,Q(c,N)),f,-a) for a,row,law in zip(weights,counts,data['laws']) for c,f in zip(row,law)];need(type(splits)is int and 0<=splits<=1024,'fit split limit')
    def score(x):return sum(abs(evaluate(p,x)) for p in P)/2
    best=min((score(x),x) for x in S);leaves=[];used=0;ng=len(G);root=((Q(0),)*d,(Q(1),)*d,[tensor_bernstein(g,d) for g in G+P]);active=[j for j in range(d) if any(t[0][j] for t in root[2])]
    def insert(cell):
        nonlocal best
        l,u,ts=cell
        if any(max(b.values())<0 for _,b in ts[:ng]):return
        low=sum(max(Q(0),min(b.values()),-max(b.values())) for _,b in ts[ng:])/2
        for x in [tuple((a+b)/2 for a,b in zip(l,u))]+list(product(*zip(l,u))):
            if feasible(x,G):best=min(best,(score(x),x))
        leaves.append((low,cell))
    insert(root)
    for _ in range(splits):
        i=min(range(len(leaves)),key=lambda j:leaves[j][0]);lo,(l,u,ts)=leaves[i]
        if best[0]-lo<=spec['tol'] or not active:break
        leaves.pop(i);j=max(active,key=lambda j:(u[j]-l[j],-j));mid=(l[j]+u[j])/2;A=[];B=[]
        for t in ts:a,b=tensor_split(t,j);A.append(a);B.append(b)
        insert((l,u[:j]+(mid,)+u[j+1:],A));insert((l[:j]+(mid,)+l[j+1:],u,B));used+=1
    lo=min(z for z,c in leaves);need(lo<=best[0],'fit contradiction');return dict(bounds=[lo,best[0]],theta=list(best[1]),splits=used,episodes=N)


def fit_summary(o):
    need(set(o)=={'kind','design','counts','splits','summary'},'fit job fields');r=verify_continuous_design(o['design']);spec,data=prepare_design(**o['design']['model']);p=simplex(o['design']['weights'],len(spec['words']));z=empirical_fit(spec,data,p,o['counts'],o['splits']);gap=z['bounds'][1]-z['bounds'][0];threshold=r['approximate_fit_tolerance'];certified=r['sufficient_iid_episodes'] is not None and z['episodes']>=r['sufficient_iid_episodes'] and gap<=threshold;return dict(z,gap=gap,status='optimal' if not gap else 'interval',parameter_error_guarantee=spec['epsilon'] if certified else None,coverage=1-spec['alpha'] if certified else None,design_bounds=r['bounds'],certificates=1+r['certificates'],exact=int(not gap)+r['exact'])


def fit_continuous_design(design,counts,*,splits=64):
    o=dict(kind='fit_continuous_design',design=design,counts=counts,splits=splits,summary=None);o['summary']=fit_summary(o);return o


def verify_continuous_fit(o):
    r=fit_summary(o);need(canonical(r)==canonical(o['summary']),'continuous empirical fit summary mismatch');return r
