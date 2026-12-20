"""Constructive cardinal aggregation for finite menus of arbitrary-length plans.

Finite decoder slots can represent phases or any common history partition.
The coordinatewise L1 certificate is valid independently of the kernels and
of the time spent in each slot. Standard-library verifier.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from .protocol import need,canonical
from .adaptive_contract import rat
from .profile_contract import key


def coefficient(k,ell,q,r=1,*,separable=False):
    need(all(type(x)is int and x>0 for x in (k,ell,q,r)) and k<=ell and type(separable)is bool,'cardinal parameters')
    d=q*(2 if separable else r+1)
    return Q(1) if k==ell else Q(comb(k-1,d-1),comb(ell-1,d-1)) if d<=k else Q(0)


def prepare_aggregation(n,k,targets,policies):
    need(type(n)is int and type(k)is int and 2<=k<=n<=12,'aggregation cardinality limit');need(isinstance(targets,list) and 1<=len(targets)<=30 and all(isinstance(v,list) for v in targets),'target vectors');g=[list(map(rat,v)) for v in targets];r=len(g[0]);need(1<=r<=8 and all(len(v)==r for v in g),'target dimension');lo=[min(v[j] for v in g) for j in range(r)];hi=[max(v[j] for v in g) for j in range(r)];Js=list(combinations(range(n),k));need(len(Js)<=2048 and isinstance(policies,dict) and set(policies)=={key(J) for J in Js},'all k-subfamilies required');P={};q=None;slots=None
    for J in Js:
        v=policies[key(J)];need(isinstance(v,dict) and set(v)=={'weights','decoders'},'subpolicy fields');p=list(map(rat,v['weights']));a=v['decoders'];need(p and min(p)>=0 and sum(p)==1 and isinstance(a,list) and len(a)==len(p),'subpolicy simplex');need(all(isinstance(A,list) and 1<=len(A)<=64 for A in a),'decoder slots');S=[len(A) for A in a]
        if q is None:q=len(p);slots=S;need(q<=16 and 2*q<=k,'require k >= 2q for L1')
        need(len(p)==q and S==slots,'common menu/slots');A=[]
        for B in a:
            B=[list(map(rat,z)) for z in B];need(all(len(z)==r and all(l<=x<=h for x,l,h in zip(z,lo,hi)) for z in B),'decoder in target box');A.append(B)
        P[key(J)]=dict(weights=p,decoders=A)
    need(len(Js)*n*sum(slots)*r*len(g)<=3000000,'aggregation work limit')
    return dict(n=n,k=k,targets=g,policies=P),Js,q,slots,lo,hi


def capacities(spec,Js,q):
    n=spec['n'];k=spec['k'];w=Q(1,comb(n-2*q,k-2*q));P=spec['policies'];cap=[];pairs=[]
    for e in range(q):
        v,S=min((sum(w*P[key(J)]['weights'][e] for J in Js if a in J and b in J),(a,b)) for a,b in combinations(range(n),2));cap.append(v);pairs.append(list(S))
    need(sum(cap)>=1,'union capacity inequality');return w,cap,pairs


def intervals(spec,Js,q,slots,lo,hi,w,p):
    g=spec['targets'];P=spec['policies'];n=spec['n'];r=len(lo);out=[];inc=[[J for J in Js if i in J] for i in range(n)]
    for e in range(q):
        V=[]
        for h in range(slots[e]):
            row=[]
            for j in range(r):
                L,U=lo[j],hi[j]
                if p[e]:
                    for i in range(n):
                        for t in {z[j] for z in g}:
                            b=sum(w*P[key(J)]['weights'][e]*abs(P[key(J)]['decoders'][e][h][j]-t) for J in inc[i])/p[e];L=max(L,t-b);U=min(U,t+b)
                need(L<=U,'empty pointwise interval');row.append((L,U))
            V.append(row)
        out.append(V)
    return out


def summarize(o):
    need(set(o)=={'kind','model','certificate','summary'},'aggregation job fields');spec,Js,q,slots,lo,hi=prepare_aggregation(**o['model']);need(canonical(spec)==canonical(o['model']),'aggregation model normalization');c=o['certificate'];need(set(c)=={'weights','decoders'},'aggregation certificate fields');p=list(map(rat,c['weights']));need(len(p)==q and min(p)>=0 and sum(p)==1,'aggregate simplex');w,cap,pairs=capacities(spec,Js,q);need(all(x<=y for x,y in zip(p,cap)),'aggregate capacity');I=intervals(spec,Js,q,slots,lo,hi,w,p);A=c['decoders'];need(isinstance(A,list) and len(A)==q,'aggregate plans');checks=0
    for e in range(q):
        need(isinstance(A[e],list) and len(A[e])==slots[e],'aggregate slots')
        for h,row in enumerate(A[e]):
            need(isinstance(row,list) and len(row)==len(lo),'aggregate vector')
            for x,(l,u) in zip(row,I[e][h]):need(l<=rat(x)<=u,'pointwise loss domination failed');checks+=1
    factor=w*comb(spec['n']-1,spec['k']-1);need(1/factor==coefficient(spec['k'],spec['n'],q,len(lo),separable=True),'cardinal factor');return dict(status='certified',certificates=1,exact=1,coefficient=1/factor,upper_factor=factor,plan_count=q,dimension=len(lo),subfamilies=len(Js),capacity=cap,capacity_sum=sum(cap),minimizing_pairs=pairs,coordinate_slot_checks=checks)


def aggregate_policies(n,k,targets,policies):
    spec,Js,q,slots,lo,hi=prepare_aggregation(n,k,targets,policies);w,cap,pairs=capacities(spec,Js,q);p=[v/sum(cap) for v in cap];I=intervals(spec,Js,q,slots,lo,hi,w,p);A=[[[ (l+u)/2 for l,u in row] for row in B] for B in I];out=dict(kind='aggregate_infinite_policies',model=spec,certificate=dict(weights=p,decoders=A),summary=None);out['summary']=summarize(out);return out


def verify_aggregation(o):
    r=summarize(o);need(canonical(r)==canonical(o['summary']),'aggregation summary mismatch');return r
