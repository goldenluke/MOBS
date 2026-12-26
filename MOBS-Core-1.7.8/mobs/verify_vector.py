"""Independent rational checker for vector LP duality and balanced hyperedges."""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import combinations
from math import comb,prod
from .protocol import need,canonical
from .vector_contract import model,dot,value,rank,norm_facets

def dual_value(K,g,s,F,p,Z):
    n,m,r=len(g),len(K[0]),len(g[0]);p=list(map(Q,p));need(len(p)==n and min(p)>=0 and sum(p)==1,'vector prior');mass=defaultdict(Q);grad=defaultdict(Q);seen=set();D=Q(0)
    for i,v,h,z in Z:
        need(type(i)is int and type(v)is int and type(h)is int and 0<=i<n and 0<=v<m and 0<=h<len(F[i]) and (i,v,h) not in seen,'dual index');seen.add((i,v,h));z=Q(z);need(z>0,'dual weight');u,b=F[i][h];mass[i,v]+=z
        for d in range(r):grad[v,d]+=z*u[d]
        D+=z*(b-dot(u,g[i]))
    need(all(mass[i,v]==p[i]*K[i][v]/s[i] for i in range(n) for v in range(m)),'dual mass');need(not any(grad.values()),'dual balance');need(D>=0,'negative dual');return D

def cert(K,g,s,F,c):
    a=[list(map(Q,x)) for x in c['a']];need(len(a)==len(K[0]) and all(len(x)==len(g[0]) for x in a),'vector action');D=dual_value(K,g,s,F,c['p'],c['z']);U=max(sum(K[i][v]*value(a[v],g[i],F[i])/s[i] for v in range(len(a))) for i in range(len(g)));need(D==Q(c['D']) and U==Q(c['U']) and D<=U,'vector bounds');return D,U

def verify_components(K,g,s,F,c,components):
    n,m,r=len(g),len(K[0]),len(g[0]);need(Q(c['D'])==Q(c['U']),'decomposition requires exact certificate');Z={(i,v,h):Q(z) for i,v,h,z in c['z']};total=defaultdict(Q);edges=defaultdict(Q)
    # Rank of the per-history dual averaged slopes (unscaled sums have same span).
    local=defaultdict(lambda:[Q(0)]*r)
    for (i,v,h),z in Z.items():
        for d,u in enumerate(F[i][h][0]):local[v,i][d]+=z*u
    ranks={v:rank([u for (w,i),u in local.items() if w==v],r) for v in range(m)}
    for co in components:
        v=co['v'];need(type(v)is int and 0<=v<m,'component column');grad=[Q(0)]*r;w=Q(0);I=set();seen=set()
        for i,h,z in co['z']:
            need(type(i)is int and type(h)is int and 0<=i<n and 0<=h<len(F[i]) and (i,h) not in seen,'component index');seen.add((i,h));z=Q(z);need(z>0,'component weight');I.add(i);total[i,v,h]+=z;u,b=F[i][h]
            for d in range(r):grad[d]+=z*u[d]
            w+=z*(b-dot(u,g[i]))
        need(0<len(I)<=ranks[v]+1 and not any(grad) and w>=0 and w==Q(co['weight']),'component balance, support or value')
        if w:edges[tuple(sorted(I))]+=w
    need(dict(total)==Z and sum(edges.values())==Q(c['D']),'component conservation');return edges,ranks

def verify_vector(o):
    K,g,s,F=model(o['K'],o['g'],o['s'],facets=o['facets']);n,m,r=len(g),len(K[0]),len(g[0]);mode=o['mode'];need(mode in ('full','global') and (mode!='full' or n<=10),'vector mode');tau=Q(o['threshold']);need(tau>=0,'threshold');J=[tuple(range(n))] if mode=='global' else [j for k in range(1,n+1) for j in combinations(range(n),k)];keys={','.join(map(str,j)):j for j in J};C=o['certs'];need(set(C)==set(keys),'subset coverage');B={}
    for key,j in keys.items():B[key]=cert([K[i] for i in j],[g[i] for i in j],[s[i] for i in j],[F[i] for i in j],C[key])
    D,U=B[','.join(map(str,range(n)))];out=dict(risk=[D,U],dimension=r,certificates=len(B),exact=sum(d==u for d,u in B.values()),status='above' if D>tau else 'at_or_below' if U<=tau else 'inconclusive')
    if mode=='global':need(not o['graphs'],'unexpected graphs');return out
    P=[[max(B[key][j] for key,T in keys.items() if len(T)<=k) for j in (0,1)] for k in range(1,n+1)];need(P[0]==[0,0] or P[0][0]==0,'singleton lower');proved=unknown=0
    for k in range(r+1,n+1):
        for l in range(k+1,n+1):
            a,b=comb(k-1,r),comb(l-1,r);need(b*P[k-1][1]>=a*P[l-1][0],'binomial contradiction')
            if b*P[k-1][0]>=a*P[l-1][1]:proved+=1
            else:unknown+=1
    out.update(profile=P,binomial_proved=proved,binomial_inconclusive=unknown)
    if r<=6 and all(row==[(list(map(Q,u)),Q(b)) for u,b in norm_facets(r,'l1')] for row in F):
        good=uncertain=0
        for k in range(2,n+1):
            for l in range(k+1,n+1):
                need((l-1)*P[k-1][1]>=(k-1)*P[l-1][0],'separable law contradiction')
                if (l-1)*P[k-1][0]>=(k-1)*P[l-1][1]:good+=1
                else:uncertain+=1
        out.update(separable_proved=good,separable_inconclusive=uncertain)
    if n>=2:out.update(excess=[max(Q(0),D-P[1][1]),U-P[1][0]],discordance='certified' if P[1][1]<=tau<D else 'excluded' if P[1][0]>tau or U<=tau else 'inconclusive')
    if out['exact']!=len(B):need(not o['graphs'],'inexact graphs not supported');return out
    need(len(o['graphs'])==n,'graph coverage');envelope=[Q(0)]*n;components=0;maxsupport=0;adaptive=[];rank_checks=0
    for k,G in enumerate(o['graphs'],1):
        key=G['subset'];need(G['k']==k and key in keys and len(keys[key])<=k and B[key][0]==P[k-1][0],'graph prior selection');j=keys[key];p=list(map(Q,C[key]['p']));E,ranks=verify_components([K[i] for i in j],[g[i] for i in j],[s[i] for i in j],[F[i] for i in j],C[key],G['components']);components+=len(G['components']);maxsupport=max([maxsupport]+[len(T) for T in E]);I=[i for i,x in enumerate(p) if x]
        rank_checks+=len(G['components'])
        h0=len(I)
        for t in range(1,k+1):
            if t>=h0: bound=B[key][0]
            else:
                bound=sum(w*Q(comb(t-1,len(T)-1),comb(h0-1,len(T)-1)) for T,w in E.items() if len(T)<=t)
            need(bound<=P[t-1][0],'adaptive support bound');adaptive.append(dict(k=t,ell=k,bound=bound))
        for h in range(1,len(I)+1):
            for T in combinations(I,h):
                mass=sum(p[i] for i in T);val=sum(w for A,w in E.items() if set(A)<=set(T))/mass;need(val<=P[h-1][0],'envelope lower bound')
                for t in range(h,n+1):envelope[t-1]=max(envelope[t-1],val)
    need(envelope==[d for d,u in P],'envelope mismatch');out.update(envelope=envelope,components=components,max_positive_support=maxsupport,local_rank_checks=rank_checks,adaptive_bounds=adaptive,kappa=next(k for k,(d,u) in enumerate(P,1) if d==D));return out

def verify_hypergraph(o):
    n,r=o['n'],o['r'];need(type(n)is int and type(r)is int and 1<=r<n<=10 and r<=8,'hypergraph dimensions');W=list(map(Q,o['vertex_weights']));need(len(W)==n and min(W)>0,'vertex weights');E={}
    for T,c in o['edges']:
        T=tuple(T);c=Q(c);need(len(T)==r+1 and T==tuple(sorted(set(T))) and min(T)>=0 and max(T)<n and c>=0 and T not in E,'edge');E[T]=c
    A=o['audit'];K,g,s,F=model(A['K'],A['g'],A['s'],facets=A['facets']);need(len(K)==n and len(K[0])==len(E)+n and len(g[0])==r,'realization dimensions');raw=[[E[T]/abs(prod(i-j for j in T if j!=i)) if i in T else Q(0) for T in E] for i in range(n)];B=max([Q(1)]+[sum(row) for row in raw]);need(s==[w/B for w in W],'realization scales')
    for i in range(n):
        u=[Q(i**j) for j in range(r)];need(g[i]==[Q(i**r)]+[Q(0)]*(r-1) and F[i]==[(u,Q(0)),([-x for x in u],Q(0)),([Q(0)]*r,Q(0))],'realization losses');need(K[i]==[x/B for x in raw[i]]+[(1-sum(raw[i])/B if j==i else Q(0)) for j in range(n)],'realization kernel')
    P=[]
    for k in range(1,n+1):
        vals=[sum(c for T,c in E.items() if set(T)<=set(J))/sum(W[i] for i in J) for J in combinations(range(n),k)];P.append(max(vals+[P[-1] if P else Q(0)]))
    out=verify_vector(A);need(A['mode']=='full' and all(d<=x<=u for (d,u),x in zip(out['profile'],P)),'hypergraph density mismatch');out.update(density=P,density_matches_exact=sum(d==u==x for (d,u),x in zip(out['profile'],P)),hyperedges=len(E));return out
