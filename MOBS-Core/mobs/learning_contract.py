"""Exact confidence contracts for stationary controlled kernels and persistent catalogs."""
from fractions import Fraction as Q
from math import isqrt
from .protocol import need, canonical
from .adaptive_contract import rat
from .infinite_contract import contract, multiply


def radius(n,m,R,alpha,anytime):
    """Outward rational Hoeffding bound, including optional union over visit counts."""
    if m==1:return Q(0)
    if n==0:return Q(1)
    # 2^m subsets, R rows, alpha_n=alpha/[n(n+1)] for anytime.
    target=Q(R)*(n*(n+1) if anytime else 1)/alpha
    b=0
    while Q(2)**b<target:b+=1
    # exp(-(m+b)) <= 2^(-m-b); ceil sqrt on a rational lattice.
    D=10**9;num=(m+b)*D*D;den=2*n
    z=isqrt(num//den);z+=int(z*z*den<num)
    return min(Q(1),Q(z,D))


def count_model(counts,g,alpha,anytime):
    g=list(map(rat,g));n=len(g);alpha=rat(alpha)
    need(1<=n<=8 and 0<alpha<1 and type(anytime)is bool,'learning parameters')
    need(isinstance(counts,dict) and 1<=len(counts)<=8,'count actions')
    A={};C={};stats=[];R=n*len(counts);r=[Q(0)]*n
    for a,v in sorted(counts.items()):
        need(isinstance(a,str) and 0<len(a)<=128 and isinstance(v,dict) and set(v)=={'cost','outcomes'},'count action fields')
        c=rat(v['cost']);O=v['outcomes'];need(c>=0 and isinstance(O,dict) and 1<=len(O)<=8,'count outcomes')
        O=dict(sorted(O.items()));m=len(O)*n
        for o,M in O.items():
            need(isinstance(o,str) and 0<len(o)<=128 and isinstance(M,list) and len(M)==n,'count shape')
            need(all(isinstance(row,list) and len(row)==n and all(type(z)is int and 0<=z<=10**12 for z in row) for row in M),'count cells')
        C[a]=dict(cost=c,outcomes=O);P={o:[[Q(0)]*n for _ in range(n)] for o in O}
        for x in range(n):
            N=sum(sum(M[x]) for M in O.values());e=radius(N,m,R,alpha,anytime);r[x]=max(r[x],e)
            for o,M in O.items():P[o][x]=[Q(z,N) if N else Q(1,m) for z in M[x]]
            stats.append(dict(action=a,state=x,visits=N,alphabet=m,radius=e))
        A[a]=dict(cost=c,outcomes=P)
    return C,g,alpha,A,r,stats


def finite_tree(A,H,stop):
    need(type(H)is int and 1<=H<=6 and type(stop)is bool,'finite learning horizon/stop')
    b=sum(len(a['outcomes']) for a in A.values());need(sum(b**j for j in range(H+1))<=2000,'finite learning tree limit')
    def build(h):
        if h==H:return dict(stop=True,actions={})
        return dict(stop=stop,actions={a:dict(cost=v['cost'],outcomes=[dict(M=M,next=build(h+1)) for M in v['outcomes'].values()]) for a,v in A.items()})
    return build(0)


def planning(A,g,s,options,r=None,models=None):
    """Return the exact downstream input; no optimizer dependency."""
    need(isinstance(options,dict),'planning options');mode=options.get('mode','finite');kw={k:v for k,v in options.items() if k!='mode'}
    common=dict(g=g,s=s,ambiguity='tv' if r is not None else 'fixed',radius=r)
    if mode=='finite':
        H=kw.pop('horizon',1);stop=kw.pop('stop',False)
        need(set(kw)<={'initial','path_budget','expected_budget','gamma','rounds','profile','threshold','tol'},'finite planning fields')
        return 'conditional_robust',dict(trees=[finite_tree(B,H,stop) for B in (models or [A])],**(common|{'g':[[x] for x in g]}),**kw)
    need(mode=='infinite' and set(kw)<={'initial','discount','gamma','horizon','controllers'},'infinite planning fields')
    return 'robust_infinite',dict(models=models or [A],**common,**kw)


def catalog(models,g,s,initial,episodes,alpha):
    """Likelihood-ratio confidence sequence for a finite persistent model catalog.
    Episodes reset to the same known initial law. Only actions and observations are logged.
    """
    g=list(map(rat,g));n=len(g);alpha=rat(alpha);I=list(map(rat,initial))
    need(0<alpha<1 and len(I)==n and min(I)>=0 and sum(I)==1,'catalog confidence/initial')
    need(isinstance(models,list) and 1<=len(models)<=16,'learning catalog size')
    A=[]
    for model in models:
        B,*_=contract(model,g,s,[I],0,0,1,None);A.append(B)
    need(len(set(map(canonical,A)))==len(A),'duplicate catalog kernels')
    base=A[0];need(all(list(B)==list(base) and all(list(B[a]['outcomes'])==list(base[a]['outcomes']) and B[a]['cost']==base[a]['cost'] for a in base) for B in A),'catalog alignment')
    need(isinstance(episodes,list) and len(episodes)<=1024 and all(isinstance(ep,list) for ep in episodes) and sum(map(len,episodes))<=1024,'learning log size')
    q=len(A);L=[Q(1)]*q;retained=set(range(q));trace=[]
    for e,ep in enumerate(episodes):
        # unnormalized forward masses include likelihood of previous episodes
        w=[[l*x for x in I] for l in L]
        for t,pair in enumerate(ep):
            need(isinstance(pair,list) and len(pair)==2,'action/observation pair');a,o=pair
            need(isinstance(a,str) and a in base and isinstance(o,str) and o in base[a]['outcomes'],'unknown logged symbol')
            w=[multiply(v,B[a]['outcomes'][o]) for v,B in zip(w,A)];L=[sum(v) for v in w];mix=sum(L)/q
            if mix==0:retained.clear()
            else:retained.intersection_update(j for j,l in enumerate(L) if l>=alpha*mix)
            trace.append(dict(episode=e,step=t,likelihood=L[:],mixture=mix,retained=sorted(retained)))
    return A,g,I,alpha,trace,sorted(retained)


def count_events(structure,n,events):
    """Accumulate labeled (action, origin, observation, destination) transitions."""
    need(type(n)is int and 1<=n<=8 and isinstance(events,list) and len(events)<=100000,'event log limit')
    need(isinstance(structure,dict) and 1<=len(structure)<=8,'event structure')
    C={}
    for a,v in structure.items():
        need(isinstance(v,dict) and set(v)=={'cost','observations'} and isinstance(v['observations'],list) and 1<=len(v['observations'])<=8 and all(isinstance(o,str) for o in v['observations']) and len(set(v['observations']))==len(v['observations']),'event structure fields')
        C[a]=dict(cost=v['cost'],outcomes={o:[[0]*n for _ in range(n)] for o in v['observations']})
    for p in events:
        need(isinstance(p,list) and len(p)==4,'labeled transition format');a,x,o,y=p
        need(isinstance(a,str) and a in C and isinstance(o,str) and o in C[a]['outcomes'] and type(x)is int and type(y)is int and 0<=x<n and 0<=y<n,'invalid labeled transition')
        C[a]['outcomes'][o][x][y]+=1
    return C


def distinguish(A,B,I):
    """Pairwise equivalence for all controlled observation words at one reset law.

    Explore reachable signed row space, of dimension at most 2*n. A nonzero
    row sum is a finite experiment witness. Closure with zero sums proves
    equality for every word, hence every common adaptive logging policy.
    """
    from collections import deque
    n=len(I);q=deque([(list(I)+[-x for x in I],[])]);basis={};alphabet=[(a,o) for a in A for o in A[a]['outcomes']]
    while q:
        v,word=q.popleft()
        if sum(v):
            return dict(equivalent=False,word=word,probabilities=[sum(v[:n]),-sum(v[n:])])
        z=v[:]
        for j,b in sorted(basis.items()):
            if z[j]:z=[x-z[j]*y for x,y in zip(z,b)]
        j=next((j for j,x in enumerate(z) if x),None)
        if j is None:continue
        basis[j]=[x/z[j] for x in z]
        for a,o in alphabet:
            q.append((multiply(v[:n],A[a]['outcomes'][o])+multiply(v[n:],B[a]['outcomes'][o]),word+[[a,o]]))
    return dict(equivalent=True,reachable_rank=len(basis))


def identifiability(A,I,indices):
    from itertools import combinations
    return [dict(pair=[j,k],**distinguish(A[j],A[k],I)) for j,k in combinations(indices,2)]
