"""Persistent multivariate polynomial ambiguity. All arithmetic is rational.
Tensor Bernstein control trees share topology and costs; coefficients are stochastic.
The parameter domain is a closed basic semialgebraic subset of the unit cube.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb,prod
from .protocol import need,canonical
from .adaptive_contract import rat
from .vector_adaptive_contract import normalize,decoders
from .conditional_contract import signature,rows,rebuild,terminal_losses
from .dynamic_contract import structure
from .nonrectangular_contract import split

MAX_TENSOR=4096
MAX_CONTROLS=32
MAX_SPLITS=1024

def indices(d):return product(*(range(k+1) for k in d))
def const(d,c):return {(0,)*d:Q(c)} if c else {}
def add(a,b,w=Q(1)):
    if w:
        for k,v in b.items():
            z=a.get(k,Q(0))+w*v
            if z:a[k]=z
            elif k in a:del a[k]
    return a

def mul(a,b):
    c={}
    for i,u in a.items():
        for j,v in b.items():
            k=tuple(x+y for x,y in zip(i,j));c[k]=c.get(k,Q(0))+u*v
    need(len(c)<=MAX_TENSOR,'polynomial term limit');return {k:v for k,v in c.items() if v}

def evaluate(p,x):return sum((v*prod(t**i for t,i in zip(x,k)) for k,v in p.items()),Q(0))
def degree(p,d):return tuple(max((k[j] for k in p),default=0) for j in range(d))
def serialize(p):return [dict(powers=list(k),coefficient=v) for k,v in sorted(p.items())]
def parse_poly(p,d,max_power=8):
    need(isinstance(p,list) and len(p)<=MAX_TENSOR,'polynomial terms');out={}
    for t in p:
        need(isinstance(t,dict) and set(t)=={'powers','coefficient'},'polynomial term fields');k=t['powers'];need(isinstance(k,list) and len(k)==d and all(type(i)is int and 0<=i<=max_power for i in k),'constraint powers');add(out,{tuple(k):rat(t['coefficient'])})
    need(prod(i+1 for i in degree(out,d))<=MAX_TENSOR,'constraint tensor limit');return out

def feasible(x,G):return all(0<=t<=1 for t in x) and all(evaluate(g,x)>=0 for g in G)

def basis(degrees):
    """Power form of each nonnegative tensor Bernstein basis function."""
    d=len(degrees);ans=[]
    for idx in indices(degrees):
        p=const(d,1)
        for j,(n,k) in enumerate(zip(degrees,idx)):
            a={tuple(k+i if z==j else 0 for z in range(d)):Q(comb(n,k)*comb(n-k,i)*(-1)**i) for i in range(n-k+1)}
            p=mul(p,a)
        ans.append(p)
    return ans

def tensor_weights(degrees,x):return [prod(Q(comb(n,k))*t**k*(1-t)**(n-k) for n,k,t in zip(degrees,idx,x)) for idx in indices(degrees)]

def prepare_multi(trees,g,s=None,*,degrees, parameter_weights=None,probability_proofs=None,constraints=None,seeds=None,splits=64,oracle_tol='1/1000000',initial=None,path_budget=None,expected_budget=None,gamma=0,norm='l1',directions=None,facets=None,rounds=8,profile=True,threshold=0,tol=0):
    need(isinstance(degrees,list) and 1<=len(degrees)<=4 and all(type(i)is int and 0<=i<=4 for i in degrees),'parameter dimension/degree limit');d=len(degrees);m=prod(i+1 for i in degrees)
    need(isinstance(trees,list) and 1<=len(trees)<=MAX_CONTROLS,'control tree count');need(parameter_weights is not None or len(trees)==m,'one tree per Bernstein control index');need(type(splits)is int and 0<=splits<=MAX_SPLITS,'subdivision limit');need(type(rounds)is int and 1<=rounds<=32 and type(profile)is bool,'round/profile limit')
    spec,t=normalize(trees[0],g,s,initial=initial,path_budget=path_budget,expected_budget=expected_budget,gamma=gamma,norm=norm,directions=directions,facets=facets);raw=[spec.pop('tree')];ts=[t]
    for x in trees[1:]:
        v,u=normalize(x,spec['g'],spec['s'],initial=spec['initial'],path_budget=spec['path_budget'],expected_budget=spec['expected_budget'],gamma=spec['gamma'],facets=spec['facets']);need(signature(v['tree'])==signature(raw[0]),'common tree topology and costs required');raw.append(v['tree']);ts.append(u)
    def depth(t):return max([0]+[1+depth(o['next']) for a in t['actions'].values() for o in a['outcomes']])
    need(prod(1+depth(raw[0])*i for i in degrees)<=MAX_TENSOR,'risk polynomial tensor limit')
    G=[] if constraints is None else constraints;need(isinstance(G,list) and len(G)<=16,'domain constraint limit');G=[parse_poly(p,d) for p in G]
    if seeds is None:
        candidates=[(Q(1,2),)*d]+list(product((Q(0),Q(1)),repeat=d));seeds=[list(x) for x in candidates if feasible(x,G)][:1]
    need(isinstance(seeds,list) and 1<=len(seeds)<=16,'nonempty rational feasible seed list required');S=[]
    for x in seeds:
        need(isinstance(x,list) and len(x)==d,'seed dimension');x=tuple(map(rat,x));need(feasible(x,G),'seed outside parameter domain');S.append(x)
    need(len(set(S))==len(S),'duplicate seed');need(not profile or len(spec['initial'])<=8,'profile scenario limit')
    eps,tau,e=map(rat,(oracle_tol,threshold,tol));need(min(eps,tau,e)>=0,'nonnegative tolerances')
    W=None;P=[]
    need(parameter_weights is not None or probability_proofs is None,'probability proofs require polynomial weights')
    if parameter_weights is not None:
        need(isinstance(parameter_weights,list) and len(parameter_weights)==len(trees),'polynomial weights count');W=[parse_poly(p,d) for p in parameter_weights];total={}
        for p in W:
            need(all(a<=b for a,b in zip(degree(p,d),degrees)),'weight degree exceeds declared degree');add(total,p)
        need(total==const(d,1),'polynomial weights must sum identically to one');P=certify_probabilities(raw,W,G,S,splits,probability_proofs)
    spec.update(trees=raw,degrees=degrees,parameter_weights=None if W is None else [serialize(p) for p in W],probability_proofs=None if W is None else P,constraints=[serialize(p) for p in G],seeds=[list(x) for x in S],splits=splits,oracle_tol=eps,rounds=rounds,profile=profile,threshold=tau,tol=e)
    return spec,ts,decoders(spec['g'],spec['facets'])

def mix(spec,ts,x):
    x=tuple(map(rat,x));d=len(spec['degrees']);G=[parse_poly(p,d) for p in spec['constraints']];need(len(x)==d and feasible(x,G),'parameter outside domain');w=tensor_weights(spec['degrees'],x) if spec['parameter_weights'] is None else [evaluate(p,x) for p in model_basis(spec)];ss=rows(ts);base=ss[0];n=len(spec['g']);assign={}
    for h,node in enumerate(base):
        for name,(c,ch) in node['actions'].items():
            for i in range(n):assign[h,name,i]=tuple(sum(w[b]*ss[b][h]['actions'][name][1][o][0][i][j] for b in range(len(w))) for o in range(len(ch)) for j in range(n))
    return rebuild(base,ss,assign,n)

def polynomials(spec,ts,a,policy,J):
    d=len(spec['degrees']);n=len(spec['g']);ss=rows(ts);base=ss[0];B=model_basis(spec);V=[None]*len(base);C=[None]*len(base)
    need(isinstance(policy,list) and len(policy)==len(base),'policy node coverage');L0=terminal_losses(spec,a)
    for h in reversed(range(len(base))):
        node=base[h];k=len(a) if node['stop'] else 0;p=list(map(rat,policy[h]));need(len(p)==k+len(node['actions']) and min(p)>=0 and sum(p)==1,'policy simplex');L=terminal_losses(spec,a,h) if 'node_loss_table' in spec else L0
        R=[const(d,sum(p[j]*L[j][x] for j in range(k))) for x in range(n)];K=[{} for x in range(n)]
        for j,(name,(c,ch)) in enumerate(node['actions'].items(),k):
            if not p[j]:continue
            for x in range(n):
                add(R[x],const(d,p[j]*spec['gamma']*c));add(K[x],const(d,p[j]*c))
                for z,(_,child) in enumerate(ch):
                    for y in range(n):
                        P={}
                        for b,f in enumerate(B):add(P,f,ss[b][h]['actions'][name][1][z][0][x][y])
                        add(R[x],mul(P,V[child][y]),p[j]);add(K[x],mul(P,C[child][y]),p[j])
        V[h]=R;C[h]=K
    def agg(M,i):
        p={}
        for w,v in zip(spec['initial'][i],M[0]):add(p,v,w)
        return p
    return [agg(V,i) for i in J],[agg(C,i) for i in J]

def tensor_bernstein(p,d):
    """Separable power-to-Bernstein transform, exactly on the unit cube."""
    D=degree(p,d);need(prod(i+1 for i in D)<=MAX_TENSOR,'Bernstein tensor limit');B={k:p.get(k,Q(0)) for k in indices(D)}
    for j,n in enumerate(D):
        if n:B={k:sum(B[k[:j]+(i,)+k[j+1:]]*Q(comb(k[j],i),comb(n,i)) for i in range(k[j]+1)) for k in B}
    return D,B

def tensor_split(T,j):
    D,B=T;n=D[j];L={};R={};other=list(D);other[j]=0
    for k in indices(other):
        ks=[k[:j]+(i,)+k[j+1:] for i in range(n+1)];a,b=split([B[z] for z in ks]);L.update(zip(ks,a));R.update(zip(ks,b))
    return (D,L),(D,R)

def envelope(p,G,seeds,splits,tol):
    """Certified maximum over {G>=0}. Exclusion only by strictly negative upper.
    Every retained box gives an upper bound; feasible rational points give lowers.
    No relaxation of feasibility in the lower witness. Bounds remain valid on stop.
    """
    d=len(seeds[0]);S=[tuple(x) for x in seeds];need(all(feasible(x,G) for x in S),'infeasible envelope seed');best=max((evaluate(p,x),x) for x in S)
    root=(tuple(Q(0) for _ in range(d)),tuple(Q(1) for _ in range(d)),[tensor_bernstein(f,d) for f in [p]+G]);leaves=[];excluded=0;used=0
    active=[j for j in range(d) if any(t[0][j] for t in root[2])]
    def insert(cell):
        nonlocal best,excluded
        l,u,ts=cell
        if any(max(b.values())<0 for _,b in ts[1:]):excluded+=1;return
        for x in [tuple((a+b)/2 for a,b in zip(l,u))]+list(product(*zip(l,u))):
            if feasible(x,G):best=max(best,(evaluate(p,x),x))
        leaves.append(cell)
    insert(root)
    for _ in range(splits):
        i=max(range(len(leaves)),key=lambda z:max(leaves[z][2][0][1].values()));l,u,ts=leaves[i];U=max(ts[0][1].values())
        if U-best[0]<=tol or not active:break
        leaves.pop(i);j=max(active,key=lambda j:(u[j]-l[j],-j));mid=(l[j]+u[j])/2;L=[];R=[]
        for t in ts:
            a,b=tensor_split(t,j);L.append(a);R.append(b)
        insert((l,u[:j]+(mid,)+u[j+1:],L));insert((l[:j]+(mid,)+l[j+1:],u,R));used+=1
    U=max(max(t[2][0][1].values()) for t in leaves);need(best[0]<=U,'envelope contradiction')
    return dict(lower=best[0],upper=U,theta=list(best[1]),splits=used,excluded_boxes=excluded,retained_boxes=len(leaves),polynomial=serialize(p))

def assess(spec,ts,a,policy,J,proofs=None):
    R,C=polynomials(spec,ts,a,policy,J);d=len(spec['degrees']);G=[parse_poly(p,d) for p in spec['constraints']];S=[tuple(x) for x in spec['seeds']]
    ans=[[envelope(p,G,S,spec['splits'],spec['oracle_tol']) for p in z] for z in (R,C)]
    if proofs is not None:
        from .polynomial_certificate import verify_upper
        need(isinstance(proofs,list) and len(proofs)==2 and all(isinstance(z,list) and len(z)==len(J) for z in proofs),'policy positivity proof coverage')
        for P,E,Z in zip((R,C),ans,proofs):
            for p,e,z in zip(P,E,Z):
                if z is None:continue
                need(isinstance(z,dict) and set(z)=={'upper','terms'},'polynomial upper proof fields');v=verify_upper(p,G,S+[tuple(e['theta'])],z['upper'],z['terms']);e['upper']=min(e['upper'],v['upper']);e['positivity_upper']=v['upper']
    return ans


def model_basis(spec):
    return basis(spec['degrees']) if spec['parameter_weights'] is None else [parse_poly(p,len(spec['degrees'])) for p in spec['parameter_weights']]

def certify_probabilities(trees,W,G,S,splits,proofs=None):
    """Signed polynomial mixing is allowed only after proving every kernel entry nonnegative on the domain. Row sums follow identically from sum W=1."""
    ss=rows(trees);base=ss[0];seen=set();d=len(S[0]);provided={};used=set();P=[]
    if proofs is not None:
        from .polynomial_certificate import verify_nonnegative
        need(isinstance(proofs,list) and len(proofs)<=256,'probability proof count')
        for r in proofs:
            need(isinstance(r,dict) and set(r)=={'polynomial','terms'},'probability proof fields');p=parse_poly(r['polynomial'],d);k=tuple(sorted(p.items()));need(k not in provided,'duplicate probability proof');verify_nonnegative(p,G,d,r['terms']);provided[k]=r['terms'];P.append(dict(polynomial=serialize(p),terms=r['terms']))
    for h,node in enumerate(base):
        for name,(_,ch) in node['actions'].items():
            for z,(M,_) in enumerate(ch):
                for x in range(len(M)):
                    for y in range(len(M)):
                        p={}
                        for b,w in enumerate(W):add(p,w,ss[b][h]['actions'][name][1][z][0][x][y])
                        k=tuple(sorted(p.items()))
                        if k in seen:continue
                        seen.add(k)
                        if k in provided:used.add(k);continue
                        if not p or min(tensor_bernstein(p,d)[1].values())>=0:continue
                        # Direct positive multiple of a declared inequality, including boundary-only domains.
                        if any(g and set(g)==set(p) and (c:=p[next(iter(g))]/g[next(iter(g))])>0 and all(p[j]==c*g[j] for j in g) for g in G):continue
                        neg={j:-v for j,v in p.items()};need(envelope(neg,G,S,splits,Q(0))['upper']<=0,'kernel nonnegativity not certified on domain')

    need(used==set(provided),'orphan probability proof');return P
