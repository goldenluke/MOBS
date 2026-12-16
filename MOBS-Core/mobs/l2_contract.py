"""Euclidean norm (not squared): rational enclosures and conic certificates."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
from .adaptive_contract import rat
from .protocol import need
from .smooth_contract import prepare_smooth,models_for,MAX_GRID,MAX_EXTRA,MAX_WORK
from .verify_expected import dot,move
from .conditional_contract import master
from .dynamic_contract import structure
from .divergence_contract import KINDS
from .vector_adaptive_contract import intersection


def sq(v):return sum((x*x for x in v),Q(0))


def sqrt_bounds(x,digits=12):
    x=rat(x);need(x>=0 and type(digits)is int and 1<=digits<=24,'sqrt contract')
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a==x.numerator and b*b==x.denominator:return Q(a,b),Q(a,b)
    D=10**digits;j=isqrt(x.numerator*D*D//x.denominator)
    return Q(j,D),Q(j+1,D)


def loss_bounds(spec,x,a):
    l,h=sqrt_bounds(sq([u-v for u,v in zip(a,spec['g'][x])]),spec['digits']);s=spec['s'][x]
    return l/s,h/s


def prepare_l2(trees,g,s=None,*,box=None,resolution=2,digits=12,initial=None,path_budget=None,expected_budget=None,gamma=0,ambiguity='fixed',radius=None,metrics=None,splits=32,oracle_tol='1/1000000',rounds=8,profile=True,threshold=0,tol='1/1000000',refinement_rounds=3,multi=None):
    need(type(digits)is int and 4<=digits<=24,'L2 precision limit');need(isinstance(g,list) and bool(g) and isinstance(g[0],list),'L2 vector targets');g=[list(map(rat,a)) for a in g];r=len(g[0]);need(1<=r<=4 and all(len(a)==r for a in g),'L2 dimension limit')
    if box is None:
        box=[]
        for j in range(r):
            l,h=min(a[j] for a in g),max(a[j] for a in g);box.append([l,h] if l<h else [l-1,h+1])
    spec,base,ts,grid,_,_=prepare_smooth(trees,g,s,box=box,resolution=resolution,initial=initial,path_budget=path_budget,expected_budget=expected_budget,gamma=gamma,ambiguity=ambiguity,radius=radius,metrics=metrics,splits=splits,oracle_tol=oracle_tol,rounds=rounds,profile=profile,threshold=threshold,tol=tol,refinement_rounds=refinement_rounds,multi=multi)
    spec.pop('terms');spec['digits']=digits
    base['loss_table']=[[loss_bounds(spec,x,a)[1] for x in range(len(g))] for a in grid]
    # Independent unbiased coordinate rounding: E||delta|| <= sqrt(sum h_j^2/4).
    delta=sqrt_bounds(sum(((h-l)/k)**2/4 for (l,h),k in zip(spec['box'],spec['resolution'])),digits)[1]
    error=(delta+Q(1,10**digits))/min(spec['s'])
    return spec,base,ts,grid,error


def menu_for(spec,base,ts,grid,extras):
    need(isinstance(extras,list) and len(extras)<=MAX_EXTRA and len(grid)+len(extras)<=MAX_GRID,'L2 enrichment limit');a=[];seen=set(grid)
    for x in extras:
        need(isinstance(x,(tuple,list)) and len(x)==len(spec['box']),'L2 action shape');x=tuple(map(rat,x));need(x not in seen and all(l<=v<=h for v,(l,h) in zip(x,spec['box'])),'L2 invalid extra action');a.append(x);seen.add(x)
    need(ts[0] is None or len(spec['g'])*(len(grid)+len(a))*len(structure(ts[0]))<=MAX_WORK,'L2 work limit')
    return base|{'loss_table':base['loss_table']+[[loss_bounds(spec,x,u)[1] for x in range(len(spec['g']))] for u in a]},grid+a


def support_lower(spec,w,dirs):
    """Feasible SOC dual vectors: ||u_x||<=1. No floating point in verification."""
    n=len(spec['g']);r=len(spec['box']);need(isinstance(dirs,list) and len(dirs)==n,'L2 dual rows');v=[Q(0)]*r;b=Q(0)
    for x,u in enumerate(dirs):
        need(isinstance(u,list) and len(u)==r,'L2 dual vector shape');u=list(map(rat,u));need(sq(u)<=1,'L2 dual outside unit ball');z=sum(w[x::n])/spec['s'][x];b-=z*dot(u,spec['g'][x]);v=[a+z*d for a,d in zip(v,u)]
    return max(Q(0),b+sum(min(d*l,d*h) for d,(l,h) in zip(v,spec['box'])))


def dual(spec,base,ts,grid,J,c,proof=None,proposer=None):
    W=models_for(spec,base,ts,c);nodes,I,B,*_=master(base,W,grid,J);cert=c['master'];lam=list(map(rat,cert['prior']));mu=list(map(rat,cert['multipliers']));N=len(I);n=len(I[0]);need(len(lam)==len(mu)==N,'L2 prior dimensions');w=[sum(lam[i]*I[i][k] for i in range(N)) for k in range(n)];v=[sum(mu[i]*I[i][k] for i in range(N)) for k in range(n)]
    if proposer is None:need(isinstance(proof,list) and len(proof)==len(nodes),'L2 dual coverage')
    out=[None]*len(nodes);m=len(grid)
    def rec(h,w,v):
        node=nodes[h];stop=not node[0][2];vals=[];k=m if stop else 0
        if stop:
            item=proposer(spec,w,grid) if proposer else proof[h];need(isinstance(item,dict) and set(item)=={'action','directions'},'L2 dual proof fields');a=list(map(rat,item['action']));need(len(a)==len(spec['box']) and all(l<=z<=u for z,(l,u) in zip(a,spec['box'])),'L2 anchor outside box');out[h]=item;vals.append(support_lower(spec,w,item['directions']))
        elif proposer is None:need(proof[h] is None,'L2 orphan dual')
        for risk,cost,ch in node[k:]:vals.append(dot(w,risk)+dot(v,cost)+sum(rec(j,move(w,M),move(v,M)) for M,j in ch))
        return min(vals)
    return rec(0,w,v),dot(mu,B),out


def mean_policy(spec,base,ts,grid,p):
    nodes=structure(ts[0]);m=len(grid);r=len(spec['box']);tables=[];pol=[];actions=[]
    need(len(p)==len(nodes),'L2 policy coverage')
    for h,node in enumerate(nodes):
        z=list(map(rat,p[h]));k=m if node['stop'] else 0;need(len(z)==k+len(node['actions']) and min(z)>=0 and sum(z)==1,'L2 policy simplex')
        if k:
            mass=sum(z[:k]);a=[sum(z[i]*grid[i][j] for i in range(k))/mass for j in range(r)] if mass else [l for l,h in spec['box']]
            tables.append([[loss_bounds(spec,x,a)[1] for x in range(len(spec['g']))]]);pol.append([mass]+z[k:]);actions.append(a)
        else:tables.append([]);pol.append(z);actions.append(None)
    return base|{'node_loss_table':tables},[grid[0]],pol,actions


def mean_evaluate(spec,base,ts,grid,J,c,proofs=None,oracle=None):
    b,a,p,actions=mean_policy(spec,base,ts,grid,c['policy']);kind=spec['ambiguity']
    if kind in KINDS:
        from .divergence_contract import evaluate_policy
        need(oracle is not None or isinstance(proofs,list) and len(proofs)==2,'L2 row proofs');R,rp=evaluate_policy(b,ts,a,p,J,'risk',proof=None if oracle else proofs[0],oracle=oracle);C,cp=evaluate_policy(b,ts,a,p,J,'cost',proof=None if oracle else proofs[1],oracle=oracle);proofs=[rp,cp]
    elif kind in ('segment','multidimensional'):
        if kind=='multidimensional':
            from .multidimensional_contract import assess
        else:
            from .nonrectangular_contract import assess
        need(proofs is None,'L2 unexpected row proofs');R,C=assess(b,ts,a,p,J);R=[x['upper'] for x in R];C=[x['upper'] for x in C]
    else:
        from .verify_conditional import robust_values
        need(proofs is None,'L2 unexpected row proofs');R,C,_=robust_values(b,ts,a,p,J)
    return R,C,actions,proofs


def pure_states(spec,ts,J):
    if ts[0] is None or ts[0]['actions']:return None
    I=spec['initial'];ids=[]
    for i in J:
        if I[i].count(Q(1))!=1:return None
        ids.append(I[i].index(Q(1)))
    return sorted(set(ids))


def algebraic_check(spec,ts,J,proof):
    """Exact sqrt(R2) by convex optimality of max squared scaled distances.
    Squaring is valid ONLY for a single deterministic terminal action with pure scenarios.
    """
    ids=pure_states(spec,ts,J);need(ids is not None,'algebraic certificate requires pure terminal scenarios');need(isinstance(proof,dict) and set(proof)=={'center','squared','weights'},'L2 algebraic proof fields');a=list(map(rat,proof['center']));R=rat(proof['squared']);w=list(map(rat,proof['weights']));need(len(a)==len(spec['box']) and all(l<=x<=h for x,(l,h) in zip(a,spec['box'])) and R>=0 and len(w)==len(ids) and min(w)>=0 and sum(w)==1,'L2 algebraic domain');gradient=[Q(0)]*len(a)
    for x,z in zip(ids,w):
        d=[u-v for u,v in zip(a,spec['g'][x])];v=sq(d)/spec['s'][x]**2;need(v<=R and (not z or v==R),'L2 algebraic active radius');gradient=[u+z*y/spec['s'][x]**2 for u,y in zip(gradient,d)]
    need(all(min(v*(l-x),v*(h-x))>=0 for v,x,(l,h) in zip(gradient,a,spec['box'])),'L2 algebraic KKT');return sqrt_bounds(R,spec['digits'])


def algebraic_propose(spec,ts,J):
    ids=pure_states(spec,ts,J)
    if ids is None:return None
    g=spec['g'];s=spec['s'];r=len(spec['box']);
    def candidate(a,T,w):
        z=dict(center=list(a),squared=max(sq([x-y for x,y in zip(a,g[i])])/s[i]**2 for i in ids),weights=[w[T.index(i)] if i in T else Q(0) for i in ids])
        try:algebraic_check(spec,ts,J,z);return z
        except ValueError:return None
    for i in ids:
        a=[min(h,max(l,x)) for x,(l,h) in zip(g[i],spec['box'])];z=candidate(a,[i],[Q(1)])
        if z:return z
    for i,j in combinations(ids,2):
        a=[(s[j]*x+s[i]*y)/(s[i]+s[j]) for x,y in zip(g[i],g[j])];z=candidate(a,[i,j],[s[i]/(s[i]+s[j]),s[j]/(s[i]+s[j])])
        if z:return z
    # Equal scale circumcentres on affine hull; nonnegative barycentric weights.
    for k in range(3,min(len(ids),r+1)+1):
        for T in combinations(ids,k):
            if len({s[i] for i in T})!=1:continue
            o=g[T[0]];v=[[x-y for x,y in zip(g[i],o)] for i in T[1:]];b=intersection([([2*dot(x,y) for y in v],sq(x)) for x in v],k-1)
            if b is None:continue
            a=[x+sum(t*y[j] for t,y in zip(b,v)) for j,x in enumerate(o)];z=candidate(a,list(T),[1-sum(b)]+list(b))
            if z:return z
    return None
