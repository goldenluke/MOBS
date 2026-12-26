"""Discounted homogeneous ambiguity contracts, with a common observation structure."""
from fractions import Fraction as Q
from .protocol import need, canonical
from .adaptive_contract import rat
from .infinite_contract import contract, tree, dot, losses, multiply
from .conditional_contract import tv, max_tv


def flat(A,a,x):
    return tuple(p for M in A[a]['outcomes'].values() for p in M[x])


def mix(A,B,t):
    return {a:dict(cost=v['cost'],outcomes={o:[[ (1-t)*p+t*q for p,q in zip(r,s)] for r,s in zip(M,B[a]['outcomes'][o])] for o,M in v['outcomes'].items()}) for a,v in A.items()}


def prepare(models,g,s=None,*,initial=None,discount='1/2',gamma=0,horizon=2,controllers=None,ambiguity='fixed',radius=None,grid=4,witnesses=None):
    need(ambiguity in ('fixed','rectangular','tv','segment'),'ambiguity type')
    need(isinstance(models,list) and 1<=len(models)<=16,'model count')
    need(ambiguity!='tv' or len(models)==1,'TV requires nominal model')
    need(ambiguity!='segment' or len(models)==2,'segment requires two endpoints')
    need(type(grid)is int and 1<=grid<=32,'grid limit')
    A,g,s,I,b,gamma,H,custom,C=contract(models[0],g,s,initial,discount,gamma,horizon,controllers)
    # Deterministic midpoint tails avoid revealing a private choice between endpoint estimates.
    mid=(min(g)+max(g))/2
    if mid not in g:
        C += [dict(initial=0,memory=[dict(action=a,estimate=mid,next={o:0 for o in A[a]['outcomes']})]) for a in A]
    n=len(g);N=len(I);R=None
    if ambiguity=='tv':
        need(radius is not None,'TV radius required');R=list(map(rat,radius)) if isinstance(radius,list) else [rat(radius)]*n
        need(len(R)==n and all(0<=r<=1 for r in R),'TV radius range')
    else:need(radius is None,'radius only for TV')
    def normalize(B):
        B,*_=contract(B,g,s,I,b,gamma,H,custom)
        need(list(B)==list(A) and all(B[a]['cost']==A[a]['cost'] and list(B[a]['outcomes'])==list(A[a]['outcomes']) for a in A),'common action/outcome structure and costs')
        return B
    M=[A]+[normalize(B) for B in models[1:]]
    need(len(set(map(canonical,M)))==len(M),'duplicate models')
    W=[] if witnesses is None else witnesses
    need(isinstance(W,list) and len(W)<=16,'witness count')
    need(not W or ambiguity=='tv','additional witnesses only for TV')
    W=[normalize(B) for B in W]
    for B in W:
        need(all(tv(flat(A,a,x),flat(B,a,x))<=R[x] for a in A for x in range(n)),'witness outside TV ball')
    G=[mix(M[0],M[1],Q(j,grid)) for j in range(grid+1)] if ambiguity=='segment' else M+W
    if ambiguity=='rectangular' and len(M)>1:
        # Every row of the mean belongs to the convex hull of its admissible rows.
        mean=M[0]
        for j,B in enumerate(M[1:],2):mean=mix(mean,B,Q(1,j))
        if canonical(mean) not in set(map(canonical,G)):G=G+[mean]
    nodes=tree(A,H);choices=[(a,d) for a in A for d in sorted(set(g))]
    size=sum(len(C) if z['depth']==H else len(choices) for z in nodes)
    need(size<=30000 and len(G)*N*size<=2000000,'aggregate LP limit')
    need(sum(len(T['memory'])*n for T in C)<=2000,'aggregate controller limit')
    spec=dict(models=M,g=g,s=s,initial=I,discount=b,gamma=gamma,horizon=H,controllers=custom,ambiguity=ambiguity,radius=R,grid=grid,witnesses=W)
    return spec,G,nodes,choices,C


def row_max(spec,a,x,v):
    A=spec['models'][0]
    if spec['ambiguity']=='tv':
        p=flat(A,a,x);return dot(max_tv(p,v,spec['radius'][x]),v)
    return max(dot(flat(B,a,x),v) for B in spec['models'])


def row_choice(spec,a,x,v):
    A=spec['models'][0]
    if spec['ambiguity']=='tv':return max_tv(flat(A,a,x),v,spec['radius'][x])
    return max((flat(B,a,x) for B in spec['models']),key=lambda p:dot(p,v))


def stage_cap(spec):
    return max(max(losses(spec['g'],spec['s'],d)) for d in set(spec['g']))+spec['gamma']*max(a['cost'] for a in spec['models'][0].values())


def genie(spec,B):
    g,s=spec['g'],spec['s'];T=set(g)
    return min(sum(min(dot(M[x],losses(g,s,d)) for d in T) for M in a['outcomes'].values()) for a in B.values() for x in range(len(g)))+spec['gamma']*min(a['cost'] for a in B.values())


def continuity(spec):
    if spec['ambiguity']!='segment':return Q(0)
    A,B=spec['models'];b=spec['discount'];rho=max(tv(flat(A,a,x),flat(B,a,x)) for a in A for x in range(len(spec['g'])))/(2*spec['grid'])
    return stage_cap(spec)*b*rho/((1-b)*(1-b+b*rho))


def validate_policy(spec,nodes,choices,C,p):
    need(isinstance(p,list) and len(p)==len(nodes),'prefix coverage')
    out=[]
    for z,r in zip(nodes,p):
        need(isinstance(r,list),'policy row');r=list(map(rat,r));need(len(r)==(len(C) if z['depth']==spec['horizon'] else len(choices)) and min(r)>=0 and sum(r)==1,'policy simplex');out.append(r)
    return out
