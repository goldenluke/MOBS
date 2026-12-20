"""Rational finite conditional ambiguity contracts; no optimizer imports."""
from fractions import Fraction as Q
from itertools import product
from .protocol import need,canonical
from .adaptive_contract import rat
from .vector_adaptive_contract import normalize,decoders,maxpath
from .vector_contract import value
from .dynamic_contract import structure

MAX_MODELS=32
MAX_AGG_STATES=128
MAX_CELLS=2000000

def signature(t):
    return (t['stop'],tuple((a,v['cost'],tuple(signature(o['next']) for o in v['outcomes'])) for a,v in t['actions'].items()))

def prepare(trees,g,s=None,*,initial=None,path_budget=None,expected_budget=None,gamma=0,norm='l1',directions=None,facets=None,ambiguity='fixed',radius=None,rounds=8,profile=True,threshold=0,tol=0):
    need(ambiguity in ('fixed','rectangular','tv'),'ambiguity type')
    need(isinstance(trees,list) and 1<=len(trees)<=MAX_MODELS,'kernel catalog size')
    need(type(rounds)is int and 1<=rounds<=32 and type(profile)is bool,'round/profile limit')
    need(ambiguity!='tv' or len(trees)==1,'TV requires one nominal tree')
    spec,t=normalize(trees[0],g,s,initial=initial,path_budget=path_budget,expected_budget=expected_budget,gamma=gamma,norm=norm,directions=directions,facets=facets)
    raw=[spec.pop('tree')];ts=[t];n=len(g)
    for x in trees[1:]:
        v,u=normalize(x,spec['g'],spec['s'],initial=spec['initial'],path_budget=spec['path_budget'],expected_budget=spec['expected_budget'],gamma=spec['gamma'],facets=spec['facets'])
        need(signature(v['tree'])==signature(raw[0]),'kernels must share observable structure and costs')
        raw.append(v['tree']);ts.append(u)
    need(len({canonical(t) for t in raw})==len(raw),'duplicate input kernels')
    R=None
    if ambiguity=='tv':
        need(radius is not None,'TV radii required');R=list(map(rat,radius)) if isinstance(radius,list) else [rat(radius)]*n
        need(len(R)==n and min(R)>=0 and max(R)<=1,'TV radii range')
    else:need(radius is None,'radius only for TV')
    need(not profile or len(spec['initial'])<=8,'profile scenario limit')
    tau,e=rat(threshold),rat(tol);need(min(tau,e)>=0,'threshold/tol')
    spec.update(trees=raw,ambiguity=ambiguity,radius=R,rounds=rounds,profile=profile,threshold=tau,tol=e)
    return spec,ts,decoders(spec['g'],spec['facets'])

def rows(trees):
    """Common flattened tree; rows are joint distributions over (o,x')."""
    return [structure(t) for t in trees]

def row(nodes,h,a,x):
    return tuple(v for M,j in nodes[h]['actions'][a][1] for v in M[x])

def tv(p,q):return sum(abs(x-y) for x,y in zip(p,q))/2

def max_tv(p,v,r):
    """Exact linear maximization over simplex TV ball, via mass transfer."""
    q=list(p);lo=sorted(range(len(p)),key=lambda j:(v[j],j));hi=list(reversed(lo));i=j=0
    while r and i<len(p) and j<len(p):
        a,b=lo[i],hi[j]
        if v[a]>=v[b]:break
        z=min(r,q[a],1-q[b]);q[a]-=z;q[b]+=z;r-=z
        if not q[a]:i+=1
        if q[b]==1:j+=1
    return tuple(q)

def terminal_losses(spec,a,h=None):
    """Internal loss table override for independently normalized smooth models."""
    if h is not None and "node_loss_table" in spec:return spec["node_loss_table"][h]
    if "loss_table" in spec:return spec["loss_table"]
    return [[value(d,g,F)/s for g,F,s in zip(spec["g"],spec["facets"],spec["s"])] for d in a]

def master(spec,trees,a,J):
    """One common behavioral policy, hidden persistent model label in block-diagonal kernels."""
    if not trees or trees[0] is None:return None
    m=len(trees);n=len(spec['g']);N=m*n;need(m<=MAX_MODELS and N<=MAX_AGG_STATES,'master model/state limit')
    ss=rows(trees);base=ss[0];need(N*N*sum(len(ch) for h in base for c,ch in h['actions'].values())<=MAX_CELLS,'master matrix limit')
    L0=[z*m for z in terminal_losses(spec,a)];Z=[Q(0)]*N;out=[]
    for h,node in enumerate(base):
        L=[z*m for z in terminal_losses(spec,a,h)] if "node_loss_table" in spec else L0
        choices=[(l,Z,[]) for l in L] if node['stop'] else []
        for name,(c,ch) in node['actions'].items():
            children=[]
            for k,(_,j) in enumerate(ch):
                M=[[Q(0)]*N for _ in range(N)]
                for b in range(m):
                    Mb=ss[b][h]['actions'][name][1][k][0]
                    for x in range(n):M[b*n+x][b*n:b*n+n]=Mb[x]
                children.append((M,j))
            choices.append(([spec['gamma']*c]*N,[c]*N,children))
        out.append(choices)
    I=[];B=[];budget=spec['expected_budget'];p=maxpath(trees[0]);
    for b in range(m):
        for i in J:
            I.append([Q(0)]*(b*n)+spec['initial'][i]+[Q(0)]*((m-b-1)*n));B.append(p if budget is None else budget[i])
    need(len(I)<=256 and len(I)*sum(len(h) for h in out)<=MAX_CELLS,'master realization limit')
    return out,I,B,Q(1),None,Q(0),Q(0)

def rebuild(base,ss,assign,n):
    def walk(h):
        node=base[h];actions={}
        for name,(c,ch) in node['actions'].items():
            outs=[]
            for k,(_,j) in enumerate(ch):
                M=[list(assign[h,name,x][k*n:(k+1)*n]) for x in range(n)]
                outs.append(dict(M=M,next=walk(j)))
            actions[name]=dict(cost=c,outcomes=outs)
        return dict(stop=node['stop'],actions=actions)
    return walk(0)

def admissible(spec,ts,t):
    """Check each serialized adversarial model against the declared set."""
    from .dynamic_contract import contract
    n=len(spec['g']);raw,_,*_=contract(t,[0]*n,spec['s'],spec['initial'],maxpath(ts[0]),0)
    need(canonical(raw)==canonical(t) and signature(raw)==signature(ts[0]),'adversarial tree structure')
    if spec['ambiguity']=='fixed':
        need(any(canonical(raw)==canonical(x) for x in ts),'outside fixed catalog');return raw
    ss=rows(ts);s=structure(raw)
    for h,node in enumerate(ss[0]):
        for name in node['actions']:
            for x in range(n):
                p=row(s,h,name,x);options=[row(z,h,name,x) for z in ss]
                if spec['ambiguity']=='rectangular':need(p in options,'outside rectangular row hull vertices')
                else:need(tv(p,options[0])<=spec['radius'][x],'outside TV ball')
    return raw
