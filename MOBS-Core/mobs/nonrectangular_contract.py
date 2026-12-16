"""Persistent scalar affine kernel ambiguity, with rational polynomial enclosures."""
from fractions import Fraction as Q
from math import comb
from .protocol import need,canonical
from .adaptive_contract import rat
from .conditional_contract import terminal_losses,prepare,rows,row,rebuild
from .vector_contract import value


def prepare_segment(trees,g,s=None,*,splits=32,oracle_tol='1/1000000',**kw):
    need(isinstance(trees,list) and len(trees)==2,'two endpoint models required')
    need(type(splits) is int and 0<=splits<=256,'Bernstein subdivision limit')
    eps=rat(oracle_tol);need(eps>=0,'nonnegative oracle tolerance')
    spec,ts,a=prepare(trees,g,s,ambiguity='fixed',**kw)
    spec.pop('ambiguity');spec.pop('radius');spec.update(splits=splits,oracle_tol=eps)
    return spec,ts,a


def mix(ts,t):
    t=rat(t);need(0<=t<=1,'parameter outside segment')
    ss=rows(ts);base=ss[0];n=len(next(iter(base[0]['actions'].values()))[1][0][0]) if base[0]['actions'] else None
    if n is None:return ts[0]
    assign={(h,a,x):tuple((1-t)*u+t*v for u,v in zip(row(ss[0],h,a,x),row(ss[1],h,a,x))) for h,node in enumerate(base) for a in node['actions'] for x in range(n)}
    return rebuild(base,ss,assign,n)


def polynomials(spec,ts,a,policy,J):
    """Power coefficients of risk and cost, independently of numeric master."""
    ss=rows(ts);base=ss[0];n=len(spec['g']);need(isinstance(policy,list) and len(policy)==len(base),'policy node coverage')
    V=[None]*len(base);C=[None]*len(base)
    def add(z,p,w):
        if len(z)<len(p):z.extend([Q(0)]*(len(p)-len(z)))
        for j,v in enumerate(p):z[j]+=w*v
    L0=terminal_losses(spec,a)
    for h in reversed(range(len(base))):
        L=terminal_losses(spec,a,h) if "node_loss_table" in spec else L0
        node=base[h];k=len(a) if node['stop'] else 0;p=list(map(rat,policy[h]));need(len(p)==k+len(node['actions']) and min(p)>=0 and sum(p)==1,'policy simplex')
        R=[[sum(p[j]*L[j][x] for j in range(k))] for x in range(n)];K=[[Q(0)] for x in range(n)]
        for j,(name,(c,ch)) in enumerate(node['actions'].items(),k):
            for x in range(n):
                R[x][0]+=p[j]*spec['gamma']*c;K[x][0]+=p[j]*c
                for z,(_,child) in enumerate(ch):
                    A=ss[0][h]['actions'][name][1][z][0];B=ss[1][h]['actions'][name][1][z][0]
                    for y in range(n):
                        for out,src in ((R[x],V[child][y]),(K[x],C[child][y])):
                            add(out,src,p[j]*A[x][y]);add(out,[Q(0)]+src,p[j]*(B[x][y]-A[x][y]))
        V[h]=R;C[h]=K
    def aggregate(M,i):
        p=[Q(0)]
        for w,v in zip(spec['initial'][i],M[0]):add(p,v,w)
        while len(p)>1 and p[-1]==0:p.pop()
        return p
    return [aggregate(V,i) for i in J],[aggregate(C,i) for i in J]


def bernstein(p):
    d=len(p)-1
    return [sum(p[j]*Q(comb(k,j),comb(d,j)) for j in range(k+1)) for k in range(d+1)]


def split(b):
    """de Casteljau at midpoint: two exact Bernstein coefficient vectors."""
    left=[b[0]];right=[b[-1]]
    while len(b)>1:
        b=[(x+y)/2 for x,y in zip(b,b[1:])];left.append(b[0]);right.append(b[-1])
    return left,list(reversed(right))


def envelope(p,splits,tol):
    """Global interval for max polynomial, plus a witnessed parameter.
    A leaf's largest Bernstein coefficient bounds its whole interval.
    Endpoints are actual function evaluations; no grid-only inference.
    """
    b=bernstein(p);leaves=[(Q(0),Q(1),b)];best=max((b[0],Q(0)),(b[-1],Q(1)));used=0
    for _ in range(splits):
        i=max(range(len(leaves)),key=lambda j:max(leaves[j][2]));l,u,c=leaves[i]
        if max(c)-best[0]<=tol:break
        mid=(l+u)/2;L,R=split(c);best=max(best,(L[-1],mid));leaves[i:i+1]=[(l,mid,L),(mid,u,R)];used+=1
    U=max(max(c) for l,u,c in leaves)
    return dict(lower=best[0],upper=U,theta=best[1],splits=used,polynomial=p)


def assess(spec,ts,a,policy,J):
    R,C=polynomials(spec,ts,a,policy,J)
    return [[envelope(p,spec['splits'],spec['oracle_tol']) for p in x] for x in (R,C)]
