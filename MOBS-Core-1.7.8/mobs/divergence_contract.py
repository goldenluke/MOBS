"""Finite row-rectangular W1 and oriented KL contracts (rational certificates)."""
from fractions import Fraction as Q
from functools import lru_cache
from .protocol import need
from .adaptive_contract import rat
from .conditional_contract import terminal_losses,prepare, rows, row, rebuild
from .vector_contract import value
from .verify_expected import dot

KINDS=('wasserstein','kl_forward','kl_reverse')
MAX_ALPHABET=16
MAX_ROWS=512
SCALE=10**15

def metric(m,c=None):
    C=[[Q(int(i!=j)) for j in range(m)] for i in range(m)] if c is None else [list(map(rat,z)) for z in c]
    need(len(C)==m and all(len(z)==m for z in C),'metric shape')
    need(all(C[i][j]==C[j][i] and (C[i][j]>0 if i!=j else C[i][j]==0) for i in range(m) for j in range(m)),'metric symmetry/positivity')
    need(all(C[i][j]<=C[i][k]+C[k][j] for i in range(m) for j in range(m) for k in range(m)),'metric triangle inequality')
    return C

def prepare_divergence(trees,g,s=None,*,ambiguity='wasserstein',radius=None,metrics=None,**kw):
    need(ambiguity in KINDS and len(trees)==1,'one nominal tree, W1 or oriented KL')
    spec,ts,a=prepare(trees,g,s,ambiguity='tv',radius=0,**kw)
    need(radius is not None,'radius required')
    n=len(g);R=list(map(rat,radius)) if isinstance(radius,list) else [rat(radius)]*n
    need(len(R)==n and min(R)>=0,'nonnegative radius per origin state')
    base=rows(ts)[0] if ts[0] is not None else []
    sizes={n*len(ch) for node in base for c,ch in node['actions'].values()}
    need(max(sizes,default=0)<=MAX_ALPHABET and n*sum(len(h['actions']) for h in base)<=MAX_ROWS,'divergence row/ alphabet limit')
    need(metrics is None or isinstance(metrics,dict),'metric mapping by joint alphabet size')
    metrics=metrics or {};need(set(metrics)<={str(m) for m in sizes},'unused metric size')
    need(ambiguity=='wasserstein' or not metrics,'metric only for Wasserstein')
    spec.update(ambiguity=ambiguity,radius=R,metrics={str(m):metric(m,metrics.get(str(m))) for m in sorted(sizes)} if ambiguity=='wasserstein' else {})
    return spec,ts,a

def down(x):return Q(x.numerator*SCALE//x.denominator,SCALE)
def up(x):return -down(-x)

def _log12(x):
    # x in [1,2], z in [0,1/3]; positive series plus geometric remainder.
    z=(x-1)/(x+1);z2=z*z;t=z;s=Q(0)
    for k in range(24):s+=t/(2*k+1);t*=z2
    return 2*s,2*(s+t/(49*(1-z2)))

@lru_cache(maxsize=8192)
def log_bounds(x):
    x=Q(x);need(x>0,'log positive');k=0
    while x<1:x*=2;k-=1
    while x>2:x/=2;k+=1
    l,u=_log12(x);a,b=_log12(Q(2));lo=l+k*(a if k>=0 else b);hi=u+k*(b if k>=0 else a)
    return down(lo),up(hi)

def kl_bounds(a,b):
    """None denotes +infinity. All logs natural; 0 log(0/b)=0."""
    if a==b:return Q(0),Q(0)
    if any(x>0 and y==0 for x,y in zip(a,b)):return None
    L=U=Q(0)
    for x,y in zip(a,b):
        if x:
            l,u=log_bounds(x/y);L+=x*l;U+=x*u
    return max(Q(0),L),U

def simplex(q,m):
    q=list(map(rat,q));need(len(q)==m and min(q)>=0 and sum(q)==1,'row simplex');return q

def feasible(kind,p,r,cert,C=None):
    m=len(p);q=simplex(cert['q'],m)
    if kind=='wasserstein':
        T=[list(map(rat,z)) for z in cert['transport']];need(len(T)==m and all(len(z)==m and min(z)>=0 for z in T),'transport shape/nonnegative')
        need([sum(z) for z in T]==list(p) and [sum(z[j] for z in T) for j in range(m)]==q,'transport marginals')
        need(sum(dot(z,c) for z,c in zip(T,C))<=r,'transport budget')
    else:
        b=kl_bounds(q,p) if kind=='kl_forward' else kl_bounds(p,q)
        need(b is not None and b[1]<=r,'KL witness not certified feasible')
    return q

def kl_affine(kind,p,u):
    # D >= b + a*q; forward domain is nominal support only.
    ix=[i for i,x in enumerate(p) if x];need(all(u[i]>0 for i in ix),'KL anchor support')
    if kind=='kl_forward':
        need(all(u[i]==0 for i in range(len(p)) if not p[i]),'forward anchor outside support')
        return ix,[log_bounds(u[i]/p[i])[0] for i in ix],Q(0)
    b=kl_bounds(p,u)[0]+1
    return list(range(len(p))),[-p[i]/u[i] if p[i] else Q(0) for i in range(len(p))],b

def upper(kind,p,v,r,cert,C=None):
    q=feasible(kind,p,r,cert,C)
    if r==0:
        need(q==list(p),'zero radius');return dot(p,v)
    t=rat(cert['multiplier']);need(t>=0,'nonnegative dual multiplier')
    if kind=='wasserstein':
        return t*r+sum(x*max(y-t*c for y,c in zip(v,z)) for x,z in zip(p,C))
    u=simplex(cert['anchor'],len(p));ix,a,b=kl_affine(kind,p,u)
    return t*(r-b)+max(v[i]-t*z for i,z in zip(ix,a))

def row_layout(spec,ts):
    base=rows(ts)[0];n=len(spec['g'])
    for h in reversed(range(len(base))):
        for name,(c,ch) in base[h]['actions'].items():
            for x in range(n):
                p=row(base,h,name,x);yield h,name,x,p,spec['radius'][x],spec['metrics'].get(str(len(p)))

def witness(spec,ts,proof):
    layout=list(row_layout(spec,ts));need(len(proof)==len(layout),'adversarial row coverage');assign={}
    for (h,name,x,p,r,C),c in zip(layout,proof):assign[h,name,x]=feasible(spec['ambiguity'],p,r,c,C)
    ss=rows(ts);return rebuild(ss[0],ss,assign,len(spec['g']))

def evaluate_policy(spec,ts,a,policy,J,objective,proof=None,oracle=None):
    base=rows(ts)[0];n=len(spec['g']);kind=spec['ambiguity'];need(len(policy)==len(base),'policy coverage')
    V=[None]*len(base);out=[];it=iter(proof or [])
    L0=terminal_losses(spec,a)
    for h in reversed(range(len(base))):
        L=terminal_losses(spec,a,h) if "node_loss_table" in spec else L0
        node=base[h];k=len(a) if node['stop'] else 0;p=simplex(policy[h],k+len(node['actions']))
        z=[sum(p[j]*L[j][x] for j in range(k)) if objective=='risk' else Q(0) for x in range(n)]
        for j,(name,(cost,ch)) in enumerate(node['actions'].items(),k):
            vals=[v for _,i in ch for v in V[i]]
            for x in range(n):
                q=row(base,h,name,x);r=spec['radius'][x];C=spec['metrics'].get(str(len(q)))
                c=oracle(kind,q,vals,r,C) if oracle is not None else next(it,None);need(c is not None,'missing row proof');out.append(c)
                U=upper(kind,q,vals,r,c,C);z[x]+=p[j]*(cost*(spec['gamma'] if objective=='risk' else 1)+U)
        V[h]=z
    need(next(it,None) is None,'extra row proof')
    return [dot(spec['initial'][i],V[0]) for i in J],out


def calibrated_radii(counts,alpha='1/20',anytime=True,metrics=None):
    """Rowwise confidence balls: stationary labelled samples, known finite alphabets.
    Reverse KL uses method of types; W1 uses diameter times a simultaneous TV radius.
    None means no finite reverse KL radius is asserted (unvisited row).
    """
    from .learning_contract import radius as tv_radius
    alpha=rat(alpha);need(0<alpha<1 and type(anytime)is bool,'confidence parameters')
    need(isinstance(counts,list) and 1<=len(counts)<=MAX_ROWS,'count rows')
    need(all(isinstance(c,list) and 1<=len(c)<=MAX_ALPHABET and all(type(z)is int and 0<=z<=10**12 for z in c) for c in counts),'count cells')
    R=len(counts);metrics=metrics or {};need(set(metrics)<={str(len(c)) for c in counts},'unused metric size')
    ans=[]
    for c in counts:
        m=len(c);N=sum(c);C=metric(m,metrics.get(str(m)));diam=max(map(max,C));p=[Q(z,N) for z in c] if N else [Q(1,m)]*m
        tv=tv_radius(N,m,R,alpha,anytime)
        # m=1 is a known singleton, even without data.
        k=Q(0) if m==1 else None if not N else (m*log_bounds(Q(N+1))[1]+log_bounds(Q(R)*(N*(N+1) if anytime else 1)/alpha)[1])/N
        ans.append(dict(visits=N,center=p,tv_radius=tv,wasserstein_radius=diam*tv,kl_reverse_radius=k))
    return dict(confidence=1-alpha,anytime=anytime,rows=ans,assumption='stationary labelled conditional rows; known finite alphabets; each family simultaneous separately')
