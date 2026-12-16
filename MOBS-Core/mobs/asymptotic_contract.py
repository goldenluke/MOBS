"""Exact finite Markov reward and average-cost contracts. Standard library only."""
from fractions import Fraction as Q
from math import gcd,lcm
from .protocol import need,canonical
from .adaptive_contract import rat
from .infinite_contract import dot,losses,multiply
from .robust_infinite_contract import prepare,flat,stage_cap
from .verify_infinite import linear_solve
from .verify_robust_infinite import worst


def prepare_average(models,g,s=None,*,initial=None,gamma=0,horizon=1,controllers=None,ambiguity='fixed',radius=None,grid=4,witnesses=None):
    spec,G,nodes,choices,C=prepare(models,g,s,initial=initial,discount=0,gamma=gamma,horizon=horizon,controllers=controllers,ambiguity=ambiguity,radius=radius,grid=grid,witnesses=witnesses)
    del spec['discount']
    return spec,G,nodes,choices,C


def identity(n):return [[Q(int(i==j)) for j in range(n)] for i in range(n)]
def transition(A,a):
    M=list(A[a]['outcomes'].values());n=len(M[0]);return [[sum(v[i][j] for v in M) for j in range(n)] for i in range(n)]
def matmul(A,B):return [multiply(w,B) for w in A]


def recurrent(P):
    n=len(P);reach=[]
    for i in range(n):
        S={i};todo=[i]
        while todo:
            for j,p in enumerate(P[todo.pop()]):
                if p and j not in S:S.add(j);todo.append(j)
        reach.append(S)
    seen=set();classes=[]
    for i in range(n):
        if i in seen:continue
        S=sorted(j for j in reach[i] if i in reach[j]);seen.update(S)
        if set(S)==reach[i]:classes.append(S)
    return classes


def markov_gain_bias(P,r):
    """Exact Cesaro gain and Poisson bias, with one anchor per recurrent class."""
    n=len(P);need(n and len(r)==n and all(len(w)==n and min(w)>=0 and sum(w)==1 for w in P),'Markov reward matrix')
    classes=recurrent(P);g=[None]*n
    for C in classes:
        m=len(C);A=[[Q(int(i==j))-P[C[j]][C[i]] for j in range(m)] for i in range(m)];A[-1]=[Q(1)]*m
        w=linear_solve(A,[Q(0)]*(m-1)+[Q(1)]);need(min(w)>=0 and sum(w)==1,'stationary distribution');v=dot(w,[r[i] for i in C])
        for i in C:g[i]=v
    T=[i for i in range(n) if g[i] is None];R=[i for i in range(n) if g[i] is not None]
    if T:
        v=linear_solve([[Q(int(i==j))-P[i][j] for j in T] for i in T],[sum(P[i][j]*g[j] for j in R) for i in T])
        for i,x in zip(T,v):g[i]=x
    A=[[Q(int(i==j))-P[i][j] for j in range(n)] for i in range(n)];b=[x-y for x,y in zip(r,g)]
    for C in classes:i=C[0];A[i]=identity(n)[i];b[i]=Q(0)
    h=linear_solve(A,b)
    need(all(g[i]==dot(P[i],g) and g[i]+h[i]==r[i]+dot(P[i],h) for i in range(n)),'Poisson identities')
    return g,h


def span(v):return max(v)-min(v)


def controller_data(spec,T,B=None):
    A=spec['models'][0] if B is None else B;n=len(spec['g']);r=[];dest=[];keys=[]
    for z in T['memory']:
        a=z['action'];L=losses(spec['g'],spec['s'],z['estimate']);ds=[z['next'][o]*n+k for o in A[a]['outcomes'] for k in range(n)]
        for x in range(n):r.append(L[x]+spec['gamma']*A[a]['cost']);dest.append(ds);keys.append((a,x))
    return r,dest,keys


def induced(rows,dest):
    N=len(dest);P=[]
    for row,ds in zip(rows,dest):
        p=[Q(0)]*N
        for j,v in zip(ds,row):p[j]+=v
        P.append(p)
    return P


def fixed_tail(spec,T,B):
    r,dest,keys=controller_data(spec,T,B);P=induced([flat(B,a,x) for a,x in keys],dest);g,h=markov_gain_bias(P,r)
    n=len(spec['g']);j=T['initial']*n
    return g[j:j+n],span(h)


def check_robust_tail(spec,T,cert):
    from .conditional_contract import tv
    need(isinstance(cert,dict) and set(cert)=={'gain','bias','rows'},'average tail certificate fields')
    r,dest,keys=controller_data(spec,T);N=len(r);g=list(map(rat,cert['gain']));h=list(map(rat,cert['bias']));cap=stage_cap(spec)
    need(len(g)==len(h)==N and all(0<=x<=cap for x in g),'gain/bias dimensions or range')
    for i,(a,x) in enumerate(keys):
        need(worst(spec,a,x,[g[j] for j in dest[i]])<=g[i],'gain not superharmonic')
        need(r[i]+worst(spec,a,x,[h[j] for j in dest[i]])<=g[i]+h[i],'bias not supersolution')
    rows=cert['rows'];exact=False
    if rows is not None:
        need(isinstance(rows,list) and len(rows)==N,'tail adversary row coverage');rows=[tuple(map(rat,w)) for w in rows]
        for (a,x),w in zip(keys,rows):
            p=flat(spec['models'][0],a,x);need(len(w)==len(p) and min(w)>=0 and sum(w)==1,'tail adversary probability')
            need(tv(p,w)<=spec['radius'][x] if spec['ambiguity']=='tv' else any(w==flat(B,a,x) for B in spec['models']),'tail adversary inadmissible')
        P=induced(rows,dest);need(all(g[i]==dot(P[i],g) and g[i]+h[i]==r[i]+dot(P[i],h) for i in range(N)),'tail equality witness invalid');exact=True
    n=len(spec['g']);j=T['initial']*n
    return g[j:j+n],span(h),exact


def genie_data(spec,B):
    """At t>=1 reveal previous state and model before deciding at t-1.
    The expected loss at t plus cost at t-1 is bounded below by this reward.
    """
    n=len(spec['g']);actions=list(B);L=[losses(spec['g'],spec['s'],d) for d in set(spec['g'])];P=[transition(B,a) for a in actions]
    rewards=[[sum(min(dot(M[x],v) for v in L) for M in B[a]['outcomes'].values())+spec['gamma']*B[a]['cost'] for a in actions] for x in range(n)]
    return actions,P,rewards


def check_genie(spec,B,cert):
    need(isinstance(cert,dict) and set(cert)=={'gain','bias'},'genie fields');g=list(map(rat,cert['gain']));h=list(map(rat,cert['bias']));a,P,r=genie_data(spec,B);n=len(r)
    need(len(g)==len(h)==n and all(0<=v<=stage_cap(spec) for v in g),'genie dimensions/range')
    for x in range(n):
        for j in range(len(a)):
            need(dot(P[j][x],g)>=g[x],'genie gain inequality')
            need(r[x][j]+dot(P[j][x],h)>=g[x]+h[x],'genie bias inequality')
    return g,span(h)


def prefix_value(spec,nodes,choices,p,tails,B=None):
    """No prefix reward in Cesaro limit; propagate terminal gains."""
    n=len(spec['g']);A=spec['models'][0];H=spec['horizon'];V=[None]*len(nodes)
    for j in reversed(range(len(nodes))):
        z=nodes[j];r=p[j]
        if z['depth']==H:V[j]=[sum(w*v[x] for w,v in zip(r,tails)) for x in range(n)];continue
        V[j]=[Q(0)]*n
        for prob,(a,d) in zip(r,choices):
            if not prob:continue
            v=[V[z['children'][a][o]][k] for o in A[a]['outcomes'] for k in range(n)]
            for x in range(n):V[j][x]+=prob*(worst(spec,a,x,v) if B is None else dot(flat(B,a,x),v))
    return [dot(w,V[0]) for w in spec['initial']]


def period(P,C):
    root=C[0];S=set(C);d={root:0};todo=[root]
    while todo:
        i=todo.pop()
        for j in C:
            if P[i][j] and j not in d:d[j]=d[i]+1;todo.append(j)
    p=0
    for i in C:
        for j in C:
            if P[i][j]:p=gcd(p,abs(d[i]+1-d[j]))
    need(p>0,'invalid recurrent period');return p


def blind_phase_data(spec,G):
    """Exact phase limit for action-independent dynamics and observations independent
    of hidden states, future state, and persistent model. None outside this class.
    """
    if spec['ambiguity']!='fixed':return None
    A=G[0];n=len(spec['g']);a0=next(iter(A));P=[];L=1
    obs={a:{o:sum(M[0]) for o,M in v['outcomes'].items()} for a,v in A.items()}
    for B in G:
        T=transition(B,a0)
        if any(M[x][y]!=obs[a][o]*T[x][y] for a,v in B.items() for o,M in v['outcomes'].items() for x in range(n) for y in range(n)):return None
        P.append(T)
        for C in recurrent(T):L=lcm(L,period(T,C))
    if L>64:return None
    phases=[]
    for T in P:
        TL=identity(n)
        for _ in range(L):TL=matmul(TL,T)
        # P^L has only aperiodic recurrent classes. Its Cesaro projector is its ordinary limit.
        cols=[markov_gain_bias(TL,[Q(int(i==j)) for i in range(n)])[0] for j in range(n)]
        proj=[list(w) for w in zip(*cols)];W=matmul(spec['initial'],proj);seq=[]
        for _ in range(L):seq.append(W);W=matmul(W,T)
        phases.append(seq)
    targets=sorted(set(spec['g']));cost=spec['gamma']*min(v['cost'] for v in A.values());loss=[losses(spec['g'],spec['s'],d) for d in targets]
    R=[[[dot(W[i],v)+cost for v in loss] for W in seq] for seq in phases for i in range(len(spec['initial']))]
    return L,targets,R


def segment_menu_values(spec,C):
    """Endpoint gains and safe interior gains on the fixed support graph.
    For 0<theta<1, the graph of P(theta) is the union of endpoint graphs.
    Every finite chain reaches a recurrent class a.s.; the largest recurrent
    reward accessible from a state bounds its Cesaro gain. No uniform mixing
    rate is asserted. If recurrent rewards are constant, bounds can be exact.
    """
    A,B=spec['models'];n=len(spec['g']);I=spec['initial'];tables=[[],[],[]]
    for T in C:
        for j,M in enumerate((A,B)):
            v,_=fixed_tail(spec,T,M);tables[j].append([dot(w,v) for w in I])
        r,dest,keys=controller_data(spec,T);N=len(r);P=induced([tuple((p+q)/2 for p,q in zip(flat(A,a,x),flat(B,a,x))) for a,x in keys],dest)
        R=set(i for S in recurrent(P) for i in S);u=[]
        for i in range(T['initial']*n,(T['initial']+1)*n):
            S={i};todo=[i]
            while todo:
                for j,p in enumerate(P[todo.pop()]):
                    if p and j not in S:S.add(j);todo.append(j)
            u.append(max(r[j] for j in S&R))
        tables[2].append([dot(w,u) for w in I])
    return [[list(v) for v in zip(*tab)] for tab in tables]
