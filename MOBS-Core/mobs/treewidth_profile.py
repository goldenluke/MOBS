"""Exact cardinal density via tree decompositions, standard-library arithmetic.
The decomposition is of the primal graph, not the incidence graph.
"""
from fractions import Fraction as Q
from math import lcm
from .protocol import need,canonical
from .adaptive_contract import rat

MAX_N=300
MAX_WIDTH=10
MAX_WORK=100_000_000

def minfill(n,E):
    """Deterministic min-fill heuristic. Width is an upper bound, not an optimum."""
    adj=[set() for _ in range(n)]
    for T,_ in E:
        for x in T:adj[x].update(set(T)-{x})
    left=set(range(n));order=[];bags=[]
    while left:
        def score(x):
            s=sorted(adj[x]&left);return (sum(b not in adj[a] for i,a in enumerate(s) for b in s[i+1:]),len(s),x)
        x=min(left,key=score);s=adj[x]&left;need(len(s)<=MAX_WIDTH,'min-fill exceeds width limit; supply a decomposition');bags.append(sorted(s|{x}));order.append(x)
        for y in s:adj[y].update(s-{y})
        left.remove(x)
    pos={x:i for i,x in enumerate(order)};parents=[];roots=[]
    for i,B in enumerate(bags):
        later=[pos[x] for x in B if pos[x]>i]
        if later:parents.append([i,min(later)])
        else:roots.append(i)
    for j in roots[1:]:parents.append([roots[0],j])
    return bags,parents

def contract(n,edges,vertex_weights=None,bags=None,links=None):
    need(type(n)is int and 1<=n<=MAX_N,'treewidth vertex limit')
    need(isinstance(edges,(list,tuple)) and len(edges)<=10000,'edge limit');E=[];seen=set()
    for T,w in edges:
        need(isinstance(T,(list,tuple)) and 1<=len(T)<=MAX_WIDTH+1 and all(type(i)is int and 0<=i<n for i in T) and len(set(T))==len(T),'hyperedge vertices')
        T=tuple(sorted(T));w=rat(w);need(T not in seen and w>=0,'duplicate or negative edge');seen.add(T);E.append((T,w))
    W=[Q(1)]*n if vertex_weights is None else list(map(rat,vertex_weights));need(len(W)==n and min(W)>0,'vertex weights')
    if bags is None:need(links is None,'links without bags');bags,links=minfill(n,E)
    need(isinstance(bags,list) and 1<=len(bags)<=2*n+1 and isinstance(links,list) and len(links)==len(bags)-1,'decomposition size')
    B=[]
    for b in bags:
        need(isinstance(b,(list,tuple)) and len(b)<=MAX_WIDTH+1 and all(type(i)is int and 0<=i<n for i in b) and len(set(b))==len(b),'bag vertices/width');B.append(sorted(b))
    N=len(B);A=[[] for _ in B];L=[]
    for e in links:
        need(isinstance(e,(list,tuple)) and len(e)==2 and all(type(i)is int and 0<=i<N for i in e) and e[0]!=e[1],'decomposition edge');a,b=sorted(e);need(b not in A[a],'duplicate decomposition edge');A[a].append(b);A[b].append(a);L.append([a,b])
    L.sort();parent={0:-1};order=[0]
    for a in order:
        for b in sorted(A[a]):
            if b==parent[a]:continue
            need(b not in parent,'decomposition cycle');parent[b]=a;order.append(b)
    need(len(order)==N,'disconnected decomposition')
    sets=list(map(set,B));locations=[[] for _ in range(n)]
    for i in order:
        for v in B[i]:locations[v].append(i)
    owner=[]
    for v,loc in enumerate(locations):
        need(bool(loc),'missing vertex');s=set(loc);roots=[i for i in loc if parent[i] not in s];need(len(roots)==1,'running intersection violated');owner.append(roots[0])
    hosted=[[] for _ in B]
    for T,w in E:
        i=next((i for i in locations[T[0]] if set(T)<=sets[i]),None);need(i is not None,'uncovered hyperedge');hosted[i].append((T,w))
    a=lcm(*(x.denominator for _,x in E));b=lcm(*(x.denominator for x in W));V=[int(x*b) for x in W];M=sum(int(w*a) for _,w in E);bits=max(1,M.bit_length())+2*sum(V).bit_length()+2
    need(bits<=1024,'integer weight bit limit')
    # Work estimate uses all masks and conservative n^2 convolution bound.
    work=sum(2**len(bag)*(1+len(A[i])) for i,bag in enumerate(B))
    uniform=len(set(W))==1
    need(work*n*n*(1 if uniform else n*(bits+2))<=MAX_WORK,'treewidth estimated work limit')
    return E,W,B,L,parent,order,owner,hosted,Q(b,a),V,M,bits

def dp(B,parent,order,owner,hosted,W,z=Q(0),limit=None):
    """Return optimal additive scores and witness bitsets by exact cardinality.
    Messages retain only separator selections and cardinality. Each factor is
    counted once at its host; each vertex is counted once at its owner.
    """
    n=len(W);limit=n if limit is None else limit;bags=[sum(1<<x for x in bag) for bag in B];owned=[0]*len(B)
    for v,i in enumerate(owner):owned[i]|=1<<v
    children=[[] for _ in B]
    for i in order[1:]:children[parent[i]].append(i)
    msg={};states=0;transitions=0
    for i in reversed(order):
        sep=bags[i]&bags[parent[i]] if parent[i]>=0 else 0;out={};loc=[(sum(1<<x for x in T),w) for T,w in hosted[i]]
        mask=bags[i]
        while True:
            own=mask&owned[i];k=own.bit_count();v=sum(w for T,w in loc if mask&T==T)-z*sum(W[x] for x in B[i] if own>>x&1)
            tab={k:(v,own)} if k<=limit else {};states+=1
            for c in children[i]:
                sub=msg[c][mask&bags[c]];new={}
                for k,(v,S) in tab.items():
                    for j,(u,T) in sub.items():
                        if k+j>limit:continue
                        transitions+=1;score=v+u
                        if k+j not in new or score>new[k+j][0]:new[k+j]=(score,S|T)
                tab=new
            dest=out.setdefault(mask&sep,{})
            for k,val in tab.items():
                if k not in dest or val[0]>dest[k][0]:dest[k]=val
            if mask==0:break
            mask=(mask-1)&bags[i]
        msg[i]=out
        for c in children[i]:del msg[c]
    return msg[0][0],states,transitions

def value(E,W,S):
    return sum(w for T,w in E if all(S>>x&1 for x in T))/sum(w for i,w in enumerate(W) if S>>i&1)

def treewidth_density_profile(n,edges,vertex_weights=None,bags=None,links=None):
    E,W,B,L,P,O,owner,H,scale,V,M,bits=contract(n,edges,vertex_weights,bags,links);levels=[];calls=0
    def run(z=Q(0),limit=None):
        nonlocal calls
        calls+=1;return dp(B,P,O,owner,H,W,z,limit)[0]
    if len(set(W))==1:
        tab=run();best=None
        for k in range(1,n+1):
            v,S=tab[k];x=v/(k*W[0]);best=(x,S) if best is None or x>best[0] else best;levels.append(dict(order=k,value=best[0],witness=[i for i in range(n) if best[1]>>i&1]))
    else:
        # Rational separation: distinct densities (after integer scaling) differ by >=1/sum(V)^2.
        sep=scale/Q(sum(V)**2);hi0=Q(M)*scale+scale;low=Q(0);S=1
        for k in range(1,n+1):
            lo=low;hi=hi0
            while hi-lo>=sep:
                z=(lo+hi)/2;tab=run(z,k);v,T=max((v,T) for j,(v,T) in tab.items() if j)
                if v>=0:lo=z;S=T
                else:hi=z
            low=value(E,W,S);levels.append(dict(order=k,value=low,witness=[i for i in range(n) if S>>i&1]))
    job=dict(kind='treewidth_density_profile',n=n,edges=E,vertex_weights=W,bags=B,links=L,levels=levels);job['summary']=summarize(job);return job

def summarize(o):
    n=o['n'];E,W,B,L,P,O,owner,H,_,_,_,_=contract(n,o['edges'],o['vertex_weights'],o['bags'],o['links']);need(canonical([E,W,B,L])==canonical([o['edges'],o['vertex_weights'],o['bags'],o['links']]),'noncanonical decomposition');levels=o['levels'];need(len(levels)==n,'profile coverage');values=[];states=transitions=calls=0
    for k,r in enumerate(levels,1):
        J=r['witness'];need(set(r)=={'order','value','witness'} and r['order']==k and isinstance(J,list) and 1<=len(J)<=k and J==sorted(set(J)) and all(type(i)is int and 0<=i<n for i in J),'invalid density witness');v=rat(r['value']);need(v==value(E,W,sum(1<<i for i in J)),'density witness value');values.append(v)
    if len(set(W))==1:
        tab,states,transitions=dp(B,P,O,owner,H,W);calls=1
        for k in range(1,n+1):need(tab[k][0]<=values[k-1]*k*W[0],'density upper violation')
    else:
        for k,z in enumerate(values,1):
            tab,s,t=dp(B,P,O,owner,H,W,z,k);states+=s;transitions+=t;calls+=1;need(max(v for j,(v,_) in tab.items() if j)<=0,'density threshold violated')
    need(all(a<=b for a,b in zip(values,values[1:])),'density monotonicity')
    return dict(levels=values,critical_order=values.index(values[-1])+1,vertex_count=n,treewidth_upper=max(map(len,B))-1,bags=len(B),dp_calls_verifier=calls,dp_states_verifier=states,dp_transitions_verifier=transitions,full_enumeration=2**n-1,uniform_vertex_weights=len(set(W))==1,certificates=n,exact=n)

def verify_treewidth_profile(o):
    need(set(o)=={'kind','n','edges','vertex_weights','bags','links','levels','summary'},'treewidth fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'treewidth summary mismatch');return r
