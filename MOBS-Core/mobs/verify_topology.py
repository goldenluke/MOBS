"""Independent topology checker: exact LP certificate verification and GF(2) rank invariant."""
from fractions import Fraction as Q
from .topology_contract import *
from .verify import cert,same,rational

def insert(b,v):
    while v:
        p=v.bit_length()-1
        if p not in b:b[p]=v;return True
        v^=b[p]
    return False

def basis(vectors):
    b={}
    for v in vectors:insert(b,v)
    return b

def cycles(columns):
    """Nullspace vectors in global p-simplex coordinates via elimination with provenance."""
    b={};z=[]
    for i,c in columns:
        v=1<<i
        while c:
            p=c.bit_length()-1
            if p not in b:b[p]=(c,v);break
            d,w=b[p];c^=d;v^=w
        if not c:z.append(v)
    return z

def rank_bars(W):
    """Compute bar multiplicities from ranks of H_p(K_s)->H_p(K_t), not persistence reduction."""
    levels=sorted(set(W.values())); F=sorted(W,key=lambda j:(len(j),j)); idx={j:i for i,j in enumerate(F)}; B={j:sum(1<<idx[j[:i]+j[i+1:]] for i in range(len(j))) if len(j)>1 else 0 for j in F};out=[];N=len(levels)
    for p in range(max(map(len,F))):
        Z=[cycles((idx[j],B[j]) for j in F if len(j)==p+1 and W[j]<=t) for t in levels]
        Y=[basis(B[j] for j in F if len(j)==p+2 and W[j]<=t) for t in levels]
        R={}
        for i in range(N):
            for k in range(i,N):
                b=Y[k].copy();R[i,k]=sum(insert(b,z) for z in Z[i])
        def rank(i,k):return 0 if i<0 else R[i,k]
        for i in range(N):
            for j in range(i+1,N):
                mult=rank(i,j-1)-rank(i-1,j-1)-rank(i,j)+rank(i-1,j)
                need(mult>=0,'negative persistence multiplicity');out.extend([[p,levels[i],levels[j]] for _ in range(mult)])
            mult=rank(i,N-1)-rank(i-1,N-1);need(mult>=0,'negative essential multiplicity');out.extend([[p,levels[i],None] for _ in range(mult)])
    return bar_sort(out)

def threshold_ranks(B,thresholds):
    """Rank of inclusion inner(t)->outer(t): certified lower bound for true Betti."""
    F=sorted(B,key=lambda j:(len(j),j));idx={j:i for i,j in enumerate(F)}
    bd={j:sum(1<<idx[j[:i]+j[i+1:]] for i in range(len(j))) if len(j)>1 else 0 for j in F}
    result=[]
    for t in sorted(set(map(Q,thresholds))):
        ranks=[]
        for p in range(max(map(len,F))):
            z=cycles((idx[j],bd[j]) for j in F if len(j)==p+1 and B[j][1]<=t)
            b=basis(bd[j] for j in F if len(j)==p+2 and B[j][0]<=t)
            ranks.append(sum(insert(b,v) for v in z))
        result.append(dict(threshold=t,betti_lower=ranks,exact=all(u<=t or d>t for d,u in B.values())))
    return result

def check(P,g,s,o,thresholds):
    n=len(P);F=faces(n);need(len(o['local'])==n,'local coverage');local=[cert(c,k,g,s) for c,k in zip(o['local'],P)];count=n;exact=sum(d==u for d,u in local);B={}
    need(set(o['certs'])=={key(j) for j in F if len(j)>1},'face coverage')
    for J in F:
        if len(J)==1:B[J]=(Q(0),Q(0));continue
        K,G,S=stack(P,g,s,J);lo=[local[t][0] for t in J for _ in g];hi=[local[t][1] for t in J for _ in g];row=o['certs'][key(J)]
        a=cert(row['low'],K,G,S,hi);count+=1;exact+=a[0]==a[1]
        if lo==hi:need(row['up'] is None,'duplicate upper proof');b=a
        else:b=cert(row['up'],K,G,S,lo);count+=1;exact+=b[0]==b[1]
        B[J]=(max(Q(0),a[0]),b[1])
    B=closure(n,B);need(same(o['births'],{key(j):list(v) for j,v in B.items()}),'birth bounds')
    L=rank_bars({j:v[0] for j,v in B.items()});U=rank_bars({j:v[1] for j,v in B.items()});need(same(L,o['lower_bars']) and same(U,o['upper_bars']),'persistence mismatch');T=filtration_summary(n,B,thresholds);need(same(T,o['thresholds']),'threshold mismatch')
    # Certified persistence distance to true filtration bounded by width (or half width for midpoint, not computed).
    width=max(u-d for d,u in B.values());return B,dict(certificates=count,exact=exact,faces=len(F),exact_births=sum(d==u for d,u in B.values()),max_birth_width=width,lower_bars=L,upper_bars=U,exact_diagram=L if width==0 else None,thresholds=T,threshold_ranks=threshold_ranks(B,thresholds),endpoint_interleaving_bound=width)

def verify_topology(o):
    P,g,s=contract(o['phases'],o['g'],o['s']);B,r=check(P,g,s,o['base'],o['thresholds']);out=dict(r)
    if 'comparison' in o:
        R,_,_=contract(o['comparison'],g,s);need(len(R)==len(P) and len(R[0][0])==len(P[0][0]),'comparison alignment');C,c=check(R,g,s,o['other'],o['thresholds']);etas=perturb(P,R,g,s);F=faces(len(P));bounds={j:2*max(etas[t] for t in j) if len(j)>1 else Q(0) for j in F}
        need(all(B[j][0]<=C[j][1]+bounds[j] and C[j][0]<=B[j][1]+bounds[j] for j in F),'TV stability contradiction');out['comparison']=c;out['certificates']+=c['certificates'];out['exact']+=c['exact'];out['stability']=dict(phase_radii=etas,uniform_birth_bound=max(bounds.values()),observed_birth_distance=max(abs(B[j][0]-C[j][0]) for j in F) if all(d==u for d,u in list(B.values())+list(C.values())) else None,certified_filtration_distance=min(max(bounds.values()),max(max(abs(B[j][0]-C[j][1]),abs(B[j][1]-C[j][0])) for j in F)))
    else:need('other' not in o,'unexpected comparison')
    return out
