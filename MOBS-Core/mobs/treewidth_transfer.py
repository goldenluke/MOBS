"""Tree-decomposition optimization of a verified robust witness packing.
Exact density is a certified lower bound on the minimax profile, not an exact
minimax result unless a separate upper bound meets it.
"""
from fractions import Fraction as Q
from collections import defaultdict
from .protocol import need,canonical
from .profile_contract import key
from .treewidth_profile import treewidth_density_profile,verify_treewidth_profile

def data(source,subset=None,packing_order=None):
    from .verify import verify_job
    R=verify_job(source);kind=source['kind'];need(kind in ('robust_cardinal_law','optimal_witness_coupling'),'verified witness source required')
    candidates=R['sources'];need(bool(candidates),'no verified packings');candidates=[x for x in candidates if sum(map(Q,x['prior']))>0];need(bool(candidates),'no positive risk prior')
    J=max(candidates,key=lambda x:len(x['subset']))['subset'] if subset is None else subset
    z=next((x for x in candidates if x['subset']==J),None);need(z is not None,'unknown witness subset');lam=list(map(Q,z['prior']));off=list(map(Q,z['offset']));active=z.get('active',J);h=len(lam)
    if kind=='robust_cardinal_law':
        need(packing_order is None,'packing order only for optimal coupling');W={int(m):Q(v) for m,v in source['packings'][key(J)].items()}
    else:
        from .coupling_contract import family_setup,plan_tables,lp_contract
        s,ts,a,n,q,r,b,e=family_setup(source['robust']);t=plan_tables(source['robust'],s,ts,a,tuple(J),b,e,z['pass_index']);U=lp_contract([t['cap']],h,len(t['tables'])*(r+1),'union');need(U is not None,'union LP unavailable')
        k=h if packing_order is None else packing_order;need(type(k)is int and 1<=k<=h,'invalid packing order');W=defaultdict(Q)
        for i,w in source['sources'][key(J)]['union'][k-1]['primal'].items():W[U['unions'][int(i)]]+=Q(w)
        packing_order=k
    # Restrict to positive prior vertices. Dropping other edges only weakens the bound.
    idx=[i for i,p in enumerate(lam) if p>0];S=sum(1<<i for i in idx);need(bool(idx),'empty positive prior support');W={m:w for m,w in W.items() if m&S==m and w>0};shift=max(off[i]/lam[i] for i in idx);E=defaultdict(Q);pos={i:j for j,i in enumerate(idx)}
    for m,w in W.items():E[tuple(pos[i] for i in idx if m>>i&1)]+=w
    # Shift the additive budget penalty so every edge coefficient is nonnegative.
    for i in idx:
        w=shift*lam[i]-off[i]
        if w:E[(pos[i],)]+=w
    return R,J,packing_order,[active[i] for i in idx],[(T,w) for T,w in sorted(E.items()) if w],[lam[i] for i in idx],shift

def treewidth_witness_profile(source,subset=None,packing_order=None,bags=None,links=None):
    R,J,k,A,E,W,shift=data(source,subset,packing_order);d=treewidth_density_profile(len(A),E,W,bags,links);o=dict(kind='treewidth_witness_profile',source=source,subset=J,packing_order=k,density=d);o['summary']=summarize(o);return o

def summarize(o):
    R,J,k,A,E,W,shift=data(o['source'],o['subset'],o['packing_order']);d=o['density'];need(d['kind']=='treewidth_density_profile' and d['n']==len(A) and canonical(d['edges'])==canonical(E) and canonical(d['vertex_weights'])==canonical(W),'packing density model mismatch');r=verify_treewidth_profile(d);n=R['scenario_count'];levels=[];strict=0
    for i in range(n):
        prev=R['levels'][i];v=max(Q(0),Q(r['levels'][min(i,len(A)-1)])-shift);u=prev['upper'];lo=prev['lower'];inf=prev['infeasible'];need(u is None or v<=Q(u),'witness density exceeds robust upper')
        if lo is not None:strict+=v>Q(lo);lo=max(Q(lo),v)
        levels.append(dict(order=i+1,density_lower=v,lower=lo,upper=u,infeasible=inf))
    return dict(levels=levels,subset=J,active_scenarios=A,packing_order=k,budget_shift=shift,treewidth_upper=r['treewidth_upper'],strict_improvements=strict,certificates=R['certificates']+r['certificates'],exact=R['exact']+r['exact'])

def verify_treewidth_witness(o):
    need(set(o)=={'kind','source','subset','packing_order','density','summary'},'treewidth witness fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'treewidth witness summary mismatch');return r

def treewidth_vector_profile(n,r,edges,vertex_weights=None,bags=None,links=None):
    """Implicit polynomial-interpolation minimax realization of a uniform hypergraph."""
    d=treewidth_density_profile(n,edges,vertex_weights,bags,links);o=dict(kind='treewidth_vector_profile',dimension=r,density=d);o['summary']=summarize_vector(o);return o

def summarize_vector(o):
    r=o['dimension'];d=o['density'];n=d['n'];need(type(r)is int and 1<=r<n and r<=8 and all(len(T)==r+1 for T,w in d['edges']),'uniform interpolation realization required');R=verify_treewidth_profile(d)
    # This is the exact implicit realization from the divided-difference theorem.
    # Store B and scales; no dense n*(m+n) kernel or exponential family is required.
    from math import prod
    sums=[Q(0)]*n
    for T,w in d['edges']:
        for i in T:sums[i]+=Q(w)/abs(prod(i-j for j in T if j!=i))
    B=max([Q(1)]+sums);return R|dict(realization_dimension=r,normalizer=B,scales=[Q(w)/B for w in d['vertex_weights']],alphabet_size=len(d['edges'])+n,representation='implicit uniform hypergraph interpolation')

def verify_treewidth_vector(o):
    need(set(o)=={'kind','dimension','density','summary'},'treewidth vector fields');r=summarize_vector(o);need(canonical(r)==canonical(o['summary']),'treewidth vector summary mismatch');return r

def realization(o):
    """Materialize the kernel and losses of a verified implicit realization."""
    from math import prod
    R=verify_treewidth_vector(o);d=o['density'];n=d['n'];r=o['dimension'];E=d['edges'];B=R['normalizer'];K=[[Q(0)]*(len(E)+n) for _ in range(n)]
    for j,(T,w) in enumerate(E):
        for i in T:K[i][j]=Q(w)/(B*abs(prod(i-x for x in T if x!=i)))
    for i,row in enumerate(K):row[len(E)+i]=1-sum(row)
    g=[[Q(i**r)]+[Q(0)]*(r-1) for i in range(n)];F=[]
    for i in range(n):
        u=[Q(i**j) for j in range(r)];F.append([(u,Q(0)),([-x for x in u],Q(0)),([Q(0)]*r,Q(0))])
    return dict(K=K,g=g,s=R['scales'],facets=F)
