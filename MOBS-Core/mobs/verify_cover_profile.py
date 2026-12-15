"""Check density profile witnesses and exact upper bounds without the solver."""
from fractions import Fraction as Q
from itertools import combinations
from .cover_contract import contract
from .protocol import need,canonical

def summarize(o):
    n=o['n'];E,C,W,_,_,_=contract(n,o['edges'],o['cover'],o['vertex_weights']);need(canonical(E)==canonical(o['edges']) and C==o['cover'],'noncanonical cover model');levels=o['levels'];need(len(levels)==n,'density levels')
    outside=set(range(n))-set(C);values=[]
    for k,row in enumerate(levels,1):
        need(set(row)=={'order','value','witness'} and row['order']==k,'density level fields');J=row['witness'];need(isinstance(J,list) and 1<=len(J)<=k and J==sorted(set(J)) and all(type(i)is int and 0<=i<n for i in J),'invalid density witness');S=set(J);z=Q(row['value']);need(z>=0 and z*sum(W[i] for i in S)==sum(w for T,w in E if set(T)<=S),'density witness mismatch');values.append(z)
    # For each intersection S with the cover, the objective is additive in
    # the remaining vertices. Verify all thresholds, with no numerical solver.
    for h in range(len(C)+1):
        for S0 in combinations(C,h):
            S=set(S0);base=Q(0);gain={i:Q(0) for i in outside}
            for T,w in E:
                missing=set(T)-S
                if not missing:base+=w
                elif len(missing)==1:
                    i=next(iter(missing))
                    if i in outside:gain[i]+=w
            mass=sum(W[i] for i in S)
            if len(set(W))==1:
                # All cardinalities in a single sort; compare against the prefix profile.
                c=base;order=sorted(gain.values(),reverse=True)
                for j in range(len(order)+1):
                    k=h+j
                    if k:need(c<=values[k-1]*(mass+j*W[0]),'density upper bound violated')
                    if j<len(order):c+=order[j]
            else:
                for k,z in enumerate(values,1):
                    if h>k:continue
                    score=base-z*mass;scores=sorted((w-z*W[i] for i,w in gain.items()),reverse=True)
                    if h:need(score<=0,'density cover upper bound violated')
                    for x in scores[:k-h]:
                        score+=x;need(score<=0,'density upper bound violated')
    need(all(a<=b for a,b in zip(values,values[1:])),'density monotonicity');return dict(levels=values,critical_order=next(k for k,x in enumerate(values,1) if x==values[-1]),vertex_count=n,cover_size=len(C),cover_configurations=2**len(C),full_enumeration=2**n-1,uniform_vertex_weights=len(set(W))==1,certificates=n,exact=n)

def verify_cover_profile(o):
    need(set(o)=={'kind','n','edges','cover','vertex_weights','levels','summary'},'cover profile fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'density summary mismatch');return r
