"""Finite dynamic vector model and exact finite reduction of polyhedral decoders."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
from .adaptive_contract import rat
from .dynamic_contract import contract, structure, fixed_schedules, fixed_tree
from .vector_contract import model, rank, norm_facets, value
from .expected_contract import budgets
from .protocol import need

MAX_HYPERPLANE_BASES=200000
MAX_DECODERS=4096
MAX_CHOICE_CELLS=200000


def intersection(rows, d):
    a=[list(u)+[b] for u,b in rows]
    for j in range(d):
        p=next((i for i in range(j,d) if a[i][j]),None)
        if p is None:return None
        a[j],a[p]=a[p],a[j]; z=a[j][j];a[j]=[v/z for v in a[j]]
        for i in range(d):
            if i!=j:
                z=a[i][j];a[i]=[v-z*w for v,w in zip(a[i],a[j])]
    return tuple(row[-1] for row in a)


def is_l1(g,F):
    r=len(g[0]);return r<=6 and all(row==[(list(map(Q,u)),Q(b)) for u,b in norm_facets(r,'l1')] for row in F)


def decoders(g,F):
    """All vertices of a common loss arrangement modulo its lineality.
    For L1, use the much smaller coordinate grid. No floating arithmetic.
    """
    r=len(g[0]);n=len(g)
    if is_l1(g,F):
        grid=[sorted({x[j] for x in g}) for j in range(r)]
        need(prod(map(len,grid))<=MAX_DECODERS,'L1 decoder grid limit')
        return list(product(*grid))
    slopes=[u for row in F for u,b in row]
    cols=[]
    for j in range(r):
        cand=cols+[j]
        if rank([[u[k] for k in cand] for u in slopes],len(cand))>len(cols):cols=cand
    d=len(cols)
    if not d:return [tuple(Q(0) for _ in range(r))]
    planes=set()
    for x,row in zip(g,F):
        for (u,b),(v,c) in combinations(row,2):
            a=[u[j]-v[j] for j in cols]
            if not any(a):continue
            rhs=sum((u[j]-v[j])*x[j] for j in range(r))+c-b
            scale=next(z for z in a if z);planes.add((tuple(z/scale for z in a),rhs/scale))
    need(len(planes)>=d and comb(len(planes),d)<=MAX_HYPERPLANE_BASES,'polyhedral arrangement basis limit')
    ans=set()
    for rows in combinations(sorted(planes),d):
        z=intersection(rows,d)
        if z is not None:
            a=[Q(0)]*r
            for j,v in zip(cols,z):a[j]=v
            ans.add(tuple(a));need(len(ans)<=MAX_DECODERS,'polyhedral decoder limit')
    need(bool(ans),'empty essential arrangement');return sorted(ans)


def maxpath(t):
    return max([Q(0)]+[a['cost']+max(maxpath(o['next']) for o in a['outcomes']) for a in t['actions'].values()])


def normalize(tree,g,s=None,*,initial=None,path_budget=None,expected_budget=None,gamma=0,norm='l1',directions=None,facets=None):
    n=len(g);_,g,s,F=model([[1] for _ in g],g,s,norm,directions,facets)
    raw,_,_,_,I,_,gamma=contract(tree,[0]*n,s,initial,0,gamma)
    p=None if path_budget is None else rat(path_budget)
    B=None if expected_budget is None else budgets(expected_budget,len(I))
    need(p is None or p>=0,'path budget nonnegative')
    _,t,*_=contract(raw,[0]*n,s,I,maxpath(raw) if p is None else p,gamma)
    spec=dict(tree=raw,g=g,s=s,facets=F,initial=I,path_budget=p,expected_budget=B,gamma=gamma)
    return spec,t


def choices(spec,t,actions):
    if t is None:return None
    g,s,F,I=map(spec.get,('g','s','facets','initial'));n=len(g);Z=[Q(0)]*n
    B=spec['expected_budget'];B=[maxpath(t)]*len(I) if B is None else B
    L=[[value(a,x,f)/v for x,f,v in zip(g,F,s)] for a in actions]
    nodes=structure(t);need(n*sum((len(L) if h['stop'] else 0)+len(h['actions']) for h in nodes)<=MAX_CHOICE_CELLS,'vector realization size limit')
    out=[]
    for h in nodes:
        row=[(l,Z,[]) for l in L] if h['stop'] else []
        row += [([spec['gamma']*c]*n,[c]*n,ch) for c,ch in h['actions'].values()]
        out.append(row)
    return out,I,B,Q(1),None,Q(0),Q(0)


def models(spec,t,actions,compare):
    need(type(compare)is bool,'comparison flag')
    a=choices(spec,t,actions)
    if not compare or t is None:return a,None,None
    seq=fixed_schedules(t)
    return a,choices(spec,fixed_tree(t,seq,len(spec['g'])),actions) if seq else None,seq


def restrict(spec,J):
    return spec|{'initial':[spec['initial'][i] for i in J],'expected_budget':None if spec['expected_budget'] is None else [spec['expected_budget'][i] for i in J]}
