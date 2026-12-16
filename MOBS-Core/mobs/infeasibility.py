"""Independent infeasibility certificates. SciPy proposes; fractions verify."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement,islice,product
from .infeasibility_contract import *

def monomials(n,d):
    for k in range(d+1):
        for ids in combinations_with_replacement(range(n),k):
            e=[0]*n
            for i in ids:e[i]+=1
            yield {tuple(e):Q(1)}

def columns(n,G,H,D,cap,square_height=1,square_terms=2):
    C=[];desc=[]
    def add(p,t):
        if p and degree(p)<=D:
            if len(C)>=cap:raise OverflowError('column cap')
            C.append(p);desc.append(t)
    for i,h in enumerate(H):
        if not h or degree(h)>D:continue
        for m in monomials(n,D-degree(h)):
            v=times(h,m);add(v,('ideal',i,m));add(scale(v,-1),('ideal',i,scale(m,-1)))
    # Squarefree products suffice for a preordering when arbitrary squares are allowed.
    # The bounded dictionary is deliberately incomplete: monomials and pairwise sums/differences.
    active=[i for i,g in enumerate(G) if degree(g)>0]
    attempts=0
    for k in range(min(len(active),D)+1):
        for ids in combinations(active,k):
            attempts+=1
            if attempts>cap*8:raise OverflowError("product enumeration cap")
            p=const(n,1)
            for i in ids:
                p=times(p,G[i])
                if degree(p)>D:break
            if degree(p)>D or not p:continue
            B=list(islice(monomials(n,(D-degree(p))//2),cap+1))
            if len(B)>cap:raise OverflowError("square dictionary cap")
            for s in B:add(times(p,times(s,s)),('sos',list(ids),s))
            coeffs=[v for v in range(-square_height,square_height+1) if v]
            from math import gcd
            for k in range(2,min(len(B),square_terms)+1):
                for bb in combinations(B,k):
                    for cc in product(range(1,square_height+1),*([coeffs]*(k-1))):
                        if gcd(*cc)!=1:continue
                        s={}
                        for a,b in zip(bb,cc):s=plus(s,a,b)
                        add(times(p,times(s,s)),('sos',list(ids),s))
    return C,desc

def exact_solution(C,keys,ids):
    # RREF on selected columns. Free variables zero; verify nonnegativity and all rows.
    A=[[C[i].get(k,Q(0)) for i in ids]+[Q(-1) if not any(k) else Q(0)] for k in keys];n=len(ids);r=0;piv=[]
    for j in range(n):
        k=next((k for k in range(r,len(A)) if A[k][j]),None)
        if k is None:continue
        A[k],A[r]=A[r],A[k];q=A[r][j];A[r]=[v/q for v in A[r]]
        for k in range(len(A)):
            if k!=r and A[k][j]:q=A[k][j];A[k]=[a-q*b for a,b in zip(A[k],A[r])]
        piv.append(j);r+=1
    if any(not any(row[:-1]) and row[-1] for row in A):return None
    x=[Q(0)]*n
    for k,j in enumerate(piv):x[j]=A[k][-1]
    return x if all(v>=0 for v in x) else None

def propose_identity(n,G,H,max_degree=6,max_columns=3000,search='numeric',max_bases=50000,square_height=1,square_terms=2):
    need(search in ('numeric','rational') and type(max_bases)is int and 1<=max_bases<=200000,'search backend/basis cap')
    need(type(square_height)is int and 1<=square_height<=4 and type(square_terms)is int and 1<=square_terms<=6,'square dictionary caps')
    if search=='numeric':
        import numpy as np
        from scipy.optimize import linprog
    left=max_bases
    need(type(max_degree)is int and 0<=max_degree<=12 and type(max_columns)is int and 1<=max_columns<=20000,'search caps')
    for i,g in enumerate(G):
        if degree(g)==0 and g.get((0,)*n,0)<0:
            return dict(sos=[dict(weight=-1/g[(0,)*n],square=ser(const(n,1)),factors=[i])],ideal=[],gram=[])
    for D in range(max_degree+1):
        try:C,desc=columns(n,G,H,D,max_columns,square_height,square_terms)
        except OverflowError:break
        if not C:continue
        keys=sorted(set().union({(0,)*n},*(set(p) for p in C)))
        if len(keys)*len(C)>3000000:break
        if search=='rational':
            x=None;ids=[]
            for k in range(1,min(len(keys),len(C))+1):
                for ids in combinations(range(len(C)),k):
                    if left<=0:return None
                    left-=1;x=exact_solution(C,keys,ids)
                    if x is not None:break
                if x is not None:break
        else:
            try:
                A=np.array([[float(p.get(k,0)) for p in C] for k in keys]);b=np.array([-1. if not any(k) else 0. for k in keys])
                r=linprog(np.ones(len(C)),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
            except (ValueError,OverflowError):continue
            if not r.success:continue
            ids=[i for i,v in enumerate(r.x) if v>1e-9];x=exact_solution(C,keys,ids)
        if x is None:continue
        proof=dict(sos=[],ideal=[],gram=[]);h={}
        for i,w in zip(ids,x):
            if not w:continue
            typ,j,p=desc[i]
            if typ=='sos':proof['sos'].append(dict(weight=w,square=ser(p),factors=j))
            else:h[j]=plus(h.get(j,{}),p,w)
        proof['ideal']=[dict(index=j,multiplier=ser(p)) for j,p in sorted(h.items()) if p]
        check_identity(n,G,H,proof);return proof
    return None

def propose_witness(m):
    kinds={q['kind'] for q in m['quantifiers']};d=m['dimension']
    if len(kinds)!=1:return None
    truth='exists' in kinds
    for x in islice(product([Q(0),Q(1,2),Q(1),Q(-1),Q(2)],repeat=d),512):
        if evaluate(d,m['formula'],list(x))==truth:return dict(method='witness',point=list(x))
    return None

def infeasibility_certificate(dimension,formula,quantifiers=None,method='auto',max_degree=6,max_columns=3000,limits=None,certificate=None,search='numeric',max_bases=50000,square_height=1,square_terms=2):
    m=model(dimension,formula,quantifiers);need(method in ('auto','identity','cad'),'method')
    if certificate is None:
        c=dict(method='unknown');B,target=identity_branches(m) if method!='cad' else (None,None)
        w=propose_witness(m) if method=='auto' else None
        if w is not None:c=w
        elif B is not None:
            c=dict(method='identity',branches=[propose_identity(*normalize(dimension,b),max_degree,max_columns,search,max_bases,square_height,square_terms) for b in B])
        if method=='cad' or (method=='auto' and check(m,c)['truth'] is None and dimension<=12):
            from .cad import cad_eliminate
            c=dict(method='cad',job=cad_eliminate(**m,limits=limits))
    else:c=certificate
    return dict(kind='infeasibility_certificate',model=m,certificate=c,summary=check(m,c))

def infeasibility_bound(dimension,domain,objective,bound,sense='min',strict=False,**options):
    m=dict(dimension=dimension,domain=domain,objective=objective,bound=bound,sense=sense,strict=strict);inner=infeasibility_certificate(**bound_model(**m),**options);r=inner['summary'];return dict(kind='infeasibility_bound',model=m,inner=inner,summary=dict(r,bound_certified=r['truth'] is False,bound=bound_value(bound),sense=sense,strict=strict))

def infeasibility_profile(dimension,domain,constraints,**options):
    m=dict(dimension=dimension,domain=domain,constraints=constraints);need(1<=len(constraints)<=6,'profile size');checks=[]
    for k in range(1,len(constraints)+1):
        for J in combinations(range(len(constraints)),k):checks.append(infeasibility_certificate(dimension,conj(domain,*(constraints[j] for j in J)),**options))
    return dict(kind='infeasibility_profile',model=m,checks=checks,summary=profile_summary(m,checks))

def infeasibility_dynamic(graph,worlds,horizon,constraints,**options):
    from .exact_dynamic_contract import compile_problem
    m=dict(graph=graph,worlds=worlds,horizon=horizon,constraints=constraints);d,f,_,_=compile_problem(m,'feasibility');inner=infeasibility_certificate(d,f,**options);return dict(kind='infeasibility_dynamic',model=m,inner=inner,summary=inner['summary'])
