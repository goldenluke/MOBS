"""Rational Gram/ideal certificates. No numerical dependencies in verification."""
from fractions import Fraction as Q
from .protocol import need
from .adaptive_contract import rat
from .multidimensional_contract import add,mul,const,parse_poly,serialize,evaluate,feasible
from .polynomial_certificate import generators

MAX_BASIS=35

def psd(A):
    """Exact symmetric Schur-complement test, including singular matrices."""
    n=len(A);need(0<n<=MAX_BASIS and all(isinstance(r,list) and len(r)==n for r in A),'Gram dimension')
    B=[list(map(rat,r)) for r in A];need(all(B[i][j]==B[j][i] for i in range(n) for j in range(n)),'Gram symmetry')
    for k in range(n):
        a=B[k][k];need(a>=0,'negative Gram pivot')
        if not a:
            need(all(B[k][j]==0 for j in range(k+1,n)),'nonzero row at zero Gram pivot');continue
        for i in range(k+1,n):
            for j in range(i,n):
                B[i][j]-=B[k][i]*B[k][j]/a;B[j][i]=B[i][j]
    return True

def equalities(G):
    return [i for i,g in enumerate(G) if g and any(h=={k:-v for k,v in g.items()} for h in G[:i]+G[i+1:])]

def verify_gram(p,G,d,proof):
    need(isinstance(proof,dict) and set(proof)=={'gram','ideal'},'Gram proof fields')
    blocks=proof['gram'];ideal=proof['ideal'];need(isinstance(blocks,list) and len(blocks)<=64 and isinstance(ideal,list) and len(ideal)<=16,'Gram/ideal block count')
    A=generators(G,d);total={}
    for block in blocks:
        need(isinstance(block,dict) and set(block)=={'basis','matrix','factors'},'Gram block fields')
        z=block['basis'];f=block['factors'];M=block['matrix'];need(isinstance(z,list) and 0<len(z)<=MAX_BASIS,'Gram basis size')
        need(all(isinstance(k,list) and len(k)==d and all(type(i)is int and 0<=i<=8 for i in k) for k in z),'Gram monomials');z=list(map(tuple,z));need(len(set(z))==len(z),'duplicate monomial')
        need(isinstance(f,list) and len(f)<=8 and all(type(i)is int and 0<=i<len(A) for i in f),'Gram factors');need(isinstance(M,list) and len(M)==len(z),'Gram matrix size');psd(M)
        P={}
        for i,u in enumerate(z):
            for j,v in enumerate(z):add(P,{tuple(x+y for x,y in zip(u,v)):rat(M[i][j])})
        for i in f:P=mul(P,A[i])
        add(total,P)
    eq=equalities(G)
    for t in ideal:
        need(isinstance(t,dict) and set(t)=={'equality','multiplier'},'ideal term fields');i=t['equality'];need(type(i)is int and i in eq,'ideal generator is not an equality');add(total,mul(G[i],parse_poly(t['multiplier'],d,24)))
    need(total==p,'Gram/ideal polynomial identity mismatch');return True

def verify_algebraic_upper(p,G,S,U,proof):
    U=rat(U);d=len(S[0]);need(all(feasible(x,G) for x in S),'infeasible algebraic witness');verify_gram(add(const(d,U),p,Q(-1)),G,d,proof);L=max(evaluate(p,x) for x in S);need(L<=U,'algebraic bound contradiction');return L,U
