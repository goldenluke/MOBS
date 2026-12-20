"""Nonnegative weighted hypergraph density with a supplied primal-graph cover."""
from fractions import Fraction as Q
from math import lcm
from .protocol import need
from .adaptive_contract import rat

def contract(n,edges,cover,vertex_weights=None):
    need(type(n)is int and 1<=n<=300,'cover profile vertex limit')
    need(isinstance(cover,(list,tuple)) and all(type(i)is int and 0<=i<n for i in cover) and len(set(cover))==len(cover) and len(cover)<=12,'cover limit/vertices')
    C=sorted(cover);S=set(C);E=[];seen=set()
    need(isinstance(edges,(list,tuple)) and len(edges)<=10000,'edge limit')
    for T,w in edges:
        need(isinstance(T,(list,tuple)) and 1<=len(T)<=9 and all(type(i)is int and 0<=i<n for i in T) and len(set(T))==len(T),'edge vertices')
        T=tuple(sorted(T));w=rat(w);need(w>=0 and T not in seen and len(set(T)-S)<=1,'duplicate, negative, or uncovered hyperedge');seen.add(T);E.append((T,w))
    W=[Q(1)]*n if vertex_weights is None else list(map(rat,vertex_weights));need(len(W)==n and min(W)>0,'vertex weights');need(2**len(C)*n*max(1,len(E))<=40000000,'cover work limit')
    a=lcm(*(x.denominator for _,x in E));b=lcm(*(x.denominator for x in W));I=[(T,int(w*a)) for T,w in E];V=[int(w*b) for w in W];need(max(sum(V).bit_length(),sum(w for _,w in I).bit_length())<=1024,'integer weight size limit')
    # Heterogeneous ratio search has an additional n and bit-length factor.
    if len(set(V))>1:need(2**len(C)*n*n*(1+sum(V).bit_length()+sum(w for _,w in I).bit_length())<=25000000,'heterogeneous cover work limit')
    return E,C,W,I,V,Q(b,a)
