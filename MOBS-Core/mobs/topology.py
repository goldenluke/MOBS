"""Construct phase filtration and compute persistence by boundary reduction over F2."""
from fractions import Fraction as Q
from .topology_contract import *
from .core import solve
from .engine import offset_solve

def persistence(weights):
    F=sorted(weights,key=lambda j:(weights[j],len(j),j)); ix={j:i for i,j in enumerate(F)}
    reduced={};pivot={};births=set();bars=[]
    for i,j in enumerate(F):
        col=sum(1<<ix[j[:h]+j[h+1:]] for h in range(len(j))) if len(j)>1 else 0
        while col and col.bit_length()-1 in pivot:col^=reduced[pivot[col.bit_length()-1]]
        reduced[i]=col
        if not col:births.add(i)
        else:
            p=col.bit_length()-1;pivot[p]=i;births.remove(p)
            if weights[F[p]]<weights[j]:bars.append([len(F[p])-1,weights[F[p]],weights[j]])
    bars.extend([len(F[i])-1,weights[F[i]],None] for i in births)
    return bar_sort(bars)

def build(P,g,s,thresholds):
    n=len(P);local=[solve(p,g,s) for p in P];certs={};B={}
    for J in faces(n):
        if len(J)==1:B[J]=(Q(0),Q(0));continue
        K,G,S=stack(P,g,s,J);lo=[local[t]['D'] for t in J for _ in g];hi=[local[t]['U'] for t in J for _ in g]
        a=offset_solve(K,G,S,hi);b=offset_solve(K,G,S,lo) if lo!=hi else None
        certs[key(J)]={'low':a,'up':b};B[J]=(max(Q(0),a['D']), (b or a)['U'])
    B=closure(n,B);return dict(local=local,certs=certs,births={key(j):list(v) for j,v in B.items()},lower_bars=persistence({j:v[0] for j,v in B.items()}),upper_bars=persistence({j:v[1] for j,v in B.items()}),thresholds=filtration_summary(n,B,thresholds))

def topology(phases,g,s=None,thresholds=(0,),comparison=None):
    P,g,s=contract(phases,g,s);thresholds=list(map(Q,thresholds));out=dict(kind='topology',phases=P,g=g,s=s,thresholds=thresholds,base=build(P,g,s,thresholds))
    if comparison is not None:
        R,_,_=contract(comparison,g,s);need(len(R)==len(P) and len(R[0][0])==len(P[0][0]),'comparison alignment');out.update(comparison=R,other=build(R,g,s,thresholds))
    # The report is verified independently at publication, not trusted from the proposer.
    return out
