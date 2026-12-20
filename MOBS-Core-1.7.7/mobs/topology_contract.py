"""Finite phase filtration contract, rational and solver-free."""
from fractions import Fraction as Q
from itertools import combinations
from .common import model,tv,key,need

def faces(n):
    return [j for k in range(1,n+1) for j in combinations(range(n),k)]

def contract(phases,g,s=None):
    need(1<=len(phases)<=7,'topology: 1..7 phases')
    K,g,s=model(phases[0],g,s)
    P=[model(p,g,s)[0] for p in phases]
    need(all(len(p[0])==len(K[0]) for p in P),'phase alphabet mismatch')
    need(len(g)*len(P)<=500 and len(g)*len(P)*len(K[0])<=100000,'stacked dimensions')
    return P,g,s

def stack(P,g,s,J):
    return [row for t in J for row in P[t]],g*len(J),s*len(J)

def closure(n,B):
    """Monotone tightening of interval-valued births."""
    F=faces(n); S={j:set(j) for j in F}
    out={j:(max(B[h][0] for h in F if S[h]<=S[j]),min(B[h][1] for h in F if S[j]<=S[h])) for j in F}
    need(all(0<=d<=u for d,u in out.values()),'inconsistent filtration bounds')
    return out

def perturb(P,R,g,s):
    """Per-phase uniform loss bound under row-wise TV, after clipping actions."""
    return [max(max(x-min(g),max(g)-x)*e/z for x,z,e in zip(g,s,tv(p,r))) for p,r in zip(P,R)]

def filtration_summary(n,B,thresholds):
    F=faces(n); levels=[Q(t) for t in thresholds];need(all(t>=0 for t in levels),'negative threshold')
    need(len(levels)<=64,'threshold limit')
    records=[]
    for t in sorted(set(levels)):
        inner={j for j in F if B[j][1]<=t};outer={j for j in F if B[j][0]<=t}
        minimal=[j for j in F if j not in outer and all(j[:i]+j[i+1:] in outer or len(j)==1 for i in range(len(j)))]
        records.append(dict(threshold=t,inner=[key(j) for j in F if j in inner],outer=[key(j) for j in F if j in outer],minimal_excluded_outer=[key(j) for j in minimal]))
    return records

def bar_sort(bars):
    return sorted(bars,key=lambda b:(b[0],b[1],b[2] is None,b[2] if b[2] is not None else Q(0)))
