"""Finite exact-master cutting plane for scalar absolute-loss selection and intervention."""
from fractions import Fraction as Q
from .combinatorial_contract import specification
from .protocol import need
from .core import solve,bayes

def transform(K,J,operation,outcomes=None):
    if operation=='selection':
        groups={}
        for v,o in enumerate(outcomes):groups.setdefault(tuple(o[i] for i in J),[]).append(v)
        return [[sum(row[v] for v in groups[key]) for key in sorted(groups)] for row in K]
    removed=set(J);n=len(K)
    return [[Q(0) if v in removed else w for v,w in enumerate(row)]+[sum(row[v] for v in J) if i==h else Q(0) for h in range(n)] for i,row in enumerate(K)]

def optimize(K,g,costs,budget,s=None,operation='selection',outcomes=None,objective='risk',threshold=None,max_steps=None,reference=False):
    K,g,s,costs,budget,outcomes,threshold,C=specification(K,g,s,costs,budget,operation,outcomes,objective,threshold)
    need(max_steps is None or type(max_steps)is int and max_steps>=0,'max_steps');need(type(reference)is bool,'reference flag')
    # Exact master: finite feasible decisions, objective lower bounded by all prior cuts.
    L={J:Q(0) for J in C};steps=[];seen=set();inc=None;chosen=None
    transformed={J:transform(K,J,operation,outcomes) for J in C}
    while True:
        if objective=='risk':
            J=min(C,key=lambda j:(L[j],C[j],j));bound=L[J]
            if inc is not None and bound>=inc:status='optimal';break
        else:
            feasible=[j for j in C if L[j]<=threshold]
            if not feasible:status='infeasible';break
            J=min(feasible,key=lambda j:(C[j],L[j],j));bound=C[J]
            if inc is not None and bound>=inc:status='optimal';break
        if J in seen or (max_steps is not None and len(steps)>=max_steps):status='interval';break
        r=solve(transformed[J],g,s);seen.add(J)
        if objective=='risk':
            if inc is None or r['U']<inc:inc=r['U'];chosen=J
        elif r['U']<=threshold and (inc is None or C[J]<inc):inc=C[J];chosen=J
        steps.append(dict(selected=list(J),master_bound=bound,cert=r))
        p=r['p']
        if operation=='intervention':
            c=[bayes([[row[v]] for row in K],g,s,p) for v in range(len(K[0]))]
            total=sum(c)
            for j in C:L[j]=max(L[j],total-sum(c[i] for i in j))
        else:
            for j in C:L[j]=max(L[j],bayes(transformed[j],g,s,p))
    lower=min(L.values()) if objective=='risk' else min((C[j] for j in C if L[j]<=threshold),default=None)
    o=dict(kind='combinatorial',K=K,g=g,s=s,costs=costs,budget=budget,operation=operation,outcomes=outcomes,objective=objective,threshold=threshold,max_steps=max_steps,steps=steps,status=status,lower=lower,upper=inc,selected=None if chosen is None else list(chosen))
    if reference:o['reference']=[dict(selected=list(j),cert=solve(transformed[j],g,s)) for j in C]
    return o
