"""Independent verifier: replays every exact master and prior cut without an optimizer."""
from fractions import Fraction as Q
from .combinatorial_contract import specification
from .protocol import need
from .verify import cert,same,rational

def project(K,J,operation,outcomes):
    if operation=='selection':
        labels=[tuple(o[i] for i in J) for o in outcomes];return [[sum(w for v,w in enumerate(row) if labels[v]==label) for label in sorted(set(labels))] for row in K]
    # Private output for each row. Original columns are retained with zeros.
    return [[w if v not in J else Q(0) for v,w in enumerate(row)]+[sum(w for v,w in enumerate(row) if v in J)*int(h==i) for h in range(len(K))] for i,row in enumerate(K)]

def prior_value(K,g,s,p):
    total=Q(0)
    for v in range(len(K[0])):
        w=[p[i]*K[i][v]/s[i] for i in range(len(g))]; active={g[i] for i in range(len(g)) if w[i]}
        if active:total+=min(sum(w[i]*abs(x-g[i]) for i in range(len(g))) for x in active)
    return total

def verify_combinatorial(o):
    op,obj=o['operation'],o['objective'];K,g,s,costs,budget,outcomes,t,C=specification(o['K'],o['g'],o['s'],o['costs'],o['budget'],op,o['outcomes'],obj,o['threshold']);limit=o['max_steps'];need(limit is None or type(limit)is int and limit>=0,'max_steps');steps=o['steps'];need(len(steps)<=len(C) and (limit is None or len(steps)<=limit),'step count')
    M={j:project(K,j,op,outcomes) for j in C};L={j:Q(0) for j in C};inc=None;selected=None;seen=set();count=exact=0
    def master():
        if obj=='risk':
            j=min(C,key=lambda j:(L[j],C[j],j));return j,L[j]
        F=[j for j in C if L[j]<=t]
        if not F:return None,None
        j=min(F,key=lambda j:(C[j],L[j],j));return j,C[j]
    for step in steps:
        j,b=master();need(j is not None and j not in seen and (inc is None or b<inc),'invalid continuation');need(same(list(j),step['selected']) and b==rational(step['master_bound']),'master selection/bound');seen.add(j)
        r=step['cert'];D,U=cert(r,M[j],g,s);need(D>=0,'negative risk');count+=1;exact+=D==U
        if obj=='risk' and (inc is None or U<inc):inc=U;selected=j
        if obj=='cost' and U<=t and (inc is None or C[j]<inc):inc=C[j];selected=j
        p=list(map(rational,r['p']))
        # Recompute cuts directly on each transformed kernel (not additive shortcut).
        for h in C:L[h]=max(L[h],prior_value(M[h],g,s,p))
        need(L[j]>=D,'cut fails at evaluated candidate')
    j,b=master();status='infeasible' if j is None else 'optimal' if inc is not None and b>=inc else 'interval'
    need(status!='interval' or j in seen or (limit is not None and len(steps)>=limit),'premature termination')
    lower=min(L.values()) if obj=='risk' else min((C[h] for h in C if L[h]<=t),default=None)
    need(lower is None or inc is None or lower<=inc,'invalid objective bounds')
    need(status==o['status'] and same(lower,o['lower']) and same(inc,o['upper']) and same(None if selected is None else list(selected),o['selected']),'optimization summary')
    result=dict(operation=op,objective=obj,status=status,bounds=[lower,inc],selected=None if selected is None else list(selected),selected_cost=None if selected is None else C[selected],candidates=len(C),oracle_calls=len(steps),avoided=len(C)-len(steps),certificates=count,exact=exact)
    if 'reference' in o:
        R={}
        for r in o['reference']:
            h=tuple(r['selected']);need(h in C and h not in R,'reference coverage');D,U=cert(r['cert'],M[h],g,s);R[h]=(D,U);count+=1;exact+=D==U
            need(L[h]<=U,'cut violates reference upper')
        need(set(R)==set(C),'reference coverage')
        if obj=='risk':ref=[min(d for d,u in R.values()),min(u for d,u in R.values())]
        else:ref=[min((C[h] for h,(d,u) in R.items() if d<=t),default=None),min((C[h] for h,(d,u) in R.items() if u<=t),default=None)]
        if status=='optimal':need(ref[0] is not None and ref[1] is not None and ref[0]<=inc<=ref[1],'reference optimum contradiction')
        if status=='infeasible':need(ref[1] is None,'reference infeasibility contradiction')
        result.update(reference_bounds=ref,certificates=count,exact=exact)
    return result
