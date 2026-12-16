"""Finite masters and certified global separation for polynomial ambiguity."""
from .multidimensional_contract import prepare_multi,mix,assess,parse_poly
from .conditional_contract import master
from .expected import propose
from .profile_contract import subsets,key
from .verify_multidimensional import summarize

def solve(spec,ts,a,J,algebraic_order=None):
    if ts[0] is None:return dict(seed_master=None,parameters=[],master=None,policy=None)
    T=[tuple(x) for x in spec['seeds']];S=len(T);seed=propose({},master(spec,[mix(spec,ts,x) for x in T],a,J))['certificate'];m=seed;best=None;bestU=None;best_proofs=None
    for it in range(spec['rounds']):
        if len(T)>S:m=propose({},master(spec,[mix(spec,ts,x) for x in T],a,J))['certificate']
        v=m['evaluation'];p=m['policy'];extra=[]
        if v['status']=='infeasible':best=None;best_proofs=None;break
        if p is not None:
            R,C=assess(spec,ts,a,p,J);B=spec['expected_budget'];proofs=None
            if spec['constraints'] or algebraic_order is not None:
                if algebraic_order is None:
                    from .polynomial_propose import propose_upper
                else:
                    from .algebraic_propose import propose_upper as gram_upper
                    from .polynomial_propose import propose_upper as old_upper
                    def propose_upper(p,G,x,U):
                        return gram_upper(p,G,x,U,algebraic_order) or old_upper(p,G,x,U)
                d=len(spec['degrees']);G=[parse_poly(g,d) for g in spec['constraints']];proofs=[]
                for E in (R,C):
                    row=[]
                    for z in E:
                        try:q=propose_upper(parse_poly(z['polynomial'],d,24),G,z['theta'],z['lower']) if z['upper']>z['lower'] else None
                        except (ValueError,OverflowError):q=None
                        if q is not None:z['upper']=q['upper']
                        row.append(q)
                    proofs.append(row)
                if not any(q is not None for row in proofs for q in row):proofs=None
            U=max(z['upper'] for z in R)
            if B is None or all(z['upper']<=B[i] for i,z in zip(J,C)):
                if bestU is None or U<bestU:best,bestU,best_proofs=p,U,proofs
            extra=([tuple(z['theta']) for z in C] if B is not None else [])+[tuple(z['theta']) for z in R]
        if bestU is not None and bestU-v['bounds'][0]<=spec['tol']:break
        if it+1==spec['rounds']:break
        new=list(dict.fromkeys(x for x in extra if x not in T));added=False
        for x in new:
            try:master(spec,[mix(spec,ts,y) for y in T+[x]],a,J)
            except ValueError:break
            T.append(x);added=True
        if not added:break
    return dict(seed_master=seed,parameters=[list(x) for x in T],master=m,policy=best)|({'positivity_proofs':best_proofs} if best_proofs is not None else {})

def multidimensional_robust(trees,g,s=None,**kwargs):
    spec,ts,a=prepare_multi(trees,g,s,**kwargs);n=len(spec['initial']);Js=subsets(n) if spec['profile'] else [tuple(range(n))]
    out=dict(kind='multidimensional_robust',model=spec,decoders=a,subproblems={key(J):solve(spec,ts,a,J) for J in Js});out['summary']=summarize(out);return out
