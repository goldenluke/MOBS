"""Solver-free verification of discounted robust infinite-policy certificates."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .infinite_contract import dot,losses,multiply
from .verify_infinite import tail_values
from .robust_infinite_contract import prepare,flat,stage_cap,genie,continuity,validate_policy


def worst(spec,a,x,v):
    # Independent support-function formula for the full-simplex TV ball.
    if spec['ambiguity']!='tv':return max(dot(flat(B,a,x),v) for B in spec['models'])
    p=flat(spec['models'][0],a,x);rem=spec['radius'][x];m=max(v);ans=dot(p,v)
    for j in sorted(range(len(v)),key=lambda j:v[j]):
        z=min(rem,p[j]);ans+=z*(m-v[j]);rem-=z
        if rem==0:break
    return ans


def check_tails(spec,C,tails):
    n=len(spec['g']);b=spec['discount'];A=spec['models'][0];g,s=spec['g'],spec['s'];gam=spec['gamma'];cap=stage_cap(spec)/(1-b)
    need(isinstance(tails,list) and len(tails)==len(C),'robust tail coverage');out=[];eq=0
    for T,V in zip(C,tails):
        mem=T['memory'];need(isinstance(V,list) and len(V)==len(mem)*n,'tail dimension');V=list(map(rat,V));need(all(0<=v<=cap for v in V),'tail value bounds');exact=True
        for j,z in enumerate(mem):
            a=z['action'];v=[V[z['next'][o]*n+k] for o in A[a]['outcomes'] for k in range(n)];L=losses(g,s,z['estimate'])
            for x in range(n):
                rhs=L[x]+gam*A[a]['cost']+b*worst(spec,a,x,v);need(V[j*n+x]>=rhs,'invalid robust Bellman supersolution');exact &= V[j*n+x]==rhs
        eq+=int(exact);j=T['initial'];out.append(V[j*n:(j+1)*n])
    return out,eq


def policy_value(spec,nodes,choices,p,tails,B=None):
    n=len(spec['g']);H=spec['horizon'];A=spec['models'][0];b=spec['discount'];gam=spec['gamma'];g,s=spec['g'],spec['s'];V=[None]*len(nodes)
    for h in reversed(range(len(nodes))):
        node=nodes[h];r=p[h]
        if node['depth']==H:V[h]=[sum(t*v[x] for t,v in zip(r,tails)) for x in range(n)];continue
        z=[Q(0)]*n
        for prob,(a,d) in zip(r,choices):
            if not prob:continue
            L=losses(g,s,d);v=[V[node['children'][a][o]][k] for o in A[a]['outcomes'] for k in range(n)]
            for x in range(n):z[x]+=prob*(L[x]+gam*A[a]['cost']+b*(worst(spec,a,x,v) if B is None else dot(flat(B,a,x),v)))
        V[h]=z
    return [dot(w,V[0]) for w in spec['initial']]


def lower(spec,G,nodes,prior):
    n=len(spec['g']);I=spec['initial'];N=len(I);b=spec['discount'];H=spec['horizon'];g,s=spec['g'],spec['s'];gam=spec['gamma'];A=G[0];T=sorted(set(g))
    need(isinstance(prior,list) and len(prior)==len(G)*N,'prior coverage');p=list(map(rat,prior));need(min(p)>=0 and sum(p)==1,'prior simplex')
    w=[[sum(p[j*N+i]*I[i][x] for i in range(N)) for x in range(n)] for j in range(len(G))]
    # Under a static uninformative witness, future observations cannot change
    # its posterior. Reveal the model to the decoder at H (a relaxation).
    blind=[all(all(M[x][y]==(M[0][0] if x==y else 0) for x in range(n) for y in range(n)) for a in B.values() for M in a['outcomes'].values()) for B in G]
    def rec(h,w,extra=False):
        node=nodes[h]
        if node['depth']==H:
            return sum(min(dot(v,losses(g,s,d)) for d in T) for v,yes in zip(w,blind) if yes)/(1-b) if extra else Q(0)
        mass=[sum(v[x] for v in w) for x in range(n)]
        if not sum(mass):return Q(0)
        return min(dot(mass,losses(g,s,d)) for d in T)+min(gam*A[a]['cost']*sum(mass)+b*sum(rec(ch,[multiply(v,B[a]['outcomes'][o]) for v,B in zip(w,G)],extra) for o,ch in node['children'][a].items()) for a in A)
    D0=rec(0,w);floor=sum(sum(v)*genie(spec,B) for v,B in zip(w,G));tail=b**H*floor/(1-b)
    if any(blind):tail+=rec(0,w,True)-D0
    return D0,tail


def summarize(o):
    need(set(o)=={'kind','model','certificate','summary'},'robust infinite job fields')
    spec,G,nodes,choices,C=prepare(**o['model']);need(canonical(spec)==canonical(o['model']),'model normalization');c=o['certificate'];need(set(c)=={'policy','prior','tails'},'certificate fields')
    p=validate_policy(spec,nodes,choices,C,c['policy']);D0,tl=lower(spec,G,nodes,c['prior']);D=D0+tl;cap=stage_cap(spec)/(1-spec['discount']);extra=continuity(spec)
    if spec['ambiguity'] in ('tv','rectangular'):
        tails,eq=check_tails(spec,C,c['tails']);values=policy_value(spec,nodes,choices,p,tails);U=max(values);sample_values=None
    else:
        need(c['tails'] is None,'persistent tails recomputed');eq=None;sample_values=[policy_value(spec,nodes,choices,p,tail_values(B,spec['g'],spec['s'],spec['discount'],spec['gamma'],C),B) for B in G];values=[min(cap,max(r[i] for r in sample_values)+extra) for i in range(len(spec['initial']))];U=max(values)
    need(0<=D<=U<=cap,'invalid infinite robust interval')
    return dict(status='optimal' if D==U else 'interval',bounds=[D,U],gap=U-D,certificates=1,exact=int(D==U),truncated_dual=D0,tail_lower=tl,continuity_allowance=extra,scenario_upper=values,sampled_values=sample_values,tail_equalities=eq,controllers=len(C),witness_models=len(G),nodes=len(nodes),ambiguity=spec['ambiguity'])


def verify_robust_infinite(o):
    r=summarize(o);need(canonical(r)==canonical(o['summary']),'robust infinite summary mismatch');return r
