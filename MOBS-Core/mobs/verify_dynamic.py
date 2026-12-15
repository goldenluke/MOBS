"""Independent rational verification: backward policy values and forward-weight Bellman."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .dynamic_contract import contract,structure,fixed_tree,fixed_schedules,rat

def evaluate(nodes,g,s,I,gamma,policy,prior):
    n=len(g);N=len(I);targets=sorted(set(g));p=list(map(rat,prior));need(len(p)==N and min(p)>=0 and sum(p)==1,'dynamic prior');need(isinstance(policy,list) and len(policy)==len(nodes),'dynamic policy coverage')
    parsed=[]
    for node,a in zip(nodes,policy):
        need(isinstance(a,dict) and set(a)=={'stop','act'} and isinstance(a['act'],dict) and set(a['act'])==set(node['actions']),'policy action coverage')
        z=list(map(rat,a['stop']));y={k:rat(v) for k,v in a['act'].items()};need(len(z)==(len(targets) if node['stop'] else 0),'stop coverage');v=z+list(y.values());need(bool(v) and min(v)>=0 and sum(v)==1,'policy simplex');parsed.append((z,y))
    # Backward expected terminal loss and expected cumulative cost, conditional on current state.
    R=[None]*len(nodes);C=[None]*len(nodes)
    for h in reversed(range(len(nodes))):
        node=nodes[h];z,y=parsed[h];r=[sum(w*abs(t-g[i])/s[i] for t,w in zip(targets,z)) for i in range(n)];c=[Q(0)]*n
        for a,(cost,children) in node['actions'].items():
            for i in range(n):
                r[i]+=y[a]*sum(sum(v*R[j][k] for k,v in enumerate(M[i])) for M,j in children)
                c[i]+=y[a]*(cost+sum(sum(v*C[j][k] for k,v in enumerate(M[i])) for M,j in children))
        R[h]=r;C[h]=c
    risk=[sum(x*y for x,y in zip(row,R[0])) for row in I];cost=[sum(x*y for x,y in zip(row,C[0])) for row in I];U=max(r+gamma*c for r,c in zip(risk,cost))
    # Prior mixture of initial scenarios. Propagate unnormalized state mass without policy probabilities.
    V=[None]*len(nodes)
    def bellman(h,w):
        node=nodes[h];choices=[]
        if node['stop']:choices.append(min(sum(w[i]*abs(t-g[i])/s[i] for i in range(n)) for t in targets))
        for c,children in node['actions'].values():
            choices.append(gamma*c*sum(w)+sum(bellman(j,[sum(w[i]*M[i][k] for i in range(n)) for k in range(n)]) for M,j in children))
        V[h]=min(choices);return V[h]
    D=bellman(0,[sum(p[i]*I[i][k] for i in range(N)) for k in range(n)]);need(0<=D<=U,'dynamic bounds')
    return dict(D=D,U=U,risk=risk,expected_cost=cost,bellman=V)

def check(nodes,g,s,I,gamma,c):
    need(isinstance(c,dict) and set(c)=={'policy','prior','evaluation'},'dynamic certificate fields');v=evaluate(nodes,g,s,I,gamma,c['policy'],c['prior']);need(canonical(v)==canonical(c['evaluation']),'dynamic certificate mismatch');return v

def verify_dynamic(o):
    raw,t,g,s,I,b,gamma=contract(o['tree'],o['g'],o['s'],o['initial'],o['budget'],o['gamma']);base={'kind','tree','g','s','initial','budget','gamma','certificate'}
    need(set(o) in (base,base|{'open_loop'}),'dynamic job fields')
    if t is None:
        need(o['certificate'] is None and 'open_loop' not in o,'infeasibility certificate mismatch');return dict(status='infeasible',bounds=None,certificates=0,exact=0)
    nodes=structure(t);v=check(nodes,g,s,I,gamma,o['certificate']);D,U=v['D'],v['U'];need(max(v['expected_cost'])<=b,'budget contradiction');r=dict(status='optimal' if D==U else 'interval',bounds=[D,U],risk=v['risk'],expected_cost=v['expected_cost'],nodes=len(nodes),certificates=1,exact=int(D==U))
    if 'open_loop' in o:
        z=o['open_loop'];seq=fixed_schedules(t);need(set(z)=={'schedules','certificate'} and z['schedules']==seq,'fixed schedule coverage')
        if not seq:
            need(z['certificate'] is None,'unexpected fixed certificate');r.update(open_loop_status='infeasible',open_loop_bounds=None,open_loop_schedules=0,adaptivity_gain=None)
        else:
            f=check(structure(fixed_tree(t,seq,len(g))),g,s,I,gamma,z['certificate']);d,u=f['D'],f['U'];need(D<=u and max(f['expected_cost'])<=b,'fixed contradiction');r.update(open_loop_status='optimal' if d==u else 'interval',open_loop_bounds=[d,u],open_loop_schedules=len(seq),adaptivity_gain=[max(Q(0),d-U),u-D],certificates=2,exact=r['exact']+int(d==u))
    return r
