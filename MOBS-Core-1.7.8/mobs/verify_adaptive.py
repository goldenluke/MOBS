"""Independent exact evaluation and Bellman lower certificates; stdlib only."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import contract,flatten,fixed_schedules,fixed_tree,rat,MAX_FIXED_NODES

def evaluate(nodes,g,s,gamma,policy,prior):
    n=len(g);targets=sorted(set(g));p=list(map(rat,prior));need(len(p)==n and min(p)>=0 and sum(p)==1,'adaptive prior')
    need(isinstance(policy,list) and len(policy)==len(nodes),'policy coverage')
    # A behavioral policy is a simplex at each history, independent of hidden state.
    reach=[Q(0)]*len(nodes);reach[0]=Q(1);risk=[Q(0)]*n;cost=[Q(0)]*n;terminal=[Q(0)]*n
    for j,node in enumerate(nodes):
        a=policy[j];need(isinstance(a,dict) and set(a)=={'stop','act'} and isinstance(a['act'],dict) and set(a['act'])==set(node['actions']),'policy action coverage')
        z=list(map(rat,a['stop']));y={k:rat(v) for k,v in a['act'].items()};need(len(z)==(len(targets) if node['stop'] else 0),'stop coverage');v=z+list(y.values());need(bool(v) and min(v)>=0 and sum(v)==1,'policy simplex')
        for i,l in enumerate(node['likelihood']):
            mass=reach[j]*l;terminal[i]+=mass*sum(z);risk[i]+=mass*sum(w*abs(t-g[i])/s[i] for w,t in zip(z,targets));cost[i]+=mass*sum(y[k]*c for k,(c,_) in node['actions'].items())
        for k,(_,children) in node['actions'].items():
            for h in children:reach[h]=reach[j]*y[k]
    need(all(x==1 for x in terminal),'terminal probability')
    # Bayes dynamic program over unnormalized likelihoods, not the LP dual.
    V=[Q(0)]*len(nodes)
    for j in reversed(range(len(nodes))):
        node=nodes[j];w=[p[i]*node['likelihood'][i] for i in range(n)];choices=[]
        if node['stop']:choices.append(min(sum(w[i]*abs(t-g[i])/s[i] for i in range(n)) for t in targets))
        for c,children in node['actions'].values():choices.append(gamma*c*sum(w)+sum(V[h] for h in children))
        V[j]=min(choices)
    D=V[0];U=max(r+gamma*c for r,c in zip(risk,cost));need(0<=D<=U,'adaptive bounds')
    return dict(D=D,U=U,risk=risk,expected_cost=cost,bellman=V)

def check_certificate(nodes,g,s,gamma,c):
    need(set(c)=={'policy','prior','evaluation'},'certificate fields');v=evaluate(nodes,g,s,gamma,c['policy'],c['prior']);need(canonical(v)==canonical(c['evaluation']),'adaptive certificate mismatch');return v

def verify_adaptive(o):
    raw,t,g,s,b,gamma=contract(o['tree'],o['g'],o['s'],o['budget'],o['gamma']);nodes=flatten(t,len(g));v=check_certificate(nodes,g,s,gamma,o['certificate']);D,U=v['D'],v['U'];r=dict(bounds=[D,U],status='optimal' if D==U else 'interval',risk=v['risk'],expected_cost=v['expected_cost'],nodes=len(nodes),certificates=1,exact=int(D==U));need(max(v['expected_cost'])<=b,'budget contradiction')
    if 'open_loop' in o:
        q=o['open_loop'];seq=fixed_schedules(t);need(seq==q['schedules'],'fixed schedule coverage');ft=fixed_tree(t,seq,len(g));fv=check_certificate(flatten(ft,len(g),MAX_FIXED_NODES),g,s,gamma,q['certificate']);d,u=fv['D'],fv['U'];need(D<=u and max(fv['expected_cost'])<=b,'open loop contradiction');r.update(open_loop_bounds=[d,u],open_loop_schedules=len(seq),adaptivity_gain=[max(Q(0),d-U),u-D],certificates=2,exact=r['exact']+int(d==u))
    return r
