"""Exact infinite-horizon checker: Bellman lower bound and finite controller tail values."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .infinite_contract import contract,tree,multiply,dot,losses

def linear_solve(A,b):
    M=[list(r)+[v] for r,v in zip(A,b)];n=len(M)
    for j in range(n):
        k=next((k for k in range(j,n) if M[k][j]),None);need(k is not None,'singular controller system');M[j],M[k]=M[k],M[j];p=M[j][j];M[j]=[x/p for x in M[j]]
        for k in range(n):
            if k!=j and M[k][j]:
                p=M[k][j];M[k]=[x-p*y for x,y in zip(M[k],M[j])]
    return [r[-1] for r in M]

def tail_values(A,g,s,b,gamma,C):
    n=len(g);out=[]
    for T in C:
        mem=T['memory'];N=len(mem)*n;P=[[Q(0)]*N for _ in range(N)];r=[]
        for j,z in enumerate(mem):
            a=A[z['action']];L=losses(g,s,z['estimate'])
            for i in range(n):
                r.append(L[i]+gamma*a['cost'])
                for o,M in a['outcomes'].items():
                    for k,p in enumerate(M[i]):P[j*n+i][z['next'][o]*n+k]+=p
        v=linear_solve([[Q(int(i==j))-b*P[i][j] for j in range(N)] for i in range(N)],r)
        need(all(v[i]==r[i]+b*dot(P[i],v) for i in range(N)),'controller Bellman equation');j=T['initial'];out.append(v[j*n:(j+1)*n])
    return out

def evaluate(A,g,s,I,b,gamma,H,C,policy,prior):
    nodes=tree(A,H);n=len(g);targets=sorted(set(g));choices=[(a,d) for a in A for d in targets];tv=tail_values(A,g,s,b,gamma,C)
    p=list(map(rat,prior));need(len(p)==len(I) and min(p)>=0 and sum(p)==1,'infinite prior');need(isinstance(policy,list) and len(policy)==len(nodes),'infinite policy coverage')
    pol=[]
    for node,row in zip(nodes,policy):
        r=list(map(rat,row));need(len(r)==(len(C) if node['depth']==H else len(choices)) and min(r)>=0 and sum(r)==1,'infinite policy simplex');pol.append(r)
    V=[None]*len(nodes)
    for h in reversed(range(len(nodes))):
        node=nodes[h];r=pol[h]
        if node['depth']==H:V[h]=[sum(p*v[i] for p,v in zip(r,tv)) for i in range(n)];continue
        v=[Q(0)]*n
        for prob,(a,d) in zip(r,choices):
            L=losses(g,s,d);spec=A[a]
            for i in range(n):v[i]+=prob*(L[i]+gamma*spec['cost']+b*sum(dot(M[i],V[node['children'][a][o]]) for o,M in spec['outcomes'].items()))
        V[h]=v
    risks=[dot(row,V[0]) for row in I];U=max(risks)
    w0=[sum(pj*row[i] for pj,row in zip(p,I)) for i in range(n)]
    def bellman(h,w):
        node=nodes[h]
        if node['depth']==H:return Q(0)
        stop=min(dot(w,losses(g,s,d)) for d in targets)
        return stop+min(gamma*spec['cost']*sum(w)+b*sum(bellman(node['children'][a][o],multiply(w,M)) for o,M in spec['outcomes'].items()) for a,spec in A.items())
    D0=bellman(0,w0)
    # At each t>=1 a genie reveals the previous hidden state. Conditional on that state,
    # previous action and new observation, even a genie cannot beat the weighted median loss.
    delta=min(sum(min(dot(M[i],losses(g,s,d)) for d in targets) for M in spec['outcomes'].values()) for spec in A.values() for i in range(n))
    floor=delta+gamma*min(spec['cost'] for spec in A.values());tail_lower=b**H*floor/(1-b);D=D0+tail_lower
    M=max(max(losses(g,s,d)) for d in targets)+gamma*max(a['cost'] for a in A.values());need(0<=D<=U<=M/(1-b),'infinite bounds')
    return dict(D=D,U=U,truncated_dual=D0,tail_lower=tail_lower,stage_floor=floor,tail_bound=b**H*M/(1-b),scenario_values=risks,tail_values=tv,nodes=len(nodes))

def verify_infinite(o):
    need(set(o)=={'kind','actions','g','s','initial','discount','gamma','horizon','controllers','certificate'},'infinite job fields')
    A,g,s,I,b,gamma,H,_,C=contract(o['actions'],o['g'],o['s'],o['initial'],o['discount'],o['gamma'],o['horizon'],o['controllers']);c=o['certificate'];need(set(c)=={'policy','prior','evaluation'},'infinite certificate fields');v=evaluate(A,g,s,I,b,gamma,H,C,c['policy'],c['prior']);need(canonical(v)==canonical(c['evaluation']),'infinite evaluation mismatch');D,U=v['D'],v['U'];return dict(status='optimal' if D==U else 'interval',bounds=[D,U],gap=U-D,certificates=1,exact=int(D==U),**v)
