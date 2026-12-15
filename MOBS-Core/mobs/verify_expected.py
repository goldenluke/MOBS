"""Exact independent checker: policy evaluation and two-weight Bellman recursion."""
from fractions import Fraction as Q
from .adaptive_contract import rat
from .protocol import need,canonical
from .expected_contract import from_job

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def move(w,M):return [sum(w[i]*M[i][j] for i in range(len(w))) for j in range(len(w))]

def policy_values(model,policy):
    nodes,I,B,b,H,_,_=model;n=len(I[0]);need(isinstance(policy,list) and len(policy)==len(nodes),'policy coverage')
    R=[None]*len(nodes);C=[None]*len(nodes)
    for h in reversed(range(len(nodes))):
        choices=nodes[h];p=list(map(rat,policy[h]));need(len(p)==len(choices) and min(p)>=0 and sum(p)==1,'policy simplex')
        r=[Q(0)]*n;c=r.copy()
        for z,(u,v,children) in zip(p,choices):
            for i in range(n):
                r[i]+=z*(u[i]+b*sum(dot(M[i],R[j]) for M,j in children))
                c[i]+=z*(v[i]+b*sum(dot(M[i],C[j]) for M,j in children))
        R[h]=r;C[h]=c
    return [dot(row,R[0]) for row in I],[dot(row,C[0]) for row in I]

def lower(model,lam,mu):
    nodes,I,B,b,H,rf,cf=model;n=len(I[0]);N=len(I)
    w=[sum(lam[i]*I[i][k] for i in range(N)) for k in range(n)]
    v=[sum(mu[i]*I[i][k] for i in range(N)) for k in range(n)]
    def rec(h,w,v,depth):
        if H is not None and depth==H:return Q(0)
        return min(dot(w,r)+dot(v,c)+b*sum(rec(j,move(w,M),move(v,M),depth+1) for M,j in children) for r,c,children in nodes[h])
    return rec(0,w,v,0)+sum(lam)*rf+sum(mu)*cf-dot(mu,B)

def evaluate(model,c):
    need(isinstance(c,dict) and set(c)=={'mode','policy','prior','multipliers','evaluation'},'expected certificate fields')
    mode=c['mode'];need(mode in ('risk','infeasible','unresolved'),'expected certificate mode')
    N=len(model[1]);B=model[2];p=list(map(rat,c['prior']));u=list(map(rat,c['multipliers']));need(len(p)==len(u)==N and min(p+u)>=0,'dual dimensions/nonnegative')
    if mode=='infeasible':
        need(sum(p)==0 and sum(u)==1 and c['policy'] is None,'infeasibility dual')
        D=lower(model,p,u);need(D>0,'no strict infeasibility proof');return dict(status='infeasible',violation_lower=D,bounds=None)
    need(sum(p)==1,'risk prior simplex');D=max(Q(0),lower(model,p,u))
    if mode=='unresolved':
        need(c['policy'] is None,'unresolved policy');return dict(status='unresolved',bounds=[D,None])
    risk,cost=policy_values(model,c['policy']);need(all(x<=y for x,y in zip(cost,B)),'expected budget violated')
    U=max(risk);need(D<=U,'dual exceeds feasible risk');return dict(status='optimal' if D==U else 'interval',bounds=[D,U],risk=risk,expected_cost=cost,slack=[y-x for x,y in zip(cost,B)],gap=U-D)

def verify_expected(o):
    spec,model=from_job(o);need(set(o)==set(spec)|{'certificate'} and canonical(spec)==canonical({k:v for k,v in o.items() if k!='certificate'}),'expected job fields')
    c=o['certificate']
    if model is None:
        need(c is None,'structural infeasibility');return dict(status='infeasible',bounds=None,certificates=0,exact=0)
    v=evaluate(model,c);need(canonical(v)==canonical(c['evaluation']),'expected certificate mismatch')
    return v|dict(certificates=1,exact=int(v['status']=='optimal'))
