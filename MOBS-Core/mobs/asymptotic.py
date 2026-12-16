"""Average-cost proposal engine and infinite cardinal profiles."""
from fractions import Fraction as Q
from .protocol import need
from .adaptive_contract import rat
from .asymptotic_contract import (prepare_average,markov_gain_bias,controller_data,induced,check_robust_tail,genie_data,check_genie,blind_phase_data,fixed_tail,segment_menu_values)
from .robust_infinite_contract import row_choice,flat,stage_cap
from .verify_infinite import linear_solve
from .infinite_contract import dot,multiply
from .robust_infinite import flow,simplex,robust_infinite
from .verify_asymptotic import summarize_average,phase_values,summarize_profile,orders
from .profile_contract import key


def max_gain(n,choose,upper,cap):
    """Discounted policy iteration proposes a Blackwell-type gain/bias certificate.
    Verify inequalities exactly; constant upper bound is a safe fallback.
    choose(i,v) returns (reward, row, token); upper(i,v,reward) a support function.
    """
    for b in (Q(9,10),Q(99,100),Q(999,1000),Q(9999,10000)):
        v=[Q(0)]*n
        for _ in range(40):
            opts=[choose(i,[b*x for x in v]) for i in range(n)];r=[t[0] for t in opts];P=[t[1] for t in opts]
            v=linear_solve([[Q(int(i==j))-b*P[i][j] for j in range(n)] for i in range(n)],r)
            if all(upper(i,[b*x for x in v],True)<=v[i] for i in range(n)):break
        else:continue
        g,h=markov_gain_bias(P,r)
        if any(upper(i,g,False)>g[i] for i in range(n)):continue
        for K in [0]+[2**j for j in range(25)]:
            z=[x+K*y for x,y in zip(h,g)]
            if all(upper(i,z,True)<=g[i]+z[i] for i in range(n)):
                return g,z,[t[2] for t in opts]
    return [cap]*n,[Q(0)]*n,None


def robust_tail(spec,T):
    r,dest,keys=controller_data(spec,T);N=len(r)
    def choose(i,v):
        a,x=keys[i];row=row_choice(spec,a,x,[v[j] for j in dest[i]]);p=[Q(0)]*N
        for j,m in zip(dest[i],row):p[j]+=m
        return r[i],p,row
    def upper(i,v,reward):
        a,x=keys[i];row=row_choice(spec,a,x,[v[j] for j in dest[i]]);return (r[i] if reward else 0)+dot(row,[v[j] for j in dest[i]])
    g,h,rows=max_gain(N,choose,upper,stage_cap(spec));cert=dict(gain=g,bias=h,rows=rows);check_robust_tail(spec,T,cert);return cert


def genie_cert(spec,B):
    a,P,r=genie_data(spec,B);N=len(r)
    def choose(i,v):
        j=max(range(len(a)),key=lambda j:dot(P[j][i],v)-r[i][j]);return -r[i][j],P[j][i],j
    def upper(i,v,reward):return max(dot(M[i],v)-(r[i][j] if reward else 0) for j,M in enumerate(P))
    g,h,_=max_gain(N,choose,upper,-min(min(row) for row in r));cert=dict(gain=[-v for v in g],bias=[-v for v in h]);check_genie(spec,B,cert);return cert


def prefix_lp(spec,G,nodes,choices,C,tails,rect):
    lp,ids,U=flow(nodes,choices,C,spec['horizon']);H=spec['horizon'];A=spec['models'][0];n=len(spec['g']);I=spec['initial']
    if not rect:
        for B,tv in zip(G,tails):
            q=[None]*len(nodes);q[0]=I;rows=[[(U,-1)] for _ in I]
            for h,z in enumerate(nodes):
                if z['depth']==H:
                    for i,w in enumerate(q[h]):rows[i]+=[(j,dot(w,v)) for j,v in zip(ids[h],tv)]
                for a,ch in z['children'].items():
                    for o,j in ch.items():q[j]=[multiply(w,B[a]['outcomes'][o]) for w in q[h]]
            for row in rows:lp.add(row)
    else:
        W=[[lp.var() for _ in range(n)] for z in nodes]
        for h,z in enumerate(nodes):
            for x in range(n):
                row=[(W[h][x],-1)]
                if z['depth']==H:row += [(j,v[x]) for j,v in zip(ids[h],tails)]
                else:
                    for a,ch in z['children'].items():
                        v=[W[j][k] for j in ch.values() for k in range(n)];zmax=lp.var();row.append((zmax,1))
                        if spec['ambiguity']=='tv':
                            p=flat(A,a,x);t=lp.var();u=[lp.var() for _ in p]
                            for i,m in enumerate(p):
                                if m:
                                    for k,j in enumerate(v):lp.add([(j,1),(u[i],-1),(t,-int(i!=k))])
                            lp.add([(zmax,-1),(t,spec['radius'][x])]+[(j,m) for j,m in zip(u,p)])
                        else:
                            for B in spec['models']:lp.add([(zmax,-1)]+list(zip(v,flat(B,a,x))))
                lp.add(row)
        for w in I:lp.add([(U,-1)]+list(zip(W[0],w)))
    return lp.run(U),ids


def phase_solve(data):
    import numpy as np
    from scipy.optimize import linprog
    L,T,R=data;m=len(T);n=L*m;A=np.array([list(v for row in r for v in row)+[-L] for r in R],float);E=np.zeros((L,n+1))
    for j in range(L):E[j,j*m:(j+1)*m]=1
    c=np.zeros(n+1);c[-1]=1;res=linprog(c,A_ub=A,b_ub=np.zeros(len(R)),A_eq=E,b_eq=np.ones(L),bounds=(0,None),method='highs');need(res.success,'phase LP failed')
    best=None
    for den in (10000,1000000,100000000):
        p=[simplex(res.x[j*m:(j+1)*m],den) for j in range(L)];prior=simplex([-v for v in res.ineqlin.marginals],den);D,U=phase_values(data,p,prior);gap=max(U)-D
        if best is None or gap<best[0]:best=gap,dict(mode='phase',policy=p,prior=prior)
        if not gap:break
    return best[1]


def blind_witnesses(spec,G):
    out=[];Js=[[i] for i in range(len(G))]
    if len(G)>1:Js.append(list(range(len(G))))
    for J in Js:
        data=blind_phase_data(spec|{'ambiguity':'fixed'},[G[j] for j in J])
        if data is not None:out.append(dict(models=J,prior=phase_solve(data)['prior']))
    return out


def segment_menu(spec,C):
    import numpy as np
    from scipy.optimize import linprog
    tab=segment_menu_values(spec,C);q=len(C);A=np.array([r+[-1] for T in tab for r in T],float);c=np.zeros(q+1);c[-1]=1
    sol=linprog(c,A_ub=A,b_ub=np.zeros(len(A)),A_eq=[([1]*q)+[0]],b_eq=[1],bounds=(0,None),method='highs');need(sol.success,'segment menu LP');return simplex(sol.x[:q],10**8)


def robust_average(models,g,s=None,**kwargs):
    spec,G,nodes,choices,C=prepare_average(models,g,s,**kwargs);phase=blind_phase_data(spec,G)
    if phase is not None:
        out=dict(kind='robust_average',model=spec,certificate=phase_solve(phase),summary=None);out['summary']=summarize_average(out);return out
    genie=[genie_cert(spec,B) for B in G];bw=blind_witnesses(spec,G);rect=spec['ambiguity']!='fixed';tails=[robust_tail(spec,T) for T in C] if rect else None
    tv=[check_robust_tail(spec,T,t)[0] for T,t in zip(C,tails)] if rect else [[fixed_tail(spec,T,B)[0] for T in C] for B in G];r,ids=prefix_lp(spec,G,nodes,choices,C,tv,rect);best=None
    for den in (10000,1000000,100000000):
        p=[simplex([r.x[j] for j in ix],den) for ix in ids];out=dict(kind='robust_average',model=spec,certificate=dict(mode='controller',policy=p,tails=tails,genie=genie,blind_witnesses=bw),summary=None);out['summary']=summarize_average(out)
        if best is None or out['summary']['gap']<best['summary']['gap']:best=out
        if not out['summary']['gap']:break
    if spec['ambiguity']=='segment':
        out=dict(kind='robust_average',model=spec,certificate=dict(mode='segment-menu',policy=segment_menu(spec,C),tails=None,genie=genie,blind_witnesses=bw),summary=None);out['summary']=summarize_average(out)
        if out['summary']['gap']<best['summary']['gap']:best=out
    return best


def asymptotic_profile(model,*,discounts=(),full=True):
    spec,*_=prepare_average(**model);n=len(spec['initial']);need(type(full)is bool and (not full or n<=8),'full profile limit');bs=list(map(rat,discounts));need(len(bs)<=8 and len(set(bs))==len(bs) and all(0<=b<1 for b in bs),'discount list');J=orders(n,full);sub={}
    for S in J:
        m=spec|{'initial':[spec['initial'][i] for i in S]};sub[key(S)]=dict(average=robust_average(**m),discounted=[robust_infinite(**m,discount=b) for b in bs])
    out=dict(kind='asymptotic_profile',model=spec,discounts=bs,full=full,subproblems=sub,summary=None);out['summary']=summarize_profile(out);return out
