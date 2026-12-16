"""Exact contracts for robust continuous-parameter active estimation.
Only standard-library arithmetic. Parameters persist throughout a trajectory.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from .protocol import need,canonical
from .adaptive_contract import rat
from .hidden_parametric import prepare,forward,confidence_cover,sum_poly,common_tensor
from .multidimensional_contract import (const,add,mul,evaluate,degree,serialize,feasible,basis,tensor_split,tensor_bernstein,MAX_TENSOR)


def normalize(models,initial,degrees,*,episodes=None,alpha='1/20',constraints=None,reference_points=None,seeds=None,continuation=True,g=None,s=None,parameter_weights=None,recovery_weight=0,gamma=0,horizon=1,allow_stop=False,path_budget=None,expected_budget=None,grid=4,rounds=5,splits=64,tol='1/1000000',compare_open_loop=False):
    spec,G,S,R=prepare(models,initial,degrees,episodes=episodes,alpha=alpha,constraints=constraints,reference_points=reference_points,seeds=seeds,splits=splits,tol=tol)
    d=len(degrees);n=len(initial);need(type(horizon)is int and 0<=horizon<=4 and type(rounds)is int and 1<=rounds<=16 and type(grid)is int and 1<=grid<=8,'exploration limits');need((grid+1)**d<=256,'decoder grid limit')
    need(all(type(v)is bool for v in (continuation,allow_stop,compare_open_loop)),'boolean options');need(prod((sum(map(len,spec['episodes']))+horizon)*j+3 for j in degrees)<=MAX_TENSOR,'exploration tensor limit')
    g=[Q(0)]*n if g is None else list(map(rat,g));s=[Q(1)]*n if s is None else list(map(rat,s));v=[Q(1)]*d if parameter_weights is None else list(map(rat,parameter_weights));rw,ga=map(rat,(recovery_weight,gamma));need(len(g)==len(s)==n and min(s)>0 and len(v)==d and min(v)>=0 and min(rw,ga)>=0,'loss parameters')
    P=None if path_budget is None else rat(path_budget);E=None if expected_budget is None else rat(expected_budget);need(all(x is None or x>=0 for x in (P,E)),'budgets')
    spec.pop('plan');spec.update(continuation=continuation,g=g,s=s,parameter_weights=v,recovery_weight=rw,gamma=ga,horizon=horizon,allow_stop=allow_stop,path_budget=P,expected_budget=E,grid=grid,rounds=rounds,compare_open_loop=compare_open_loop)
    L,w,C,trace=forward(spec);G=G+C;floor=spec['alpha']*trace[-1]['mixture'] if trace else Q(1)
    # For conditioning, a positive likelihood uniformly on the confidence set is mandatory.
    need(not continuation or floor>0,'continuation requires positive reference likelihood; choose a predeclared reference with support')
    cover=confidence_cover(L,w,G,S,splits,floor)
    T=list(dict.fromkeys([x for x in S if feasible(x,G)]+[tuple(map(rat,x)) for x in cover['seeds']]))[:16];need(bool(T),'no rational feasible confidence witness found (not a proof of emptiness)')
    den=L if continuation else const(d,1);start=w if continuation else [const(d,x) for x in spec['initial']];floor=floor if continuation else Q(1)
    need(all(evaluate(den,x)>=floor for x in T),'conditional denominator')
    base=spec['models'][0];B=basis(degrees);A={(a,o):[[sum_poly([(b,M[a]['outcomes'][o][x][y]) for b,M in zip(B,spec['models'])]) for y in range(n)] for x in range(n)] for a in base for o in base[a]['outcomes']}
    return spec,dict(G=G,seeds=T,den=den,floor=floor,start=start,A=A,cover=cover,trace=trace)


def tree(spec,data,fixed=False):
    """Observable histories, unconditional polynomial state masses, and sequence flow."""
    d=len(spec['degrees']);n=len(spec['g']);H=spec['horizon'];base=spec['models'][0];P=spec['path_budget'];stop=spec['allow_stop'];nodes=[];minc=min(v['cost'] for v in base.values())
    def new(w,hist,parent):
        need(len(nodes)<1500,'exploration node limit');i=len(nodes);nodes.append(dict(w=w,mass=sum_poly([(z,1) for z in w]),history=hist,parent=parent,choices=[]));return i
    def build(w,hist,parent,t,cost,schedule=None):
        i=new(w,hist,parent);ch=nodes[i]['choices'];end=t==(H if schedule is None else len(schedule))
        if end or (stop and schedule is None):ch.append(dict(stop=True,children=[]))
        if not end:
            for a in (base if schedule is None else [schedule[t]]):
                c=base[a]['cost'];future=0 if stop or schedule is not None else (H-t-1)*minc
                if P is not None and cost+c+future>P:continue
                j=len(ch);ch.append(dict(action=a,cost=c,children=[]))
                for o in base[a]['outcomes']:
                    M=data['A'][a,o];v=[sum_poly([(mul(w[x],M[x][y]),1) for x in range(n)]) for y in range(n)]
                    k=build(v,hist+[[a,o]],(i,j),t+1,cost+c,schedule);ch[j]['children'].append(k)
        need(bool(ch),'empty policy node');return i
    if not stop and any(x is not None and H*minc>x for x in (P,spec['expected_budget'])):return None
    if not fixed:build(data['start'],[],None,0,Q(0))
    else:
        need(sum(len(base)**t for t in (range(H+1) if stop else [H]))<=128,'schedule count limit');i=new(data['start'],[],None)
        for t in (range(H+1) if stop else [H]):
            for z in product(base,repeat=t):
                if P is not None and sum(base[a]['cost'] for a in z)>P:continue
                j=len(nodes[i]['choices']);nodes[i]['choices'].append(dict(schedule=list(z),cost=Q(0),children=[]));nodes[i]['choices'][j]['children'].append(build(data['start'],[dict(schedule=list(z))],(i,j),0,Q(0),z))
    return nodes


def grid_menu(spec):
    d=len(spec['degrees']);q=spec['grid'];return list(product([Q(i,q) for i in range(q+1)],repeat=d))


def terminal(spec,node,a,b):
    d=len(a);p={}
    for j,(z,v) in enumerate(zip(a,spec['parameter_weights'])):
        k=tuple(int(i==j) for i in range(d));f=add(const(d,z*z),{k:-2*z,tuple(2*x for x in k):Q(1)});add(p,f,v)
    r=mul(node['mass'],p)
    for w,g,s in zip(node['w'],spec['g'],spec['s']):add(r,w,spec['recovery_weight']*abs(b-g)/s)
    return r


def policy_polynomials(spec,nodes,policy):
    """Continuous deterministic estimate conditional on stopping; actions randomized."""
    need(isinstance(policy,list) and len(policy)==len(nodes),'policy coverage');reach=[Q(0)]*len(nodes);reach[0]=Q(1);R={};C={};d=len(spec['degrees']);targets=spec['g']
    for i,(node,row) in enumerate(zip(nodes,policy)):
        need(set(row)=={'probabilities','estimate','state_estimate'},'policy fields');p=list(map(rat,row['probabilities']));a=list(map(rat,row['estimate']));b=rat(row['state_estimate']);need(len(p)==len(node['choices']) and min(p)>=0 and sum(p)==1,'policy simplex');need(len(a)==d and min(a)>=0 and max(a)<=1 and min(targets)<=b<=max(targets),'decoder domain')
        for z,ch in zip(p,node['choices']):
            f=reach[i]*z
            if ch.get('stop'):add(R,terminal(spec,node,a,b),f)
            else:
                add(C,node['mass'],f*ch['cost']);add(R,node['mass'],f*spec['gamma']*ch['cost'])
                for j in ch['children']:reach[j]=f
    return R,C


def bayes_lower(spec,data,nodes,points,prior,multipliers):
    """Exact continuous Bayes dual, including means not on any finite menu."""
    D=[evaluate(data['den'],x) for x in points];w=[a/b for a,b in zip(prior,D)];v=[a/b for a,b in zip(multipliers,D)];r=[None]*len(nodes);means=set()
    for i in reversed(range(len(nodes))):
        node=nodes[i];m=[evaluate(node['mass'],x) for x in points];mass=sum(a*b for a,b in zip(w,m));cmass=sum(a*b for a,b in zip(v,m));values=[]
        for ch in node['choices']:
            if ch.get('stop'):
                a=tuple(sum(z*p*x[j] for z,p,x in zip(w,m,points))/mass if mass else Q(1,2) for j in range(len(spec['degrees'])));means.add(a)
                b=min(spec['g'],key=lambda b:sum(z*evaluate(terminal(spec,node,a,b),x) for z,x in zip(w,points))) if spec['recovery_weight'] else spec['g'][0]
                values.append(sum(z*evaluate(terminal(spec,node,a,b),x) for z,x in zip(w,points)))
            else:values.append((spec['gamma']*mass+cmass)*ch['cost']+sum(r[j] for j in ch['children']))
        r[i]=min(values)
    return max(Q(0),r[0]-(spec['expected_budget'] or Q(0))*sum(multipliers)),sorted(means)


def ratio_bound(N,data,seeds,splits,tol,cap):
    """Rational Bernstein upper for N/L over confidence constraints. No optimizer."""
    G=data['G'];L=data['den'];floor=data['floor'];d=len(seeds[0]);D=tuple(max(degree(p,d)[j] for p in (N,L)) for j in range(d));best=max((evaluate(N,x)/evaluate(L,x),x) for x in seeds);leaves=[];excluded=0;used=0
    root=((Q(0),)*d,(Q(1),)*d,[common_tensor(N,D),common_tensor(L,D)]+[tensor_bernstein(g,d) for g in G]);active=[j for j in range(d) if any(t[0][j] for t in root[2])]
    def insert(cell):
        nonlocal best,excluded
        l,u,ts=cell
        if any(max(b.values())<0 for _,b in ts[2:]):excluded+=1;return
        a,b=ts[0][1],ts[1][1];upper=min(cap,max(Q(0),max(a.values()))/max(floor,min(b.values())))
        if min(b.values())>=0 and all(b[k] or a[k]<=0 for k in b):
            ratios=[a[k]/z for k,z in b.items() if z]
            if ratios:upper=min(upper,max(ratios))
        for x in [tuple((p+q)/2 for p,q in zip(l,u))]+list(product(*zip(l,u))):
            if feasible(x,G):
                den=evaluate(L,x);need(den>=floor,'denominator floor');best=max(best,(evaluate(N,x)/den,x))
        leaves.append((upper,cell))
    insert(root)
    for _ in range(splits):
        i=max(range(len(leaves)),key=lambda j:leaves[j][0]);U,(l,u,ts)=leaves[i]
        if U-best[0]<=tol or not active:break
        leaves.pop(i);j=max(active,key=lambda j:(u[j]-l[j],-j));mid=(l[j]+u[j])/2;A=[];B=[]
        for t in ts:
            a,b=tensor_split(t,j);A.append(a);B.append(b)
        insert((l,u[:j]+(mid,)+u[j+1:],A));insert((l[:j]+(mid,)+l[j+1:],u,B));used+=1
    U=max(v for v,c in leaves);need(best[0]<=U,'ratio bound contradiction');return dict(bounds=[best[0],U],theta=list(best[1]),splits=used,excluded=excluded,polynomial=serialize(N))


def assess(spec,data,nodes,policy,points):
    R,C=policy_polynomials(spec,nodes,policy);costcap=spec['horizon']*max(a['cost'] for a in spec['models'][0].values());riskcap=sum(spec['parameter_weights'])+spec['recovery_weight']*(max(spec['g'])-min(spec['g']))/min(spec['s'])+spec['gamma']*costcap
    return ratio_bound(R,data,points,spec['splits'],spec['tol'],riskcap),ratio_bound(C,data,points,spec['splits'],spec['tol'],costcap)


def subreport(spec,data,nodes,cert):
    if nodes is None:need(cert is None,'structural infeasibility');return dict(status='infeasible',bounds=None,certificates=0,exact=0)
    need(set(cert)=={'points','prior','multipliers','policy','menu_size','iterations'},'exploration certificate fields');T=[tuple(map(rat,x)) for x in cert['points']];p=list(map(rat,cert['prior']));u=list(map(rat,cert['multipliers']));need(1<=len(T)<=128 and len(T)==len(set(T)) and T[:len(data['seeds'])]==data['seeds'] and all(len(x)==len(spec['degrees']) and feasible(x,data['G']) and evaluate(data['den'],x)>=data['floor'] for x in T),'adversarial points');need(len(T)==len(p)==len(u) and min(p+u)>=0 and sum(p)==1 and (spec['expected_budget'] is not None or not any(u)),'dual weights');need(type(cert['menu_size'])is int and 1<=cert['menu_size']<=1024 and type(cert['iterations'])is int and 1<=cert['iterations']<=spec['rounds'],'solver metadata')
    D,_=bayes_lower(spec,data,nodes,T,p,u);R,C=assess(spec,data,nodes,cert['policy'],T);U=R['bounds'][1];need(spec['expected_budget'] is None or C['bounds'][1]<=spec['expected_budget'],'uncertified expected budget');need(D<=U,'minimax bound contradiction');return dict(status='optimal' if D==U else 'interval',bounds=[D,U],gap=U-D,risk_envelope=R,cost_envelope=C,points=len(T),nodes=len(nodes),certificates=1,exact=int(D==U))


def summary(o):
    need(set(o)=={'kind','model','adaptive','open_loop','summary'},'continuous exploration job fields');spec,data=normalize(**o['model']);need(canonical(spec)==canonical(o['model']),'normalization mismatch');r=subreport(spec,data,tree(spec,data),o['adaptive']);fixed=None
    if spec['compare_open_loop']:fixed=subreport(spec,data,tree(spec,data,True),o['open_loop'])
    else:need(o['open_loop'] is None,'unexpected fixed policy')
    out=dict(r,parameter_dimension=len(spec['degrees']),conditional=spec['continuation'],confidence_coverage=1-spec['alpha'],confidence=data['cover'],confidence_constraints=[serialize(p) for p in data['G']],denominator_floor=data['floor'],open_loop=fixed)
    if fixed is not None:
        out['certificates']+=fixed['certificates'];out['exact']+=fixed['exact'];out['adaptive_advantage']=None if r['bounds'] is None or fixed['bounds'] is None else [max(Q(0),fixed['bounds'][0]-r['bounds'][1]),fixed['bounds'][1]-r['bounds'][0]];need(out['adaptive_advantage'] is None or out['adaptive_advantage'][1]>=out['adaptive_advantage'][0],'adaptive containment contradiction')
    return out


def verify_continuous_exploration(o):
    r=summary(o);need(canonical(r)==canonical(o['summary']),'continuous exploration summary mismatch');return r
