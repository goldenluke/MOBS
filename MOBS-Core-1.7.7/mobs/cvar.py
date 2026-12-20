"""Certified static CVaR optimization via threshold branch-and-bound and LP proposals."""
from fractions import Fraction as Q
import heapq
from .adaptive_contract import rat
from .protocol import need,canonical
from .regret_contract import prepare,subsets,key,submodel
from .cvar_contract import CVaRGame,cvar_summary,continuous_spec,continuous_summary,discounted_summary,nonstationary_summary,alpha_value


def propose(g,aggregation,open_loop=False,max_nodes=63,rounds=16,tol='0'):
    import numpy as np
    from scipy.optimize import linprog
    need(type(max_nodes)is int and 1<=max_nodes<=255,'CVaR node limit');need(type(rounds)is int and 1<=rounds<=128,'CVaR rounds');tol=rat(tol);need(tol>=0,'CVaR tolerance')
    n=g.N;pol=[];laws=[];seen=set();best=None;bestU=None;bestprior=None;extraD=Q(0);heap=[];serial=0
    def norm(xs):
        v=[Q(max(0,float(x))).limit_denominator(10**9) for x in xs];return [x/sum(v) for x in v] if sum(v) else [Q(1,len(v))]*len(v)
    def add(p):
        k=canonical(p)
        if k in seen or len(pol)>=256:return False
        seen.add(k);pol.append(p);laws.append(g.regret_laws(p,open_loop));return True
    def update(w):
        nonlocal best,bestU,bestprior,extraD
        ids=[i for i,x in enumerate(w) if x];ps=[pol[i] for i in ids];ws=[w[i] for i in ids];mix=g.policy_laws(ps,ws,open_loop);U,t,p,individual=g.objective_value(mix,aggregation)
        if bestU is None or U<bestU:
            bestU=U;best=dict(policies=ps,weights=ws)
            if (aggregation=='mixture' or n==1) and len(g.points)<=64:
                p=[Q(1)] if n==1 else p;D=g.prior_bound(p,open_loop)
                if bestprior is None or D>extraD:extraD=D;bestprior=p
    def solve(box,parent,depth,node):
        nonlocal serial
        intervals=g.bounds(box,aggregation);prior=[Q(1,n)]*n
        if not pol:add(g.lower_best(prior,intervals,open_loop)[1])
        Dbest=None;pbest=None
        for _ in range(rounds):
            V=np.array([g.row(x,intervals) for x in laws],dtype=float).T;m=len(pol)
            lp=linprog([0]*m+[1],A_ub=np.c_[V,-np.ones(n)],b_ub=np.zeros(n),A_eq=[[1]*m+[0]],b_eq=[1],bounds=[(0,None)]*m+[(None,None)],method='highs')
            w=norm(lp.x[:-1]) if lp.success else [Q(1,m)]*m;prior=norm(-lp.ineqlin.marginals) if lp.success else [Q(1,n)]*n
            D,p=g.lower_best(prior,intervals,open_loop);U=max(sum(wj*r for wj,r in zip(w,row)) for row in zip(*(g.row(x,intervals) for x in laws)))
            if Dbest is None or D>Dbest:Dbest,pbest=D,prior
            update(w)
            if U-D<=tol or not add(p):break
        node['prior']=pbest;D=max(Q(0),parent,Dbest);serial+=1;heapq.heappush(heap,(D,serial,box,depth,node))
    root={};solve(g.root(aggregation),Q(0),0,root);frozen=[]
    while heap and serial+2<=max_nodes:
        D,_,box,depth,node=heapq.heappop(heap)
        if max(D,extraD)>=bestU-tol:heapq.heappush(heap,(D,_,box,depth,node));break
        if depth>=64 or all(l==h for l,h in box):frozen.append(D);continue
        j,left,right=g.partition(box,aggregation);node['axis']=j;node['children']=[{},{}]
        solve(left,D,depth+1,node['children'][0]);solve(right,D,depth+1,node['children'][1])
    best['partition']=root
    if bestprior is not None:best['mixture_prior']=bestprior
    return best


def minimax_cvar(models,horizon,alpha='1/20',discount=1,action_costs=None,budget=None,target='regret',reference='expected_oracle',aggregation='scenario',profile=False,compare_open_loop=False,max_nodes=63,rounds=16,tol='0'):
    s=prepare(models,horizon,discount,action_costs,budget);a=alpha_value(alpha);need(aggregation in ('scenario','mixture'),'aggregation');out={}
    for J in subsets(len(s['models']),profile):
        g=CVaRGame(submodel(s,J),a,target,reference);r={'adaptive':propose(g,aggregation,False,max_nodes,rounds,tol)}
        if compare_open_loop:r['open_loop']=propose(g,aggregation,True,max_nodes,rounds,tol)
        out[key(J)]=r
    job=dict(kind='minimax_cvar',model=s,alpha=a,target=target,reference=reference,aggregation=aggregation,profile=profile,compare_open_loop=compare_open_loop,subproblems=out);job['summary']=cvar_summary(job);return job


def continuous_cvar(vertices,dimension,grid,horizon,alpha='1/20',discount=1,action_costs=None,budget=None,target='regret',aggregation='scenario',max_nodes=63,rounds=16,tol='0'):
    from .regret_continuous import family
    s=family(vertices,dimension,grid,horizon,discount,action_costs,budget);spec=dict(vertices=s['models'],dimension=dimension,grid=grid,horizon=horizon,discount=s['discount'],action_costs=s['action_costs'],budget=s['budget']);ss,_,_=continuous_spec(spec)
    inner=minimax_cvar(**ss,alpha=alpha,target=target,aggregation=aggregation,max_nodes=max_nodes,rounds=rounds,tol=tol);job=dict(kind='continuous_cvar',model=spec,grid_job=inner);job['summary']=continuous_summary(job);return job


def discounted_cvar(models,horizon,alpha='1/20',discount='1/2',target='regret',aggregation='scenario',max_nodes=63,rounds=16,tol='0'):
    inner=minimax_cvar(models,horizon,alpha,discount,target=target,aggregation=aggregation,max_nodes=max_nodes,rounds=rounds,tol=tol);job=dict(kind='discounted_cvar',finite_job=inner);job['summary']=discounted_summary(job);return job


def nonstationary_cvar(models,horizon,max_switches=None,variation=None,alpha='1/20',discount=1,action_costs=None,budget=None,target='regret',reference='expected_oracle',aggregation='scenario',profile=False,max_nodes=63,rounds=16,tol='0'):
    from .nonstationary_contract import path_contract,lift
    s,paths,_=path_contract(models,horizon,max_switches,variation);dec=dict(discount=discount,action_costs=action_costs,budget=budget);inner=minimax_cvar([lift(s['models'],p) for p in paths],horizon,alpha,**dec,target=target,reference=reference,aggregation=aggregation,profile=profile,max_nodes=max_nodes,rounds=rounds,tol=tol);job=dict(kind='nonstationary_cvar',path_model=s,paths=paths,decision=dec,finite_job=inner);job['summary']=nonstationary_summary(job);return job
