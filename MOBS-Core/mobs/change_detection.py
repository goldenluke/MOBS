"""Active minimax change detection by column generation, exact validation."""
from fractions import Fraction as Q
from .protocol import need, canonical
from .adaptive_contract import rat
from .change_detection_contract import prepare,subsets,submodel,key,alt_indices,best_response,evaluate,summary

def propose(s,rounds,tol):
    import numpy as np
    from scipy.optimize import linprog
    K=len(alt_indices(s));N=len(s['scenarios']);alpha=s['alpha'];P=[];vals=[];seen=set()
    def add(t):
        k=canonical(t)
        if k in seen:return False
        seen.add(k);P.append(t);vals.append(evaluate(s,t));return True
    def norm(v):
        r=[Q(max(0,float(x))).limit_denominator(10**9) for x in v];return [x/sum(r) for x in r] if sum(r) else [Q(1,len(r))]*len(r)
    add(None);add('alarm')
    for i in range(K):add(best_response(s,[int(j==i) for j in range(K)],[0]*N)[1])
    best=(max(vals[0][0]),[None],[Q(1)]);bestD=Q(0);bestp=[Q(1,K)]*K;bestmu=[Q(0)]*N
    for _ in range(rounds):
        m=len(P);L=np.array([v[0] for v in vals],dtype=float).T;F=np.array([v[1] for v in vals],dtype=float).T
        lp=linprog([0]*m+[1],A_ub=np.r_[np.c_[L,-np.ones(K)],np.c_[F,np.zeros(N)]],b_ub=[0]*K+[float(alpha)]*N,A_eq=[[1]*m+[0]],b_eq=[1],bounds=[(0,None)]*(m+1),method='highs')
        if not lp.success:break
        w=norm(lp.x[:-1]);f=max(sum(x*v[1][i] for x,v in zip(w,vals)) for i in range(N))
        # Rational repair by mixing with the always-no-alarm policy (index 0).
        if f>alpha:
            q=alpha/f;w=[q*x for x in w];w[0]+=1-q
        U=max(sum(x*v[0][i] for x,v in zip(w,vals)) for i in range(K))
        if U<best[0]:best=(U,P[:],w)
        marg=-lp.ineqlin.marginals;p=norm(marg[:K]);mu=[Q(max(0,float(x))).limit_denominator(10**9) for x in marg[K:]]
        # Any normalized p and nonnegative mu are valid, even if rounded.
        D,t=best_response(s,p,mu);D-=alpha*sum(mu)
        if D>bestD:bestD,bestp,bestmu=D,p,mu
        if best[0]-bestD<=tol or len(P)>=256 or not add(t):break
    return dict(policies=best[1],weights=best[2],prior=bestp,multipliers=bestmu)

def minimax_change_detection(scenarios,horizon,alpha='1/20',criterion='delay',action_costs=None,budget=None,profile=False,rounds=64,tol='0'):
    s=prepare(scenarios,horizon,alpha,criterion,action_costs,budget);need(type(rounds)is int and 1<=rounds<=128,'rounds');tol=rat(tol);need(tol>=0,'tolerance');need(type(profile)is bool,'profile')
    job=dict(kind='minimax_change_detection',model=s,profile=profile,subproblems={key(J):propose(submodel(s,J),rounds,tol) for J in subsets(s,profile)})
    job['summary']=summary(job);return job


def exchangeable_change_detection(alternatives,horizon,alpha='1/20',criterion='delay',profile=False,rounds=64,tol='0'):
    """Finite minimax optimum against every exchangeable binary null, finite alternatives."""
    from .change_detection_contract import exchangeable_nulls,exchangeable_summary
    need(isinstance(alternatives,list) and bool(alternatives) and all(z['change'] is not None for z in alternatives),'alternatives only')
    inner=minimax_change_detection(exchangeable_nulls(horizon)+alternatives,horizon,alpha,criterion,profile=profile,rounds=rounds,tol=tol)
    job=dict(kind='exchangeable_change_detection',alternatives=alternatives,horizon=horizon,alpha=alpha,criterion=criterion,profile=profile,finite_job=inner);job['summary']=exchangeable_summary(job);return job
