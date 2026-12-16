"""Solvers for coherent response laws. SciPy is only a proposal engine."""
from fractions import Fraction as Q
from .protocol import need
from .structural_multiworld_contract import *

def _reconstruct(A,b,B,d,x):
    # Rationalize the free coordinates of a numerical vertex, then solve
    # its active rows exactly if independent rounding missed feasibility.
    n=len(x);r=[Q(float(v)).limit_denominator(10**9) for v in x]
    def valid(v):return all(0<=z<=1 for z in v) and all(dot(a,v)==t for a,t in zip(A,b)) and all(dot(a,v)<=t for a,t in zip(B,d))
    if valid(r):return r
    free=[i for i,v in enumerate(x) if 1e-8<v<1-1e-8];fixed=[Q(int(v>=1-1e-8)) for v in x];rows=[(a,t) for a,t in zip(A,b)]+[(a,t) for a,t in zip(B,d) if abs(sum(float(v)*float(w) for v,w in zip(a,x))-float(t))<1e-7];M=[[a[i] for i in free]+[t-dot(a,fixed)] for a,t in rows];k=0;piv=[]
    for j in range(len(free)):
        t=next((i for i in range(k,len(M)) if M[i][j]),None)
        if t is None:continue
        M[k],M[t]=M[t],M[k];v=M[k][j];M[k]=[z/v for z in M[k]]
        for i in range(len(M)):
            if i!=k and M[i][j]:v=M[i][j];M[i]=[a-v*b for a,b in zip(M[i],M[k])]
        piv.append(j);k+=1
    v=[r[i] for i in free]
    for i,j in reversed(list(enumerate(piv))):v[j]=M[i][-1]-sum(M[i][k]*v[k] for k in range(len(v)) if k!=j)
    for i,z in zip(free,v):fixed[i]=z
    need(valid(fixed),'rational feasible reconstruction failed');return fixed

def propose_lp(P):
    import numpy as np
    from scipy.optimize import linprog
    c,A,b,B,d=P;n=len(c);res=linprog(np.asarray(c,float),A_eq=np.asarray(A,float) if A else None,b_eq=np.asarray(b,float) if A else None,A_ub=np.asarray(B,float) if B else None,b_ub=np.asarray(d,float) if B else None,bounds=(0,1),method='highs')
    need(res.success,'LP proposal failed (infeasible, numerical, or resource issue); use structural_audit for contradictory constraints')
    cert=dict(x=_reconstruct(A,b,B,d,res.x),y=[Q(float(x)).limit_denominator(10**9) for x in res.eqlin.marginals],z=[min(Q(0),Q(float(x)).limit_denominator(10**9)) for x in res.ineqlin.marginals]);lpcheck(P,cert);return cert

def structural_audit(marginals,constraints=None):
    raw=dict(marginals=marginals,constraints=constraints);c=propose_lp(audit_lp(raw)[0]);return dict(kind='structural_audit',model=raw,certificate=c,summary=audit_summary(raw,c))

def structural_profile(marginals,constraints=None):
    raw=dict(marginals=marginals,constraints=constraints);j=dict(kind='structural_profile',model=raw,checks=[propose_lp(audit_lp(raw,set(J))[0]) for J in subsets(raw)]);j['summary']=profile_summary(j);return j

def structural_bounds(marginals,costs,constraints=None):
    raw=dict(marginals=marginals,costs=costs,constraints=constraints);P=static_lp(raw);c,A,b,B,d=P;j=dict(kind='structural_bounds',model=raw,minimum=propose_lp(P),maximum=propose_lp(([-v for v in c],A,b,B,d)));j['summary']=bounds_summary(j);return j

def structural_cvar(marginals,costs,alpha='1/2',constraints=None):
    raw=dict(base=dict(marginals=marginals,costs=costs,constraints=constraints),alpha=alpha);pts,mins,maxP=cvar_lps(raw);j=dict(kind='structural_cvar',model=raw,minimum_checks=[propose_lp(p) for p in mins],maximum=propose_lp(maxP));j['summary']=cvar_summary(j);return j

def structural_fixed(marginals,worlds,initial,law,objective='max_regret',threshold=0,discount=None,constraints=None):
    raw=dict(marginals=marginals,worlds=worlds,initial=initial,constraints=constraints);j=dict(kind='structural_fixed',model=raw,law=law,objective=objective,threshold=threshold,discount=discount);j['summary']=fixed_summary(j);return j

def structural_dynamic_bounds(marginals,worlds,initial,discount='1/2',objective='max_regret',threshold=0,constraints=None,laws=None,iterations=8):
    raw=dict(marginals=marginals,worlds=worlds,initial=initial,constraints=constraints);data=dyn_spec(raw);T,A,b,S,mu,J,R=data;beta=rat(discount);need(0<beta<1 and type(iterations)is int and 0<=iterations<=32 and len(S)*len(T)*(iterations+1)<=150000,'dynamic solver work limit');u=rat(threshold);stage=[payoff(r,objective,u) for r in R];base=propose_lp(([Z]*len(T),A,b,[],[]))['x'];ls=[base]+([] if laws is None else laws);need(len(ls)<=64,'law menu limit');out={}
    for name,sign in [('minimum',ONE),('maximum',-ONE)]:
        v=fixed_result(data,base,objective,u,beta)['value']
        for _ in range(iterations):
            cs=[propose_lp(row_lp(data,v,i,sign)) for i in range(len(S))];P=[]
            for i,c in enumerate(cs):
                row=[Z]*len(S)
                for k,w in zip(J[i],c['x']):row[k]+=w
                P.append(row)
            vv=linear_solve([[Q(i==j)-beta*x for j,x in enumerate(row)] for i,row in enumerate(P)],stage)
            if vv==v:break
            v=vv
        cs=[propose_lp(row_lp(data,v,i,sign)) for i in range(len(S))]
        for c in cs:
            if c['x'] not in ls and len(ls)<64:ls.append(c['x'])
        out[name]=dict(value=v,rows=cs)
    j=dict(kind='structural_dynamic_bounds',model=raw,objective=objective,threshold=threshold,discount=discount,laws=ls,**out);j['summary']=dynamic_summary(j);return j

def structural_game(marginals,loss_matrix,constraints=None,iterations=32):
    from .endogenous_tail import propose_matrix
    raw=dict(marginals=marginals,loss_matrix=loss_matrix,constraints=constraints);T,A,b,G=game_data(raw);need(type(iterations)is int and 1<=iterations<=128,'game iteration limit');laws=[propose_lp(([Z]*len(T),A,b,[],[]))['x']];best=None
    for _ in range(iterations):
        M=[[dot(p,r) for r in G] for p in laws];a=propose_matrix(M);w=a['learner_weights'];p=[sum((q*laws[i][j] for i,q in zip(a['rows'],a['adversary_weights'])),Z) for j in range(len(T))];c=[-sum(wi*r[j] for wi,r in zip(w,G)) for j in range(len(T))];cert=propose_lp((c,A,b,[],[]));job=dict(kind='structural_game',model=raw,weights=w,prior=p,upper=cert);job['summary']=game_summary(job);l,u=job['summary']['bounds']
        if best is None or u-l<best['summary']['bounds'][1]-best['summary']['bounds'][0]:best=job
        if l==u or cert['x'] in laws:break
        laws.append(cert['x'])
    return best


def structural_global_discounted(marginals,worlds,initial,discount='1/2',objective='max_regret',threshold=0,constraints=None,depth=4):
    raw=dict(marginals=marginals,worlds=worlds,initial=initial,constraints=constraints);data,free,a,B,boxes=cover_data(raw,depth);j=dict(kind='structural_global_discounted',model=raw,discount=discount,objective=objective,threshold=threshold,depth=depth,checks=[propose_lp(cell_lp(data,free,box)) for box in boxes]);j['summary']=global_summary(j);return j

def structural_persistent_bounds(marginals,worlds,initial,objective='max_regret',threshold=0,discount=None,criterion='limit',constraints=None):
    raw=dict(marginals=marginals,worlds=worlds,initial=initial,constraints=constraints);P=persistent_lp(raw,objective,threshold,discount,criterion);c,A,b,B,d=P;j=dict(kind='structural_persistent_bounds',model=raw,objective=objective,threshold=threshold,discount=discount,criterion=criterion,minimum=propose_lp(P),maximum=propose_lp(([-x for x in c],A,b,B,d)));j['summary']=persistent_summary(j);return j


def structural_endogenous(models,rule,controllers,initial_mode='shared_physical',analysis='dynamic',**options):
    from .global_average import structural_global_average
    raw=dict(models=models,rule=rule,controllers=controllers,initial_mode=initial_mode);data,keys=endogenous_model(**raw);f={'fixed':structural_fixed,'dynamic':structural_dynamic_bounds,'global':structural_global_discounted,'global_average':structural_global_average,'persistent':structural_persistent_bounds};need(analysis in f,'structural analysis');j=dict(kind='structural_endogenous',model=raw,inner=f[analysis](**data,**options));j['summary']=endogenous_summary(j);return j
