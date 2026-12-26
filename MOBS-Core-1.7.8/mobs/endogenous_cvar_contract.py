"""Static causal CVaR on the same complete-rule law bank. Solver-free checks."""
from collections import defaultdict
from fractions import Fraction as Q
from .protocol import canonical,need
from .adaptive_contract import rat
from .regret_contract import simplex
from .cvar_contract import alpha_value,cvar_law,common_risk,phi
from .endogenous_tail_contract import CausalTailGame,spec,Z,ONE


class CausalCVaR:
    def __init__(self,s,alpha,aggregation):
        need(aggregation in ('scenario','mixture'),'causal CVaR aggregation');self.g=CausalTailGame(s);self.a=alpha_value(alpha);self.agg=aggregation
        self.N=len(self.g.rows);self.P=len(self.g.P)
        need(self.N<=64,'causal CVaR up to 64 distinct law rows; reduce scan limit for certified interval')
        self.supports=[sorted({z for law in row for z,p in law}) for row in self.g.rows];self.points=self.g.points();self.cache={}
    def root(self):
        return tuple((0,len(p)-1) for p in self.supports) if self.agg=='scenario' else ((self.points[0],self.points[-1]),)
    def intervals(self,box):
        return [(p[l],p[h]) for p,(l,h) in zip(self.supports,box)] if self.agg=='scenario' else [box[0]]*self.N
    def split(self,box,axis=None):
        j=max(range(len(box)),key=lambda j:box[j][1]-box[j][0]) if axis is None else axis
        need(type(j)is int and 0<=j<len(box),'CVaR axis');l,h=box[j];need(l<h,'CVaR nontrivial split')
        c=(l+h)//2 if self.agg=='scenario' else (l+h)/2
        x=list(box);y=list(box);x[j]=(l,c);y[j]=(c+1,h) if self.agg=='scenario' else (c,h)
        return j,tuple(x),tuple(y)
    def matrix(self,box):
        if box not in self.cache:
            self.cache[box]=[tuple(sum(p*phi(z,min(h,max(l,z)),self.a) for z,p in law) for law in row) for row,(l,h) in zip(self.g.rows,self.intervals(box))]
        return self.cache[box]
    def laws(self,w):
        out=[]
        for row in self.g.rows:
            d=defaultdict(Q)
            for v,law in zip(w,row):
                if v:
                    for z,p in law:d[z]+=v*p
            out.append(sorted(d.items()))
        return out
    def evaluate(self,w):
        laws=self.laws(w);individual=[cvar_law(l,self.a) for l in laws]
        if self.agg=='scenario':
            val=max(v['value'] for v in individual);ts=[v['threshold'] for v in individual];prior=None
        else:val,t,prior=common_risk(laws,self.a);ts=[t]
        U=val;method='complete_enumeration'
        if not self.g.complete:
            # A shared threshold against the full class gives a conservative
            # upper bound also for the individual-scenario CVaR.
            _,t,_=common_risk(laws,self.a) if self.agg=='scenario' else (val,ts[0],prior)
            z,method=self.g.loss_envelope(w,t,'excess');U=min(self.g.span,t+z/self.a);method='range_or_'+method
        need(0<=val<=U,'causal CVaR upper');return U,val,ts,prior,method
    def mixture_lower(self,p):
        need(self.agg=='mixture','mixture lower requires mixture criterion');p=simplex(p,self.N);v=[]
        for j in range(self.P):
            d=defaultdict(Q)
            for q,row in zip(p,self.g.rows):
                if q:
                    for z,m in row[j]:d[z]+=q*m
            v.append(cvar_law(list(d.items()),self.a)['value'])
        return min(v)
    def lower(self,box,rows,prior):
        need(isinstance(rows,list) and bool(rows) and len(rows)==len(set(rows)) and all(type(i)is int and 0<=i<self.N for i in rows),'CVaR dual rows');p=simplex(prior,len(rows));M=self.matrix(box)
        return max(Z,min(sum(q*M[i][j] for i,q in zip(rows,p)) for j in range(self.P)))
    def certificate(self,c):
        w=simplex(c['learner_weights'],self.P);U,val,ts,prior,method=self.evaluate(w);nodes=0
        def rec(node,box,depth):
            nonlocal nodes
            nodes+=1;need(nodes<=127 and depth<=64,'causal CVaR partition size');D=self.lower(box,node['rows'],node['adversary_weights'])
            if 'children' in node:
                need(set(node)=={'rows','adversary_weights','axis','children'} and isinstance(node['children'],list) and len(node['children'])==2,'CVaR coverage');_,x,y=self.split(box,node['axis']);return max(D,min(rec(node['children'][0],x,depth+1),rec(node['children'][1],y,depth+1)))
            need(set(node)=={'rows','adversary_weights'},'CVaR leaf fields');return D
        D=rec(c['partition'],self.root(),0)
        if 'mixture_prior' in c:D=max(D,self.mixture_lower(c['mixture_prior']))
        need(0<=D<=val<=U,'causal CVaR certificate')
        return dict(bounds=[D,U],scanned_upper=val,thresholds=ts,worst_scanned_mixture=prior,upper_method=method,complete=self.g.complete,strategies_scanned=len(self.g.trees),distinct_law_rows=self.N,learner_plans=self.P,nodes=nodes,alpha=self.a,aggregation=self.agg,reference=self.g.reference,certificates=1,exact=int(D==U))


def verify_causal_cvar(job):
    g=CausalCVaR(spec(**job['model']),job['alpha'],job['aggregation']);r=g.certificate(job['certificate']);need(canonical(r)==canonical(job['summary']),'causal CVaR summary');return r
