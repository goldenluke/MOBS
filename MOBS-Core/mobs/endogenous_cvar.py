"""Certified causal static CVaR via finite law rows and threshold partition."""
from fractions import Fraction as Q
import heapq
from .protocol import need
from .adaptive_contract import rat
from .endogenous_tail import propose_matrix
from .endogenous_tail_contract import spec
from .endogenous_cvar_contract import CausalCVaR


def endogenous_cvar(models,horizon,alpha='1/20',aggregation='scenario',max_nodes=63,tol=0,**kwargs):
    s=spec(models,horizon,**kwargs);g=CausalCVaR(s,alpha,aggregation);need(type(max_nodes)is int and 1<=max_nodes<=127,'CVaR node count');tol=rat(tol);need(tol>=0,'tolerance')
    serial=0;heap=[];best=None;bestU=None;mix_prior=None;mixD=Q(0)
    def solve(box,node,parent,depth):
        nonlocal serial,best,bestU,mix_prior,mixD
        c=propose_matrix(g.matrix(box));w=c['learner_weights'];U,_,_,p,_=g.evaluate(w)
        if bestU is None or U<bestU:bestU,best=U,w
        if p is not None:
            d=g.mixture_lower(p)
            if mix_prior is None or d>mixD:mixD,mix_prior=d,p
        node.update(rows=c['rows'],adversary_weights=c['adversary_weights']);D=max(parent,g.lower(box,c['rows'],c['adversary_weights']));serial+=1;heapq.heappush(heap,(D,serial,box,depth,node))
    # Additional lower witnesses from linear regret / tail games. Their
    # prior is independently checked against every pure learner plan.
    if aggregation=='mixture':
        matrices=[g.g.matrix(Q(0),'mean')]
        pts=g.points
        for i in sorted({0,len(pts)//2,max(0,len(pts)-2)}):matrices.append(g.g.matrix(pts[i],'tail'))
        for M in matrices:
            c=propose_matrix(M);p=[Q(0)]*g.N
            for j,v in zip(c['rows'],c['adversary_weights']):p[j]=v
            d=g.mixture_lower(p)
            if mix_prior is None or d>mixD:mixD,mix_prior=d,p
    root={};solve(g.root(),root,Q(0),0)
    while heap and serial+2<=max_nodes:
        D,_,box,depth,node=heapq.heappop(heap)
        if max(D,mixD)>=bestU-tol:break
        if depth>=64 or all(l==h for l,h in box):continue
        j,x,y=g.split(box);node.update(axis=j,children=[{},{}]);solve(x,node['children'][0],D,depth+1);solve(y,node['children'][1],D,depth+1)
    c=dict(learner_weights=best,partition=root)
    if mix_prior is not None:c['mixture_prior']=mix_prior
    job=dict(kind='endogenous_cvar',model=s,alpha=g.a,aggregation=aggregation,certificate=c);job['summary']=g.certificate(c);return job
