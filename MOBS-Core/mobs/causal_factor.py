"""Causal factor optimization. All numerical proposals are replayed rationally."""
from fractions import Fraction as Q
from itertools import product,combinations
from .protocol import need
from .causal_factor_contract import (Model,Problem,split,meanpoint,summary,profile_summary,relaxation_lp,verify,dist_to)
from .structural_multiworld import propose_lp
from .structural_multiworld_contract import lpcheck
from .endogenous_tail import propose_matrix

def event_score(event,weight=1):return dict(terms=[dict(event=event,weight=weight)])

def response_node(name,size,parents,parent_sizes,source_name,law=None):
    """Enumerate all deterministic response maps for a finite stochastic node.
    One root selects a whole table, not independent draws in different worlds.
    """
    from math import prod
    need(type(size)is int and 1<=size<=8 and len(parents)==len(parent_sizes) and all(type(d)is int and 1<=d<=8 for d in parent_sizes),'response dimensions');n=prod(parent_sizes);need(n<=4096 and size**n<=8,'response source limit');T=list(product(range(size),repeat=n));d=len(T);s=dict(name=source_name,size=d,law=law);node=dict(name=name,size=size,parents=list(parents)+[source_name],table=[t[i] for i in range(n) for t in T]);return s,node

def _raw(graph,worlds,constraints):return dict(graph=graph,worlds=worlds,constraints=[] if constraints is None else constraints)

def _search(raw,kind,depth,witnesses):
    need(type(depth)is int and 0<=depth<=11,'subdivision depth 0..11');P=Problem(raw,kind);M=P.model;need(witnesses is None or isinstance(witnesses,list) and len(witnesses)<=256,'witness limit');best=[None,None];vals=[None,None];splits=[];found={};outer=set()
    def sample(p):
        m,v,_=P.values(p)
        if kind=='game':
            if P.feasible(p) and len(found)<256:found[p]=v
        elif kind=='audit' or (v is not None and P.feasible(p)):
            for i in (0,1):
                if vals[i] is None or (v<vals[i] if i==0 else v>vals[i]):best[i]=p;vals[i]=v
    for p in witnesses or []:sample(M.point(p))
    stack=[('',M.root)]
    while stack:
        key,cell=stack.pop();vs=list(product(*cell));center=tuple(meanpoint(V) for V in cell)
        for p in vs:sample(p)
        sample(center)
        if kind=='game':
            # Feasibility screening uses only moment ranges, via a zero-weight score.
            r=P.cell(cell,[Q(0)]*len(P.scores))
        else:r=P.cell(cell)
        if r is None:continue
        done=kind=='audit' and vals[0] is not None and r[0]>=vals[0] or kind=='bounds' and vals[0] is not None and r[0]>=vals[0] and r[1]<=vals[1]
        ch=split(cell) if len(key)<depth and not done else None
        if ch is not None:
            splits.append(key);stack.extend([(key+'1',ch[1]),(key+'0',ch[0])]);continue
        if kind=='game':outer.update(P.values(p)[1] for p in vs)
    if kind=='game':
        need(found and outer,'game requires a rational feasible witness');pts=list(found);rows=list(found.values());a=propose_matrix(rows);prior=[Q(0)]*len(pts)
        for i,x in zip(a['rows'],a['adversary_weights']):prior[i]=x
        b=propose_matrix(sorted(outer));w=b['learner_weights'];return dict(splits=splits,points=pts,prior=prior,weights=w)
    pts=[] if best[0] is None else [best[0]] if kind=='audit' or best[0]==best[1] else best
    return dict(splits=splits,points=pts)

def causal_factor_audit(graph,worlds,constraints,depth=6,witnesses=None):
    raw=_raw(graph,worlds,constraints);j=dict(kind='causal_factor_audit',model=raw,**_search(raw,'audit',depth,witnesses));j['summary']=summary(j);return j

def causal_factor_bounds(graph,worlds,objective,constraints=None,depth=6,witnesses=None):
    raw=_raw(graph,worlds,constraints)|dict(objective=objective);j=dict(kind='causal_factor_bounds',model=raw,**_search(raw,'bounds',depth,witnesses));j['summary']=summary(j);return j

def causal_factor_evaluate(graph,worlds,objective,point,constraints=None):
    j=dict(kind='causal_factor_evaluate',model=_raw(graph,worlds,constraints)|dict(objective=objective),point=point);j['summary']=summary(j);return j

def causal_factor_profile(graph,worlds,constraints,depth=6,witnesses=None):
    raw=_raw(graph,worlds,constraints);n=len(constraints);need(1<=n<=6,'profile size');j=dict(kind='causal_factor_profile',model=raw,checks=[causal_factor_audit(graph,worlds,[constraints[i] for i in J],depth,witnesses) for k in range(1,n+1) for J in combinations(range(n),k)]);j['summary']=profile_summary(j);return j

def causal_factor_relaxation(graph,worlds,constraints):
    raw=_raw(graph,worlds,constraints);P=relaxation_lp(raw);c=propose_lp(P);l,u=lpcheck(P,c);l=max(Q(0),l);return dict(kind='causal_factor_relaxation',model=raw,certificate=c,summary=dict(bounds=[l,u],status='compatible' if u==0 else 'incompatible' if l>0 else 'undetermined',certificates=1,exact=int(l==u)))

def causal_factor_game(graph,worlds,scores,constraints=None,depth=4,witnesses=None):
    raw=_raw(graph,worlds,constraints)|dict(scores=scores);j=dict(kind='causal_factor_game',model=raw,**_search(raw,'game',depth,witnesses));j['summary']=summary(j);return j


def causal_factor_separation(graph,worlds,left,right,given=None):
    from .causal_factor_contract import separation_summary
    raw=dict(graph=graph,worlds=worlds,left=left,right=right,given=[] if given is None else given);return dict(kind='causal_factor_separation',model=raw,summary=separation_summary(raw))

def independence_constraints(graph,worlds,left,right,given=None):
    """All finite event cells for X ⟂ Y | Z, including zero-mass strata.
    References are [world,node]; latent roots shared across worlds.
    """
    M=Model(graph,worlds);given=[] if given is None else given;groups=[left,right,given];refs=[(w,n) for g in groups for w,n in g];need(all(w in worlds and n in M.dom for w,n in refs),'CI reference');keys=[('',n) if n in M.sources else (w,n) for w,n in refs];need(len(set(keys))==len(keys) and left and right,'CI sets disjoint');need(__import__('math').prod(M.dom[n] for w,n in refs)<=32,'CI cell limit')
    def events(g):
        for vals in product(*(range(M.dom[n]) for w,n in g)):
            e={}
            for (w,n),v in zip(g,vals):e.setdefault(w,{})[n]=v
            yield e
    return [dict(independence=dict(left=l,right=r,given=c),target=0) for l,r,c in product(*(list(events(g)) for g in groups))]


def causal_factor_linear(graph,worlds,score,constraints=None):
    from .causal_factor_contract import linear_lp,linear_summary
    raw=_raw(graph,worlds,constraints)|dict(score=score);P,_=linear_lp(raw);c,A,b,B,d=P;j=dict(kind='causal_factor_linear',model=raw,minimum=propose_lp(P),maximum=propose_lp(([-x for x in c],A,b,B,d)));j['summary']=linear_summary(j);return j
