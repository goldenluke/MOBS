"""Dynamic SCM synthesis and exact replayable certificates."""
from fractions import Fraction as Q
from itertools import product,combinations
from .protocol import need
from .dynamic_causal_contract import (Model,Problem,split,meanpoint,prefix_summary,fixed_summary,profile_summary,separation_summary,cover)
from .endogenous_tail import propose_matrix

def raw(graph,worlds,horizon,constraints=None):return dict(graph=graph,worlds=worlds,horizon=horizon,constraints=[] if constraints is None else constraints)

def search(R,kind,depth,witnesses):
    need(type(depth)is int and 0<=depth<=10,'depth 0..10');P=Problem(R,kind);M=P.M;need(witnesses is None or isinstance(witnesses,list) and len(witnesses)<=256,'witness cap');seen={};best=[None,None];vals=[None,None];splits=[];outer=[]
    def sample(p):
        if p in seen:return
        m,v,d,ok=P.val(p);seen[p]=(v,ok)
        if kind=='game' or not(kind=='audit' or ok) or v is None:return
        for i in (0,1):
            if vals[i] is None or (v<vals[i] if i==0 else v>vals[i]):best[i]=p;vals[i]=v
    for p in witnesses or []:sample(M.point(p))
    stack=[('',M.root)]
    while stack:
        k,c=stack.pop();need(len(seen)<=50000,'sample cap');sample(tuple(meanpoint(v) for v in c))
        for p in product(*c):sample(p)
        r=P.cell(c,[Q(0)]*len(P.scores) if kind=='game' else None)
        if r is None:continue
        done=kind=='audit' and vals[0] is not None and r[0]>=vals[0] or kind=='bounds' and vals[0] is not None and r[0]>=vals[0] and r[1]<=vals[1]
        ch=split(c) if len(k)<depth and not done else None
        if ch is not None:splits.append(k);stack.extend([(k+'1',ch[1]),(k+'0',ch[0])]);continue
        if kind=='game':
            L=P.bernstein(c)
            if L is not None:outer.extend(P.stats(l)[1] for l in L)
            else:outer.append(tuple(P.cell(c,[Q(i==j) for j in range(len(P.scores))])[1] for i in range(len(P.scores))))
    if kind=='game':
        pts=[p for p,(v,ok) in seen.items() if ok][:256];need(pts and outer,'game requires a feasible rational witness');inner=[seen[p][0] for p in pts];a=propose_matrix(inner);prior=[Q(0)]*len(pts)
        for i,x in zip(a['rows'],a['adversary_weights']):prior[i]=x
        w=propose_matrix(sorted(set(outer)))['learner_weights'];return dict(splits=splits,points=pts,prior=prior,weights=w)
    pts=[] if best[0] is None else [best[0]] if kind=='audit' or best[0]==best[1] else best
    return dict(splits=splits,points=pts)

def make(k,R,kind,depth,witnesses):
    j=dict(kind=k,model=R,**search(R,kind,depth,witnesses));j['summary']=prefix_summary(j);return j

def dynamic_causal_bounds(graph,worlds,horizon,objective,constraints=None,depth=4,witnesses=None):return make('dynamic_causal_bounds',raw(graph,worlds,horizon,constraints)|dict(objective=objective),'bounds',depth,witnesses)
def dynamic_causal_audit(graph,worlds,horizon,constraints,depth=4,witnesses=None):return make('dynamic_causal_audit',raw(graph,worlds,horizon,constraints),'audit',depth,witnesses)
def dynamic_causal_evaluate(graph,worlds,horizon,objective,point=None,constraints=None):
    M=Model(graph,worlds);j=dict(kind='dynamic_causal_evaluate',model=raw(graph,worlds,horizon,constraints)|dict(objective=objective),point=M.center() if point is None else point);j['summary']=prefix_summary(j);return j

def dynamic_causal_profile(graph,worlds,horizon,constraints,depth=4,witnesses=None):
    R=raw(graph,worlds,horizon,constraints);n=len(constraints);need(1<=n<=5,'profile size');j=dict(kind='dynamic_causal_profile',model=R,checks=[dynamic_causal_audit(graph,worlds,horizon,[constraints[i] for i in J],depth,witnesses) for k in range(1,n+1) for J in combinations(range(n),k)]);j['summary']=profile_summary(j);return j

def dynamic_causal_game(graph,worlds,horizon,scores,constraints=None,depth=4,witnesses=None):return make('dynamic_causal_game',raw(graph,worlds,horizon,constraints)|dict(scores=scores),'game',depth,witnesses)

def dynamic_causal_discounted(graph,worlds,horizon,score,discount='1/2',risk='mean',alpha='1/2',constraints=None,depth=4,witnesses=None):
    o=dict(kind=risk,score=score,stage=True,discount=discount,alpha=alpha);return make('dynamic_causal_discounted',raw(graph,worlds,horizon,constraints)|dict(objective=o),'bounds',depth,witnesses)

def dynamic_causal_fixed(graph,worlds,scores,point=None,criterion='stage',alpha='1/2',discount=None):
    M=Model(graph,worlds);j=dict(kind='dynamic_causal_fixed',model=dict(graph=graph,worlds=worlds,scores=scores,criterion=criterion,alpha=alpha,discount=discount),point=M.center() if point is None else point);j['summary']=fixed_summary(j);return j

def dynamic_causal_separation(graph,worlds,horizon,left,right,given=None):
    R=dict(graph=graph,worlds=worlds,horizon=horizon,left=left,right=right,given=[] if given is None else given);return dict(kind='dynamic_causal_separation',model=R,summary=separation_summary(R))

def dynamic_response_node(name,size,parents,parent_sizes,source_name,law=None,period=1,initial=0,persistent=False):
    """Independent latent response maps. Unknown law is a named parameter row."""
    from math import prod
    n=prod(parent_sizes);need(1<=size<=8 and 1<=n<=4096 and size**n<=64,'response map cap');T=list(product(range(size),repeat=n));d=len(T);row=[Q(1,d)]*d if law is None else law
    return (dict(name=source_name,size=d,initial=row,transitions=[[[int(i==j) for j in range(d)] if persistent else row for i in range(d)] for _ in range(period)]),dict(name=name,size=size,initial=initial,parents=list(parents)+[[source_name,0]],tables=[[t[i] for i in range(n) for t in T] for _ in range(period)]))

def independent_path_source(name,alphabet,horizon,law,initial=0):
    """All words, independent across sources; repeat chosen word each period.
    For the first H slices represents every law on one source's H-word.
    """
    need(type(alphabet)is int and 2<=alphabet<=8 and type(horizon)is int and 1<=horizon<=8 and alphabet**horizon<=64,'path source cap');W=list(product(range(alphabet),repeat=horizon));d=len(W);n=name+'_word';return dict(name=n,size=d,initial=law,transitions=[[[int(i==j) for j in range(d)] for i in range(d)] for _ in range(horizon)]),dict(name=name,size=alphabet,initial=initial,parents=[[n,0]],tables=[[w[t] for w in W] for t in range(horizon)])

def dynamic_causal_coupling(graph,worlds,horizon,score,point=None):
    from .dynamic_causal_contract import coupling_data,coupling_summary
    from .structural_multiworld import propose_lp
    M=Model(graph,worlds);p=M.center() if point is None else point;R=dict(graph=graph,worlds=worlds,horizon=horizon,score=score);P,v=coupling_data(R,p);c,A,b,B,d=P;j=dict(kind='dynamic_causal_coupling',model=R,point=p,minimum=propose_lp(P),maximum=propose_lp(([-x for x in c],A,b,B,d)));j['summary']=coupling_summary(j);return j

def dynamic_causal_global_average(graph,worlds,scores,objective='stage',criterion='average_stage',alpha='1/2',depth=4,resolution=8,cutoff=48,max_cells=64):
    from .dynamic_causal_contract import affine_chain_data,global_summary
    from .global_average import parametric_global_average
    R=dict(graph=graph,worlds=worlds,scores=scores,objective=objective,criterion=criterion,alpha=alpha);D,obj=affine_chain_data(R);j=dict(kind='dynamic_causal_global_average',model=R,inner=parametric_global_average(**D,objective=obj,criterion=criterion,alpha=alpha,depth=depth,resolution=resolution,cutoff=cutoff,max_cells=max_cells));j['summary']=global_summary(j);return j

def dynamic_independence_constraints(graph,worlds,horizon,left,right,given=None):
    """All cell identities for finite conditional independence of time-indexed variables."""
    from math import prod
    M=Model(graph,worlds);groups=[left,right,[] if given is None else given];refs=[tuple(x) for g in groups for x in g];need(left and right and all(len(x)==3 for x in refs),'CI references');keys=[]
    for t,w,n in refs:M.validate_event([[t,w,n,0]],horizon);keys.append((t,'' if n in M.latent else w,n))
    need(len(keys)==len(set(keys)) and prod(M.dom[n] for t,w,n in refs)<=32,'CI disjoint / cell cap')
    def cells(g):return [[list(x)+[v] for x,v in zip(g,vs)] for vs in product(*(range(M.dom[n]) for t,w,n in g))]
    return [dict(independence=dict(left=l,right=r,given=g),target=0) for l,r,g in product(*(cells(g) for g in groups))]
