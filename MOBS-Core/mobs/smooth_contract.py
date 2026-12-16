"""Bounded continuous vector actions; rational convex C1 losses and rounding bounds."""
from fractions import Fraction as Q
from itertools import product
from math import prod
from .adaptive_contract import rat
from .protocol import need
from .conditional_contract import prepare,master,admissible
from .nonrectangular_contract import prepare_segment,mix
from .divergence_contract import prepare_divergence,witness,KINDS
from .verify_expected import dot,move

MAX_GRID=1024
MAX_TERMS=32
MAX_EXTRA=128
MAX_WORK=2000000


def term_value(t,z):
    k=t['kind'];p=t['power'];d=t['delta']
    if k=='power':return z**p,p*z**(p-1)
    if k=='positive_power':
        z=max(Q(0),z);return z**p,p*z**(p-1)
    if abs(z)<=d:return z*z/2,z
    return d*abs(z)-d*d/2,d if z>0 else -d


def loss_grad(spec,x,a):
    r=len(a);v=Q(0);grad=[Q(0)]*r
    for t in spec['terms'][x]:
        z=dot(t['direction'],[u-b for u,b in zip(a,spec['g'][x])])+t['offset']
        if t['kind']=='bregman_power':
            p=t['power'];b=dot(t['direction'],spec['g'][x])+t['offset'];z=dot(t['direction'],a)+t['offset'];f=z**p-b**p-p*b**(p-1)*(z-b);df=p*(z**(p-1)-b**(p-1))
        else:f,df=term_value(t,z)
        w=t['weight']/spec['s'][x];v+=w*f
        for j,u in enumerate(t['direction']):grad[j]+=w*df*u
    return v,grad


def curvature(spec):
    """Uniform per-coordinate derivative Lipschitz bounds (also valid across Huber knots)."""
    out=[]
    for x,terms in enumerate(spec['terms']):
        L=[Q(0)]*len(spec['box'])
        for t in terms:
            a=t['direction'];lo=hi=t['offset']-(Q(0) if t['kind']=='bregman_power' else dot(a,spec['g'][x]))
            for u,(l,h) in zip(a,spec['box']):lo+=min(u*l,u*h);hi+=max(u*l,u*h)
            p=t['power'];K=Q(1) if t['kind']=='huber' else p*(p-1)*(max(abs(lo),abs(hi)) if t['kind'] in ('power','bregman_power') else max(Q(0),hi))**(p-2)
            for j,u in enumerate(a):L[j]+=t['weight']*K*u*u/spec['s'][x]
        out.append(L)
    return out


def prepare_smooth(trees,g,s=None,*,box,terms=None,resolution=4,initial=None,path_budget=None,expected_budget=None,gamma=0,ambiguity='fixed',radius=None,metrics=None,splits=32,oracle_tol='1/1000000',rounds=8,profile=True,threshold=0,tol=0,refinement_rounds=1,multi=None):
    need(type(refinement_rounds)is int and 1<=refinement_rounds<=8,'smooth refinement round limit')
    need(isinstance(g,list) and bool(g) and isinstance(g[0],list),'vector targets');g=[list(map(rat,z)) for z in g];n=len(g);r=len(g[0]);need(1<=r<=4 and all(len(z)==r for z in g),'smooth action dimension limit')
    need(isinstance(box,list) and len(box)==r and all(len(b)==2 for b in box),'box dimensions');box=[list(map(rat,b)) for b in box];need(all(l<h for l,h in box),'strict box bounds')
    if type(resolution)is int:resolution=[resolution]*r
    need(isinstance(resolution,list) and len(resolution)==r and all(type(k)is int and 1<=k<=128 for k in resolution),'grid resolution');need(prod(k+1 for k in resolution)<=MAX_GRID,'smooth grid limit')
    if terms is None:terms=[[dict(direction=[int(j==k) for j in range(r)]) for k in range(r)] for x in g]
    need(isinstance(terms,list) and len(terms)==n,'loss rows');T=[]
    for row in terms:
        need(isinstance(row,list) and 0<len(row)<=MAX_TERMS,'loss term count');z=[]
        for t in row:
            need(isinstance(t,dict) and set(t)<={'kind','direction','weight','power','offset','delta'},'loss term fields');kind=t.get('kind','power');p=t.get('power',2);d=rat(t.get('delta',1));a=list(map(rat,t['direction']));w=rat(t.get('weight',1));b=rat(t.get('offset',0))
            need(kind in ('power','positive_power','huber','bregman_power') and type(p)is int and 2<=p<=8 and (kind not in ('power','bregman_power') or p%2==0) and (kind!='huber' or p==2) and len(a)==r and w>=0 and d>0,'convex smooth loss term')
            z.append(dict(kind=kind,direction=a,weight=w,power=p,offset=b,delta=d))
        T.append(z)
    kw=dict(initial=initial,path_budget=path_budget,expected_budget=expected_budget,gamma=gamma,facets=[[[[0]*r,0]] for _ in g],rounds=rounds,profile=profile,threshold=threshold,tol=tol)
    need(ambiguity in ('fixed','rectangular','tv','segment','multidimensional')+KINDS,'smooth ambiguity');need(ambiguity in KINDS or metrics is None,'metric only for divergence')
    need(ambiguity=='multidimensional' or multi is None,'multi only for multidimensional ambiguity')
    if ambiguity=='multidimensional':
        from .multidimensional_contract import prepare_multi
        need(radius is None and isinstance(multi,dict) and set(multi)<={'degrees','parameter_weights','probability_proofs','constraints','seeds'},'multidimensional parameters');base,ts,_=prepare_multi(trees,g,s,splits=splits,oracle_tol=oracle_tol,**multi,**kw)
    elif ambiguity=='segment':
        need(radius is None,'segment has no radius');base,ts,_=prepare_segment(trees,g,s,splits=splits,oracle_tol=oracle_tol,**kw)
    elif ambiguity in KINDS:base,ts,_=prepare_divergence(trees,g,s,ambiguity=ambiguity,radius=radius,metrics=metrics,**kw)
    else:base,ts,_=prepare(trees,g,s,ambiguity=ambiguity,radius=radius,**kw)
    # Normalize unused segment settings too, so serialized inputs are unambiguous.
    need(type(splits)is int and 0<=splits<=(1024 if ambiguity=='multidimensional' else 256) and rat(oracle_tol)>=0,'segment settings')
    spec={k:base[k] for k in ('trees','g','s','initial','path_budget','expected_budget','gamma','rounds','profile','threshold','tol')}
    spec.update(box=box,terms=T,resolution=resolution,ambiguity=ambiguity,radius=base.get('radius'),metrics=base.get('metrics') if ambiguity in KINDS else None,splits=splits,oracle_tol=rat(oracle_tol),refinement_rounds=refinement_rounds)
    if ambiguity=='multidimensional':spec['multi']={k:base[k] for k in ('degrees','parameter_weights','probability_proofs','constraints','seeds')}
    grid=list(product(*[[l+(h-l)*Q(i,k) for i in range(k+1)] for (l,h),k in zip(box,resolution)]));base['loss_table']=[[loss_grad(spec,x,a)[0] for x in range(n)] for a in grid]
    from .dynamic_contract import structure
    need(ts[0] is None or n*len(grid)*len(structure(ts[0]))<=MAX_WORK,'smooth grid/tree work limit')
    L=curvature(spec);errors=[sum(v*((h-l)/k)**2/8 for v,(l,h),k in zip(row,box,resolution)) for row in L]
    return spec,base,ts,grid,L,errors


def models_for(spec,base,ts,c):
    k=spec['ambiguity']
    if k=='multidimensional':
        from .multidimensional_contract import mix as multi_mix
        return [multi_mix(base,ts,t) for t in c['parameters']]
    if k=='segment':return [mix(ts,t) for t in c['parameters']]
    if k in KINDS:return [ts[0]]+[witness(base,ts,p) for p in c['witnesses']]
    return [admissible(base,ts,w) for w in c['witnesses']]


def weighted(spec,w,a):
    n=len(spec['g']);v=Q(0);grad=[Q(0)]*len(a)
    for x in range(n):
        z=sum(w[x::n]);f,d=loss_grad(spec,x,a);v+=z*f
        for j,y in enumerate(d):grad[j]+=z*y
    return v,grad


def tangent(spec,w,a):
    need(isinstance(a,(list,tuple)) and len(a)==len(spec['box']),'anchor shape');a=list(map(rat,a));need(all(l<=z<=h for z,(l,h) in zip(a,spec['box'])),'anchor outside action box')
    f,d=weighted(spec,w,a)
    return max(Q(0),f+sum(min(v*(l-z),v*(h-z)) for v,z,(l,h) in zip(d,a,spec['box'])))


def continuous_dual(spec,base,ts,grid,J,c,anchors=None,proposer=None):
    """Reconstruct finite adversarial master prior; replace discrete stopping by a tangent lower bound."""
    W=models_for(spec,base,ts,c);model=master(base,W,grid,J);nodes,I,B,*_=model;cert=c['master'];lam=list(map(rat,cert['prior']));mu=list(map(rat,cert['multipliers']));N=len(I);n=len(I[0]);need(len(lam)==len(mu)==N,'smooth dual dimensions')
    w=[sum(lam[i]*I[i][k] for i in range(N)) for k in range(n)];v=[sum(mu[i]*I[i][k] for i in range(N)) for k in range(n)]
    if proposer is None:need(isinstance(anchors,list) and len(anchors)==len(nodes),'anchor coverage')
    out=[None]*len(nodes);m=len(grid)
    def rec(h,w,v):
        node=nodes[h];stop=not node[0][2];vals=[];k=m if stop else 0
        if stop:
            a=proposer(spec,w,grid) if proposer is not None else anchors[h];out[h]=a;vals.append(tangent(spec,w,a))
        elif proposer is None:need(anchors[h] is None,'anchor on non-stopping node')
        for risk,cost,ch in node[k:]:vals.append(dot(w,risk)+dot(v,cost)+sum(rec(j,move(w,M),move(v,M)) for M,j in ch))
        return min(vals)
    gross=rec(0,w,v);offset=dot(mu,B)
    return gross,offset,out


def barycentric_policy(spec,base,ts,grid,p):
    """Replace randomized terminal decoders by their conditional mean, preserving acquisition."""
    from .dynamic_contract import structure
    nodes=structure(ts[0]);m=len(grid);r=len(spec['box']);n=len(spec['g']);tables=[];pol=[];actions=[]
    need(len(p)==len(nodes),'barycentric policy coverage')
    for h,node in enumerate(nodes):
        z=list(map(rat,p[h]));k=m if node['stop'] else 0;need(len(z)==k+len(node['actions']) and min(z)>=0 and sum(z)==1,'barycentric simplex')
        if k:
            mass=sum(z[:k]);a=[sum(z[i]*grid[i][j] for i in range(k))/mass for j in range(r)] if mass else [l for l,h in spec['box']]
            tables.append([[loss_grad(spec,x,a)[0] for x in range(n)]]);pol.append([mass]+z[k:]);actions.append(a)
        else:tables.append([]);pol.append(z);actions.append(None)
    return base|{'node_loss_table':tables},[grid[0]],pol,actions


def mean_evaluate(spec,base,ts,grid,J,c,proofs=None,oracle=None):
    """The verifier derives the mean policy; only W1/KL row proofs are provided."""
    b,a,p,actions=barycentric_policy(spec,base,ts,grid,c['policy']);kind=spec['ambiguity']
    if kind in KINDS:
        from .divergence_contract import evaluate_policy
        need(oracle is not None or isinstance(proofs,list) and len(proofs)==2,'mean row proofs')
        R,rp=evaluate_policy(b,ts,a,p,J,'risk',proof=None if oracle else proofs[0],oracle=oracle);C,cp=evaluate_policy(b,ts,a,p,J,'cost',proof=None if oracle else proofs[1],oracle=oracle);proofs=[rp,cp]
    elif kind in ('segment','multidimensional'):
        if kind=='multidimensional':
            from .multidimensional_contract import assess
        else:
            from .nonrectangular_contract import assess
        need(proofs is None,'unexpected mean proofs');R,C=assess(b,ts,a,p,J);R=[x['upper'] for x in R];C=[x['upper'] for x in C]
    else:
        from .verify_conditional import robust_values
        need(proofs is None,'unexpected mean proofs');R,C,_=robust_values(b,ts,a,p,J)
    return R,C,actions,proofs


def enriched_menu(spec,base,ts,grid,extras):
    """All extra actions must be rational points of the original compact box."""
    from .dynamic_contract import structure
    need(isinstance(extras,list) and len(extras)<=MAX_EXTRA and len(grid)+len(extras)<=MAX_GRID,'enrichment limit')
    a=[];seen=set(grid)
    for x in extras:
        need(isinstance(x,(list,tuple)) and len(x)==len(spec['box']),'extra decoder dimension');x=tuple(map(rat,x));need(all(l<=v<=h for v,(l,h) in zip(x,spec['box'])) and x not in seen,'extra decoder duplicate or outside box');seen.add(x);a.append(x)
    need(ts[0] is None or len(spec['g'])*(len(grid)+len(a))*len(structure(ts[0]))<=MAX_WORK,'enriched grid work limit')
    return base|{'loss_table':base['loss_table']+[[loss_grad(spec,x,u)[0] for x in range(len(spec['g']))] for u in a]},grid+a


def effective_dimension(spec):
    # Each terminal coordinate can be minimized independently on a box.
    return 1 if all(sum(bool(u) for u in t['direction'])<=1 for row in spec['terms'] for t in row) else len(spec['box'])
