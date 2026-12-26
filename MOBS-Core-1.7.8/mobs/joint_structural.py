"""Joint synthesis proposers. SciPy proposes LPs; rational contract checks them."""
from fractions import Fraction as Q
from itertools import product,combinations
from .protocol import need
from .structural_multiworld import propose_lp
from .endogenous_tail import propose_matrix
from .joint_structural_contract import Game,summary,profile_summary,dot,split,meanpoint,Z,ONE

def lp_cert(g,iterations):
    A,b,G=g.A,g.b,g.G;n=len(g.words);mins=[propose_lp((r,A,b,[],[])) for r in G];maxs=[propose_lp(([-x for x in r],A,b,[],[])) for r in G];laws=[mins[0]['x']];best=None
    for _ in range(iterations):
        M=[[dot(p,r) for r in G] for p in laws];a=propose_matrix(M);w=a['learner_weights'];p=[sum((q*laws[i][j] for i,q in zip(a['rows'],a['adversary_weights'])),Z) for j in range(n)];c=[-sum(wi*r[j] for wi,r in zip(w,G)) for j in range(n)];upper=propose_lp((c,A,b,[],[]));from .joint_structural_contract import lp_summary
        cert=dict(weights=w,prior=p,upper=upper,minimum=mins,maximum=maxs);r=lp_summary(g,cert);l,u=r['bounds'];gap=u-l
        if best is None or gap<best[0]:best=(gap,cert)
        if gap==0 or upper['x'] in laws:break
        laws.append(upper['x'])
    return best[1]

def iid_cert(g,depth):
    paths=[];stack=[('',g.root)];samples=set()
    while stack:
        k,c=stack.pop();ch=split(c) if len(k)<depth else None
        if ch is None:
            samples.add(tuple(meanpoint(V) for V in c));samples.update(product(*c));need(len(samples)<=4096,'cover samples cap')
        else:paths.append(k);stack.extend([(k+'0',ch[0]),(k+'1',ch[1])])
    samples=sorted(samples);M=[g.values(p) for p in samples];a=propose_matrix(M);prior=[Z]*len(samples)
    for i,w in zip(a['rows'],a['adversary_weights']):prior[i]=w
    return dict(splits=paths,samples=samples,weights=a['learner_weights'],prior=prior)

def _solve(kind,raw,depth,iterations):
    need(type(depth)is int and 0<=depth<=10 and type(iterations)is int and 1<=iterations<=128,'solver resources');g=Game(raw);c=iid_cert(g,depth) if g.mode in ('iid','factored_iid') else lp_cert(g,iterations);j=dict(kind=kind,model=raw,certificate=c);j['summary']=summary(j);return j

def joint_structural(marginals,worlds,initial,horizon,mode='marginal',objective='spread',threshold=0,criterion='average_stage',discount='1/2',constraints=None,events=None,groups=None,open_loop=False,cost_table=None,depth=4,iterations=32):
    raw=dict(marginals=marginals,worlds=worlds,initial=initial,horizon=horizon,mode=mode,objective=objective,threshold=threshold,criterion=criterion,discount=discount,constraints=[] if constraints is None else constraints,events=[] if events is None else events,groups=groups,open_loop=open_loop,cost_table=cost_table);return _solve('joint_structural',raw,depth,iterations)

def joint_structural_discounted(marginals,worlds,initial,horizon,**kwargs):
    need('criterion' not in kwargs and not kwargs.get('open_loop',False),'discounted uses unrestricted local histories');j=joint_structural(marginals,worlds,initial,horizon,criterion='discounted_stage',**kwargs);j['kind']='joint_structural_discounted';j['summary']=summary(j);return j

def joint_structural_reset_average(marginals,worlds,initial,horizon,**kwargs):
    need('criterion' not in kwargs and not kwargs.get('open_loop',False),'reset uses unrestricted local histories');j=joint_structural(marginals,worlds,initial,horizon,criterion='average_stage',**kwargs);j['kind']='joint_structural_reset_average';j['summary']=summary(j);return j

def joint_structural_profile(marginals,worlds,initial,horizon,constraints,**kwargs):
    need(1<=len(constraints)<=5,'profile constraints');base=joint_structural(marginals,worlds,initial,horizon,constraints=constraints,**kwargs);raw=base['model'];subs={}
    for k in range(1,len(constraints)+1):
        for J in combinations(range(len(constraints)),k):subs[','.join(map(str,J))]=base if k==len(constraints) else joint_structural(**(raw|{'constraints':[constraints[i] for i in J]}),depth=kwargs.get('depth',4),iterations=kwargs.get('iterations',32))
    j=dict(kind='joint_structural_profile',model=raw,subproblems=subs);j['summary']=profile_summary(j);return j


def joint_structural_reset_discounted(marginals,worlds,initial,horizon,**kwargs):
    need('criterion' not in kwargs and not kwargs.get('open_loop',False),'reset uses unrestricted local histories');j=joint_structural(marginals,worlds,initial,horizon,criterion='discounted_stage',**kwargs);j['kind']='joint_structural_reset_discounted';j['summary']=summary(j);return j

def joint_structural_average_bounds(marginals,worlds,initial,horizon,mode='marginal',objective='spread',threshold=0,constraints=None,cost_table=None,iterations=32):
    from copy import copy
    from .joint_structural_contract import block_summary
    need(type(iterations)is int and 1<=iterations<=128,'iterations');raw=dict(marginals=marginals,worlds=worlds,initial=initial,horizon=horizon,mode=mode,objective=objective,threshold=threshold,criterion='average_stage',discount='1/2',constraints=[] if constraints is None else constraints,events=[],groups=None,open_loop=False,cost_table=cost_table);g=Game(raw);need(mode in ('marginal','conditional'),'block mode');S,L,U=g.block_matrices();a=copy(g);a.G=L;b=copy(g);b.G=U;j=dict(kind='joint_structural_average_bounds',model=raw,lower=lp_cert(a,iterations),upper=lp_cert(b,iterations));j['summary']=block_summary(j);return j
