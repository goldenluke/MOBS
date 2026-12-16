"""Synthetic non-affine Markov kernels, exact and deliberately limited controls."""
from .polynomial_average import polynomial_average,polynomial_average_fixed,polynomial_dynamic_average
from .exact_real_contract import var,const,plus,times,scale,ser,atom,conj,disj
from .dynamic_causal_benchmark import graph,iid,node,S,ev,W,two_sources,feedback,binary,prob,confounded
from fractions import Fraction as Q

def box(d,strict=False):return conj(*(atom(p,'gt' if strict else 'ge') for i in range(d) for p in (var(d,i),plus(const(d,1),var(d,i),-1))))
def two_state(d,a,b,domain=None,initial=None,rewards=None):
    one=const(d,1);return dict(dimension=d,domain=box(d) if domain is None else domain,transitions=[[ser(plus(one,a,-1)),ser(a)],[ser(b),ser(plus(one,b,-1))]],initial=[1,0] if initial is None else initial,rewards=[[0],[1]] if rewards is None else rewards)
def nonattainment():
    x=var(1,0);return two_state(1,times(x,x),x,initial=[0,1])
def directional(open_domain=False):
    x,y=var(2,0),var(2,1);return two_state(2,times(x,x),times(y,y),domain=box(2,open_domain))
def irrational():
    x=var(1,0);return two_state(1,x,plus(times(x,x),const(1,'1/8')),domain=conj(atom(x,'ge'),atom(plus(const(1,'3/4'),x,-1),'ge')))
def persistent():
    x=var(1,0);p=times(x,plus(const(1,1),x,-1));return dict(dimension=1,domain=box(1),transitions=[[1,0],[0,1]],initial=[ser(plus(const(1,1),p,-1)),ser(p)],rewards=[[0],[1]])
def shared():
    G=graph([iid('U','p'),iid('V','p')],[node('X',[['U',0]],[0,1]),node('Y',[['V',0]],[0,1])],{'p':2});return dict(graph=G,worlds=W,scores=[S((1,ev(0,'X',0)+ev(0,'Y',1)))])
def case(k='polynomial_average',**kw):return dict(kind=k,**kw)
def cases():
    x=var(1,0);p=times(x,x);y=var(2,1);xx=var(2,0);zero={'op':'false'};true={'op':'true'};A=two_state(1,p,p);B=nonattainment();C=directional();F=irrational();D=persistent();G,V=two_sources(True);H,HW=feedback(True);K,KW=binary('alternating',True)
    J=graph([iid('U','p'),iid('V','q')],[node('X',[['U',0]],[0,1]),node('Y',[['V',0]],[0,1])],{'p':2,'q':2});CG,CW=confounded();one=const(2,1);biv=scale(plus(times(xx,plus(one,xx,-1)),times(y,plus(one,y,-1))),Q(1,2))
    return {
      'quadratic-parity':case(**A),
      'nonattainment':case(**B),
      'nonattainment-fixed':case('polynomial_average_fixed',**B,point=['1/4']),
      'nonattainment-zero':case('polynomial_average_fixed',**B,point=[0]),
      'directional':case(**C),
      'directional-open':case(**directional(True)),
      'irrational-interior':case(**F),
      'irrational-fixed':case('polynomial_average_fixed',**F,point=['1/2']),
      'persistent-mean':case(**D,criterion='limit'),
      'persistent-cvar':case(**D,criterion='limit_cvar',alpha='1/2'),
      'persistent-tail':case(**D,criterion='limit_tail',threshold='1/2'),
      'persistent-excess':case(**D,criterion='limit_excess',threshold='1/2'),
      'persistent-alpha-one':case(**D,criterion='limit_cvar',alpha=1),
      'strict-tail-atom':case(**(D|{'rewards':[[0],['1/2']]}),criterion='limit_tail',threshold='1/2'),
      'multiclass-changing-order':case(**(D|{'initial':['1/2','1/2'],'rewards':[[ser(x)],[ser(plus(const(1,1),x,-1))]]}),criterion='limit_cvar',alpha='1/2'),
      'signed-limit':case(**(D|{'rewards':[[0,1],[1,0]]}),criterion='limit',objective='difference'),
      'stage-spread':case(dimension=1,domain=box(1),transitions=[[0,1],[1,0]],initial=[1,0],rewards=[[0,1],[1,0]],objective='spread'),
      'limit-spread':case(dimension=1,domain=box(1),transitions=[[0,1],[1,0]],initial=[1,0],rewards=[[0,1],[1,0]],objective='spread',criterion='limit'),
      'transient-absorption':case(dimension=1,domain=box(1),transitions=[[0,ser(p),ser(plus(const(1,1),p,-1))],[0,1,0],[0,0,1]],initial=[1,0,0],rewards=[[7],[1],[0]],criterion='limit_cvar',alpha='1/2'),
      'lower-dimensional-domain':case(dimension=2,domain=conj(box(2),atom(plus(xx,y,-1))),transitions=[[ser(plus(const(2,1),xx,-1)),ser(y)],[1,0]],initial=[1,0],rewards=[[0],[1]]),
      'disconnected-domain':case(**(A|{'domain':disj(atom(x),atom(plus(x,const(1,-1))))})),
      'invalid-kernel':case(**(A|{'domain':true})),
      'invalid-initial':case(**(A|{'initial':[1,1]})),
      'empty-domain':case(**(A|{'domain':zero})),
      'unbounded-reward':case(dimension=1,domain=atom(x,'gt'),transitions=[[1]],initial=[1],rewards=[[ser(p)]]),
      'budget':case(**F,limits={'max_cells':1}),
      'stratum-budget':case(**C,max_strata=1),
      'shared-dynamic':case('polynomial_dynamic_average',**shared()),
      'dynamic-multiblock':case('polynomial_dynamic_average',graph=G,worlds=V,scores=[S((1,ev(0,'X',1)+ev(0,'Y',1)))],criterion='limit_cvar',alpha='1/2'),
      'dynamic-parity':case('polynomial_dynamic_average',graph=H,worlds=HW,scores=[prob(0,'X')]),
      'dynamic-alternating':case('polynomial_dynamic_average',graph=K,worlds=KW,scores=[prob(0,'X')],criterion='limit_cvar'),
      'bivariate-interior-budget':case(**two_state(2,biv,plus(one,biv,-1)),limits={'max_projection':20}),
      'dynamic-independent':case('polynomial_dynamic_average',graph=J,worlds=W,scores=[S((1,ev(0,'X',1)+ev(0,'Y',1)))]),
      'dynamic-multiworld':case('polynomial_dynamic_average',graph=CG,worlds=CW,scores=[prob(0,'Y'),prob(0,'Y',w='do0')],objective='spread',criterion='limit_cvar'),
      'regret-limit':case(**(D|{'rewards':[[1,0],[0,1]]}),objective='max_regret',criterion='limit'),
      'dynamic-constrained':case('polynomial_dynamic_average',**shared(),parameter_domain=atom(plus(x,const(1,'-1/4')))),
    }
def jobs():
    funcs={f.__name__:f for f in (polynomial_average,polynomial_average_fixed,polynomial_dynamic_average)}
    return {'polynomial-average/'+name:funcs[c['kind']](**{k:v for k,v in c.items() if k!='kind'}) for name,c in cases().items()}
