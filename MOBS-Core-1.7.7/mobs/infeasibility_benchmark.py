"""Independent refutation controls and supplied rational Gram proof."""
from .infeasibility import *
from .exact_real_benchmark import box, collective, audit_problem, qr
from .dynamic_causal_benchmark import binary, prob
from .exact_real_contract import disj

def gram_case():
    x,y=var(2,0),var(2,1);p=plus(times(plus(x,y),plus(x,y)),const(2,1))
    return dict(dimension=2,formula=atom(p),certificate=dict(method='identity',branches=[dict(sos=[],ideal=[dict(index=0,multiplier=ser(const(2,-1)))],gram=[dict(factors=[],gram=dict(basis=[ser(x),ser(y)],matrix=[[1,1],[1,1]]))])]))

def cases():
    x=var(1,0);y,z=var(2,0),var(2,1);a,b,c=[var(3,i) for i in range(3)];D,o=audit_problem();G,W=binary(unknown=True)
    def case(d,f,**kw):return dict(kind='infeasibility_certificate',dimension=d,formula=f,**kw)
    return {
      'farkas':case(1,conj(atom(x,'ge'),atom(plus(scale(x,-1),const(1,-1)),'ge')),method='identity'),
      'equality-farkas':case(2,conj(atom(plus(y,z)),atom(plus(y,const(2,-1)),'ge'),atom(z,'ge')),method='identity'),
      'strict':case(1,conj(atom(x,'gt'),atom(x,'le')),method='identity'),
      'strict-negative':case(1,conj(atom(x,'lt'),atom(x,'ge')),method='identity'),
      'disequality':case(1,conj(atom(x),atom(x,'ne')),method='identity'),
      'real-not-complex':case(1,atom(plus(times(x,x),const(1,1))),method='identity'),
      'ideal-contradiction':case(2,conj(atom(times(y,z)),atom(plus(times(y,z),const(2,-1)))),method='identity'),
      'preordering':case(2,conj(atom(y,'ge'),atom(z,'ge'),atom(plus(times(y,z),const(2,1)))),method='identity'),
      'gram':dict(kind='infeasibility_certificate',**gram_case()),
      'disjunction':case(1,disj(conj(atom(x,'gt'),atom(x,'le')),atom(plus(times(x,x),const(1,1)))),method='identity'),
      'false':case(1,{'op':'false'},method='identity'),
      'constant-negative':case(1,atom(const(1,-3),'ge'),method='identity'),
      'universal-square':case(1,atom(times(x,x),'ge'),quantifiers=[qr('forall',0)],method='identity'),
      'universal-implication':case(1,dict(op='implies',args=[atom(x,'ge'),atom(plus(x,const(1,1)),'gt')]),quantifiers=[qr('forall',0)],method='identity'),
      'rational-feasible':case(1,atom(plus(x,const(1,-1)))),
      'universal-counterexample':case(1,atom(x,'ge'),quantifiers=[qr('forall',0)]),
      'irrational-feasible':case(1,atom(plus(times(x,x),const(1,-2))),max_degree=2),
      'alternating-false':case(2,atom(plus(times(z,z),y,-1)),quantifiers=[qr('forall',0),qr('exists',1)],method='cad'),
      'alternating-true':case(2,atom(plus(z,y,-1)),quantifiers=[qr('forall',0),qr('exists',1)],method='cad'),
      'budget':case(1,atom(plus(times(x,x),const(1,1))),method='identity',max_degree=0),
      'partial-disjunction':case(1,disj(atom(plus(times(x,x),const(1,1))),atom(plus(times(x,x),const(1,-2)))),method='identity',max_degree=2),
      'collective':dict(kind='infeasibility_profile',dimension=2,domain=box(2),constraints=collective()),
      'collective-lower-bound':dict(kind='infeasibility_bound',dimension=3,domain=D,objective=o,bound='1/8',method='identity',max_degree=4),
      'strict-bound':dict(kind='infeasibility_bound',dimension=1,domain=atom(plus(x,const(1,-1)),'gt'),objective=ser(x),bound=1,strict=True,method='identity'),
      'upper-bound':dict(kind='infeasibility_bound',dimension=1,domain=atom(plus(const(1,1),x,-1),'ge'),objective=ser(x),bound=1,sense='max',method='identity'),
      'invalid-bound':dict(kind='infeasibility_bound',dimension=1,domain=atom(x,'ge'),objective=ser(x),bound=1),
      'rational-search':case(1,atom(plus(times(x,x),const(1,1))),method='identity',search='rational'),
      'irrational-bound':dict(kind='infeasibility_bound',dimension=1,domain=conj(atom(x,'ge'),atom(plus(times(x,x),const(1,-2)),'ge')),objective=ser(x),bound=dict(polynomial=[-2,0,1],root=2),method='cad'),
      'dynamic-infeasible':dict(kind='infeasibility_dynamic',graph=G,worlds=W,horizon=1,constraints=[dict(score=prob(0,'X'),target=2)],method='identity'),
    }

def jobs():
    from . import infeasibility as M
    return {'infeasibility/'+name:getattr(M,c['kind'])(**{k:v for k,v in c.items() if k!='kind'}) for name,c in cases().items()}
