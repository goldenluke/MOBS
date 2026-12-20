"""CAD controls, all abstract, including degree drops and nullification."""
from .cad import *
from .exact_real_contract import var,atom,plus,times,const,ser,conj,disj,scale
from .exact_real_benchmark import qr,irr_pair,box,collective,audit_problem
from .dynamic_causal_benchmark import binary,prob,mean,S,ev,two_sources,constraints

def square(p):return times(p,p)
def power(p,n,d):
    v=const(d,1)
    for _ in range(n):v=times(v,p)
    return v

def nullified():
    x,y,z=[var(3,i) for i in range(3)]
    return atom(plus(times(x,z),y))

def quadratic():
    a,b,x=[var(3,i) for i in range(3)]
    return atom(plus(plus(times(a,square(x)),times(b,x)),const(3,1)))

def quantified_threshold():
    z,y=var(2,0),var(2,1);return dict(op='implies',args=[conj(atom(y,'ge'),atom(plus(const(2,1),y,-1),'ge')),atom(plus(z,plus(scale(y,2),square(y),-1),-1),'ge')])

def cases():
    x,y=var(2,0),var(2,1);u=var(1,0);a,b,c=[var(3,i) for i in range(3)];B,W=binary(unknown=True);G,V=two_sources(True)
    return {
      'square-root-qe':dict(kind='cad_eliminate',dimension=2,formula=atom(plus(square(y),x,-1)),free_variables=[0]),
      'quadratic-parameters':dict(kind='cad_eliminate',dimension=3,formula=quadratic(),free_variables=[0,1]),
      'nullification':dict(kind='cad_eliminate',dimension=3,formula=nullified(),free_variables=[0,1]),
      'degree-drop':dict(kind='cad_eliminate',dimension=2,formula=atom(plus(times(x,square(y)),y)),free_variables=[0]),
      'repeated-roots':dict(kind='cad_eliminate',dimension=2,formula=conj(atom(plus(square(plus(y,x,-1)),x)),atom(plus(y,x,-1),'gt')),free_variables=[0]),
      'common-root':dict(kind='cad_eliminate',dimension=2,formula=conj(atom(plus(square(y),x,-1)),atom(plus(square(y),const(2,-1)))),free_variables=[0]),
      'conjugate-filter':dict(kind='cad_eliminate',dimension=2,formula=conj(atom(plus(square(x),const(2,-2))),atom(x,'lt'),atom(plus(square(y),x,-1)))),
      'irrational-tower':dict(kind='cad_eliminate',dimension=2,formula=irr_pair()),
      'forall-exists-false':dict(kind='cad_eliminate',dimension=2,formula=atom(plus(square(y),x,-1)),quantifiers=[qr('forall',0),qr('exists',1)]),
      'forall-exists-true':dict(kind='cad_eliminate',dimension=2,formula=atom(plus(y,x,-1)),quantifiers=[qr('forall',0),qr('exists',1)]),
      'exists-forall-false':dict(kind='cad_eliminate',dimension=2,formula=atom(plus(y,x,-1)),quantifiers=[qr('exists',1),qr('forall',0)]),
      'three-blocks':dict(kind='cad_eliminate',dimension=3,formula=atom(plus(c,times(a,b),-1)),quantifiers=[qr('exists',0),qr('forall',1),qr('exists',2)]),
      'reordered-free':dict(kind='cad_eliminate',dimension=3,formula=atom(plus(square(c),plus(a,b,-1),-1)),free_variables=[1,0]),
      'constant-true':dict(kind='cad_eliminate',dimension=2,formula={'op':'true'},quantifiers=[qr('forall',1),qr('exists',0)]),
      'budget':dict(kind='cad_eliminate',dimension=2,formula=irr_pair(),limits={'max_cells':1}),
      'irrational-optimum':dict(kind='cad_optimize',dimension=2,domain=irr_pair(),objective=ser(y)),
      'circle-maximum':dict(kind='cad_optimize',dimension=2,domain=atom(plus(plus(square(x),square(y)),const(2,-1))),objective=ser(plus(x,y)),sense='max'),
      'open-irrational':dict(kind='cad_optimize',dimension=1,domain=conj(atom(u,'gt'),atom(plus(square(u),const(1,-2)),'gt')),objective=ser(u)),
      'infinity-path':dict(kind='cad_optimize',dimension=2,domain=conj(atom(x,'gt'),atom(plus(times(x,y),const(2,-1)))),objective=ser(x)),
      'unbounded':dict(kind='cad_optimize',dimension=1,domain={'op':'true'},objective=ser(u),sense='max'),
      'empty':dict(kind='cad_optimize',dimension=1,domain=conj(atom(u,'gt'),atom(u,'lt')),objective=ser(u)),
      'collective':dict(kind='cad_optimize',dimension=3,domain=audit_problem()[0],objective=audit_problem()[1]),
      'profile':dict(kind='cad_profile',dimension=2,domain=box(2),constraints=collective()),
      'quantified-optimum':dict(kind='cad_quantified_optimum',dimension=2,formula=quantified_threshold(),quantifiers=[qr('forall',1)]),
      'dynamic-interior':dict(kind='cad_dynamic_causal',graph=B,worlds=W,horizon=2,analysis='bounds',objective=mean(S((1,ev(0,'X',1)+ev(1,'X',0)))),sense='max'),
      'dynamic-game':dict(kind='cad_dynamic_game',graph=B,worlds=W,horizon=1,scores=[prob(0,'X'),prob(0,'X',0)]),
      'dynamic-empty':dict(kind='cad_dynamic_causal',graph=B,worlds=W,horizon=1,analysis='feasibility',constraints=[dict(score=prob(0,'X'),target=2)]),
    }

def jobs():
    from . import cad
    return {'cad/'+k:getattr(cad,c['kind'])(**{a:b for a,b in c.items() if a!='kind'}) for k,c in cases().items()}
