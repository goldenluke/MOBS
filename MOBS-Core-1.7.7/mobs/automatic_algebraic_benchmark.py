"""Automatically discovered endpoints; no optimum candidates supplied."""
from .automatic_algebraic import *
from .exact_real_contract import atom,var,const,plus,times,scale,ser,conj,disj
from .exact_real_benchmark import box,audit_problem,irr_pair,qr
from .dynamic_causal_benchmark import two_sources,constraints,binary,prob,mean,S,ev

def power(p,k,d):
    r=const(d,1)
    for _ in range(k):r=times(r,p)
    return r

def open_irrational():
    x,y=var(2,0),var(2,1);return conj(atom(x,'gt'),atom(y,'gt'),atom(plus(times(y,y),const(2,-2)),'gt')),ser(plus(x,y))

def infinity():
    x,y=var(2,0),var(2,1);return conj(atom(x,'gt'),atom(plus(times(x,y),const(2,-1)))),ser(x)

def circle():
    x,y=var(2,0),var(2,1);return atom(plus(plus(times(x,x),times(y,y)),const(2,-1))),ser(plus(x,y))

def irrational_interval():
    x,y=var(2,0),var(2,1);return conj(atom(x,'ge'),atom(plus(times(x,x),const(2,-2)),'ge'),atom(plus(const(2,2),x,-1),'ge'),atom(y)),ser(x)

def jobs():
    x,y=var(2,0),var(2,1);u=var(1,0);f,p=audit_problem();G,W=two_sources(True);B,BW=binary(unknown=True);a,b=open_irrational();c,d=infinity();C,J=circle();I,K=irrational_interval();s=ser(times(times(x,plus(const(2,1),x,-1)),times(y,plus(const(2,1),y,-1))))
    # An existential-universal value set: b >= sup_{y∈[0,1]} (2y-y²)=1.
    z,t=var(2,0),var(2,1);q=conj(atom(t,'ge'),atom(plus(const(2,1),t,-1),'ge'));formula=dict(op='implies',args=[q,atom(plus(z,plus(scale(t,2),times(t,t),-1),-1),'ge')]);
    return {
      'automatic-algebraic/collective':automatic_algebraic_optimum(3,f,p,timeout_ms=5000),
      'automatic-algebraic/interior':automatic_algebraic_optimum(2,box(2),s,'max'),
      'automatic-algebraic/irr-pair':automatic_algebraic_optimum(2,irr_pair(),ser(y)),
      'automatic-algebraic/open-irr':automatic_algebraic_optimum(2,a,b,timeout_ms=1000),
      'automatic-algebraic/infinity':automatic_algebraic_optimum(2,c,d,timeout_ms=1000),
      'automatic-algebraic/circle-max':automatic_algebraic_optimum(2,C,J,'max'),
      'automatic-algebraic/circle-min':automatic_algebraic_optimum(2,C,J,'min'),
      'automatic-algebraic/enum-only':automatic_algebraic_optimum(2,I,K,projection_cap=0,use_endpoint_model=False),
      'automatic-algebraic/seventh-root':automatic_algebraic_optimum(1,conj(atom(u,'gt'),atom(plus(power(u,7,1),const(1,-2)),'ge')),ser(u)),
      'automatic-algebraic/disconnected':automatic_algebraic_optimum(1,disj(conj(atom(plus(times(u,u),const(1,-2)),'ge'),atom(u,'gt')),atom(plus(u,const(1,-3)))),ser(u)),
      'automatic-algebraic/unbounded':automatic_algebraic_optimum(2,{'op':'true'},ser(x),'max',bracket_steps=3),
      'automatic-algebraic/infeasible':automatic_algebraic_optimum(2,conj(atom(x,'gt'),atom(x,'lt')),ser(x)),
      'automatic-algebraic/constant':automatic_algebraic_optimum(2,box(2),ser(const(2,'3/7'))),
      'automatic-algebraic/interval':automatic_algebraic_optimum(2,I,K,projection_cap=0,enum_cap=0,use_endpoint_model=False,bisection_steps=8),
      'automatic-algebraic/unknown':automatic_algebraic_optimum(2,I,K,query_cap=1),
      'automatic-algebraic/range':automatic_algebraic_range(2,box(2),ser(plus(x,y))),
      'automatic-algebraic/quantified':automatic_quantified_optimum(2,formula,[qr('forall',1)]),
      'automatic-algebraic/dynamic-audit':automatic_dynamic_causal(G,W,2,constraints=constraints(),timeout_ms=5000),
      'automatic-algebraic/dynamic-profile':automatic_dynamic_profile(G,W,2,constraints(),timeout_ms=5000),
      'automatic-algebraic/dynamic-interior':automatic_dynamic_causal(B,BW,2,analysis='bounds',objective=mean(S((1,ev(0,'X',1)+ev(1,'X',0)))),sense='max'),
      'automatic-algebraic/dynamic-game':automatic_dynamic_game(B,BW,1,[prob(0,'X'),prob(0,'X',0)]),
    }
