"""Abstract real-algebraic controls, including irrational feasible sets."""
from .exact_real import *
from .exact_real_contract import *
from .dynamic_causal_benchmark import binary,two_sources,confounded,constraints,prob,mean,S,ev

def box(d):return conj(*(a for i in range(d) for a in (atom(var(d,i),'ge'),atom(plus(const(d,1),var(d,i),-1),'ge'))))
def qr(q,*i):return dict(kind=q,variables=list(i))
def irr_pair():
    x,y=var(2,0),var(2,1);return conj(atom(plus(times(x,x),const(2,-2))),atom(x,'gt'),atom(plus(times(y,y),x,-1)),atom(y,'gt'))
def collective():
    x,y=var(2,0),var(2,1);return [atom(plus(x,const(2,'-1/2'))),atom(plus(y,const(2,'-1/2'))),atom(times(x,y))]
def audit_problem():
    x,y,t=[var(3,i) for i in range(3)];f=conj(box(3),atom(plus(plus(x,t),const(3,'-1/2')),'ge'),atom(plus(plus(t,x,-1),const(3,'1/2')),'ge'),atom(plus(plus(y,t),const(3,'-1/2')),'ge'),atom(plus(plus(t,y,-1),const(3,'1/2')),'ge'),atom(plus(t,times(x,y),-1),'ge'));return f,ser(t)
def jobs():
    x,y=var(2,0),var(2,1);u=var(1,0);q=times(x,x);r=times(y,y);unit=box(2);I=irr_pair();G,W=two_sources(True);B,BW=binary(unknown=True);C,CW=confounded();cs=constraints();obj=mean(S((1,ev(0,'X',1)+ev(1,'X',0))));delta={'polynomial':['1/4',-2,1],'root':1};f,p=audit_problem();pcond=dict(kind='conditional',score=prob(1,'Y',1,'do0'),evidence=ev(0,'A',1),minimum_evidence='1/2')
    return {
      'exact-real/isolate-fourth-root':exact_real_isolate({'polynomial':[-2,0,0,0,1],'root':2},bits=32),
      'exact-real/isolate-repeated':exact_real_isolate({'polynomial':[4,0,-4,0,1],'root':1},bits=24),
      'exact-real/irrational-pair':exact_real_decision(2,I),
      'exact-real/irrational-infeasible':exact_real_decision(2,conj(I,atom(plus(y,const(2,-1)),'lt'))),
      'exact-real/strict':exact_real_decision(1,conj(atom(u,'gt'),atom(u,'le'))),
      'exact-real/boolean':exact_real_decision(1,disj(atom(u),atom(plus(u,const(1,-1))))),
      'exact-real/universal-true':exact_real_decision(2,atom(times(plus(x,y,-1),plus(x,y,-1)),'ge'),[qr('forall',0,1)]),
      'exact-real/universal-false':exact_real_decision(2,atom(plus(q,r,-1),'ge'),[qr('forall',0,1)]),
      'exact-real/forall-exists-true':exact_real_decision(2,atom(plus(r,plus(q,const(2,1)),-1)),[qr('forall',0),qr('exists',1)]),
      'exact-real/forall-exists-false':exact_real_decision(2,atom(plus(r,x,-1)),[qr('forall',0),qr('exists',1)]),
      'exact-real/exists-forall-true':exact_real_decision(2,atom(plus(q,r),'ge'),[qr('exists',0),qr('forall',1)]),
      'exact-real/exists-forall-false':exact_real_decision(2,atom(plus(x,y,-1),'ge'),[qr('exists',0),qr('forall',1)]),
      'exact-real/three-blocks':exact_real_decision(3,atom(plus(var(3,2),times(var(3,0),var(3,1)),-1)),[qr('exists',0),qr('forall',1),qr('exists',2)]),
      'exact-real/irrational-optimum':exact_real_optimize(2,I,ser(y),'min'),
      'exact-real/nonattainment':exact_real_optimize(1,conj(atom(u,'gt'),atom(plus(const(1,1),u,-1),'gt')),ser(u),'min'),
      'exact-real/unbounded':exact_real_optimize(1,{'op':'true'},ser(u),'max'),
      'exact-real/infeasible':exact_real_optimize(1,conj(atom(u,'gt'),atom(u,'lt')),ser(u)),
      'exact-real/interior':exact_real_optimize(2,unit,ser(times(times(x,plus(const(2,1),x,-1)),times(y,plus(const(2,1),y,-1)))),'max',{'rational':'1/16'}),
      'exact-real/interval-irrational':exact_real_interval(2,I,ser(y),[1,2],steps=12),
      'exact-real/collective':exact_real_profile(2,unit,collective()),
      'exact-real/collective-exact':exact_real_optimize(3,f,p,candidate=delta),
      'exact-real/dynamic-incompatible':exact_dynamic_causal(G,W,2,constraints=cs),
      'exact-real/dynamic-profile':exact_dynamic_profile(G,W,2,cs,candidates={'0,1,2':delta}),
      'exact-real/dynamic-irrational':exact_dynamic_causal(G,W,2,analysis='audit',constraints=cs,candidate=delta),
      'exact-real/dynamic-interior':exact_dynamic_causal(B,BW,2,analysis='bounds',objective=obj,sense='max'),
      'exact-real/dynamic-conditional':exact_dynamic_causal(C,CW,2,analysis='bounds',objective=pcond,candidate={'rational':1}),
      'exact-real/dynamic-cvar':exact_dynamic_causal(B,BW,1,analysis='bounds',objective=dict(kind='cvar',score=prob(0,'X'),alpha='1/2'),sense='max',candidate={'rational':1}),
      'exact-real/dynamic-robust-true':exact_dynamic_game(B,BW,1,[prob(0,'X'),prob(0,'X',0)],'1/2'),
      'exact-real/dynamic-robust-false':exact_dynamic_game(B,BW,1,[prob(0,'X'),prob(0,'X',0)],'49/100'),
    }
