"""Demand-driven projection controls."""
from .exact_real_contract import var,const,plus,times,atom,conj,disj
from .cad_benchmark import cases as cad_cases,square
from .local_cad import *

def guarded():
    x,y=var(2,0),var(2,1)
    return disj(conj(atom(x,'ge'),atom(plus(square(y),x,-1))),conj(atom(x,'lt'),atom(plus(square(y),const(2,1)))))

def branches(n=5):
    d=n+1;t=var(d,0)
    return conj(*(atom(plus(square(var(d,i)),t,-1)) for i in range(1,d)))

def lazy(n=6):
    d=n+1;x=var(d,0)
    return disj(atom(x),conj(*(atom(plus(square(var(d,i)),times(x,var(d,i))),'gt') for i in range(1,d))))

def cases():
    base=cad_cases();out={}
    for k in ('square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','open-irrational','infinity-path','unbounded','empty','collective','profile','quantified-optimum','budget'):
        out[k]=dict(base[k],kind='local_'+base[k]['kind'])
    def case(d,f,free=(),**kw):return dict(kind='local_cad_eliminate',dimension=d,formula=f,free_variables=list(free),**kw)
    out['guarded']=case(2,guarded(),[0]);x,y=var(2,0),var(2,1)
    out['guarded-connected']=case(2,conj(atom(y,'ge'),guarded()),[0])
    out['guarded-connected-universal']=case(2,disj(atom(y,'lt'),guarded()),[0],quantifiers=[dict(kind='forall',variables=[1])])
    out['guard-cap']=dict(out['guarded-connected'],max_regions=1)
    out['guarded-universal']=case(2,dict(op='implies',args=[atom(x,'ge'),atom(plus(square(y),x),'ge')]),[0],quantifiers=[dict(kind='forall',variables=[1])])
    out['shared-parameter-five']=case(6,branches(5),[0])
    out['independent-six']=case(6,conj(*(atom(plus(square(var(6,i)),const(6,-2))) for i in range(6))))
    out['lazy-seven']=case(7,lazy())
    out['alternating-independent']=case(2,disj(atom(plus(square(x),const(2,1))),atom(y,'ne')),quantifiers=[dict(kind='forall',variables=[0]),dict(kind='exists',variables=[1])])
    out['alternating-dependent']=case(2,atom(plus(square(y),x,-1)),quantifiers=[dict(kind='forall',variables=[0]),dict(kind='exists',variables=[1])])
    out['lazy-dnf']=case(2,conj(atom(y,'ge'),disj(atom(plus(y,x,-1)),atom(plus(square(y),const(2,1))))),[0])
    out['strict-guard']=case(2,disj(conj(atom(x,'gt'),atom(y)),conj(atom(x,'le'),atom(plus(y,const(2,-1))))),[0])
    out['vacuous']=case(4,atom(var(4,0)),[2])
    out['free-only']=case(2,atom(plus(x,y)),[1,0])
    for n,v in [('negative',-1),('zero',0),('positive','1/2')]:
        out['fiber-'+n]=dict(kind='local_cad_fiber',dimension=2,formula=atom(plus(square(y),x,-1)),free_variables=[0],fixed=[dict(variable=0,value=v)])
    a,b,c=[var(3,i) for i in range(3)]
    out['partial-fiber']=dict(kind='local_cad_fiber',dimension=3,formula=atom(plus(square(c),plus(a,b),-1)),free_variables=[1,0],fixed=[dict(variable=0,value='1/2')])
    out['constant-fiber']=dict(kind='local_cad_fiber',dimension=1,formula=atom(var(1,0),'gt'),free_variables=[0],fixed=[dict(variable=0,value=0)])
    out['local-budget']=dict(out['guarded'],max_subproblems=1,fallback=False)
    out['safe-fallback']=dict(out['guarded'],max_subproblems=1,fallback=True)
    out['clause-budget']=dict(out['lazy-dnf'],max_clauses=1,fallback=False)
    out['partial-backend']=dict(out['guarded'],backend='partial')
    return out

def jobs():return {'local-cad/'+k:globals()[v['kind']](**{a:b for a,b in v.items() if a!='kind'}) for k,v in cases().items()}
