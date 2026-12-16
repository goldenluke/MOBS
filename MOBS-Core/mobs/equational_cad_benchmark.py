"""Controls for reduced equational projection and safe degeneracy fallback."""
from .cad_benchmark import cases as full_cases, square
from .exact_real_contract import var,const,plus,times,scale,atom,conj,disj,ser
from .equational_cad import *


def dense():
    # Off-equation discriminants and mutual root collisions are irrelevant.
    x,y=var(2,0),var(2,1)
    gs=[atom(plus(plus(square(y),times(plus(x,const(2,i)),y)),const(2,i+1)),'ge') for i in range(1,5)]
    return conj(atom(y),*gs)


def cases():
    base=full_cases();out={}
    for name in ('square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','open-irrational','infinity-path','unbounded','empty','collective','profile','quantified-optimum','budget'):
        out[name]=dict(base[name],kind='equational_'+base[name]['kind'])
    x,y=var(2,0),var(2,1);a,b,c=[var(3,i) for i in range(3)]
    def case(f,d=2,free=(0,),**kw):return dict(kind='equational_cad_eliminate',dimension=d,formula=f,free_variables=list(free),**kw)
    out['linear-crossings']=case(conj(atom(y),*(atom(plus(plus(y,scale(x,i)),const(2,i*i+1)),'ge') for i in range(1,6))))
    out['dense-off-equation']=case(dense())
    out['dense-tight-projection']=case(dense(),limits={'max_projection':12})
    out['universal-guard']=case(dict(op='implies',args=[atom(plus(square(y),x,-1)),atom(y,'ge')]),quantifiers=[dict(kind='forall',variables=[1])])
    out['universal-true']=case(disj(atom(plus(square(y),x,-1),'ne'),atom(plus(square(y),x,-1),'eq')),quantifiers=[dict(kind='forall',variables=[1])])
    out['disjunctive-product']=case(disj(conj(atom(plus(y,x,-1)),atom(x,'ge')),conj(atom(plus(y,x)),atom(x,'lt'))))
    out['unprotected-disjunction']=case(disj(atom(y),atom(x,'gt')))
    out['negated-disequality']=case({'op':'not','arg':atom(plus(square(y),x,-1),'ne')})
    out['content-nullification']=case(conj(atom(times(x,y)),atom(plus(y,const(2,-1)),'gt')))
    out['non-ec-nullification']=case(conj(atom(plus(square(c),const(3,-2))),atom(plus(times(a,c),b),'ge')),d=3,free=(0,1))
    out['non-ec-degree-drop']=case(conj(atom(plus(square(y),const(2,-2))),atom(plus(times(x,y),const(2,1)),'gt')))
    out['shared-root-change']=case(conj(atom(plus(square(y),x,-1)),atom(plus(plus(square(y),x,-1),times(x,y)),'ge')))
    out['nullification-required']=dict(out['content-nullification'],fallback=False)
    out['guard-required']=dict(out['unprotected-disjunction'],fallback=False)
    out['sparse-order']=dict(out['three-blocks'],ordering='sparse_first')
    out['no-pruning']=dict(out['square-root-qe'],pruning=False)
    out['univariate-no-real-root']=case(atom(plus(square(var(1,0)),const(1,1))),d=1,free=())
    out['free-only']=case(atom(x),free=(0,1))
    return out


def jobs():return {'equational-cad/'+k:globals()[v['kind']](**{a:b for a,b in v.items() if a!='kind'}) for k,v in cases().items()}
