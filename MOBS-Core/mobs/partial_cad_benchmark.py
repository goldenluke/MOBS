"""Exact comparison controls for lazy lifting."""
from .cad_benchmark import cases as full_cases
from .exact_real_contract import var,const,plus,times,atom,conj,disj,ser
from .partial_cad import *

def cases():
    base=full_cases();out={}
    for name in ('square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','open-irrational','infinity-path','unbounded','empty','collective','profile','quantified-optimum'):
        out[name]=dict(base[name],kind='partial_'+base[name]['kind'])
    d=7;xs=[var(d,i) for i in range(d)]
    out['early-contradiction']=dict(kind='partial_cad_eliminate',dimension=d,formula=conj(atom(xs[0],'gt'),atom(xs[0],'lt'),*(atom(plus(times(x,x),const(d,-1))) for x in xs[1:])),limits={'max_cells':20})
    out['early-existential']=dict(kind='partial_cad_eliminate',dimension=d,formula=conj(*(atom(x) for x in xs)),limits={'max_cells':10})
    out['early-universal']=dict(kind='partial_cad_eliminate',dimension=d,formula=disj(*(atom(x,'ne') for x in xs)),quantifiers=[dict(kind='forall',variables=list(range(d)))],limits={'max_cells':10})
    out['constant-dead-projection']=dict(kind='partial_cad_eliminate',dimension=3,formula=disj({'op':'true'},base['quadratic-parameters']['formula']),limits={'max_cells':1,'max_projection':1})
    out['budget']=dict(kind='partial_cad_eliminate',dimension=2,formula=base['irrational-tower']['formula'],limits={'max_cells':1})
    out['sparse-order']=dict(out['three-blocks'],ordering='sparse_first')
    out['no-pruning']=dict(out['square-root-qe'],pruning=False)
    return out

def jobs():return {'partial-cad/'+k:globals()[c['kind']](**{a:b for a,b in c.items() if a!='kind'}) for k,c in cases().items()}
