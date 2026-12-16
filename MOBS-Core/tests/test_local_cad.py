import copy
import unittest
from fractions import Fraction as Q
from math import prod
from unittest.mock import patch
from mobs import local_cad as lc
from mobs.partial_cad import partial_cad_eliminate
from mobs.equational_cad import equational_cad_eliminate
from mobs.local_cad_benchmark import cases,branches,lazy,guarded
from mobs.local_cad_contract import nnf,components,clauses,remap,expand
from mobs.exact_real_contract import var,const,plus,times,atom,conj,disj,poly,ser
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job


def execute(k,**kw):
    args=cases()[k];args.update(kw);return getattr(lc,args.pop('kind'))(**args)

def evalf(f,v):
    o=f['op']
    if o in ('true','false'):return o=='true'
    if o=='atom':
        z=sum(c*prod(x**k for x,k in zip(v,e)) for e,c in poly(f['poly'],len(v)).items());return {'eq':z==0,'ne':z!=0,'gt':z>0,'ge':z>=0,'lt':z<0,'le':z<=0}[f['relation']]
    if o=='not':return not evalf(f['arg'],v)
    a=[evalf(g,v) for g in f['args']];return all(a) if o=='and' else any(a) if o=='or' else not a[0] or a[1]

def equiv(f,g,d):
    if d==0:return f==g
    xor=disj(conj(f,{'op':'not','arg':g}),conj(g,{'op':'not','arg':f}))
    return partial_cad_eliminate(d,xor)['summary']['truth'] is False

class LocalCAD(unittest.TestCase):
    def r(self,k,**kw):return execute(k,**kw)['summary']
    def points(self,k,pred,values=None):
        f=self.r(k)['formula'];values=values or [(Q(i,2),) for i in range(-5,6)]
        for v in values:self.assertEqual(evalf(f,v),pred(*v),(k,v))
    def test_sqrt(self):self.points('square-root-qe',lambda x:x>=0)
    def test_quadratic(self):self.points('quadratic-parameters',lambda a,b:(a!=0 and b*b-4*a>=0) or (a==0 and b!=0),[(Q(i),Q(j)) for i in range(-2,3) for j in range(-2,3)])
    def test_nullification(self):self.points('nullification',lambda a,b:a!=0 or b==0,[(Q(i),Q(j)) for i in range(-2,3) for j in range(-2,3)])
    def test_degree_drop(self):self.points('degree-drop',lambda x:True)
    def test_repeated_root(self):self.points('repeated-roots',lambda x:x<0)
    def test_common_root(self):self.points('common-root',lambda x:x==1)
    def test_conjugate(self):self.assertIs(self.r('conjugate-filter')['truth'],False)
    def test_irrational_tower(self):self.assertIs(self.r('irrational-tower')['truth'],True)
    def test_alternation_false(self):self.assertIs(self.r('forall-exists-false')['truth'],False)
    def test_alternation_true(self):self.assertIs(self.r('forall-exists-true')['truth'],True)
    def test_reversed_alternation(self):self.assertIs(self.r('exists-forall-false')['truth'],False)
    def test_three_blocks(self):self.assertIs(self.r('three-blocks')['truth'],True)
    def test_order_free(self):self.points('reordered-free',lambda b,a:a>=b,[(Q(i),Q(j)) for i in range(-2,3) for j in range(-2,3)])
    def test_constant(self):self.assertEqual(self.r('constant-true')['statistics']['local_projections'],0)
    def test_irrational_optimum(self):self.assertEqual(self.r('irrational-optimum')['value'],{'polynomial':[-2,0,0,0,1],'root':2})
    def test_circle(self):self.assertEqual(self.r('circle-maximum')['value'],{'polynomial':[-2,0,1],'root':2})
    def test_open_irrational(self):self.assertEqual(self.r('open-irrational')['attainment'],'not_attained')
    def test_infinity(self):r=self.r('infinity-path');self.assertEqual(r['value'],{'rational':Q(0)});self.assertEqual(r['attainment'],'not_attained')
    def test_unbounded(self):self.assertEqual(self.r('unbounded')['status'],'unbounded')
    def test_empty(self):self.assertEqual(self.r('empty')['status'],'infeasible')
    def test_collective(self):self.assertEqual(self.r('collective')['value'],{'polynomial':[1,-8,4],'root':1})
    def test_profile(self):self.assertEqual(self.r('profile')['levels'],['compatible','compatible','incompatible'])
    def test_quantified_optimum(self):self.assertEqual(self.r('quantified-optimum')['value'],{'rational':Q(1)})
    def test_guarded(self):self.points('guarded',lambda x:x>=0)
    def test_guarded_connected(self):self.points('guarded-connected',lambda x:x>=0);self.assertGreater(self.r('guarded-connected')['statistics']['regions'],0)
    def test_guarded_universal(self):self.points('guarded-universal',lambda x:True)
    def test_connected_universal(self):self.points('guarded-connected-universal',lambda x:False)
    def test_guard_cap(self):self.points('guard-cap',lambda x:x>=0)
    def test_shared_parameter(self):self.points('shared-parameter-five',lambda x:x>=0);r=self.r('shared-parameter-five')['statistics'];self.assertEqual((r['local_projections'],r['cache_hits'],r['max_local_dimension']),(1,4,2))
    def test_independent(self):r=self.r('independent-six');self.assertTrue(r['truth']);self.assertEqual(r['statistics']['cache_hits'],5)
    def test_lazy(self):r=self.r('lazy-seven');self.assertTrue(r['truth']);self.assertEqual(r['statistics']['local_projections'],1);self.assertEqual(r['statistics']['max_local_dimension'],1)
    def test_independent_alternation(self):self.assertTrue(self.r('alternating-independent')['truth'])
    def test_dependent_alternation(self):self.assertFalse(self.r('alternating-dependent')['truth'])
    def test_dnf(self):self.points('lazy-dnf',lambda x:x>=0)
    def test_strict_guard(self):self.points('strict-guard',lambda x:True)
    def test_vacuous(self):self.points('vacuous',lambda x:True)
    def test_free_only(self):self.points('free-only',lambda y,x:x+y==0,[(Q(i),Q(j)) for i in range(-2,3) for j in range(-2,3)])
    def test_fiber_negative(self):self.assertIs(self.r('fiber-negative')['truth'],False)
    def test_fiber_zero(self):self.assertIs(self.r('fiber-zero')['truth'],True)
    def test_fiber_positive(self):self.assertIs(self.r('fiber-positive')['truth'],True)
    def test_partial_fiber(self):self.points('partial-fiber',lambda b:b>=-Q(1,2))
    def test_constant_fiber(self):self.assertFalse(self.r('constant-fiber')['truth'])
    def test_budget(self):self.assertEqual(self.r('budget')['status'],'unknown')
    def test_local_budget(self):self.assertEqual(self.r('local-budget')['status'],'unknown')
    def test_clause_budget(self):self.assertEqual(self.r('clause-budget')['status'],'unknown')
    def test_fallback(self):r=self.r('safe-fallback');self.assertEqual(r['mode'],'fallback');self.assertEqual(r['status'],'eliminated')
    def test_partial_backend(self):self.points('partial-backend',lambda x:x>=0)
    def test_invalid_fiber_bound(self):
        with self.assertRaises(ValueError):execute('fiber-zero',fixed=[dict(variable=1,value=0)])
    def test_invalid_fiber_duplicate(self):
        with self.assertRaises(ValueError):execute('fiber-zero',fixed=[dict(variable=0,value=0)]*2)
    def test_invalid_float(self):
        with self.assertRaises(ValueError):execute('fiber-zero',fixed=[dict(variable=0,value=.1)])
    def test_invalid_backend(self):
        with self.assertRaises(ValueError):execute('guarded',backend='z3')
    def test_invalid_cap(self):
        with self.assertRaises(ValueError):execute('guarded',max_subproblems=0)
    def test_replay(self):j=json_loads(canonical(execute('guarded-connected')));self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
    def test_tamper_formula(self):j=execute('guarded-connected');j['summary']['formula']={'op':'true'};self.assertRaises(ValueError,verify_job,j)
    def test_tamper_projection(self):j=execute('guarded-connected');j['certificate']['events'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_tamper_guard(self):j=execute('guarded-connected');e=next(e for e in j['certificate']['events'] if e['rule']=='guard');e['predicate']['relation']='eq';self.assertRaises(ValueError,verify_job,j)
    def test_tamper_cache(self):j=execute('shared-parameter-five');e=next(e for e in j['certificate']['events'] if e['rule']=='reuse');e['target']+=1;self.assertRaises(ValueError,verify_job,j)
    def test_tamper_fiber(self):j=execute('fiber-positive');j['model']['fixed'][0]['value']=-1;self.assertRaises(ValueError,verify_job,j)
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.run',side_effect=AssertionError('Z3 forbidden')):self.assertTrue(self.r('irrational-tower')['truth'])
    def test_equivalence_exact(self):
        for name in ('square-root-qe','quadratic-parameters','nullification','common-root','guarded-connected','guarded-connected-universal','lazy-dnf','strict-guard'):
            c=cases()[name];a=execute(name)['summary'];b=equational_cad_eliminate(**{k:v for k,v in c.items() if k!='kind'})['summary'];self.assertTrue(equiv(a['formula'],b['formula'],len(c['free_variables'])),name)
    def test_unknown_not_false(self):r=self.r('local-budget');self.assertIsNone(r['truth']);self.assertIsNone(r['formula']);self.assertEqual(r['exact'],0)
    def test_unknown_masked(self):
        # Large first clause hits cap; a disjunct with a rational witness
        # still determines truth without trusting that inconclusive branch.
        x,y=var(2,0),var(2,1)
        f=disj(conj(atom(plus(times(x,x),const(2,-2))),atom(plus(times(y,y),x,-1))),atom(x))
        j=lc.local_cad_eliminate(2,f,limits={'max_cells':1},fallback=False);self.assertTrue(j['summary']['truth'])
    def test_nnf_neg_scale(self):
        x=var(1,0);f={'op':'not','arg':atom({(1,):Q(-2)},'gt')};g=nnf(f,1);self.assertEqual(g,atom(x,'ge'))

if __name__=='__main__':unittest.main()
