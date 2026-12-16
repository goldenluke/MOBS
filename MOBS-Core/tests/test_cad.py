import copy,json,unittest
from fractions import Fraction as Q
from unittest.mock import patch
from itertools import product
from mobs.cad import *
from mobs.cad_benchmark import cases,square,quadratic,nullified,quantified_threshold,power
from mobs.exact_real_contract import atom,var,const,ser,plus,times,scale,conj,disj,poly
from mobs.exact_real_benchmark import qr,irr_pair,box
from mobs.verify import verify_job
from mobs.protocol import canonical
from mobs.cad_core import CAD,encode
from mobs.cad_contract import options


def evaluate(f,x):
    from math import prod
    o=f['op']
    if o=='atom':
        v=sum(c*prod(Q(a)**k for a,k in zip(x,e)) for e,c in poly(f['poly'],len(x)).items());return {'eq':v==0,'ne':v!=0,'gt':v>0,'lt':v<0,'ge':v>=0,'le':v<=0}[f['relation']]
    if o in ('true','false'):return o=='true'
    if o=='not':return not evaluate(f['arg'],x)
    if o=='and':return all(evaluate(a,x) for a in f['args'])
    if o=='or':return any(evaluate(a,x) for a in f['args'])
    return not evaluate(f['args'][0],x) or evaluate(f['args'][1],x)

class CADTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from mobs import cad
        from pathlib import Path
        # Generate all controls independently; the large collective control is
        # also replayed by the reference verifier and not repeated per test.
        cls.jobs={k:getattr(cad,c['kind'])(**{a:b for a,b in c.items() if a!='kind'}) for k,c in cases().items()}
    def r(self,k):return self.jobs[k]['summary']
    def qf(self,k,x):return evaluate(self.r(k)['formula'],x)
    def test_square_root(self):
        for t in [-2,-1,0,1,2,Q(1,3)]:self.assertEqual(self.qf('square-root-qe',[t]),t>=0)
    def test_quadratic_degree_drop(self):
        for a,b in product(range(-3,4),repeat=2):self.assertEqual(self.qf('quadratic-parameters',[a,b]),(b*b-4*a>=0 if a else b!=0))
        self.assertGreater(self.r('quadratic-parameters')['degree_drops'],0)
    def test_nullification(self):
        self.assertGreater(self.r('nullification')['nullifications'],0)
        for a,b in product(range(-2,3),repeat=2):self.assertEqual(self.qf('nullification',[a,b]),a!=0 or b==0)
    def test_nullification_forall(self):
        q=cad_eliminate(3,nullified(),[qr('forall',2)],[0,1]);f=q['summary']['formula']
        for a,b in product(range(-2,3),repeat=2):self.assertEqual(evaluate(f,[a,b]),a==b==0)
    def test_degree_drop(self):self.assertGreater(self.r('degree-drop')['degree_drops'],0);self.assertEqual(self.r('degree-drop')['formula'],{'op':'true'})
    def test_repeated_roots(self):
        for t in [-2,-1,0,1,2]:self.assertEqual(self.qf('repeated-roots',[t]),t<0)
    def test_common_roots(self):
        for t in [-2,0,1,2,3]:self.assertEqual(self.qf('common-root',[t]),t==1)
    def test_common_root_gcd_degree(self):
        a,b,z=[var(3,i) for i in range(3)];p=plus(square(z),b);q=plus(p,times(a,z));f=conj(atom(p),atom(q),atom(z,'ne'));r=cad_eliminate(3,f,free_variables=[0,1])['summary'];self.assertEqual(r['status'],'eliminated')
        for x,y in product(range(-2,3),repeat=2):self.assertEqual(evaluate(r['formula'],[x,y]),x==0 and y<0)
    def test_conjugate_filter(self):self.assertIs(self.r('conjugate-filter')['truth'],False)
    def test_irrational_tower(self):
        j=self.jobs['irrational-tower'];self.assertIs(j['summary']['truth'],True);self.assertIn({'polynomial':[-2,0,0,0,1],'root':2},[c['sample'] for c in j['certificate']['cells'] if c['truth'] is True and c['level']==2])
    def test_alternation_false(self):self.assertIs(self.r('forall-exists-false')['truth'],False)
    def test_alternation_true(self):self.assertIs(self.r('forall-exists-true')['truth'],True)
    def test_order_matters(self):self.assertIs(self.r('exists-forall-false')['truth'],False)
    def test_three_blocks(self):self.assertIs(self.r('three-blocks')['truth'],True)
    def test_reordered_free(self):
        self.assertEqual(self.r('reordered-free')['free_variables'],[1,0])
        for y,x in product(range(-2,3),repeat=2):self.assertEqual(self.qf('reordered-free',[y,x]),x>=y)
    def test_constant_true(self):self.assertIs(self.r('constant-true')['truth'],True)
    def test_zero_dim_result(self):self.assertEqual(self.r('conjugate-filter')['formula'],{'op':'false'})
    def test_no_quantifiers(self):
        x=var(1,0);j=cad_eliminate(1,atom(x,'ne'),[],[0]);self.assertTrue(evaluate(j['summary']['formula'],[1]));self.assertFalse(evaluate(j['summary']['formula'],[0]))
    def test_budget(self):self.assertEqual(self.r('budget')['status'],'unknown');self.assertIsNone(self.jobs['budget']['certificate']);self.assertEqual(self.r('budget')['exact'],0)
    def test_degree_budget(self):
        j=cad_eliminate(1,atom(plus(power(var(1,0),5,1),const(1,1))),limits={'max_degree':2});self.assertEqual(j['summary']['status'],'unknown')
    def test_matrix_budget(self):
        x,y=var(2,0),var(2,1);j=cad_eliminate(2,atom(plus(power(y,3,2),x)),limits={'max_matrix':2});self.assertEqual(j['summary']['status'],'unknown')
    def test_irrational_optimum(self):self.assertEqual(self.r('irrational-optimum')['value'],{'polynomial':[-2,0,0,0,1],'root':2});self.assertEqual(self.r('irrational-optimum')['attainment'],'attained')
    def test_circle(self):self.assertEqual(self.r('circle-maximum')['value'],{'polynomial':[-2,0,1],'root':2})
    def test_open_irrational(self):self.assertEqual(self.r('open-irrational')['value'],{'polynomial':[-2,0,1],'root':2});self.assertEqual(self.r('open-irrational')['attainment'],'not_attained')
    def test_infinity_path(self):self.assertEqual(self.r('infinity-path')['value'],{'rational':0});self.assertEqual(self.r('infinity-path')['attainment'],'not_attained')
    def test_unbounded(self):self.assertEqual(self.r('unbounded')['status'],'unbounded')
    def test_empty(self):self.assertEqual(self.r('empty')['status'],'infeasible')
    def test_collective(self):self.assertEqual(self.r('collective')['value'],{'polynomial':[1,-8,4],'root':1});self.assertEqual(self.r('collective')['attainment'],'attained')
    def test_profile(self):self.assertEqual(self.r('profile')['levels'],['compatible','compatible','incompatible']);self.assertEqual(self.r('profile')['critical_order'],3)
    def test_quantified_optimum(self):self.assertEqual(self.r('quantified-optimum')['value'],{'rational':1})
    def test_dynamic_interior(self):self.assertEqual(self.r('dynamic-interior')['value'],{'rational':Q(1,4)})
    def test_dynamic_game(self):self.assertEqual(self.r('dynamic-game')['value'],{'rational':Q(1,2)});self.assertIs(self.r('dynamic-game')['feasibility']['truth'],True)
    def test_dynamic_empty(self):self.assertIs(self.r('dynamic-empty')['truth'],False)
    def test_exact_constant_objective(self):
        r=cad_optimize(1,{'op':'true'},ser(const(1,'3/7')))['summary'];self.assertEqual(r['value'],{'rational':Q(3,7)});self.assertEqual(r['attainment'],'attained')
    def test_affine_elimination(self):
        x,y=var(2,0),var(2,1);r=cad_optimize(2,conj(atom(plus(x,const(2,-1))),atom(plus(y,x,-1))),ser(plus(x,y)))['summary'];self.assertEqual(r['value'],{'rational':2})
    def test_algebraic_compositum(self):
        import sympy as sp
        C=CAD(3,[0,1,2],options({}));x,y,z=C.x;t=sp.Symbol('t');a=sp.CRootOf(t*t-2,1);b=sp.CRootOf(t*t-3,1);roots=C.roots(z-x-y,(a,b));self.assertEqual(len(roots),1);self.assertEqual(encode(roots[0]),{'polynomial':[1,0,-10,0,1],'root':4})
    def test_scaled_polynomial_root(self):
        C=CAD(1,[0],options({}));x=C.x[0];roots=C.roots(x**3-8*x-8,());self.assertEqual(len(roots),3);self.assertEqual(encode(roots[-1]),{'polynomial':[-4,-2,1],'root':2})
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.backend',side_effect=AssertionError('no Z3')),patch('mobs.exact_real_backend.run',side_effect=AssertionError('no SMT')),patch('mobs.automatic_algebraic_backend.run',side_effect=AssertionError('no SMT')):
            self.assertEqual(verify_job(self.jobs['dynamic-game'])['value'],{'rational':Q(1,2)})
            self.assertIs(verify_job(self.jobs['irrational-tower'])['truth'],True)
    def test_no_missing_cell(self):
        j=copy.deepcopy(self.jobs['square-root-qe']);j['certificate']['cells'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_projection(self):
        j=copy.deepcopy(self.jobs['square-root-qe']);j['certificate']['projection'][0].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_truth(self):
        j=copy.deepcopy(self.jobs['forall-exists-true']);j['summary']['truth']=False
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_root(self):
        j=copy.deepcopy(self.jobs['irrational-optimum']);j['summary']['value']['root']=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_invalid_quantifiers(self):
        with self.assertRaises(ValueError):cad_eliminate(2,{'op':'true'},[qr('forall',0),qr('exists',0)])
    def test_json_replay(self):
        for k in ('square-root-qe','nullification','irrational-tower','dynamic-interior','budget'):
            j=json.loads(canonical(self.jobs[k]));self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
