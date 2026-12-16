"""Independent checking, logical coverage, and adversarial modifications."""
import unittest,copy,json,subprocess,sys
from unittest.mock import patch
from fractions import Fraction as Q
from mobs.infeasibility import *
from mobs.infeasibility_benchmark import cases,jobs,gram_case
from mobs.verify import verify_job
from mobs.exact_real_contract import disj

class IndependentProofs(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs()
    def job(self,name):return copy.deepcopy(self.jobs['infeasibility/'+name])
    def test_all(self):
        for name,j in self.jobs.items():
            with self.subTest(name=name):self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
    def test_no_solver_replay(self):
        with patch('mobs.exact_real_backend.backend',side_effect=AssertionError('Z3')),patch('scipy.optimize.linprog',side_effect=AssertionError('LP')):
            for j in self.jobs.values():verify_job(j)
    def test_stdlib_process(self):
        j=self.job('gram');program='import json,sys; from mobs.verify import verify_job; j=json.load(sys.stdin); print(verify_job(j)["truth"]); assert not any(x in sys.modules for x in ("numpy","scipy","sympy","z3"))'
        r=subprocess.run([sys.executable,'-S','-c',program],input=canonical(j),text=True,capture_output=True);self.assertEqual(r.returncode,0,r.stderr);self.assertEqual(r.stdout.strip(),'False')
    def test_false_literal(self):self.assertFalse(verify_job(self.job('false'))['truth'])
    def test_partial(self):self.assertIsNone(verify_job(self.job('partial-disjunction'))['truth'])
    def test_budget(self):self.assertIsNone(verify_job(self.job('budget'))['truth'])
    def test_collective(self):self.assertEqual(verify_job(self.job('collective'))['levels'],['compatible','compatible','incompatible'])
    def test_bound(self):self.assertTrue(verify_job(self.job('collective-lower-bound'))['bound_certified'])
    def test_invalid_bound(self):self.assertFalse(verify_job(self.job('invalid-bound'))['bound_certified'])
    def test_strict_bound(self):self.assertTrue(verify_job(self.job('strict-bound'))['strict'])
    def test_negative_weight(self):
        j=self.job('farkas');j['certificate']['branches'][0]['sos'][0]['weight']=-1
        with self.assertRaises(ValueError):verify_job(j)
    def test_bad_factor(self):
        j=self.job('farkas');j['certificate']['branches'][0]['sos'][0]['factors']=[999]
        with self.assertRaises(ValueError):verify_job(j)
    def test_bool_index(self):
        j=self.job('farkas');j['certificate']['branches'][0]['sos'][0]['factors']=[False]
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_square(self):
        j=self.job('farkas');j['certificate']['branches'][0]['sos'][0]['square']=ser(var(1,0))
        with self.assertRaises(ValueError):verify_job(j)
    def test_bad_multiplier(self):
        j=self.job('real-not-complex');j['certificate']['branches'][0]['ideal'][0]['multiplier']=ser(const(1,1))
        with self.assertRaises(ValueError):verify_job(j)
    def test_missing_branch(self):
        j=self.job('disjunction');j['certificate']['branches'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_unproved_branch(self):
        j=self.job('disjunction');j['certificate']['branches'][0]=None
        with self.assertRaises(ValueError):verify_job(j)
    def test_forged_summary(self):
        j=self.job('budget');j['summary']['truth']=False
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_formula(self):
        j=self.job('farkas');j['model']['formula']={'op':'true'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_bound(self):
        j=self.job('collective-lower-bound');j['model']['bound']='1/4'
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_profile(self):
        j=self.job('collective');j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_dynamic(self):
        j=self.job('dynamic-infeasible');j['model']['constraints'][0]['target']=0
        with self.assertRaises(ValueError):verify_job(j)
    def test_gram_negative_pivot(self):
        j=self.job('gram');j['certificate']['branches'][0]['gram'][0]['gram']['matrix']=[[1,2],[2,1]]
        with self.assertRaises(ValueError):verify_job(j)
    def test_gram_asymmetric(self):
        j=self.job('gram');j['certificate']['branches'][0]['gram'][0]['gram']['matrix']=[[1,2],[1,1]]
        with self.assertRaises(ValueError):verify_job(j)
    def test_gram_zero_pivot(self):
        j=self.job('gram');j['certificate']['branches'][0]['gram'][0]['gram']['matrix']=[[0,1],[1,1]]
        with self.assertRaises(ValueError):verify_job(j)
    def test_gram_shape(self):
        j=self.job('gram');j['certificate']['branches'][0]['gram'][0]['gram']['matrix']=[[1]]
        with self.assertRaises(ValueError):verify_job(j)
    def test_gram_psd(self):
        x,y=var(2,0),var(2,1);self.assertEqual(gram_poly(dict(basis=[ser(x),ser(y)],matrix=[[0,0],[0,1]]),2),times(y,y))
    def test_gram_rational(self):
        x,y=var(2,0),var(2,1);self.assertEqual(gram_poly(dict(basis=[ser(x),ser(y)],matrix=[['1/2','1/3'],['1/3','2/9']]),2),scale(times(plus(x,y,Q(2,3)),plus(x,y,Q(2,3))),Q(1,2)))
    def test_bad_witness(self):
        j=self.job('rational-feasible');j['certificate']['point']=[0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_cad_binding(self):
        j=self.job('alternating-false');j['certificate']['job']=self.job('alternating-true')['certificate']['job']
        with self.assertRaises(ValueError):verify_job(j)
    def test_quantifier_coverage(self):
        with self.assertRaises(ValueError):model(2,{'op':'true'},[dict(kind='exists',variables=[0])])
    def test_alternating_no_identity(self):
        j=self.job('alternating-false');j['certificate']={'method':'identity','branches':[]}
        with self.assertRaises(ValueError):verify_job(j)
    def test_dnf_negation(self):
        x=var(1,0);f={'op':'not','arg':disj(atom(x,'ge'),atom(x,'lt'))};B=dnf(1,f);self.assertEqual([r for p,r in B[0]],['lt','ge'])
    def test_dnf_constants(self):self.assertEqual(dnf(1,{'op':'not','arg':{'op':'false'}}),[[]])
    def test_dnf_cap(self):
        f=conj(*[disj({'op':'true'},{'op':'true'}) for _ in range(8)])
        with self.assertRaises(ValueError):dnf(1,f)
    def test_strict_lift(self):
        n,G,H=normalize(1,[(var(1,0),'gt')]);self.assertEqual(n,2);self.assertEqual(H[0],plus(times(var(2,0),times(var(2,1),var(2,1))),const(2,-1)))
    def test_disequality_lift(self):
        n,G,H=normalize(1,[(var(1,0),'ne')]);self.assertEqual(H[0],plus(times(var(2,0),var(2,1)),const(2,-1)))
    def test_wrong_point_dimension(self):
        j=self.job('rational-feasible');j['certificate']['point']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_float_weight(self):
        j=self.job('farkas');j['certificate']['branches'][0]['sos'][0]['weight']=1.0
        with self.assertRaises(ValueError):verify_job(j)
    def test_exact_support(self):self.assertEqual(exact_solution([const(1,-2)],[(0,)],[0]),[Q(1,2)])
    def test_reject_negative_support(self):self.assertIsNone(exact_solution([const(1,2)],[(0,)],[0]))
    def test_reject_residual(self):self.assertIsNone(exact_solution([var(1,0)],[(0,),(1,)],[0]))
    def test_no_approximation(self):
        j=self.job('farkas');j['certificate']['branches'][0]['sos'][0]['weight']='10000001/10000000'
        with self.assertRaises(ValueError):verify_job(j)
    def test_certificate_roundtrip(self):
        for name in ('farkas','gram','collective','alternating-false'):
            j=self.job(name);self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_rational_search_no_external(self):
        program='from mobs.infeasibility import *; x=var(1,0); j=infeasibility_certificate(1,atom(plus(times(x,x),const(1,1))),method="identity",search="rational"); assert verify(j)["truth"] is False'
        r=subprocess.run([sys.executable,'-S','-c',program],text=True,capture_output=True);self.assertEqual(r.returncode,0,r.stderr)
    def test_algebraic_bound(self):self.assertTrue(verify_job(self.job('irrational-bound'))['bound_certified'])
    def test_algebraic_root_binding(self):
        j=self.job('irrational-bound');j['model']['bound']['root']=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_algebraic_root_invalid(self):
        with self.assertRaises(ValueError):bound_value(dict(polynomial=[-2,0,1],root=3))
    def test_rational_basis_budget(self):
        x=var(1,0);j=infeasibility_certificate(1,atom(plus(times(x,x),const(1,1))),method='identity',search='rational',max_bases=1);self.assertIsNone(verify_job(j)['truth'])
    def test_extended_square_dictionary(self):
        C,D=columns(1,[],[],2,100,square_height=2,square_terms=2);x=var(1,0);p=plus(x,const(1,2));self.assertIn(times(p,p),C)
