import unittest,copy
from fractions import Fraction as Q
from mobs.algebraic import polynomial_bound,algebraic_robust
from mobs.algebraic_benchmark import polynomial_models,robust_models
from mobs.algebraic_certificate import psd,verify_gram,equalities
from mobs.algebraic_propose import propose_gram,reconstruct
from mobs.multidimensional_contract import parse_poly,evaluate,const,add
from mobs.multidimensional_benchmark import term as t
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads

class Algebraic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.P={k:polynomial_bound(**v) for k,v in polynomial_models().items()}
        cls.R={k:algebraic_robust(**v) for k,v in robust_models().items()}
    def test_psd_singular(self):self.assertTrue(psd([[1,2],[2,4]]))
    def test_psd_zero(self):self.assertTrue(psd([[0,0],[0,1]]))
    def test_psd_nondd(self):self.assertTrue(psd([[1,2,3],[2,4,6],[3,6,9]]))
    def test_indefinite(self):
        with self.assertRaises(ValueError):psd([[1,2],[2,1]])
    def test_zero_pivot(self):
        with self.assertRaises(ValueError):psd([[0,1],[1,2]])
    def test_asymmetric(self):
        with self.assertRaises(ValueError):psd([[1,0],[1,1]])
    def test_ideal(self):self.assertEqual(self.P['parabolic-ideal']['summary']['bounds'],[0,0])
    def test_triangle(self):self.assertEqual(self.P['triangle']['summary']['bounds'],[Q(1,4)]*2)
    def test_line(self):self.assertTrue(self.P['line-variety']['proof']['terms']['ideal'])
    def test_dense(self):
        self.assertEqual(self.P['dense-gram']['summary']['bounds'],[Q(1,4)]*2)
        self.assertGreater(self.P['dense-gram']['summary']['bernstein_upper'],Q(1,4))
    def test_quartic(self):self.assertEqual(self.P['quartic-square']['summary']['bounds'],[Q(1,4)]*2)
    def test_disconnected(self):self.assertEqual(self.P['disconnected']['summary']['bounds'],[Q(3,16)]*2)
    def test_irrational(self):
        L,U=self.P['irrational-maximum']['summary']['bounds'];self.assertLess(L*L,Q(4,27));self.assertGreater(U*U,Q(4,27))
    def test_three_parameters(self):self.assertEqual(self.P['three-parameters']['summary']['bounds'],[Q(1,4)]*2)
    def test_robust_line(self):self.assertEqual(self.R['line']['summary']['bounds'],[Q(1,4)]*2)
    def test_robust_vector(self):self.assertEqual(self.R['vector-line']['summary']['bounds'],[Q(1,2)]*2)
    def test_robust_parabola(self):self.assertEqual(self.R['parabola']['summary']['bounds'],[Q(1,4)]*2)
    def test_budget(self):self.assertEqual(self.R['budget-tight']['summary']['bounds'],[0,0])
    def test_infeasibility(self):self.assertEqual(self.R['budget-infeasible']['summary']['status'],'infeasible')
    def test_signed_kernel(self):self.assertEqual(self.R['signed-ideal-kernel']['summary']['bounds'],[0,0])
    def test_serialization(self):
        for j in list(self.P.values())+list(self.R.values()):self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
    def test_mutated_gram(self):
        j=copy.deepcopy(self.P['dense-gram']);j['proof']['terms']['gram'][0]['matrix'][0][0]=-1
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutated_identity(self):
        j=copy.deepcopy(self.P['dense-gram']);j['proof']['upper']+=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_inequality_not_ideal(self):
        j=copy.deepcopy(self.P['parabolic-ideal']);j['model']['constraints'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutated_policy_proof(self):
        j=copy.deepcopy(self.R['line']);j['subproblems']['0']['positivity_proofs'][0][0]['upper']=0
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutated_probability(self):
        j=copy.deepcopy(self.R['signed-ideal-kernel']);j['model']['probability_proofs'][0]['terms']['ideal'][0]['multiplier'][0]['coefficient']=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_exact_reconstruction(self):
        self.assertEqual(reconstruct([[Q(2),Q(3)]],[Q(1)],[.2,.2],10),[Q(1,5),Q(1,5)])
    def test_reconstruction_inconsistent(self):self.assertIsNone(reconstruct([[Q(1)],[Q(1)]],[Q(1),Q(2)],[1.],10))
    def test_no_false_certificate(self):self.assertIsNone(propose_gram({(0,):Q(-1)},[],1,1))
    def test_no_feasible_seed(self):
        with self.assertRaises(ValueError):polynomial_bound([t((1,),1)],1,equalities=[[t((1,),1),t((0,),-1)]],seeds=[[0]])
    def test_summary_tampering(self):
        j=copy.deepcopy(self.P['triangle']);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_random_psd(self):
        from random import Random
        r=Random(619)
        for n in range(1,9):
            for _ in range(8):
                A=[[Q(r.randint(-4,4),r.randint(1,5)) for j in range(n)] for i in range(n)]
                self.assertTrue(psd([[sum(x*y for x,y in zip(a,b)) for b in A] for a in A]))

if __name__=='__main__':unittest.main()
