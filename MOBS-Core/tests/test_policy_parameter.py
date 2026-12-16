import copy,unittest
from fractions import Fraction as Q
from unittest.mock import patch
from mobs.policy_parameter_benchmark import jobs,gap,bilinear,fsc_gap,collective
from mobs.policy_parameter import policy_parameter_average,policy_parameter_fixed,fsc_parameter_average,policy_parameter_guarantee
from mobs.policy_parameter_contract import model,base_model,fsc_compile,vertices_for,pieces_of
from mobs.polynomial_average_contract import rational_truth,fixed
from mobs.exact_real_contract import var,const,atom,ser,scale
from mobs.verify import verify_job
from mobs.protocol import canonical

class JointPolicyParameterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs()
    def r(self,k):return self.jobs['policy-parameter/'+k]['summary']
    def v(self,k,order):return self.r(k)['values'][order]['value']
    def val(self,k,order,v):self.assertEqual(self.v(k,order),{'rational':Q(v)})
    def test_replay(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.run',side_effect=AssertionError('SMT prohibited')):
            self.val('nonconvex-gap','robust','1/2');self.assertEqual(verify_job(self.jobs['policy-parameter/nonconvex-gap'])['exact'],4)
    def test_gap_cooperative(self):self.val('nonconvex-gap','cooperative',0)
    def test_gap_robust(self):self.val('nonconvex-gap','robust','1/2')
    def test_gap_informed(self):self.val('nonconvex-gap','informed','1/4')
    def test_bilinear(self):
        self.val('bilinear','robust','1/2');self.val('bilinear','informed','1/2')
    def test_nonattained(self):
        self.val('nonattainment','robust',0);self.assertEqual(self.r('nonattainment')['values']['robust']['attainment'],'not_attained')
    def test_inner_outer_attainment(self):self.assertEqual(self.r('nonattainment')['values']['informed']['attainment'],'attained')
    def test_irrational(self):self.assertEqual(self.v('irrational','cooperative'),{'polynomial':[-1,2,1],'root':2})
    def test_cvar(self):
        self.val('absorption-cvar','robust',0);self.val('absorption-cvar','informed',0)
    def test_tail(self):self.val('absorption-tail','robust',0)
    def test_empty_policy(self):self.assertEqual(self.r('empty-policy')['status'],'infeasible')
    def test_empty_nature(self):self.assertEqual(self.r('empty-nature')['status'],'infeasible')
    def test_invalid(self):self.assertEqual(self.r('invalid-kernel')['status'],'invalid_kernel')
    def test_budget(self):self.assertEqual(self.r('budget')['status'],'unknown');self.assertEqual(self.r('budget')['exact'],0)
    def test_open_policy(self):self.assertEqual(self.r('open-policy')['values']['robust']['attainment'],'not_attained')
    def test_fsc_gap(self):self.val('fsc-gap','robust','1/2')
    def test_unrestricted_no_feedback(self):
        r=self.r('fsc-gap')['unrestricted_history'];self.assertEqual(r['lower'],r['upper']);self.assertEqual(r['upper'],{'rational':Q(1,2)})
    def test_fsc_fixed(self):self.val('fsc-fixed','cooperative','1/4');self.assertNotIn('unrestricted_history',self.r('fsc-fixed'))
    def test_memory_update(self):self.val('fsc-memory-update','robust','1/2')
    def test_hidden(self):self.val('fsc-hidden','robust','1/2');self.assertNotIn('unrestricted_history',self.r('fsc-hidden'))
    def test_reveal(self):self.val('fsc-informed','robust',0);self.assertEqual(self.r('fsc-informed')['unrestricted_history']['lower'],{'rational':Q(0)})
    def test_invalid_unused_action(self):self.assertEqual(self.r('fsc-invalid-unused-action')['status'],'invalid_kernel')
    def test_guarantee(self):
        f=self.r('guarantee-optimum')['formula'];self.assertTrue(rational_truth(f,[Q(1,2)]));self.assertFalse(rational_truth(f,[Q(49,100)]))
    def test_impossible_guarantee(self):self.assertEqual(self.r('guarantee-impossible')['formula'],{'op':'false'})
    def test_algebraic_guarantee(self):
        f=self.r('guarantee-algebraic')['formula'];self.assertTrue(rational_truth(f,[Q(1,2)]));self.assertFalse(rational_truth(f,[Q(0)]))
    def test_fixed(self):self.assertEqual(self.r('fixed')['value'],Q(1,4))
    def test_profile(self):self.assertEqual(self.r('profile')['levels'],[{'rational':Q(0)},{'rational':Q(1,2)}])
    def test_collective(self):
        r=self.r('collective');self.assertEqual(r['levels'],[{'rational':Q(0)},{'rational':Q(1,2)},{'rational':Q(2,3)}]);self.assertEqual(r['collective_excess'],{'rational':Q(1,6)})
    def test_positive_infinity(self):self.assertEqual(self.r('positive-unbounded')['values']['robust']['direction'],'positive')
    def test_negative_infinity(self):self.assertEqual(self.r('negative-unbounded')['values']['informed']['direction'],'negative')
    def test_tampered_value(self):
        j=copy.deepcopy(self.jobs['policy-parameter/bilinear']);j['summary']['values']['robust']['value']={'rational':Q(0)}
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_certificate(self):
        j=copy.deepcopy(self.jobs['policy-parameter/bilinear']);j['certificate']['orders']['robust']['reduction']['vertices'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_partition(self):
        j=copy.deepcopy(self.jobs['policy-parameter/nonattainment']);j['certificate']['partition']['strata'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_invalid_dimensions(self):
        with self.assertRaises(ValueError):policy_parameter_average(**(gap()|dict(policy_dimension=0)))
    def test_invalid_order(self):
        with self.assertRaises(ValueError):policy_parameter_average(**(gap()|dict(orders=['wrong'])))
    def test_invalid_fixed_row(self):
        with self.assertRaises(ValueError):fsc_parameter_average(**fsc_gap(),action_rows=[[[1,1]]])
    def test_point_outside(self):
        with self.assertRaises(ValueError):policy_parameter_fixed(model(**gap()),[2],[0])
    def test_joint_fixed_grid(self):
        m=model(**gap())
        for p in map(Q,['0','1/4','1/2','3/4','1']):
            for t in map(Q,['0','1/4','1/2','3/4','1']):self.assertEqual(policy_parameter_fixed(m,[p],[t])['summary']['value'],p*t*t+(1-p)*(1-t)**2)
    def test_reduction_conservative(self):
        m=model(**gap());_,ps,_,_=pieces_of(m);self.assertEqual(len(vertices_for(m,ps,'parameter','robust')[0]),2)
        # Negating the payoff invalidates the convex-in-nature shortcut.
        m=model(**(gap()|dict(rewards=[[ser(scale(__import__('mobs.exact_real_contract',fromlist=['poly']).poly(gap()['rewards'][0][0],2),-1))]])));_,ps,_,_=pieces_of(m);self.assertIsNone(vertices_for(m,ps,'parameter','robust')[0])

if __name__=='__main__':unittest.main()
