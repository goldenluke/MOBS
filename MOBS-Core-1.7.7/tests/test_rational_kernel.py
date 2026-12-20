"""Exact rational-kernel controls and certificate mutation tests."""
import unittest,copy
from fractions import Fraction as Q
from unittest.mock import patch
from mobs.rational_kernel import *
from mobs.rational_kernel_benchmark import jobs, two_state, removable, absorbing, sign_changing, game, rational_nonattainment
from mobs.rational_kernel_contract import rational_truth
from mobs.exact_real_contract import var,const,ser,atom
from mobs.verify import verify_job
from mobs.protocol import canonical

class RationalKernelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs()
    def job(self,k):return copy.deepcopy(self.jobs['rational-kernel/'+k])
    def result(self,k):return self.jobs['rational-kernel/'+k]['summary']
    def interval(self,k,l,u):
        s=self.result(k);self.assertEqual(s['minimum']['value'],{'rational':Q(l)});self.assertEqual(s['maximum']['value'],{'rational':Q(u)})
    def test_replay_all(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
    def test_average(self):self.interval('rational-average',0,Q(1,3))
    def test_discount(self):self.interval('rational-discounted',0,Q(1,5))
    def test_fixed(self):self.assertEqual(self.result('rational-fixed')['value'],Q(1,4))
    def test_fixed_discount(self):self.assertEqual(self.result('rational-discounted-fixed')['value'],Q(1,7))
    def test_negative_den(self):self.interval('negative-denominator',0,Q(1,3))
    def test_cancelled_pole(self):self.assertEqual(self.result('removable-reject')['status'],'undefined_kernel')
    def test_exclude(self):self.interval('removable-exclude',1,1)
    def test_exclusion_empty(self):self.assertEqual(self.result('all-poles-excluded')['status'],'infeasible')
    def test_reward_pole(self):self.assertEqual(self.result('pole-in-reward')['status'],'undefined_kernel')
    def test_unbounded(self):
        r=self.result('unbounded-reward');self.assertEqual(r['maximum']['status'],'unbounded');self.assertEqual(r['minimum']['attainment'],'not_attained')
    def test_pole_nonattainment(self):self.interval('nonattained-at-pole',0,1);self.assertEqual(self.result('nonattained-at-pole')['minimum']['attainment'],'not_attained')
    def test_invalid(self):self.assertEqual(self.result('invalid-negative')['status'],'invalid_kernel')
    def test_row(self):self.assertEqual(self.result('invalid-row-sum')['status'],'invalid_kernel')
    def test_initial(self):self.assertEqual(self.result('invalid-initial')['status'],'invalid_kernel')
    def test_directional_open(self):
        self.interval('directional-open',0,1);r=self.result('directional-open');self.assertEqual(r['minimum']['attainment'],'not_attained');self.assertEqual(r['maximum']['attainment'],'not_attained')
    def test_punctured(self):
        self.interval('directional-punctured',0,1);r=self.result('directional-punctured');self.assertEqual(r['minimum']['attainment'],'attained');self.assertEqual(r['maximum']['attainment'],'attained')
    def test_irrational(self):self.assertEqual(self.result('irrational')['maximum']['value'],{'polynomial':[2,-4,1],'root':1})
    def test_mean(self):self.interval('absorbing-mean',0,Q(1,2))
    def test_cvar(self):self.interval('absorbing-cvar',0,1)
    def test_tail(self):self.interval('absorbing-tail',0,Q(1,2))
    def test_excess(self):self.interval('absorbing-excess',0,Q(1,4))
    def test_strict_atom(self):self.interval('strict-tail-atom',0,0)
    def test_empty(self):self.assertEqual(self.result('empty')['status'],'infeasible')
    def test_budget(self):self.assertEqual(self.result('budget')['status'],'unknown')
    def test_sign_changes(self):self.interval('sign-changing',-1,1)
    def test_support_nonattainment(self):self.interval('nonattained-support',0,1);self.assertEqual(self.result('nonattained-support')['minimum']['attainment'],'not_attained')
    def test_joint(self):
        v=self.result('joint')['values'];self.assertEqual([v[k]['value']['rational'] for k in ('cooperative','robust','informed')],[0,Q(1,3),Q(1,3)])
    def test_joint_guarantee(self):
        f=self.result('joint-guarantee')['formula'];self.assertTrue(rational_truth(f,[Q(1,3)]));self.assertFalse(rational_truth(f,[Q(1,2)]));self.assertFalse(rational_truth(f,[Q(0)]))
    def test_joint_pole(self):self.assertEqual(self.result('joint-undefined')['status'],'undefined_kernel')
    def test_joint_budget(self):self.assertEqual(self.result('joint-nonconvex-budget')['status'],'unknown')
    def test_guard_tamper(self):
        j=self.job('removable-exclude');j['certificate']['denominator_guards']={'op':'true'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_support_tamper(self):
        j=self.job('rational-average');j['certificate']['strata'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_optimum_tamper(self):
        j=self.job('irrational');j['summary']['maximum']['value']['root']=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_den_tamper(self):
        j=self.job('rational-average');j['model']['transitions'][0][0]['denominator']=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_pole_fixed(self):
        with self.assertRaises(ValueError):rational_kernel_fixed(point=[0],**removable())
    def test_zero_den(self):
        m=removable();m['transitions']=[[ratio(1,0)]]
        with self.assertRaises(ValueError):rational_kernel_average(**m)
    def test_fixed_independent_grid(self):
        for k in range(11):
            x=Q(k,10);m=two_state();r=rational_kernel_fixed(point=[x],**m)['summary'];self.assertEqual(r['value'],x/(1+2*x))
            r=rational_kernel_fixed(point=[x],discount='1/2',**m)['summary'];self.assertEqual(r['value'],x/(2+3*x))
    def test_fixed_support_jump(self):
        self.assertEqual(rational_kernel_fixed(point=[0],**rational_nonattainment())['summary']['value'],1)
        self.assertEqual(rational_kernel_fixed(point=['1/4'],**rational_nonattainment())['summary']['value'],Q(1,5))
    def test_optimizer_region(self):
        f=self.result('rational-average')['optimizer_regions']['maximum'];self.assertTrue(any(rational_truth(a['formula'],[Q(1)]) for a in f));self.assertFalse(any(rational_truth(a['formula'],[Q(1,2)]) for a in f))
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.backend',side_effect=AssertionError('Z3 forbidden')):
            verify_job(self.job('rational-average'));verify_job(self.job('joint-guarantee'))
    def test_beta_zero(self):
        r=rational_kernel_discounted(discount=0,**two_state())['summary'];self.assertEqual(r['maximum']['value'],{'rational':Q(0)})
    def test_invalid_discount(self):
        with self.assertRaises(ValueError):rational_kernel_discounted(discount=1,**two_state())
    def test_cvar_discount_rejected(self):
        with self.assertRaises(ValueError):rational_kernel_discounted(criterion='limit_cvar',**two_state())
    def test_joint_domain_not_restricted(self):
        m=game();m['rewards']=[[ratio(1,ser(var(2,0)))]];self.assertEqual(rational_kernel_synthesis(**m)['summary']['status'],'undefined_kernel')

if __name__=='__main__':unittest.main()
