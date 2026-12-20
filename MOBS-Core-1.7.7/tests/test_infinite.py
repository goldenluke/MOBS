import copy,unittest
from fractions import Fraction as Q
from mobs.infinite import infinite
from mobs.infinite_benchmark import jobs,blind,reveal_after,reveal_before,memory
from mobs.verify import verify_job
from mobs.infinite_contract import contract
from mobs.verify_infinite import tail_values
from mobs.protocol import canonical
import json

class Infinite(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs()
    def report(self,k):return verify_job(self.jobs['infinite/'+k])
    def test_static_prefix(self):
        b=Q(3,4);last=0
        for H in [1,2,4,8,16]:
            r=self.report('blind-static-'+str(H));self.assertEqual(r['bounds'],[2*(1-b**H),2]);self.assertEqual(r['gap'],2*b**H);self.assertGreater(r['bounds'][0],last);last=r['bounds'][0]
    def test_iid_reset(self):self.assertEqual(self.report('iid-reset')['bounds'],[2,2])
    def test_timing(self):
        self.assertEqual(self.report('reveal-after')['bounds'],[Q(1,2)]*2);self.assertEqual(self.report('reveal-before')['bounds'],[Q(5,4)]*2)
    def test_tail_genie(self):
        r=self.report('reveal-before');self.assertEqual(r['stage_floor'],Q(1,4));self.assertEqual(r['tail_lower'],Q(3,4));self.assertEqual(r['truncated_dual'],Q(1,2))
    def test_zero_discount(self):self.assertEqual(self.report('zero-discount')['bounds'],[Q(1,2)]*2)
    def test_cost(self):self.assertEqual(self.report('constant-target-cost')['bounds'],[Q(2,3)]*2)
    def test_heterogeneous(self):self.assertEqual(self.report('heterogeneous')['bounds'],[Q(7,10)]*2)
    def test_action_choice(self):self.assertEqual(self.report('action-choice')['bounds'],[Q(11,16),Q(3,4)])
    def test_tail_equations(self):
        P=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]]
        for factory,want in [(reveal_after,Q(0)),(reveal_before,Q(3,4))]:
            A,g,s,I,b,gamma,H,custom,C=contract(factory(P),[0,1],None,None,'3/4',0,1,memory());v=tail_values(A,g,s,b,gamma,C);self.assertEqual(v[-2][0],want);self.assertEqual(v[-2][1],want+1)
    def test_invalid_discount(self):
        for b in [-1,1,2]:
            with self.assertRaises(ValueError):infinite(blind([[1]]),[0],discount=b)
    def test_invalid_kernel(self):
        with self.assertRaises(ValueError):infinite(blind([[2,0],[0,1]]),[0,1])
    def test_invalid_initial(self):
        with self.assertRaises(ValueError):infinite(blind([[1,0],[0,1]]),[0,1],initial=[[1,1]])
    def test_invalid_controller(self):
        with self.assertRaises(ValueError):infinite(blind([[1]]),[0],controllers=[dict(initial=0,memory=[dict(action='a',estimate=0,next={'*':1})])])
    def test_tree_limit(self):
        with self.assertRaises(ValueError):infinite(reveal_after([[1,0],[0,1]]),[0,1],horizon=24)
    def test_tamper_policy(self):
        o=copy.deepcopy(self.jobs['infinite/reveal-after']);o['certificate']['policy'][0]=[0,0]
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_prior(self):
        o=copy.deepcopy(self.jobs['infinite/reveal-after']);o['certificate']['prior']=[1,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_bounds(self):
        for field in ['D','U','stage_floor','tail_bound','tail_values']:
            o=copy.deepcopy(self.jobs['infinite/reveal-after']);o['certificate']['evaluation'][field]=0
            if field=='stage_floor':o['certificate']['evaluation'][field]=1
            with self.assertRaises(ValueError):verify_job(o)
    def test_serialized(self):
        for j in self.jobs.values():self.assertEqual(verify_job(j),verify_job(json.loads(canonical(j))))
    def test_bound_contains_analytic(self):
        r=self.report('blind-static-16');self.assertLessEqual(r['bounds'][0],2);self.assertGreaterEqual(r['bounds'][1],2);self.assertLessEqual(r['gap'],r['tail_bound'])
    def test_one_state(self):
        j=infinite({'a':{'cost':2,'outcomes':{'x':[[1]]}},'b':{'cost':1,'outcomes':{'x':[[1]]}}},[3],gamma='1/2',discount='1/2',horizon=2);self.assertEqual(verify_job(j)['bounds'],[1,1])
