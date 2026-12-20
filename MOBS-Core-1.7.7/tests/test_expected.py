import unittest,copy
from fractions import Fraction as Q
from mobs.expected import expected_cost,expected_discounted_cost
from mobs.expected_benchmark import optional,asymmetric,jobs
from mobs.dynamic_benchmark import reveal_after,reveal_before,leaf
from mobs.infinite_benchmark import blind
from mobs.verify import verify_job
from mobs.verify_expected import evaluate,policy_values,lower
from mobs.expected_contract import from_job

class Expected(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs();cls.r={k:verify_job(v) for k,v in cls.jobs.items()}
    def test_frontier(self):
        for b in [Q(0),Q(1,4),Q(1,2),Q(3,4),Q(1)]:
            self.assertEqual(self.r['expected/reveal-'+str(b)]['bounds'],[(1-b)/2]*2)
    def test_path_difference(self):self.assertEqual(self.r['expected/hard-path']['bounds'],[Q(1,2)]*2)
    def test_infeasible(self):self.assertEqual(self.r['expected/forced-infeasible']['violation_lower'],Q(1,2))
    def test_structural(self):self.assertEqual(self.r['expected/structural-infeasible']['status'],'infeasible')
    def test_asymmetric(self):self.assertEqual(self.r['expected/asymmetric']['expected_cost'],[Q(1,4),Q(1,8)])
    def test_tight_other_scenario(self):
        v=verify_job(expected_cost(asymmetric(),[0,1],expected_budget=['1/8','1/2']));self.assertEqual(v['expected_cost'],[Q(1,8),Q(1,16)]);self.assertGreater(v['bounds'][0],Q(7,20))
    def test_moving(self):self.assertEqual(self.r['expected/moving-context']['bounds'],[0,0])
    def test_aging(self):self.assertEqual(self.r['expected/aging']['bounds'],[Q(1,4)]*2)
    def test_mixtures(self):self.assertEqual(self.r['expected/initial-mixtures']['bounds'],[Q(1,7)]*2)
    def test_infinite_infeasible(self):self.assertEqual(self.r['expected-infinite/forced-infeasible']['violation_lower'],1)
    def test_infinite_reset(self):self.assertEqual(self.r['expected-infinite/reset']['bounds'],[1,1])
    def test_infinite_constant(self):self.assertEqual(self.r['expected-infinite/constant-target']['expected_cost'],[Q(2,3)]*2)
    def test_infinite_intervals(self):
        for h in [1,2,3]:
            v=self.r[f'expected-infinite/reveal-h{h}'];self.assertEqual(v['status'],'interval');self.assertLessEqual(v['bounds'][0],Q(3,4));self.assertEqual(v['bounds'][1],Q(3,4))
    def test_reject_negative_multiplier(self):
        o=copy.deepcopy(self.jobs['expected/reveal-1/2']);o['certificate']['multipliers'][0]=-1
        with self.assertRaises(ValueError):verify_job(o)
    def test_reject_prior(self):
        o=copy.deepcopy(self.jobs['expected/reveal-1/2']);o['certificate']['prior']=[1,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_reject_policy_over_budget(self):
        o=copy.deepcopy(self.jobs['expected/reveal-1/2']);o['certificate']['policy'][0]=[0,0,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_reject_report(self):
        o=copy.deepcopy(self.jobs['expected/reveal-1/2']);o['certificate']['evaluation']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(o)
    def test_reject_infeasibility(self):
        o=copy.deepcopy(self.jobs['expected/forced-infeasible']);o['expected_budget']=[1,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_reject_discounted_cost(self):
        o=copy.deepcopy(self.jobs['expected-infinite/reset']);o['expected_budget']=[1,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_unresolved(self):
        o=copy.deepcopy(self.jobs['expected/reveal-1/2']);_,model=from_job(o);c=o['certificate'];c['mode']='unresolved';c['policy']=None;c['evaluation']=evaluate(model,c);self.assertEqual(verify_job(o)['bounds'],[Q(1,4),None])
    def test_pure_policy_enumeration(self):
        import itertools
        o=self.jobs['expected/asymmetric'];_,m=from_job(o);c=o['certificate'];p=c['prior'];u=c['multipliers'];B=m[2]
        vals=[]
        for ix in itertools.product(*(range(len(ch)) for ch in m[0])):
            pol=[[int(j==k) for j in range(len(ch))] for k,ch in zip(ix,m[0])];r,cost=policy_values(m,pol);vals.append(sum(x*y for x,y in zip(p,r))+sum(x*(y-z) for x,y,z in zip(u,cost,B)))
        self.assertEqual(min(vals),lower(m,p,u))
    def test_bad_budget(self):
        with self.assertRaises(ValueError):expected_cost(optional(),[0,1],expected_budget=-1)
        with self.assertRaises(ValueError):expected_cost(optional(),[0,1],expected_budget=[1])
    def test_zero_discount(self):
        v=verify_job(expected_discounted_cost(blind([[1,0],[0,1]],1),[0,1],expected_budget=1,discount=0));self.assertEqual(v['bounds'],[Q(1,2)]*2);self.assertEqual(v['expected_cost'],[1,1])
