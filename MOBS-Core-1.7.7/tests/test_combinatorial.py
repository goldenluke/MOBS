import copy,itertools,unittest
from fractions import Fraction as Q
from mobs.combinatorial import optimize,transform
from mobs.verify import verify_job
from mobs.core import solve

class Combinatorial(unittest.TestCase):
    def setUp(self):
        self.O=list(itertools.product(range(2),repeat=2));self.K=[[int(i==j) for j in range(4)] for i in range(4)];self.g=[0,1,1,0]
    def selection(self,**kw):
        return optimize(self.K,self.g,[Q(3,2),Q(5,2)],kw.pop('budget',4),outcomes=self.O,**kw)
    def intervention(self,**kw):
        return optimize([[1,0],[1,0],[0,1],[0,1]],[0,1,0,1],[Q(2,3),Q(5,3)],kw.pop('budget',3),operation='intervention',**kw)
    def test_xor_budget(self):
        self.assertEqual(verify_job(self.selection(budget=3,reference=True))['bounds'],[Q(1,2)]*2)
        self.assertEqual(verify_job(self.selection())['bounds'],[0,0])
    def test_min_cost(self):
        r=verify_job(self.selection(objective='cost',threshold=0,reference=True));self.assertEqual(r['bounds'],[4,4]);self.assertEqual(r['selected'],[0,1])
    def test_infeasible(self):
        r=verify_job(self.selection(budget=3,objective='cost',threshold=0));self.assertEqual(r['status'],'infeasible');self.assertEqual(r['bounds'],[None,None])
    def test_intervention(self):
        self.assertEqual(verify_job(self.intervention(budget=2))['bounds'],[Q(1,2)]*2)
        self.assertEqual(verify_job(self.intervention(objective='cost',threshold=0))['bounds'],[Q(7,3)]*2)
    def test_non_submodular_selection(self):
        risks=[solve(transform(self.K,J,'selection',self.O),self.g)['U'] for J in [(),(0,),(1,),(0,1)]]
        self.assertEqual(risks,[Q(1,2),Q(1,2),Q(1,2),0])
    def test_non_submodular_intervention(self):
        K=[[1,0],[1,0],[0,1],[0,1]];g=[0,1,0,1]
        risks=[solve(transform(K,J,'intervention'),g)['U'] for J in [(),(0,),(1,),(0,1)]]
        self.assertEqual(risks,[Q(1,2),Q(1,2),Q(1,2),0])
    def test_dependent_joint(self):
        O=[(0,0),(0,1),(1,0),(1,1)];K=[[Q(1,2),0,0,Q(1,2)],[0,Q(1,2),Q(1,2),0]]
        self.assertEqual(verify_job(optimize(K,[0,1],[1,1],1,outcomes=O))['bounds'],[Q(1,2)]*2)
        self.assertEqual(verify_job(optimize(K,[0,1],[1,1],2,outcomes=O))['bounds'],[0,0])
    def test_zero_budget(self):
        self.assertEqual(verify_job(self.selection(budget=0))['selected'],[])
    def test_step_limit(self):
        r=verify_job(self.selection(max_steps=1));self.assertEqual(r['status'],'interval');self.assertEqual(r['bounds'],[0,Q(1,2)])
        r=verify_job(self.selection(max_steps=0));self.assertEqual(r['bounds'],[0,None]);self.assertEqual(r['status'],'interval')
    def test_threshold_equality(self):
        r=verify_job(self.selection(objective='cost',threshold=Q(1,2)));self.assertEqual(r['bounds'],[0,0])
    def test_input_contract(self):
        for kw in [dict(costs=[0,1]),dict(costs=[1,-1]),dict(budget=-1),dict(outcomes=self.O[:-1]),dict(outcomes=[(0,0)]*4),dict(objective='cost'),dict(max_steps=-1)]:
            args=dict(K=self.K,g=self.g,costs=[1,1],budget=2,outcomes=self.O);args.update(kw)
            with self.assertRaises(ValueError):optimize(**args)
    def test_tamper_bound(self):
        x=self.selection();x['steps'][0]['master_bound']=1
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_candidate(self):
        x=self.selection();x['steps'][0]['selected']=[0]
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_prior(self):
        x=self.selection();x['steps'][0]['cert']['p'][0]+=1
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_summary(self):
        x=self.intervention();x['upper']=Q(1,5)
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_coverage(self):
        x=self.selection(reference=True);x['reference'].pop()
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_termination(self):
        x=self.selection();x['steps'].pop();x['status']='interval'
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_transformation(self):
        x=self.intervention();x['steps'][0]['cert']['K'][0]=[0,1]+[0]*4
        with self.assertRaises(ValueError):verify_job(x)
