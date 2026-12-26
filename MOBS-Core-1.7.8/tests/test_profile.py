import copy,unittest
from fractions import Fraction as Q
from mobs.adaptive_profile import adaptive_profile
from mobs.profile_benchmark import jobs,collision,budget_conflict
from mobs.dynamic_benchmark import leaf
from mobs.verify import verify_job
from mobs.verify_profile import levels,summarize
from mobs.protocol import canonical,json_loads
from mobs.expected_contract import from_job
from mobs.verify_expected import evaluate

class AdaptiveProfile(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k:verify_job(v) for k,v in cls.jobs.items()}
    def get(self,k):return self.r['adaptive-profile/'+k]
    def vals(self,k):return [v['bounds'] for v in self.get(k)['levels']]
    def test_collision(self):
        for n in (4,6):
            self.assertEqual(self.vals('collision-'+str(n)),[[0,0]]*(n-1)+[[Q(1,n)]*2]);self.assertEqual(self.get('collision-'+str(n))['critical_order'],[n,n]);self.assertEqual(self.get('collision-'+str(n))['pair_global_discordance'],'certified')
    def test_coverage(self):self.assertEqual(self.get('collision-6')['subfamilies'],63)
    def test_context_gain(self):self.assertEqual(self.get('context')['profile_gain'],[[0,0]]*3+[[Q(1,4)]*2])
    def test_context_critical(self):self.assertEqual(self.get('context')['critical_order'],[1,1]);self.assertEqual(self.get('context')['open_loop']['critical_order'],[4,4])
    def test_moving(self):self.assertEqual(self.vals('moving-context'),[[0,0]]+[[Q(1,8)]*2]*3)
    def test_dependent(self):self.assertEqual(self.get('dependent')['profile_gain'][-1],[Q(77,5200)]*2)
    def test_aging(self):self.assertEqual(self.vals('aging'),[[Q(1,4)]*2]*2);self.assertEqual(self.get('aging')['critical_order'],[1,1])
    def test_fixed_infeasible(self):self.assertEqual(self.get('no-common')['open_loop']['infeasibility_order'],[1,1]);self.assertEqual(self.get('no-common')['profile_gain'],[None,None])
    def test_expected(self):self.assertEqual(self.vals('expected'),[[0,0],[Q(3,8)]*2])
    def test_conflict(self):self.assertEqual(self.get('budget-conflict')['infeasibility_order'],[2,2]);self.assertEqual(self.get('budget-conflict')['levels'][-1]['status'],'infeasible');self.assertEqual(self.get('budget-conflict')['pair_global_discordance'],'excluded')
    def test_infinite_interval(self):self.assertEqual(self.vals('infinite'),[[0,0],[Q(7,8),2]])
    def test_discounted(self):self.assertEqual(self.vals('discounted-budget'),[[Q(1,2)]*2,[1,1]])
    def test_mixtures(self):self.assertEqual(self.vals('mixtures'),[[Q(1,3)]*2,[Q(1,2)]*2,[Q(1,2)]*2]);self.assertTrue(self.get('mixtures')['dual_support_transfers'])
    def test_round_trip(self):
        for o in self.jobs.values():self.assertEqual(canonical(verify_job(json_loads(canonical(o)))),canonical(o['summary']))
    def test_missing(self):
        o=copy.deepcopy(self.jobs['adaptive-profile/context']);del o['subproblems']['0,1']
        with self.assertRaises(ValueError):verify_job(o)
    def test_alignment(self):
        o=copy.deepcopy(self.jobs['adaptive-profile/aging']);o['subproblems']['0']=o['subproblems']['1']
        with self.assertRaises(ValueError):verify_job(o)
    def test_budget_alignment(self):
        o=copy.deepcopy(self.jobs['adaptive-profile/expected']);o['subproblems']['0']['expected_budget']=[Q(3,4)]
        with self.assertRaises(ValueError):verify_job(o)
    def test_summary(self):
        o=copy.deepcopy(self.jobs['adaptive-profile/collision-4']);o['summary']['critical_order']=[1,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_policy(self):
        o=copy.deepcopy(self.jobs['adaptive-profile/context']);o['subproblems']['0,1']['certificate']['prior']=[1,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_comparison_missing(self):
        o=copy.deepcopy(self.jobs['adaptive-profile/context']);del o['subproblems']['0,1']['open_loop']
        with self.assertRaises(ValueError):verify_job(o)
    def test_interval_propagation(self):
        a,b,c=map(frozenset,[(0,),(1,),(0,1)]);r,v,t=levels({a:(Q(0),None,False),b:(Q(1,4),Q(1,4),False),c:(Q(1,8),Q(1,2),False)},2,Q(1,5),0)
        self.assertEqual(t[a],(Q(0),Q(1,2),False));self.assertEqual(v[-1],(Q(1,4),Q(1,2),False));self.assertEqual(r['critical_order'],[1,2])
    def test_infeasible_propagation(self):
        a,b,c=map(frozenset,[(0,),(1,),(0,1)]);r,_,_=levels({a:(None,None,True),b:(0,0,False),c:(0,None,False)},2,0,0);self.assertEqual(r['infeasibility_order'],[1,1])
    def test_inconsistent_infeasible(self):
        a,b,c=map(frozenset,[(0,),(1,),(0,1)])
        with self.assertRaises(ValueError):levels({a:(None,None,True),b:(0,0,False),c:(0,1,False)},2,0,0)
    def test_unresolved(self):
        o=copy.deepcopy(self.jobs['adaptive-profile/expected']);j=o['subproblems']['0,1'];_,m=from_job(j);c=j['certificate'];c['mode']='unresolved';c['policy']=None;c['evaluation']=evaluate(m,c);o['summary']=summarize(o);r=verify_job(o);self.assertEqual(r['levels'][-1]['status'],'unresolved');self.assertIsNone(r['critical_order'])
    def test_limit(self):
        with self.assertRaises(ValueError):adaptive_profile(dict(kind='dynamic',tree=leaf(),g=[0],initial=[[1]]*9,budget=0))
    def test_static_reduction(self):
        from mobs.engine import audit
        from mobs.dynamic_benchmark import node
        K=[[Q(1,2),Q(1,2)],[1,0],[0,1]];M=[[[row[o] if i==j else 0 for j in range(3)] for i,row in enumerate(K)] for o in range(2)]
        o=adaptive_profile(dict(kind='dynamic',tree=node('fixed',M),g=[0,1,1],budget=1));r=verify_job(o);v=verify_job(audit(K,[0,1,1],mode='full'))
        self.assertEqual([z['bounds'] for z in r['levels']],v['summary']['profile'])
