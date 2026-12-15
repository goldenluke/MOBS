import unittest,copy
from fractions import Fraction as Q
from mobs.vector_adaptive import vector_adaptive_profile as profile
from mobs.vector_adaptive_contract import normalize,decoders
from mobs.vector_adaptive_benchmark import block_collision
from mobs.dynamic_benchmark import leaf,reveal_before,no_common
from mobs.dynamic_contract import lift_static
from mobs.adaptive_benchmark import branch_tree,dependent_tree
from mobs.profile_benchmark import collision,budget_conflict
from mobs.expected_benchmark import optional
from mobs.verify import verify_job
from mobs.vector import audit
from mobs.adaptive_profile import adaptive_profile

class VectorAdaptiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.block=profile(**block_collision(2,2),compare_open_loop=True)
        cls.b=verify_job(cls.block)
        cls.cost=profile(optional(),[[0,0],[1,1]],expected_budget='1/2',compare_open_loop=True)
        cls.c=verify_job(cls.cost)
    def test_sharp(self):
        self.assertEqual([x['bounds'][0] for x in self.b['levels']],[0]*5+[Q(1,6)])
        self.assertEqual(self.b['critical_order'],[6,6]);self.assertEqual(self.b['effective_plan_count'],2)
    def test_sharp_dimension_three(self):
        r=verify_job(profile(**block_collision(1,3)));self.assertEqual(r['levels'][-1]['bounds'],[Q(1,4)]*2);self.assertEqual(r['critical_order'],[4,4])
    def test_l1_separable(self):
        r=verify_job(profile(collision(4),[[0,0],[1,1]]*2,path_budget=1));self.assertEqual(r['local_support'],2);self.assertEqual(r['effective_plan_count'],2);self.assertEqual(r['critical_order'],[4,4])
    def test_context(self):
        r=verify_job(profile(lift_static(branch_tree(),4),[[0,0],[1,1]]*2,norm='linf',path_budget=2,compare_open_loop=True));self.assertEqual(r['profile_gain'][-1],[Q(1,4)]*2)
    def test_expected(self):
        self.assertEqual(self.c['levels'][-1]['bounds'],[Q(1,2)]*2);self.assertEqual(self.c['laws'],[])
    def test_budget_conflict(self):
        r=verify_job(profile(budget_conflict(),[[0,0],[1,1]],expected_budget=0));self.assertEqual(r['infeasibility_order'],[2,2])
    def test_structural_infeasible(self):
        r=verify_job(profile(reveal_before(Q(1,4)),[[0,0],[1,1]],path_budget=0,compare_open_loop=True));self.assertEqual(r['infeasibility_order'],[1,1])
    def test_no_common(self):
        r=verify_job(profile(no_common(),[[0,0],[1,1]],path_budget=1,compare_open_loop=True));self.assertEqual(r['open_loop']['infeasibility_order'],[1,1]);self.assertEqual(r['levels'][-1]['bounds'],[0,0])
    def test_drift(self):
        r=verify_job(profile(reveal_before(Q(1,4)),[[0,0],[1,1]],norm='linf',path_budget=1));self.assertEqual(r['critical_order'],[1,1]);self.assertEqual(r['levels'][-1]['bounds'],[Q(1,4)]*2)
    def test_rank_deficient(self):
        r=verify_job(profile(leaf(),[[0,0],[2,5]],facets=[[[[1,0],0],[[-1,0],0],[[0,0],0]]]*2));self.assertEqual(r['decoders'],2);self.assertEqual(r['levels'][-1]['bounds'],[1,1])
    def test_zero_loss(self):
        r=verify_job(profile(leaf(),[[0,0],[1,1]],facets=[[[[0,0],0]]]*2));self.assertEqual(r['decoders'],1);self.assertEqual(r['levels'][-1]['bounds'],[0,0])
    def test_off_target_decoder(self):
        g=[[0,0],[2,0]];s,t=normalize(leaf(),g,norm='linf');a=decoders(s['g'],s['facets']);self.assertIn((Q(1),Q(1)),a);r=verify_job(profile(leaf(),g,norm='linf'));self.assertEqual(r['levels'][-1]['bounds'],[1,1])
    def test_static_crosscheck(self):
        g=[[0,0],[1,2],[3,1]];K=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)],[Q(1,2),Q(1,2)]];tree=lift_static({'stop':False,'actions':{'a':{'cost':1,'outcomes':[{'p':[x[j] for x in K],'next':leaf()} for j in range(2)]}}},3)
        for norm in ('l1','linf','polyhedral'):
            kw=dict(norm=norm,directions=[[1,0],[0,1],[1,1]] if norm=='polyhedral' else None)
            a=verify_job(audit(K,g,**kw));b=verify_job(profile(tree,g,path_budget=1,**kw));self.assertEqual(a['profile'],[v['bounds'] for v in b['levels']])
    def test_scalar_crosscheck(self):
        t=lift_static(dependent_tree(),2);a=verify_job(adaptive_profile(dict(kind='dynamic',tree=t,g=[0,3],s=[2,5],budget=2,gamma='1/20'),compare_open_loop=True));b=verify_job(profile(t,[[0],[3]],s=[2,5],path_budget=2,gamma='1/20',compare_open_loop=True));self.assertEqual(a['levels'],b['levels']);self.assertEqual(a['profile_gain'],b['profile_gain'])
    def test_positive_binomial(self):
        from mobs.cardinal_benchmark import star
        r=verify_job(profile(star(4),[[0,0],[1,1],[1,1],[1,1]],norm='linf',path_budget=1));z=next(v for v in r['laws'] if v['k']==3 and v['ell']==4);self.assertEqual(z['binomial'],Q(1,6));self.assertEqual(r['levels'][2]['bounds'],[Q(2,5)]*2)
    def test_initial_mixture(self):
        r=verify_job(profile(leaf(),[[0,0],[2,2]],initial=[[Q(i,3),1-Q(i,3)] for i in range(4)],norm='linf'));self.assertEqual(r['rank_saturation'],2);self.assertEqual(r['critical_order'],[2,2])
    def test_missing_decoder(self):
        x=copy.deepcopy(self.block);x['decoders'].pop();self.assertRaises(ValueError,verify_job,x)
    def test_missing_subset(self):
        x=copy.deepcopy(self.block);x['subproblems'].pop('0');self.assertRaises(ValueError,verify_job,x)
    def test_wrong_policy(self):
        x=copy.deepcopy(self.block);x['subproblems']['0']['certificate']['policy'][0][0]+=1;self.assertRaises(ValueError,verify_job,x)
    def test_wrong_prior(self):
        x=copy.deepcopy(self.block);x['subproblems']['0']['certificate']['prior'][0]=0;self.assertRaises(ValueError,verify_job,x)
    def test_wrong_schedule(self):
        x=copy.deepcopy(self.block);x['subproblems']['0']['open_loop']['schedules'].pop();self.assertRaises(ValueError,verify_job,x)
    def test_wrong_summary(self):
        x=copy.deepcopy(self.block);x['summary']['critical_order']=[2,2];self.assertRaises(ValueError,verify_job,x)
    def test_wrong_budget(self):
        x=copy.deepcopy(self.cost);x['model']['expected_budget']=[0,0];self.assertRaises(ValueError,verify_job,x)
    def test_wrong_facets(self):
        x=copy.deepcopy(self.block);x['model']['facets'][0][0]=([1,0],1);self.assertRaises(ValueError,verify_job,x)

if __name__=='__main__':unittest.main()
