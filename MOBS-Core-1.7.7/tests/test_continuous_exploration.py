import unittest,copy
from fractions import Fraction as Q
from itertools import product
from mobs.continuous_exploration import continuous_exploration,policy_table,blend,safe_policy,replan_after_observation
from mobs.continuous_exploration_contract import normalize,tree,policy_polynomials,ratio_bound,bayes_lower,assess
from mobs.continuous_exploration_benchmark import models,scalar_coin,sensor_family
from mobs.continuous_design import continuous_experiment_design,fit_continuous_design,prepare_design,sample_size
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job
from mobs.multidimensional_contract import evaluate,const,add,feasible

class ContinuousExploration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs={k:continuous_exploration(**v) for k,v in models().items()}
        A=[scalar_coin(0),scalar_coin(1)];cls.design=continuous_experiment_design(A,[1],[1],[['a']],'1/2',splits=16);cls.sensors=continuous_experiment_design(sensor_family(),[1],[1,1],[['left'],['right']],'1/2',splits=24)
    def check(self,k):return verify_job(json_loads(canonical(self.jobs[k])))
    def test_no_data(self):self.assertEqual(self.check('no-data')['bounds'],[Q(1,4)]*2)
    def test_one(self):self.assertEqual(self.check('bernoulli-one')['bounds'],[Q(1,16)]*2)
    def test_two_irrational(self):
        L,U=self.check('bernoulli-two')['bounds'];self.assertLessEqual(L,Q(3,4));self.assertGreaterEqual((Q(3,4)-L)**2,Q(1,2));self.assertLessEqual((Q(3,4)-U)**2,Q(1,2));self.assertLess(U-L,Q(1,1000000))
    def test_grid_enrichment(self):self.assertEqual(self.check('coarse-grid')['bounds'],[Q(1,16)]*2);self.assertGreaterEqual(self.jobs['coarse-grid']['adaptive']['menu_size'],2)
    def test_adaptivity(self):
        r=self.check('adaptive-two-parameters');self.assertEqual(r['bounds'],[Q(1,4)]*2);self.assertEqual(r['open_loop']['bounds'],[Q(3,8)]*2);self.assertEqual(r['adaptive_advantage'],[Q(1,8)]*2)
    def test_expected_budget(self):
        r=self.check('expected-budget');self.assertLessEqual(r['bounds'][0],Q(1,8));self.assertEqual(r['bounds'][1],Q(1,8));self.assertLessEqual(r['cost_envelope']['bounds'][1],Q(1,2))
    def test_path_infeasible(self):self.assertEqual(self.check('path-infeasible')['status'],'infeasible')
    def test_expected_infeasible(self):self.assertEqual(self.check('expected-infeasible')['status'],'infeasible')
    def test_cost_penalty(self):self.assertEqual(self.check('cost-penalty')['bounds'],[Q(1,4)]*2)
    def test_constrained(self):
        L,U=self.check('constrained-interval')['bounds'];self.assertLessEqual(L,Q(1,16));self.assertGreaterEqual(U,Q(1,16));self.assertLess(U-L,Q(1,1000))
    def test_conditional(self):self.assertEqual(self.check('conditional-hidden')['bounds'],[Q(7,16)]*2)
    def test_reset(self):self.assertEqual(self.check('reset-after-log')['bounds'],[Q(3,4)]*2)
    def test_recovery(self):self.assertEqual(self.check('hidden-recovery-only')['bounds'],[Q(1,4)]*2)
    def test_truncated(self):
        L,U=self.check('truncated')['bounds'];self.assertLess(L,U)
    def test_ratio_grid(self):
        job=self.jobs['conditional-coin'];s,d=normalize(**job['model']);n=tree(s,d);R,C=policy_polynomials(s,n,job['adaptive']['policy']);r=self.check('conditional-coin')['risk_envelope'];
        for i in range(101):
            x=[Q(i,100)]
            if feasible(x,d['G']):self.assertLessEqual(evaluate(R,x)/evaluate(d['den'],x),r['bounds'][1])
    def test_exact_continuous_dual(self):
        s,d=normalize([scalar_coin(0),scalar_coin(1)],[1],[1],horizon=0,grid=1,splits=0);D,means=bayes_lower(s,d,tree(s,d),[(Q(0),),(Q(1),)],[Q(1,2)]*2,[Q(0)]*2);self.assertEqual(D,Q(1,4));self.assertIn((Q(1,2),),means)
    def test_policy_table(self):
        T=policy_table(self.jobs['adaptive-two-parameters']);self.assertEqual(T[0]['history'],[]);self.assertEqual(T[0]['decisions'][0]['choice']['action'],'probe');self.assertTrue(all(sum(z['probability'] for z in r['decisions'])==1 for r in T))
    def test_tamper_policy(self):
        j=copy.deepcopy(self.jobs['bernoulli-one']);j['adaptive']['policy'][0]['probabilities']=[0];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_decoder(self):
        j=copy.deepcopy(self.jobs['bernoulli-one']);j['adaptive']['policy'][-1]['estimate']=[2];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_prior(self):
        j=copy.deepcopy(self.jobs['bernoulli-one']);j['adaptive']['prior']=[0]*len(j['adaptive']['prior']);self.assertRaises(ValueError,verify_job,j)
    def test_tamper_witness(self):
        j=copy.deepcopy(self.jobs['conditional-coin']);j['adaptive']['points'][0]=[-1];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_budget(self):
        j=copy.deepcopy(self.jobs['expected-budget']);j['model']['expected_budget']=Q(1,4);self.assertRaises(ValueError,verify_job,j)
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['conditional-hidden']);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_zero_reference(self):
        A=[scalar_coin(0),scalar_coin(1)];self.assertRaises(ValueError,continuous_exploration,A,[1],[1],episodes=[[['a','0']]],reference_points=[[0]])
    def test_design_coin(self):
        r=verify_job(json_loads(canonical(self.design)));self.assertEqual(r['bounds'],[Q(1,2)]*2);self.assertEqual(r['sufficient_iid_episodes'],896)
    def test_design_sensors(self):
        r=verify_job(json_loads(canonical(self.sensors)));self.assertEqual(r['bounds'],[Q(1,4)]*2);self.assertEqual(self.sensors['weights'],[Q(1,2)]*2)
    def test_design_unidentified(self):
        r=verify_job(continuous_experiment_design([scalar_coin(0)]*2,[1],[1],[['a']],'1/2',splits=0));self.assertEqual(r['bounds'],[0,0]);self.assertIsNone(r['sufficient_iid_episodes'])
    def test_design_tamper(self):
        j=copy.deepcopy(self.design);j['weights']=[0];self.assertRaises(ValueError,verify_job,j)
    def test_gram_tamper(self):
        j=copy.deepcopy(self.design);j['proof']['upper']=0;self.assertRaises(ValueError,verify_job,j)
    def test_pair_tamper(self):
        j=copy.deepcopy(self.sensors);j['points'][0]=[0,0,0,0];self.assertRaises(ValueError,verify_job,j)
    def test_fit_sufficient(self):
        r=verify_job(json_loads(canonical(fit_continuous_design(self.design,[[4000,12000]],splits=8))));self.assertEqual(r['theta'],[Q(1,4)]);self.assertEqual(r['parameter_error_guarantee'],Q(1,2));self.assertEqual(r['coverage'],Q(19,20))
    def test_fit_insufficient(self):self.assertIsNone(verify_job(fit_continuous_design(self.design,[[1,3]]))['coverage'])
    def test_fit_two_sensors(self):
        r=verify_job(fit_continuous_design(self.sensors,[[1000,3000],[3000,1000]],splits=24));self.assertEqual(r['theta'],[Q(1,4),Q(3,4)]);self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['parameter_error_guarantee'],Q(1,2))
    def test_fit_bad_counts(self):self.assertRaises(ValueError,fit_continuous_design,self.design,[[1,-1]])
    def test_replan(self):
        old=self.jobs['bernoulli-one'];new=replan_after_observation(old,'a','0');self.assertEqual(new['model']['episodes'],[[['a','0']]]);self.assertEqual(new['model']['reference_points'],old['model']['reference_points']);self.assertEqual(new['model']['horizon'],0);verify_job(json_loads(canonical(new)))
    def test_replan_off_policy(self):self.assertRaises(ValueError,replan_after_observation,self.jobs['adaptive-two-parameters'],'left','0')
    def test_replan_budget(self):self.assertRaises(ValueError,replan_after_observation,self.jobs['expected-budget'],'a','0')
    def test_score_direct(self):
        s,d=prepare_design(**self.sensors['model']);p=self.sensors['weights']
        for a,b,c,e in product([Q(0),Q(1,2),Q(1)],repeat=4):self.assertEqual(sum(z*evaluate(f,[a,b,c,e]) for z,f in zip(p,d['scores'])),(a-c)**2+(b-e)**2)

if __name__=='__main__':unittest.main()
