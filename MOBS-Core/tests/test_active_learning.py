import unittest,copy
from fractions import Fraction as Q
from itertools import product
from mobs.active_learning import active_learn,exploration_design,policy_table
from mobs.active_learning_benchmark import branch_catalog,split_catalog,hidden_signal
from mobs.learning_benchmark import coin
from mobs.infinite_benchmark import blind
from mobs.robust_infinite_benchmark import calibrated
from mobs.hidden_parametric import learn_hidden_parametric,prepare,forward
from mobs.multidimensional_contract import evaluate,tensor_weights,parse_poly
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job
from mobs.active_learning_contract import word_law

class ActiveLearning(unittest.TestCase):
    def setUp(self):self.A=[coin(Q(3,4)),coin(Q(1,4))];self.I=[Q(1,2)]*2
    def check(self,j):return verify_job(json_loads(canonical(j)))
    def test_prior_only(self):
        r=self.check(active_learn(self.A,self.I,horizon=0,profile=True));self.assertEqual(r['bounds'],[Q(1,2)]*2);self.assertEqual(r['profile']['levels'][0]['bounds'],[0,0])
    def test_binary_observation(self):self.assertEqual(self.check(active_learn(self.A,self.I,horizon=1))['bounds'],[Q(1,4)]*2)
    def test_binary_three(self):self.assertEqual(self.check(active_learn(self.A,self.I,horizon=3,allow_stop=False))['bounds'],[Q(5,32)]*2)
    def test_context(self):
        r=self.check(active_learn(branch_catalog(),[1,0,0],horizon=2,allow_stop=False,compare_open_loop=True));self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['open_loop_bounds'],[Q(1,4)]*2);self.assertEqual(r['first_decision'],[dict(choice={'action':'probe'},probability=Q(1))])
    def test_infeasible(self):self.assertEqual(self.check(active_learn(branch_catalog(),[1,0,0],horizon=2,allow_stop=False,path_budget=1))['status'],'infeasible')
    def test_expected_infeasible(self):self.assertEqual(self.check(active_learn(branch_catalog(),[1,0,0],horizon=2,allow_stop=False,expected_budget=1))['status'],'infeasible')
    def test_expected_budget(self):
        r=self.check(active_learn(branch_catalog(),[1,0,0],horizon=2,expected_budget=1));self.assertEqual(r['bounds'],[Q(3,8)]*2)
    def test_joint(self):
        A=[calibrated(0),calibrated(1)];self.assertEqual(self.check(active_learn(A,self.I,g=[0,1],horizon=2,recovery_weight=1))['bounds'],[0,0]);self.assertEqual(self.check(active_learn(A,self.I,g=[0,1],horizon=1,recovery_weight=1))['bounds'],[Q(1,2)]*2)
    def test_continuation(self):
        A=[blind([[1,0],[0,1]]),blind([[0,1],[1,0]])];r=self.check(active_learn(A,[1,0],g=[0,1],episodes=[[['a','*']]],horizon=0,recovery_weight=1,identification_weight=0));self.assertEqual(r['posterior'],[[1,0],[0,1]]);self.assertEqual(r['bounds'],[Q(1,2)]*2)
    def test_posterior_calibration(self):
        r=self.check(active_learn([calibrated(0),calibrated(1)],self.I,g=[0,1],episodes=[[['calibrate','0']]],horizon=1,recovery_weight=1));self.assertEqual(r['retained'],[0]);self.assertEqual(r['bounds'],[0,0])
    def test_empty(self):
        A=copy.deepcopy(self.A)
        for B in A:B['a']['outcomes']['?']=[[0,0],[0,0]]
        r=self.check(active_learn(A,self.I,episodes=[[['a','?']]]));self.assertEqual(r['status'],'empty')
    def test_policy_table(self):
        j=active_learn(self.A,self.I,horizon=1);T=policy_table(j);self.assertEqual(T[0]['history'],[]);self.assertTrue(all(sum(x['probability'] for x in t['decisions'])==1 for t in T))
    def test_tamper_policy(self):
        j=active_learn(self.A,self.I,horizon=1);j['subproblems']['0,1']['adaptive']['policy'][0]=[0]*len(j['subproblems']['0,1']['adaptive']['policy'][0]);self.assertRaises(ValueError,verify_job,j)
    def test_tamper_summary(self):
        j=active_learn(self.A,self.I);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_design_balanced(self):
        r=self.check(exploration_design(split_catalog(),[1],[['left'],['right']]));self.assertEqual(r['bounds'],[Q(1,2)]*2);self.assertGreater(r['sufficient_iid_episodes'],0)
    def test_design_complete(self):self.assertEqual(self.check(exploration_design(split_catalog(),[1],[['left','right']]))['bounds'],[1,1])
    def test_design_equivalence(self):
        r=self.check(exploration_design([blind([[1,0],[0,1]]),blind([[0,1],[1,0]])],[1,0],[['a']]));self.assertEqual(r['bounds'],[0,0]);self.assertIsNone(r['sufficient_iid_episodes']);self.assertTrue(r['equivalence'][0]['equivalent'])
    def test_design_dual_tamper(self):
        j=exploration_design(self.A,self.I,[['a']]);j['prior']=[0];self.assertRaises(ValueError,verify_job,j)
    def test_word_law(self):
        for n in range(1,5):
            L=word_law(self.A[0],self.I,['a']*n);self.assertEqual(sum(L.values()),1);self.assertEqual(L[('0',)*n],Q(3,4)**n)
    def test_mle_exact(self):
        j=learn_hidden_parametric([coin(0),coin(1)],self.I,[1],episodes=[[['a','0'],['a','1']]],splits=8);r=self.check(j);self.assertEqual(r['mle']['bounds'],[Q(1,4)]*2);self.assertEqual(r['mle']['theta'],[Q(1,2)])
    def test_mle_interval(self):
        r=self.check(learn_hidden_parametric([coin(0),coin(1)],self.I,[1],episodes=[[['a','0']]*2+[['a','1']]],splits=20));L,U=r['mle']['bounds'];self.assertLessEqual(L,Q(4,27));self.assertGreaterEqual(U,Q(4,27))
    def test_hidden_forward(self):
        A=[hidden_signal(0),hidden_signal(1)];spec,G,S,R=prepare(A,self.I,[1],episodes=[[['a','1'],['a','0']]]) ;L,w,C,t=forward(spec)
        for j in range(21):
            p=Q(j,20);self.assertEqual(evaluate(L,[p]),(Q(1,4)+p/2)*(Q(3,4)-p/2));self.assertEqual(evaluate(w[1],[p]),(Q(1,4)+p/2)*p/4)
    def test_reset_likelihood(self):
        A=[hidden_signal(0),hidden_signal(1)];spec,G,S,R=prepare(A,self.I,[1],episodes=[[['a','1']],[['a','0']]]) ;L,w,C,t=forward(spec);self.assertEqual(evaluate(L,[Q(1,2)]),Q(1,4));self.assertEqual(evaluate(w[1],[Q(1,2)]),Q(1,16))
    def test_confidence_cover_and_tv(self):
        A=[hidden_signal(0),hidden_signal(1)];j=learn_hidden_parametric(A,self.I,[1],episodes=[[['a','1']]*5],splits=48);r=self.check(j);G=[parse_poly(p,1,32) for p in r['confidence_constraints']];L,U=r['confidence']['parameter_bounds'][0];p0=r['mle']['theta'][0]
        for i in range(101):
            p=Q(i,100)
            if all(evaluate(f,[p])>=0 for f in G):
                self.assertLessEqual(L,p);self.assertLessEqual(p,U);z=p*Q(3,4)/(Q(1,4)+p/2);lo,hi=r['confidence']['posterior_bounds'][1];self.assertLessEqual(lo,z);self.assertLessEqual(z,hi);self.assertLessEqual(abs(p-p0),r['row_tv_radii'][0]['radius'])
    def test_constant_posterior(self):
        r=self.check(learn_hidden_parametric([coin(0),coin(1)],self.I,[1],episodes=[[['a','0']]*4],splits=4));self.assertEqual(r['confidence']['posterior_bounds'],[[Q(1,2)]*2]*2)
    def test_two_parameters(self):
        r=self.check(learn_hidden_parametric([coin(Q(i+j,2)) for i in range(2) for j in range(2)],self.I,[1,1],episodes=[[['a','0'],['a','1']]],splits=16));self.assertEqual(r['mle']['bounds'][0],Q(1,4));self.assertGreaterEqual(r['mle']['bounds'][1],Q(1,4))
    def test_parametric_tamper(self):
        j=learn_hidden_parametric([coin(0),coin(1)],self.I,[1]);j['summary']['mle']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_parametric_plan(self):
        r=self.check(learn_hidden_parametric([hidden_signal(0),hidden_signal(1)],self.I,[1],episodes=[],splits=0,plan=dict(g=[0,1],horizon=1,rounds=1)));self.assertIsNotNone(r['planning']);self.assertLessEqual(r['planning']['bounds'][0],r['planning']['bounds'][1])
    def test_domain(self):
        G=[[dict(powers=[1],coefficient=1),dict(powers=[0],coefficient='-1/2')]];r=self.check(learn_hidden_parametric([coin(0),coin(1)],self.I,[1],constraints=G,episodes=[[['a','1']]],splits=12));self.assertEqual(r['mle']['bounds'][0],Q(1,2));self.assertLessEqual(r['mle']['bounds'][1],Q(2049,4096))

if __name__=='__main__':unittest.main()
