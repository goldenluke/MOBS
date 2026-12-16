import unittest, copy, math
from fractions import Fraction as Q
from itertools import product
from mobs.unlimited_comparator import *
from mobs.unlimited_comparator_contract import (controller_chain,discounted_vector,gain_law,passive_data,genie_vector,oracle_data,sqrt_bounds)
from mobs.unlimited_comparator_benchmark import noisy,identical,distinct_groups,saturated,nonpassive,jobs
from mobs.infinite_endogenous_benchmark import constant_modes,lockin_rules,constant_controller,uniform_controller,reveal_models,remember,fixed_rule,modes
from mobs.infinite_endogenous import deterministic_rule,induced_endogenous_chain
from mobs.infinite_endogenous_contract import criterion_gain
from mobs.regret_contract import bayes,prepare
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads

class UnlimitedComparatorTests(unittest.TestCase):
    def result(self,j):return verify_job(json_loads(canonical(j)))
    def check(self,j,expected):self.assertEqual(self.result(j)['bounds'],list(expected))
    def setUp(self):
        self.M=[noisy()];self.C=[constant_controller(2,i,2) for i in range(2)]
        self.L=constant_modes();self.R=lockin_rules();self.LC=[constant_controller(2,i) for i in range(2)]
    def test_passive_noisy(self):self.check(unlimited_passive_oracle(self.M),(0,0))
    def test_passive_identical(self):self.check(unlimited_passive_oracle([identical()]),(Q(1,2),Q(1,2)))
    def test_passive_groups(self):
        s=self.result(unlimited_passive_oracle([distinct_groups()]));self.assertEqual(s['bounds'],[Q(1,4)]*2);self.assertEqual(s['gain_law'],[(Q(0),Q(3,4)),(Q(1),Q(1,4))])
    def test_passive_invalid(self):
        with self.assertRaises(ValueError):unlimited_passive_oracle([nonpassive()])
    def test_passive_endogenous(self):self.check(unlimited_passive_oracle(self.M,fixed_rule(self.M)),(0,0))
    def test_count_action(self):self.assertEqual(history_action(self.M,[1,10]),'1');self.assertEqual(history_action(self.M,[10,1]),'0')
    def test_streaming_history(self):
        c=PassiveHistoryComparator(self.M)
        for o in '101111001':c.observe(o)
        self.assertEqual(c.action(),history_action(self.M,[3,6]));self.assertEqual(sum(c.weights),1)
    def test_streaming_unbounded_integer(self):
        c=BinaryHistoryComparator()
        for _ in range(20000):c.observe(1)
        self.assertEqual(c.balance,20000);self.assertEqual(c.action(),1)
    def test_history_invalid(self):
        c=BinaryHistoryComparator()
        with self.assertRaises(ValueError):c.observe(2)
        with self.assertRaises(ValueError):history_action(self.M,[-1,1])
    def test_impossible_history(self):
        M=[dict(n_states=1,actions=['a'],observations=['0','1'],initial=[1],rows=[[1,0]],losses=[[0]])]
        c=PassiveHistoryComparator(M)
        with self.assertRaises(ValueError):c.observe('1')
        with self.assertRaises(ValueError):history_action(M,[0,1])
    def test_binary_exact_average(self):self.check(unlimited_binary_memory(),(0,0))
    def test_binary_closed_formula(self):
        r=self.result(unlimited_binary_memory());D,U=r['discounted_bounds'];v=.5-.25*.9/math.sqrt(1-4*.75*.25*.9**2);self.assertAlmostEqual(float(D),v,places=14);self.assertLessEqual(U-D,Q(1,2**60))
    def test_binary_square_root_exact(self):self.assertEqual(sqrt_bounds(Q(9,25),64),(Q(3,5),Q(3,5)))
    def test_binary_prefix_independent_enumeration(self):
        # Compare with direct binomial risk, not recurrence used by implementation.
        p=Q(3,4);b=Q(9,10);H=12;v=Q(0)
        for t in range(H):
            for z in product((0,1),repeat=t):
                k=sum(z);v+=(1-b)*b**t*p**k*(1-p)**(t-k)*(1 if 2*k<t else Q(1,2) if 2*k==t else 0)
        self.assertEqual(v,self.result(unlimited_binary_memory(horizon=H))['discounted_prefix'])
    def test_binary_saturated_exact(self):
        P,r,mu,_=controller_chain(collapse(self.M),saturated());v=sum(x*w for x,w in gain_law(P,r,mu));self.assertEqual(v,Q(5,26));self.assertEqual(v,self.result(unlimited_binary_memory(memory_radius=1))['finite_memory_witness'])
    def test_binary_memory_decrease(self):
        a=[self.result(unlimited_binary_memory(memory_radius=k))['finite_memory_witness'] for k in range(6)];self.assertTrue(all(0<b<a for a,b in zip(a,a[1:])))
    def test_binary_grid_lower(self):
        r=self.result(unlimited_binary_memory(memory_radius=1));self.assertGreater(r['grid_lower'],0);self.assertLess(r['grid_lower'],r['finite_memory_witness'])
    def test_binary_grid_enumeration(self):
        # Memory one: all rational grid-2 action distributions; risk 1/2.
        for j in range(3):
            c=copy.deepcopy(self.C[0]);c['nodes'][0]['action']=[Q(j,2),Q(2-j,2)];P,r,mu,_=controller_chain(collapse(self.M),c);self.assertEqual(sum(x*w for x,w in gain_law(P,r,mu)),Q(1,2))
    def test_binary_invalid(self):
        for p in ('1/2',1,'1/4'):
            with self.assertRaises(ValueError):unlimited_binary_memory(p=p)
    def test_discounted_prefix_gap(self):
        old=None;b=Q(9,10)
        for H in range(6):
            D,U=self.result(unlimited_oracle(self.M,horizon=H))['bounds'];self.assertLessEqual(U-D,b**H)
            if old:self.assertGreaterEqual(D,old[0]);self.assertLessEqual(U,old[1])
            old=D,U
    def test_discounted_prefix_brackets_analytic(self):
        d,e=self.result(unlimited_binary_memory())['discounted_bounds']
        for H in range(5):
            D,U=self.result(unlimited_oracle(self.M,horizon=H))['bounds'];self.assertLessEqual(D,d);self.assertGreaterEqual(U,e)
    def test_discounted_bayes_lower(self):
        s=prepare(self.M,3,discount='9/10');v=bayes(s,[1])[0]*Q(1,10);self.assertEqual(self.result(unlimited_oracle(self.M,horizon=3))['bounds'][0],v)
    def test_discounted_tail_improves(self):
        a=self.result(unlimited_oracle(self.M,horizon=3))['bounds'];b=self.result(unlimited_oracle(self.M,horizon=3,tails=[saturated()]))['bounds'];self.assertEqual(a[0],b[0]);self.assertLess(b[1],a[1])
    def test_average_prefix_tail_distinction(self):
        r=self.result(unlimited_oracle(self.M,criterion='average',horizon=0));self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['prefix_tail_bound'],Q(1,2));self.assertIsNotNone(r['passive_exact'])
    def test_nonpassive_average(self):self.check(unlimited_oracle([nonpassive()],criterion='average',horizon=1,tails=[remember()]),(0,0))
    def test_nonpassive_discounted(self):self.check(unlimited_oracle([nonpassive()],horizon=2,tails=[remember()]),(Q(1,20),Q(1,20)))
    def test_genie_average_lower(self):self.assertEqual(genie_vector(collapse(self.M),'average',Q(9,10))[0],[0,0])
    def test_collapse_matches_old_lockin(self):
        for rule,c in product(self.R,self.LC):
            P,r,mu,_=controller_chain(collapse(self.L,rule),c);v=criterion_gain(induced_endogenous_chain(self.L,rule,c),Q(9,10))*Q(1,10);self.assertEqual(v,sum(x*y for x,y in zip(mu,discounted_vector(P,r,Q(9,10)))))
    def test_collapse_stochastic_rule(self):
        M=modes();r=fixed_rule(M)|{'mode_rows':[['1/4','3/4']]};self.check(unlimited_oracle(M,r,criterion='average',horizon=0),(Q(1,4),Q(1,4)))
    def test_collapse_state_informed(self):
        M=[noisy(),noisy()|{'losses':[[1,0],[0,1]]}];r=deterministic_rule(M,1,'post',True,choose=lambda k,x,a:x,update=lambda *x:0);m=collapse(M,r);self.assertEqual(m['losses'],[[0,0],[1,1]])
    def test_collapse_rule_reexecuted(self):self.check(unlimited_oracle(self.L,self.R[0],horizon=1),(0,0))
    def test_collapse_reject_catalog_without_rule(self):
        with self.assertRaises(ValueError):collapse(self.L)
    def test_game_lockin_mean(self):self.check(unlimited_comparator_game(self.L,self.LC,self.R,horizon=1),(Q(1,2),Q(1,2)))
    def test_game_lockin_tail(self):self.check(unlimited_comparator_game(self.L,self.LC,self.R,objective='tail',horizon=1),(Q(1,2),Q(1,2)))
    def test_game_lockin_quantile(self):self.check(unlimited_comparator_quantile(self.L,self.LC,self.R,horizon=1),(1,1))
    def test_game_lockin_discounted(self):self.check(unlimited_comparator_game(self.L,self.LC,self.R,criterion='discounted',horizon=1),(Q(1,2),Q(1,2)))
    def test_game_noisy(self):self.check(unlimited_comparator_game(self.M,self.C+[saturated()],horizon=0),(Q(5,26),Q(5,26)))
    def test_game_noisy_tail(self):self.check(unlimited_comparator_game(self.M,self.C+[saturated()],objective='tail',horizon=0),(Q(1,2),Q(1,2)))
    def test_game_profile(self):
        M=modes(3);C=[constant_controller(3,i) for i in range(3)];r=self.result(unlimited_comparator_profile(M,C,horizon=0));self.assertEqual(r['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_quantile_interval(self):self.check(unlimited_comparator_quantile([nonpassive()],self.C,horizon=0),(Q(1,2),1))
    def test_pair_shared(self):self.check(unlimited_passive_pair([identical()],self.C[1]),(Q(1,2),Q(1,2)))
    def test_pair_independent(self):self.check(unlimited_passive_pair([identical()],self.C[1],initial='independent'),(Q(1,4),Q(1,4)))
    def test_pair_free(self):self.check(unlimited_passive_pair([identical()],self.C[1],initial='free'),(0,Q(1,2)))
    def test_pair_free_cvar(self):self.check(unlimited_passive_pair([identical()],self.C[1],initial='free',objective='cvar',alpha='3/4'),(0,Q(1,3)))
    def test_pair_free_quantile(self):self.check(unlimited_passive_pair([identical()],self.C[1],initial='free',objective='quantile',alpha='1/4'),(0,1))
    def test_pair_mean_invariant(self):
        for init in ('shared','independent','free','terminal'):self.check(unlimited_passive_pair([identical()],self.C[1],initial=init,objective='mean'),(0,0))
    def test_pair_noisy_limit(self):self.check(unlimited_passive_pair(self.M,saturated(),initial='free'),(1,1))
    def test_pair_terminal(self):self.check(unlimited_passive_pair([distinct_groups()],self.C[1],initial='terminal',objective='excess'),(0,Q(1,4)))
    def test_pair_cvar_fixed(self):self.check(unlimited_passive_pair([identical()],self.C[1],initial='shared',objective='cvar',alpha='1/2'),(1,1))
    def test_pair_cvar_interrupted(self):
        r=self.result(unlimited_passive_pair([identical()],self.C[1],initial='free',objective='cvar',alpha='3/4',max_thresholds=1));self.assertLessEqual(r['maximum'][0],Q(1,3));self.assertGreaterEqual(r['maximum'][1],Q(1,3))
    def test_oscillation(self):
        s=self.result(unlimited_oscillation(20));self.assertEqual(s['bounds'],[0,1]);self.assertLessEqual(s['endpoint_records'][-1]['average'],Q(1,21));self.assertGreaterEqual(s['endpoint_records'][-2]['average'],Q(19,20))
    def test_tamper_oracle(self):
        j=unlimited_oracle(self.M);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_weights(self):
        j=unlimited_comparator_game(self.L,self.LC,self.R,horizon=1);j['weights']=[1,1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_pair(self):
        j=unlimited_passive_pair([identical()],self.C[1]);j['model']['initial']='free'
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_quantile(self):
        j=unlimited_comparator_quantile(self.L,self.LC,self.R,horizon=1);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=unlimited_comparator_profile(modes(),self.LC,horizon=0);j['subproblems']['0']=j['subproblems']['1']
        with self.assertRaises(ValueError):verify_job(j)
    def test_invalid_discounted_tail(self):
        with self.assertRaises(ValueError):unlimited_comparator_game(self.M,self.C,criterion='discounted',objective='tail')
    def test_work_cap(self):
        with self.assertRaises(ValueError):unlimited_oracle(self.M,horizon=12)
    def test_benchmark_roundtrip(self):
        for name,j in jobs().items():
            with self.subTest(name=name):self.result(j)

if __name__=='__main__':unittest.main()
