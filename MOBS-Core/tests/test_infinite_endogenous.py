import unittest, copy, json
from fractions import Fraction as Q
from mobs.infinite_endogenous_benchmark import *
from mobs.infinite_endogenous_contract import rule_data, regimes, induced, gain, initial_joint, game_data
from mobs.random_comparator_contract import law,parse
from mobs.protocol import canonical
from mobs.verify import verify_job

class InfiniteEndogenousTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(v) for k,v in cls.jobs.items()}
    def eq(self,k,v):self.assertEqual(self.r[k]['bounds'],[Q(v),Q(v)])
    def test_lockin_mean(self):self.eq('lockin-mean','1/2')
    def test_lockin_tail(self):self.eq('lockin-tail','1/2')
    def test_lockin_quantile(self):self.eq('lockin-quantile',1)
    def test_lockin_profile(self):self.assertEqual(self.r['lockin-profile']['levels'],[[Q(0)]*2,[Q(1,2)]*2,[Q(2,3)]*2])
    def test_lockin_random_controller(self):self.eq('lockin-random-controller','1/2')
    def test_lockin_independent(self):self.eq('lockin-independent','1/2')
    def test_lockin_frozen_counterfactual(self):
        M=constant_modes();C=[constant_controller(2,i) for i in range(2)];r=lockin_rules()[0];self.assertEqual(gain(induced_endogenous_chain(M,r,C[1]))-gain(induced_endogenous_chain(M,r,C[0])),1)
        frozen=fixed_rule(M,1);self.assertEqual(gain(induced_endogenous_chain(M,frozen,C[1]))-gain(induced_endogenous_chain(M,frozen,C[0])),0)
    def test_lockin_pair(self):self.assertEqual(self.r['lockin-pair']['result']['causal_maximum']['bounds'],[1,1])
    def test_lockin_discount(self):self.assertEqual(self.r['lockin-discounted']['result']['extrema']['max'],[2,2])
    def test_lockin_cross(self):self.assertEqual(self.r['lockin-crossing']['result']['infinite_extrema']['max'],[1,1])
    def test_lockin_cvar(self):self.assertEqual(self.r['lockin-cvar']['result']['maximum'],[Q(2,3)]*2)
    def test_discounted_game_mean(self):self.eq('lockin-discounted-game',1)
    def test_discounted_game_tail(self):self.eq('lockin-discounted-tail-game','1/2')
    def test_discounted_game_atom(self):self.eq('lockin-discounted-atom',0)
    def test_lockin_analytic(self):self.assertEqual(self.r['lockin-analytic']['mean'],Q(99,100))
    def test_anticipating(self):self.eq('anticipating','1/2');self.assertEqual(self.r['anticipating']['enumerated_rules'],2)
    def test_reactive(self):self.eq('reactive','1/2');self.assertEqual(self.r['reactive']['enumerated_rules'],4)
    def test_expected(self):self.eq('tied-expected',0)
    def test_first(self):self.eq('tied-first','1/4')
    def test_worst(self):self.eq('tied-worst','1/3')
    def test_lottery(self):self.eq('tied-lottery','1/4')
    def test_specified(self):self.eq('tied-specified','1/8')
    def test_shared(self):self.eq('tied-shared',0)
    def test_memoryless(self):self.eq('reveal-memoryless','1/2')
    def test_memory(self):self.eq('reveal-memory',0)
    def test_uniform(self):self.assertEqual(self.r['reveal-uniform']['result']['upper_bounds'],[1]*3)
    def test_stochastic(self):self.eq('stochastic-rule',0)
    def test_separation(self):
        r=self.r['causal-separation']['result'];self.assertEqual(r['terminal_extrema'],[0,Q(1,2)]);self.assertEqual(r['causal_maximum']['bounds'],[Q(1,4)]*2);self.assertEqual(r['causal_minimum']['bounds'],[Q(1,4)]*2)
    def test_causal_quantile(self):self.assertEqual(self.r['causal-quantile']['result']['bounds'],[0,0])
    def test_causal_cvar(self):self.assertEqual(self.r['causal-cvar']['result']['maximum'],[Q(1,2)]*2)
    def test_reject_cap(self):
        with self.assertRaises(ValueError):enumerate_rules(modes(),memory=2,timing='post')
    def test_reject_pre_action(self):
        M=modes();r=fixed_rule(M);r['mode_rows'].append([0,1]);
        with self.assertRaises(ValueError):induced_endogenous_chain(M,r,constant_controller(2,0))
    def test_reject_unreachable_update(self):
        M=modes();r=fixed_rule(M);r['update_rows'][-1]=[0];
        with self.assertRaises(ValueError):induced_endogenous_chain(M,r,constant_controller(2,0))
    def test_reject_rule_prob(self):
        M=modes();r=fixed_rule(M);r['mode_rows']=[[2,-1]];
        with self.assertRaises(ValueError):induced_endogenous_chain(M,r,constant_controller(2,0))
    def test_reject_initial_mismatch(self):
        M=tied_models()*2;M[1]=copy.deepcopy(M[1]);M[1]['initial']=[1,0]
        with self.assertRaises(ValueError):regimes(M)
    def test_hidden_information(self):
        M=[dict(n_states=2,actions=['a'],observations=['o'],initial=['1/2','1/2'],rows=[[1,0],[0,1]],losses=[[i,i]]) for i in range(2)];r=deterministic_rule(M,1,state_information=True,choose=lambda k,x,a:x,update=lambda *x:0);c=induced_endogenous_chain(M,r,constant_controller(1,0));self.assertEqual(law(*parse(c))[0],((Q(0),Q(1,2)),(Q(1),Q(1,2))))
    def test_stochastic_rule_persistent(self):
        M=constant_modes();r=deterministic_rule(M,2,choose=lambda k,x,a:k,update=lambda k,*x:k);r['initial']=['1/4','3/4'];c=induced_endogenous_chain(M,r,constant_controller(2,0));self.assertEqual(law(*parse(c))[0],((Q(0),Q(1,4)),(Q(1),Q(3,4))))
    def test_stochastic_update(self):
        M=constant_modes();r=deterministic_rule(M,2,choose=lambda k,x,a:k,update=lambda k,*x:k);r['update_rows']=[['1/2','1/2'] for _ in r['update_rows']];c=induced_endogenous_chain(M,r,constant_controller(2,0));self.assertEqual(law(*parse(c))[0],((Q(1,2),Q(1)),))
    def test_realized_random_action_not_averaged(self):
        M=constant_modes();r=lockin_rules()[0];c=induced_endogenous_chain(M,r,uniform_controller(2));self.assertEqual(law(*parse(c))[0],((Q(0),Q(1,2)),(Q(1),Q(1,2))))
    def test_shared_physical_joint(self):
        M=tied_models();ms=regimes(M);r=fixed_rule(M);l,ls=induced(ms,r,uniform_controller(2));q,rs=induced(ms,r,constant_controller(2,0));p=initial_joint(l,q,ls,rs,'shared_physical');self.assertEqual(sum(map(sum,p)),1);self.assertTrue(all(not p[i][j] or ls[i][0]==rs[j][0] for i in range(len(ls)) for j in range(len(rs))))
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/lockin-tail']);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_rules(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/reactive']);j['inner']['model']['rules'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_pair(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/lockin-pair']);j['inner']['model']['left']['losses'][0]=0
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_quantile(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/lockin-quantile']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_prior(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/lockin-tail']);j['prior']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/lockin-profile']);del j['subproblems']['0']
        with self.assertRaises((ValueError,KeyError)):verify_job(j)
    def test_tamper_discount(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/lockin-discounted-game']);j['model']['discount']='3/4'
        with self.assertRaises(ValueError):verify_job(j)
    def test_json_roundtrip_all(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(verify_job(j)))
    def test_analytic_m(self):
        for m in (2,3,4):
            j=infinite_endogenous_game(constant_modes(m),lockin_rules(m),[constant_controller(m,i) for i in range(m)]);self.assertEqual(verify_job(j)['bounds'],[1-Q(1,m)]*2)
    def test_discounted_quantile_rejected(self):
        with self.assertRaises(ValueError):infinite_endogenous_quantile(constant_modes(),lockin_rules(),[constant_controller(2,0)],discount='1/2',prefix=3)
    def test_terminal_initial_rejected(self):
        with self.assertRaises(ValueError):infinite_endogenous_game(constant_modes(),lockin_rules(),[constant_controller(2,0)],coupling='terminal',initial='shared_physical')
    def test_stochastic_rule_not_deterministic_enumeration(self):
        j=copy.deepcopy(self.jobs['infinite-endogenous/anticipating']);j['inner']['model']['rules'][0]['mode_rows']=[['1/2','1/2']]
        with self.assertRaises(ValueError):verify_job(j)
