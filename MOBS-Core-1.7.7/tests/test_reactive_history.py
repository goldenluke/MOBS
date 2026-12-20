import unittest,copy,json,random
from fractions import Fraction as Q
from itertools import product
from mobs.reactive_history_benchmark import *
from mobs.reactive_history_contract import HistoryGame,spec,joint_game,polytope_models
from mobs.endogenous_tail_contract import CausalTailGame
from mobs.verify import verify_job
from mobs.protocol import canonical

class ReactiveHistoryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(j) for k,j in cls.jobs.items()}
    def eq(self,k,a,b=None):self.assertEqual(self.r[k]['bounds'],[Q(a),Q(a if b is None else b)])
    def test_pre_risk(self):self.eq('pre-risk',1)
    def test_post_risk(self):self.eq('post-risk',2)
    def test_pre_regret(self):self.eq('pre-policy_regret',1)
    def test_post_regret(self):self.eq('post-policy_regret','5/4')
    def test_pre_tail(self):self.eq('pre-tail','3/4')
    def test_post_tail(self):self.eq('post-tail',1)
    def test_pre_excess(self):self.eq('pre-excess','5/8')
    def test_post_excess(self):self.eq('post-excess','3/2')
    def test_pure_gap(self):self.assertEqual(self.r['pre-risk']['private_randomization_advantage'],[1,1])
    def test_password_pre(self):self.assertEqual(self.r['password-pre']['finite_average'],[Q(5,12)]*2);self.assertEqual(self.r['password-pre']['discounted'],[Q(1,3)]*2)
    def test_password_post(self):self.assertEqual(self.r['password-post']['finite_average'],[Q(17,24)]*2);self.assertEqual(self.r['password-post']['discounted'],[Q(2,3)]*2)
    def test_password_crosscheck(self):
        for m in (2,3):
            for t in ('pre','post'):
                for H in (1,2,3):
                    j=reactive_history(lockin_models(m),H,timing=t,objective='policy_regret');l,u=verify_job(j)['bounds'];v=reactive_password(m,H,timing=t)['summary']['finite_average'][0];self.assertLessEqual(l/H,v);self.assertGreaterEqual(u/H,v)
    def test_password_discount_crosscheck(self):
        for t in ('pre','post'):
            j=reactive_history(lockin_models(),3,timing=t,objective='policy_regret',discount='1/2');D,U=verify_job(j)['bounds'];offset=int(t=='post');v=sum(Q(1,2)**k*(1-Q(1,2)**(k+offset)) for k in range(3));self.assertEqual([D,U],[v,v])
    def test_password_large(self):self.assertEqual(verify_job(reactive_password(100,100))['asymptotic'],[1,1])
    def test_quantile(self):self.eq('quantile',1)
    def test_discounted_tail(self):self.eq('discounted-tail',1)
    def test_discounted_risk(self):self.eq('discounted-risk','7/16','9/16')
    def test_discounted_regret(self):self.eq('discounted-regret','27/64','43/64')
    def test_reset_memory(self):self.eq('regret-reset-unrestricted',0,1);self.eq('regret-reset-local',0)
    def test_reset_regret_discount(self):self.eq('regret-reset-local-discounted','7/12')
    def test_reset_hidden(self):self.eq('reset-hidden','1/4')
    def test_reset_reveal(self):self.eq('reset-reveal',0)
    def test_reset_discount(self):self.eq('reset-discounted','1/6')
    def test_nonreset(self):self.eq('nonreset','1/4','3/4')
    def test_state_info(self):self.eq('state-blind',1);self.eq('state-informed',2)
    def test_negative_regret(self):self.eq('open-comparator','-1/2')
    def test_markov_pre(self):self.eq('markov-pre','1/2')
    def test_markov_post(self):self.eq('markov-post',1)
    def test_markov_discount(self):self.eq('markov-discounted','1/2')
    def test_markov_multichain(self):self.eq('markov-multichain','1/4','3/4')
    def test_polytope(self):self.eq('polytope',1);self.assertEqual(self.r['polytope']['vertex_count'],1)
    def test_polytope_free(self):self.eq('polytope-free',1);self.assertEqual(self.r['polytope-free']['vertex_count'],2)
    def test_profile(self):self.assertEqual(self.r['profile']['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_joint_pre(self):self.eq('joint-pre','1/2');self.assertEqual(self.r['joint-pre']['pure_minimax'],1)
    def test_joint_post(self):self.eq('joint-post',1)
    def test_joint_discounted(self):self.eq('joint-discounted','1/8','3/8')
    def test_joint_tail(self):self.eq('joint-tail','1/2')
    def test_joint_shared(self):self.eq('joint-shared',0)
    def test_joint_reset(self):self.eq('joint-reset','1/2')
    def test_joint_local_information(self):
        M,W,I=coupled_flip();W[1]['observations']=2;W[1]['next']=[[[[0,0],[1,1]]]]*2;j=reactive_joint(M,W,I,2,timing='pre');g,V=joint_game(j['model']);self.assertEqual(len(g.P),4);self.assertTrue(all(p[1][0]==p[1][1] for p in g.P))
    def test_independent_bruteforce_tail(self):
        # Complete deterministic rule enumeration in one-state, two-action H=2.
        for tim in ('pre','post'):
            raw=spec(mode_catalog(),2,timing=tim,objective='tail',threshold='1/2');g=HistoryGame(raw);w=[Q(i+1,len(g.P)*(len(g.P)+1)//2) for i in range(len(g.P))];t0=spec(mode_catalog(),2,timing=tim,objective='policy_regret');cg=CausalTailGame({k:v for k,v in t0.items() if k not in ('objective','threshold','reference')}|dict(reference='expected_oracle',max_adversaries=4096));trees=cg.effective_trees();self.assertLessEqual(len(trees),4096);self.assertEqual(g.best_response(w)[0],max(dot(w,g.payoff(t)) for t in trees))
    def test_random_tail_independent_enumeration(self):
        rng=random.Random(44);raw=spec(mode_catalog(),2,timing='post',objective='excess',threshold='1/3');g=HistoryGame(raw);s=spec(mode_catalog(),2,timing='post',objective='policy_regret');cg=CausalTailGame({k:v for k,v in s.items() if k not in ('objective','threshold','reference')}|dict(reference='expected_oracle',max_adversaries=4096));trees=cg.effective_trees()
        for _ in range(8):
            a=[rng.randrange(1,8) for _ in g.P];w=[Q(x,sum(a)) for x in a];self.assertEqual(g.best_response(w)[0],max(dot(w,g.payoff(t)) for t in trees))
    def test_tail_zero_atom(self):self.assertEqual(verify_job(reactive_history(mode_catalog(),1,objective='tail',threshold=1))['bounds'],[0,0])
    def test_oblivious(self):self.assertEqual(verify_job(reactive_history(mode_catalog(),2,timing='oblivious',objective='tail',threshold=0))['bounds'],[Q(3,4)]*2)
    def test_budget(self):self.assertEqual(verify_job(reactive_history(mode_catalog(),2,objective='risk',action_costs=[0,1],budget=0))['plan_count'],1)
    def test_no_global_budget(self):
        with self.assertRaises(ValueError):reactive_discounted(mode_catalog(),2,max_switches=0)
    def test_reset_reject(self):
        with self.assertRaises(ValueError):reactive_reset_discounted(absorbing(),2)
    def test_reset_regret_reject(self):
        with self.assertRaises(ValueError):reactive_reset_discounted(lockin_models(),2,objective='policy_regret')
    def test_polytope_nonlinear_reject(self):
        with self.assertRaises(ValueError):reactive_polytope(mode_catalog(),1,objective='tail')
    def test_polytope_empty(self):
        with self.assertRaises(ValueError):reactive_polytope(mode_catalog(),1,equalities=[[1,0]],targets=[2])
    def test_tamper_weights(self):
        j=copy.deepcopy(self.jobs['reactive/pre-risk']);j['certificate']['weights'][0]=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_tree(self):
        j=copy.deepcopy(self.jobs['reactive/pre-risk']);j['certificate']['rules'][0][0][0]=99
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_quantile(self):
        j=copy.deepcopy(self.jobs['reactive/quantile']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_discounted_tail(self):
        j=copy.deepcopy(self.jobs['reactive/discounted-tail']);j['threshold']=0
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_markov(self):
        j=copy.deepcopy(self.jobs['reactive/markov-pre']);j['local'][0]['prior']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_joint(self):
        j=copy.deepcopy(self.jobs['reactive/joint-pre']);j['model']['constraints']=[dict(scope=[0,1],event=[[0,1],[1,0]],target=0)]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['reactive/profile']);j['subproblems'].pop('0')
        with self.assertRaises(ValueError):verify_job(j)
    def test_roundtrip(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(verify_job(j)))
