import unittest,copy,json
from fractions import Fraction as Q
from itertools import product
from mobs.endogenous import endogenous_game,endogenous_profile,endogenous_lockin
from mobs.endogenous_contract import prepare,Game,certificate
from mobs.endogenous_benchmark import lockin_models,state_models
from mobs.nonstationary_benchmark import mode_catalog
from mobs.nonstationary import nonstationary_regret
from mobs.regret_benchmark import coin
from mobs.verify import verify_job
from mobs.protocol import canonical

class EndogenousTests(unittest.TestCase):
    def val(self,models,h,expected,**kwargs):
        job=endogenous_game(models,h,**kwargs);r=verify_job(job)
        self.assertEqual(r['bounds'],[expected,expected]);return job
    def test_oblivious(self):self.val(mode_catalog(),2,Q(1),timing='oblivious')
    def test_pre(self):self.val(mode_catalog(),2,Q(1),timing='pre')
    def test_post(self):self.val(mode_catalog(),2,Q(2),timing='post')
    def test_post_policy_regret(self):self.val(mode_catalog(),2,Q(5,4),timing='post',objective='policy_regret')
    def test_pre_policy_regret(self):self.val(mode_catalog(),2,Q(1),timing='pre',objective='policy_regret')
    def test_oblivious_policy_regret(self):
        j=self.val(mode_catalog(),2,Q(1),timing='oblivious',objective='policy_regret')
        self.assertEqual(verify_job(j)['bounds'],verify_job(nonstationary_regret(mode_catalog(),2))['bounds'])
    def test_history_adaptivity(self):self.val(state_models(),2,Q(3,2),timing='pre')
    def test_oblivious_state(self):self.val(state_models(),2,Q(1),timing='oblivious')
    def test_state_information(self):self.val(state_models(),2,Q(2),state_information=True)
    def test_hidden_state(self):self.val(state_models(False),2,Q(1))
    def test_state_budget(self):self.val(state_models(),2,Q(3,2),state_information=True,max_switches=0)
    def test_lockin_pre(self):self.val(lockin_models(),3,Q(0),timing='pre',objective='policy_regret',max_switches=0)
    def test_lockin_post(self):self.val(lockin_models(),3,Q(3,2),timing='post',objective='policy_regret',max_switches=0)
    def test_lockin_oblivious(self):self.val(lockin_models(),3,Q(0),timing='oblivious',objective='policy_regret',max_switches=0)
    def test_analytic_lockin(self):
        for a in (2,3):
            j=endogenous_lockin(1000,a);self.assertEqual(verify_job(j)['bounds'],[Q(1000*(a-1),a)]*2)
    def test_lockin_discount(self):
        self.assertEqual(verify_job(endogenous_lockin(3,2,'1/2'))['bounds'],[Q(7,8)]*2)
        self.val(lockin_models(),3,Q(7,8),discount='1/2',timing='post',objective='policy_regret',max_switches=0)
    def test_zero_learner_budget(self):self.val(mode_catalog(),2,Q(0),timing='post',objective='policy_regret',action_costs=[0,1],budget=0)
    def test_discount(self):self.val(mode_catalog(),2,Q(3,2),timing='post',discount='1/2')
    def test_variation(self):self.val([coin('3/4'),coin('1/4')],2,Q(3,8),timing='post',objective='policy_regret',variation='1/4')
    def test_profile(self):
        r=verify_job(endogenous_profile(mode_catalog(3),1,timing='post',objective='policy_regret'))
        self.assertEqual(r['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_serialization(self):
        j=endogenous_game(mode_catalog(),2,timing='post',objective='policy_regret');self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json.loads(canonical(j)))))
    def test_bad_prior(self):
        j=endogenous_game(mode_catalog(),1);j['certificate']['learner_weights'][0]=Q(2)
        with self.assertRaises(ValueError):verify_job(j)
    def test_bad_mode(self):
        j=endogenous_game(mode_catalog(),1);j['certificate']['adversaries'][0][0][0]=9
        with self.assertRaises(ValueError):verify_job(j)
    def test_bad_switch_off_path(self):
        j=endogenous_game(lockin_models(),2,max_switches=0);tree=j['certificate']['adversaries'][0];root=tree[0][0];tree[0][1][1][0][0][0]=1-root
        with self.assertRaises(ValueError):verify_job(j)
    def test_missing_branch(self):
        j=endogenous_game(mode_catalog(),1,timing='post');j['certificate']['adversaries'][0][0][1]=None
        with self.assertRaises(ValueError):verify_job(j)
    def test_invalid_initial(self):
        ms=state_models();ms[1]['initial']=[1,0]
        with self.assertRaises(ValueError):endogenous_game(ms,1)
    def test_bad_information(self):
        with self.assertRaises(ValueError):endogenous_game(mode_catalog(),1,timing='oblivious',state_information=True)
    def test_bad_summary(self):
        j=endogenous_lockin(100);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_interrupted_bounds(self):
        j=endogenous_game(mode_catalog(),2,timing='post',objective='policy_regret',rounds=1);D,U=verify_job(j)['bounds'];self.assertLessEqual(D,Q(5,4));self.assertGreaterEqual(U,Q(5,4))
    def test_one_step_exhaustive(self):
        # Explicit enumeration of all post-action strategies, without the recursive optimizer.
        for objective in ('risk','policy_regret'):
            g=Game(prepare(mode_catalog(3),1,timing='post',objective=objective));w=[Q(1,6),Q(1,3),Q(1,2)]
            rows=[g.payoff([[[j,[None]*3] for j in p]]) for p in product(range(3),repeat=3)]
            expected=max(sum(a*b for a,b in zip(w,row)) for row in rows)
            self.assertEqual(g.best_response(w)[0],expected)
    def test_two_step_exhaustive(self):
        # Enumerate all causal pre-action trees for 1 observation, 2 actions, 2 modes.
        for obj in ('risk','policy_regret'):
            g=Game(prepare(lockin_models(),2,objective=obj));w=[Q(1,10),Q(2,10),Q(3,10),Q(4,10)]
            leaves=[[[j,[[None],[None]]]] for j in range(2)]
            ts=[[[j,[[a],[b]]]] for j,a,b in product(range(2),leaves,leaves)]
            expected=max(sum(a*b for a,b in zip(w,g.payoff(t))) for t in ts)
            self.assertEqual(g.best_response(w)[0],expected)
    def test_signed_oracle(self):
        g=Game(prepare(mode_catalog(),2,timing='post'));N=len(g.P);w=[Q(1,N)]*N;w[0]-=1
        z,t=g.optimize(w);self.assertEqual(z,sum(a*b for a,b in zip(w,g.cost_vector(t))))
    def test_profile_missing_subset(self):
        j=endogenous_profile(mode_catalog(),1);del j['subproblems']['0']
        with self.assertRaises(ValueError):verify_job(j)
    def test_plan_limit(self):
        with self.assertRaises(ValueError):Game(prepare(mode_catalog(),4,timing='oblivious',objective='policy_regret'))
    def test_infeasible_budget(self):
        with self.assertRaises(ValueError):endogenous_game(mode_catalog(),2,action_costs=[1,2],budget=1)
    def test_state_info_signed(self):
        # Two actions, hidden state, state-aware adversary; compare one-step trees exhaustively.
        ms=state_models(False)
        for m in ms:m['actions']=['a','b'];m['rows']*=2;m['losses']=[m['losses'][0],list(reversed(m['losses'][0]))]
        g=Game(prepare(ms,1,timing='post',state_information=True,objective='policy_regret'));w=[Q(2,3),Q(1,3)]
        ts=[[[[p[0],[None]],[p[1],[None]]],[[p[2],[None]],[p[3],[None]]]] for p in product(range(2),repeat=4)]
        self.assertEqual(g.best_response(w)[0],max(sum(a*b for a,b in zip(w,g.payoff(t))) for t in ts))

if __name__=='__main__':unittest.main()
