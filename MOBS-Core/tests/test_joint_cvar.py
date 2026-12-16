import unittest,copy,json,random
from fractions import Fraction as Q
from mobs.joint_cvar import *
from mobs.joint_cvar_contract import TrajectoryGame,mixture_lower,autonomous_risk
from mobs.joint_cvar_benchmark import jobs,mixture_gap,cancellation,nonreset,signed,hidden_reset,gap_options,coupled_flip,joint_reset
from mobs.cvar_contract import common_risk,cvar_law
from mobs.protocol import canonical
from mobs.verify import verify_job

class JointCVaRTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(v) for k,v in cls.jobs.items()}
    def eq(self,k,v):self.assertEqual(self.r[k]['bounds'],[Q(v)]*2)
    def test_pre_mean(self):self.eq('flip-pre-1-mixture','1/2')
    def test_pre_tail(self):self.eq('flip-pre-1_2-mixture',1)
    def test_post_mean(self):self.eq('flip-post-1-mixture',1)
    def test_post_tail(self):self.eq('flip-post-1_2-mixture',1)
    def test_pre_scenario_mean(self):self.eq('flip-pre-1-scenario','1/2')
    def test_pre_scenario_tail(self):self.eq('flip-pre-1_2-scenario',1)
    def test_post_scenario(self):self.eq('flip-post-1_2-scenario',1)
    def test_gap_scenario(self):self.eq('gap-scenario','2/3')
    def test_gap_mixture(self):self.eq('gap-mixture','3/4')
    def test_gap_interior_threshold(self):self.assertEqual(self.r['gap-mixture']['threshold'],Q(1,4))
    def test_gap_prior(self):self.assertEqual(self.r['gap-mixture']['mixture_lower'],Q(3,4))
    def test_gap_incomplete(self):
        l,u=self.r['gap-initial']['bounds'];self.assertLessEqual(l,Q(3,4));self.assertGreaterEqual(u,Q(3,4))
    def test_gap_analytic(self):
        A=[(Q(0),Q(1,2)),(Q(1),Q(1,2))];B=[(Q(1,2),Q(1,2)),(Q(3,4),Q(1,2))];self.assertEqual(common_risk([A,B],Q(3,4))[0],Q(3,4));self.assertEqual(cvar_law(A,Q(3,4))['value'],Q(2,3));self.assertEqual(cvar_law(B,Q(3,4))['value'],Q(2,3))
    def test_stage(self):self.eq('cancellation-stage',2)
    def test_total(self):self.eq('cancellation-total',0)
    def test_regret(self):self.eq('cancellation-regret',0)
    def test_difference(self):self.eq('cancellation-difference',0)
    def test_signed(self):self.eq('signed-negative',-2)
    def test_signed_discount(self):self.eq('signed-discounted',-1)
    def test_fixed_law(self):self.eq('flip-fixed',0)
    def test_discount(self):self.assertEqual(self.r['gap-discounted']['bounds'],[Q(3,16),Q(7,16)])
    def test_discount_tail(self):self.assertEqual(self.r['flip-discounted-pre']['tail'],Q(1,4))
    def test_reset(self):self.eq('average-reset','1/2')
    def test_rare_reset(self):self.eq('average-reset-rare','1/2')
    def test_nonreset(self):self.eq('average-nonreset','3/4');self.assertTrue(self.r['average-nonreset']['autonomous_exact'])
    def test_average_cancellation(self):self.eq('average-cancellation',0)
    def test_average_signed(self):self.eq('average-signed',-1)
    def test_structural_reset(self):self.eq('structural-reset','1/4');self.assertTrue(self.r['structural-reset']['physical_reset'])
    def test_hidden_reset(self):self.eq('hidden-reset','1/4');self.assertTrue(self.r['hidden-reset']['physical_reset'])
    def test_revealed_reset(self):self.eq('revealed-reset',0)
    def test_hidden_prefix(self):self.eq('hidden-prefix',1)
    def test_finite_concentration(self):self.assertEqual(self.r['hidden-reset']['finite_horizon_bounds'][-1],[Q(1,4),Q(13,50)])
    def test_nonreset_interval(self):self.assertEqual(self.r['average-flip']['bounds'],[Q(1,4),Q(3,4)])
    def test_risk_curve(self):self.assertEqual(self.r['curve']['levels'],[[Q(1,2)]*2,[Q(2,3)]*2,[Q(1)]*2,[Q(1)]*2])
    def test_tamper_eta(self):
        j=copy.deepcopy(self.jobs['joint-cvar/gap-mixture']);j['certificate']['eta']=3
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_partition(self):
        j=copy.deepcopy(self.jobs['joint-cvar/gap-mixture']);j['certificate']['partition']['children']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_mixture_prior(self):
        j=copy.deepcopy(self.jobs['joint-cvar/gap-mixture']);j['certificate']['mixture_witness']['prior']=[0]*len(j['certificate']['mixture_witness']['prior'])
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_scenario(self):
        j=copy.deepcopy(self.jobs['joint-cvar/gap-scenario']);j['certificate']['priors'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['joint-cvar/gap-mixture']);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['joint-cvar/curve']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_average(self):
        j=copy.deepcopy(self.jobs['joint-cvar/hidden-reset']);j['certificate']['prior']=[0]*len(j['certificate']['prior'])
        with self.assertRaises(ValueError):verify_job(j)
    def test_reject_alpha(self):
        with self.assertRaises(ValueError):joint_trajectory_cvar(*coupled_flip(),2,alpha=0)
    def test_reject_scenario_cap(self):
        with self.assertRaises(ValueError):joint_trajectory_cvar(*mixture_gap(),2,nature_risk='scenario',max_rules=1,**gap_options())
    def test_reject_table_total(self):
        with self.assertRaises(ValueError):joint_trajectory_cvar(*mixture_gap(),2,aggregation='trajectory_spread',**gap_options())
    def test_reject_average_discount(self):
        with self.assertRaises(ValueError):joint_trajectory_average_cvar(*joint_reset(),2,discount='1/2')
    def test_roundtrip(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_exact_separation_vs_enumeration(self):
        rng=random.Random(45)
        for timing in ('pre','post','oblivious'):
            g=TrajectoryGame(model(*coupled_flip(),2,timing=timing),'trajectory_spread',Q(2,3));g.limit=128;g.next_support=lambda supp,j,a,o:__import__('mobs.endogenous_tail_contract',fromlist=['CausalTailGame']).CausalTailGame.next_support(g,supp,j,a,o);from mobs.endogenous_tail_contract import CausalTailGame
            ts=CausalTailGame.effective_trees(g);self.assertLessEqual(len(ts),128)
            for _ in range(5):
                w=[Q(rng.randrange(1,5)) for p in g.P];w=[p/sum(w) for p in w];l=Q(rng.randrange(4),4);g.interval=(l,l+Q(1,2));v,t=g.best_response(w);self.assertEqual(v,max(sum(x*y for x,y in zip(w,g.payoff(t))) for t in ts))
    def test_autonomous_stochastic(self):
        # Different observations do not change the reward path when all physical rows coincide.
        w=dict(contexts=[[0],[0]],next=[[[[0,0],[1,0]]]]*2,losses=[[0],[1]],observations=1,fixed_action=0);v=dict(contexts=[[0]],next=[[[[0,0],[0,0]]]],losses=[[0]],observations=1,fixed_action=0);r=joint_trajectory_average_cvar([['1/2']*2],[w,v],[1,0],2,alpha='1/20')['summary'];self.assertEqual(r['bounds'],[Q(1,2)]*2)
