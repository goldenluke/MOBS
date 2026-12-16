import unittest, copy,json,random
from fractions import Fraction as Q
from mobs.dynamic_causal_benchmark import *
from mobs.dynamic_causal_contract import Problem,Model,eval_score,cover,affine_chain_data
from mobs.verify import verify_job
from mobs.protocol import canonical

class DynamicCausalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(j) for k,j in cls.jobs.items()}
    def test_coarse(self):self.assertEqual(self.r['reused-parameter-coarse']['maximum'],[Q(1,4),Q(1,2)])
    def test_interior(self):self.assertEqual(self.r['reused-parameter-exact']['maximum'],[Q(1,4)]*2)
    def test_degree(self):self.assertEqual(self.r['reused-parameter-exact']['degrees'],[2])
    def test_persistent(self):self.assertEqual(self.r['persistent-switch']['value'],0)
    def test_iid(self):self.assertEqual(self.r['iid-switch']['value'],Q(1,2))
    def test_alternating(self):self.assertEqual(self.r['alternating-switch']['value'],1)
    def test_path(self):self.assertEqual(self.r['alternating-path']['value'],1)
    def test_factor(self):self.assertEqual(self.r['independent-joint']['minimum'],[Q(1,4)]*2)
    def test_relaxation(self):self.assertEqual(self.r['relaxed-joint']['maximum'],[Q(1,2)]*2);self.assertEqual(self.r['relaxed-joint']['minimum'],[0,0])
    def test_profile(self):self.assertEqual(self.r['collective-profile']['levels'],[[0,0],[0,0],[Q(1,8),Q(9,64)]])
    def test_infeasible(self):self.assertEqual(self.r['infeasible-fixed']['status'],'infeasible')
    def test_conditional(self):self.assertEqual(self.r['conditional-cross-world']['value'],1);self.assertEqual(self.r['conditional-cross-world']['evidence'],Q(1,2))
    def test_marginal(self):self.assertEqual(self.r['marginal-cross-world']['value'],Q(1,2))
    def test_effect(self):self.assertEqual(self.r['interventional-effect']['value'],0)
    def test_collider(self):self.assertEqual(self.r['collider']['bounds'],[Q(1,16)]*2)
    def test_separation(self):self.assertTrue(self.r['separation-independent']['separated']);self.assertFalse(self.r['separation-collider']['separated'])
    def test_separation_iid(self):self.assertTrue(self.r['separation-iid']['separated']);self.assertFalse(self.r['separation-persistent']['separated'])
    def test_intervention_graph(self):self.assertTrue(self.r['separation-do']['separated'])
    def test_game(self):self.assertEqual(self.r['game']['bounds'],[Q(1,2)]*2)
    def test_discounted(self):self.assertEqual(self.r['discounted']['minimum'],[Q(15,32),Q(17,32)])
    def test_discounted_cvar(self):self.assertEqual(self.r['discounted-cvar']['maximum'],[Q(15,16),1])
    def test_fixed_persistent(self):self.assertEqual(self.r['fixed-persistent']['cvar'],1);self.assertEqual(self.r['fixed-persistent']['discounted_mean'],Q(1,2))
    def test_fixed_iid(self):self.assertEqual(self.r['fixed-iid']['cvar'],Q(1,2))
    def test_fixed_periodic(self):self.assertEqual(self.r['fixed-alternating']['gain_law'],[(Q(1,2),Q(1))])
    def test_fixed_difference(self):self.assertEqual(self.r['fixed-difference']['gain_law'],[(-1,Q(1,2)),(1,Q(1,2))])
    def test_average(self):self.assertEqual(self.r['average-parity']['maximum'],[Q(1,2)]*2);self.assertEqual(self.r['average-parity']['minimum'],[0,0])
    def test_average_iid(self):self.assertEqual(self.r['average-iid']['maximum'],[1,1])
    def test_feedback(self):
        G,W=feedback(True)
        for p in [0,Q(1,4),1]:
            j=dynamic_causal_fixed(G,W,[prob(0,'X')],point=[[1-p,p]]);self.assertEqual(verify_job(j)['mean'],0 if p==0 else Q(1,2))
    def test_policy_lag(self):
        G,W=confounded();W={'f':[{'A':{'parents':[['Y',1]],'table':[1,0]}}]};r=verify_job(dynamic_causal_evaluate(G,W,2,mean(prob(1,'A'))));self.assertEqual(r['value'],Q(1,2))
    def test_periodic_intervention(self):
        G,W=binary();G['period']=2;G['sources'][0]['transitions']*=2;G['nodes'][0]['tables']*=2;W={'f':[{'X':0},{'X':1}]};r=verify_job(dynamic_causal_fixed(G,W,[prob(0,'X')]));self.assertEqual(r['mean'],Q(1,2))
    def test_response_map(self):
        a,x=dynamic_response_node('X',2,[],[],'U',law=['1/4','3/4']);G=graph([a],[x]);self.assertEqual(verify_job(dynamic_causal_evaluate(G,W,2,mean(prob(1,'X'))))['value'],Q(3,4))
    def test_CI_generation(self):
        G,W=two_sources();cs=dynamic_independence_constraints(G,W,2,[[0,'f','X']],[[1,'f','Y']]);self.assertEqual(len(cs),4);self.assertEqual(verify_job(dynamic_causal_audit(G,W,2,cs))['bounds'],[0,0])
    def test_reused_row_random(self):
        G,W=binary(unknown=True);rng=random.Random(42);J=mean(S((1,ev(0,'X',1)+ev(1,'X',0))));P=Problem(raw(G,W,2)|{'objective':J},'bounds')
        for _ in range(30):
            p=Q(rng.randrange(101),100);self.assertEqual(P.val(((1-p,p),))[1],p*(1-p))
    def test_bernstein_normalization_and_enclosure(self):
        G,W=binary(unknown=True);J=mean(S((1,ev(0,'X',1)+ev(1,'X',0))));P=Problem(raw(G,W,2)|{'objective':J},'bounds');L=P.bernstein(P.M.root);self.assertEqual(len(L),3);self.assertTrue(all(sum(l.values())==1 for l in L));self.assertEqual(P.cell(P.M.root),(0,Q(1,2)))
    def test_two_unknown_blocks(self):
        G,W=two_sources(True);J=mean(S((1,ev(0,'X',1)+ev(1,'Y',1))));P=Problem(raw(G,W,2)|{'objective':J},'bounds');self.assertEqual(P.cell(P.M.root),(0,1));self.assertEqual(P.val(((Q(1,3),Q(2,3)),(Q(3,4),Q(1,4))))[1],Q(1,6))
    def test_tv_fallback(self):
        G=graph([iid('U'+str(i),'p'+str(i)) for i in range(6)],[node('X',[['U0',0]],[0,1])],{'p'+str(i):2 for i in range(6)});P=Problem(raw(G,W,2)|{'objective':mean(prob(1,'X'))},'bounds');self.assertIsNone(P.bernstein(P.M.root));self.assertEqual(P.cell(P.M.root),(0,1));self.assertIn('tv',P.methods)
    def test_reject_cycle(self):
        G,W=binary();G['nodes'][0]['parents']=[['X',0]]
        with self.assertRaises(ValueError):Model(G,W)
    def test_reject_row(self):
        G,W=binary();G['sources'][0]['initial']=[1,1]
        with self.assertRaises(ValueError):Model(G,W)
    def test_reject_future_policy(self):
        G,W=confounded();W={'f':[{'A':{'parents':[['Y',0]],'table':[0,1]}}]}
        with self.assertRaises(ValueError):Model(G,W)
    def test_reject_latent_policy(self):
        G,W=binary();W={'f':[{'X':{'parents':[['U',0]],'table':[0,1]}}]}
        with self.assertRaises(ValueError):Model(G,W)
    def test_reject_evidence(self):
        G,W=binary();o=dict(kind='conditional',score=prob(0,'X'),evidence=ev(0,'X',1),minimum_evidence=0)
        with self.assertRaises(ValueError):dynamic_causal_bounds(G,W,1,o)
    def test_reject_nonaffine(self):
        G,W=two_sources(True)
        with self.assertRaises(ValueError):dynamic_causal_global_average(G,W,[prob(0,'X')])
    def test_reject_same_parameter_two_draws(self):
        G=graph([iid('U'),iid('V')],[node('X',[['U',0]],[0,1])],{'p':2})
        with self.assertRaises(ValueError):dynamic_causal_global_average(G,W,[prob(0,'X')])
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['dynamic-causal/reused-parameter-exact']);j['summary']['maximum']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_cover(self):
        j=copy.deepcopy(self.jobs['dynamic-causal/reused-parameter-exact']);j['splits']=['01']
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['dynamic-causal/collective-profile']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_lp(self):
        j=copy.deepcopy(self.jobs['dynamic-causal/relaxed-joint']);j['minimum']['x']=[0]*len(j['minimum']['x'])
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_average(self):
        j=copy.deepcopy(self.jobs['dynamic-causal/average-iid']);j['inner']['model']['rewards'][1][0]=Q(1,3)
        with self.assertRaises(ValueError):verify_job(j)
    def test_json_roundtrip(self):
        for j in self.jobs.values():self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(verify_job(j)))
    def test_conditioned_bounds(self):
        G,W=binary(unknown=True);o=dict(kind='conditional',score=prob(1,'X'),evidence=ev(0,'X',1),minimum_evidence='1/2');r=verify_job(dynamic_causal_bounds(G,W,2,o,depth=4));self.assertLessEqual(r['minimum'][0],Q(1,2));self.assertEqual(r['minimum'][1],Q(1,2));self.assertEqual(r['maximum'],[1,1])
if __name__=='__main__':unittest.main()
