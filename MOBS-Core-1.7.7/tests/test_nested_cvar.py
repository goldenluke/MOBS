import unittest, json, random
from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
from mobs.nested_cvar import *
from mobs.nested_cvar_contract import tail, rho, matrix_data, policy_catalog, finite_spec, bellman, mdp_spec
from mobs.nested_cvar_benchmark import delayed,reverse_gap,hidden,risk_choice,robust_rows,mixture_rows,jobs
from mobs.nonstationary_benchmark import mode_catalog
from mobs.regret_benchmark import coin
from mobs.regret_contract import evaluate,prepare
from mobs.protocol import canonical
from mobs.verify import verify_job

class NestedCVaR(unittest.TestCase):
    def test_tail_atoms(self):self.assertEqual(tail([Q(1,3),Q(2,3)],[Q(1),Q(0)],Q(1,2)),(Q(2,3),[Q(2,3),Q(1,3)],Q(0)))
    def test_tail_zero(self):self.assertEqual(rho([Q(1),Q(0)],[Q(0),Q(9)],Q(1,10)),0)
    def test_tail_signed(self):self.assertEqual(rho([Q(1,2)]*2,[Q(-2),Q(-1)],Q(1,4)),-1)
    def test_tail_duality_random(self):
        rng=random.Random(251)
        for _ in range(100):
            p=[Q(1,5)]*5;z=[Q(rng.randrange(-10,11),7) for j in p];a=Q(rng.randrange(1,11),10);self.assertEqual(rho(p,z,a),min(t+sum(w*max(0,x-t) for w,x in zip(p,z))/a for t in z))
    def test_amplification(self):
        r=verify_job(nested_cvar_tree(delayed()));self.assertEqual((r['static'],r['nested'],r['product_tail_upper']),(Q(1,2),1,1))
    def test_reverse_gap(self):
        r=verify_job(nested_cvar_tree(reverse_gap()));self.assertEqual((r['nested'],r['static']),(Q(1,2),Q(11,20)))
    def test_tree_mean(self):self.assertEqual(verify_job(nested_cvar_tree(delayed(),1))['nested'],Q(1,4))
    def test_tree_discount(self):self.assertEqual(verify_job(nested_cvar_tree(delayed(),discount='1/2'))['nested'],Q(1,4))
    def test_tree_schedule(self):self.assertEqual(verify_job(nested_cvar_tree(delayed(),['1/2',1]))['nested'],Q(1,2))
    def test_leaf(self):self.assertEqual(verify_job(nested_cvar_tree({'loss':'1/3'},[]))['nested'],Q(1,3))
    def test_tree_tamper(self):
        j=nested_cvar_tree(delayed());j['summary']['witness']['distorted']=[1,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tree_invalid(self):
        t=delayed();t['children'][0]['p']='1/3'
        with self.assertRaises(ValueError):nested_cvar_tree(t)
    def test_hidden(self):self.assertEqual(verify_job(nested_cvar([hidden()],2,latent_alpha='1/2'))['bounds'],[2,2])
    def test_public(self):self.assertEqual(verify_job(nested_cvar([hidden()],2,filtration='observable'))['bounds'],[1,1])
    def test_public_latent(self):self.assertEqual(verify_job(nested_cvar([hidden()],2,filtration='observable',latent_alpha='1/2'))['bounds'],[2,2])
    def test_mean_consistency(self):
        from mobs.endogenous_contract import thaw
        for f in ('physical','observable'):
            raw=dict(models=[coin('3/4'),coin('1/4')],horizon=3,alpha=1,filtration=f);s,P,M,_=matrix_data(raw);r=prepare(raw['models'],3)
            for j,p in enumerate(P):self.assertEqual([row[j] for row in M],evaluate(r,thaw(p)))
    def test_pure(self):self.assertEqual(verify_job(nested_cvar(mode_catalog(),2))['bounds'],[1,1])
    def test_lottery(self):self.assertEqual(verify_job(nested_cvar(mode_catalog(),2,mix=True))['bounds'],[Q(1,2)]*2)
    def test_lottery_tail(self):self.assertEqual(verify_job(nested_cvar(mode_catalog(),2,mix=True,lottery_alpha='1/2'))['bounds'],[1,1])
    def test_profile(self):self.assertEqual(verify_job(nested_cvar_profile(mode_catalog(3),1,objective='regret',mix=True))['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_profile_tamper(self):
        j=nested_cvar_profile(mode_catalog(),1);j['subproblems'].pop('0')
        with self.assertRaises(ValueError):verify_job(j)
    def test_open_loop(self):
        r=verify_job(nested_cvar([coin('3/4'),coin('1/4')],3,alpha='3/4',mix=True,objective='regret',compare_open_loop=True));self.assertEqual(r['bounds'],[Q(7,12)]*2);self.assertEqual(r['open_loop_bounds'],[Q(3,4)]*2)
    def test_budget(self):
        r=verify_job(nested_cvar(mode_catalog(),2,action_costs=[0,1],budget=0));self.assertEqual(r['plan_count'],1);self.assertEqual(r['bounds'],[2,2])
    def test_prior_tamper(self):
        j=nested_cvar(mode_catalog(),2,mix=True);j['certificate']['priors']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_weights_tamper(self):
        j=nested_cvar(mode_catalog(),2);j['certificate']['weights'][0]=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_nonstationary(self):
        r=verify_job(nested_cvar_nonstationary(mode_catalog(),2,max_switches=1,mix=True,objective='regret'));self.assertEqual(r['bounds'],[1,1]);self.assertEqual(r['path_count'],4)
    def test_nonstationary_fixed(self):self.assertEqual(verify_job(nested_cvar_nonstationary(mode_catalog(),2,max_switches=0,mix=True,objective='regret'))['bounds'],[Q(1,2)]*2)
    def test_nonstationary_tamper(self):
        j=nested_cvar_nonstationary(mode_catalog(),2);j['paths'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_mdp_mean(self):
        R,C=risk_choice();r=verify_job(nested_cvar_mdp(R,C,2,alpha=1));self.assertEqual(r['values'][0],Q(1,10));self.assertEqual(r['steps'][0]['policy'][0],1)
    def test_mdp_tail(self):
        R,C=risk_choice();r=verify_job(nested_cvar_mdp(R,C,2,alpha='1/20'));self.assertEqual(r['values'][0],Q(1,5));self.assertEqual(r['steps'][0]['policy'][0],0)
    def test_mdp_mixture(self):
        R,C,V=mixture_rows();f=verify_job(nested_cvar_mdp(R,C,1,terminal=V));r=verify_job(nested_cvar_mdp(R,C,1,terminal=V,row_aggregation='mixture'));self.assertEqual((f['values'][0],r['values'][0]),(Q(1,2),Q(9,16)));self.assertEqual(r['steps'][0]['witnesses'][0]['mixture'],[Q(1,2)]*2)
    def test_mdp_row_rejection(self):
        R,C=robust_rows();R[0][0][0]=[1,1]
        with self.assertRaises(ValueError):nested_cvar_mdp(R,C,2)
    def test_mdp_monotonicity(self):
        R,C=robust_rows();s=mdp_spec(dict(rows=R,costs=C,alpha='1/2',discount='1/2'));v=[Q(1,3),Q(2,3)];u=[x+Q(1,7) for x in v];self.assertEqual([x+Q(1,14) for x in bellman(s,v)[0]],bellman(s,u)[0])
    def test_mdp_schedule(self):
        R,C=robust_rows();r=verify_job(nested_cvar_mdp(R,C,3,alpha_schedule=[1,'1/2','1/4']));self.assertEqual(len(r['steps']),3)
    def test_infinite_exact(self):self.assertEqual(verify_job(nested_cvar_infinite([[[[1]]]],[[['1/4']]],discount='3/4',value=[1],iterations=0))['bounds'],[(1,1)])
    def test_infinite_enclosure(self):
        R,C=robust_rows();r=verify_job(nested_cvar_infinite(R,C,discount='1/2',iterations=24));self.assertLessEqual(r['bounds'][0][0],Q(2,3));self.assertGreaterEqual(r['bounds'][0][1],Q(2,3));self.assertLess(r['bounds'][0][1]-r['bounds'][0][0],Q(1,10**6))
    def test_infinite_truncated(self):
        R,C=robust_rows();r=verify_job(nested_cvar_infinite(R,C,iterations=0));self.assertEqual(r['exact'],0)
    def test_infinite_tamper(self):
        R,C=robust_rows();j=nested_cvar_infinite(R,C);j['summary']['bounds'][0]=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_average_exact(self):self.assertEqual(verify_job(nested_cvar_average([[[[0,1]]],[[[1,0]]]],[[[0]],[[1]]],potential=[0,'1/2']))['bounds'],[Q(1,2)]*2)
    def test_average_multichain(self):self.assertEqual(verify_job(nested_cvar_average([[[[1,0]]],[[[0,1]]]],[[[0]],[[1]]],iterations=4))['bounds'],[0,1])
    def test_roundtrip(self):
        for k,j in jobs().items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_alpha_invalid(self):
        with self.assertRaises(ValueError):nested_cvar(mode_catalog(),2,alpha=0)
    def test_catalog_limit(self):
        with self.assertRaises(ValueError):nested_cvar(mode_catalog(),5)
