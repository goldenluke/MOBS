from fractions import Fraction as Q
from itertools import product
from copy import deepcopy
import unittest,json
from mobs.regret import minimax_regret,discounted_regret
from mobs.regret_contract import prepare,bayes,evaluate,oracles,verify_regret
from mobs.regret_continuous import continuous_regret,interpolate,cover
from mobs.regret_bandit import symmetric_bandit_regret,continuous_symmetric_bandit,bandit_rate,coeffs
from mobs.regret_benchmark import coin,hidden,costly_probe
from mobs.verify import verify_job
from mobs.protocol import canonical

M=[coin(Q(3,4)),coin(Q(1,4))];P=[costly_probe(0),costly_probe(1)]
class RegretTests(unittest.TestCase):
    def test_zero_horizon(self):self.assertEqual(minimax_regret(M,0)['summary']['bounds'],[0,0])
    def test_singleton(self):
        j=minimax_regret([hidden()],3);self.assertEqual(j['summary']['bounds'],[0,0]);self.assertGreater(j['summary']['oracle_losses'][0],0)
    def test_first_round(self):self.assertEqual(minimax_regret(M,1)['summary']['bounds'],[Q(1,4)]*2)
    def test_four_round(self):self.assertEqual(minimax_regret(M,4)['summary']['bounds'],[Q(37,64)]*2)
    def test_open_loop(self):
        j=minimax_regret(M,4,compare_open_loop=True);self.assertEqual(j['summary']['open_loop_bounds'],[1,1]);self.assertEqual(j['summary']['adaptivity_advantage'],[Q(27,64)]*2)
    def test_blind_linear(self):
        for h in range(5):self.assertEqual(minimax_regret([coin(0,True),coin(1,True)],h)['summary']['bounds'],[Q(h,2)]*2)
    def test_probe(self):self.assertEqual(minimax_regret(P,3)['summary']['bounds'],[Q(1,4)]*2)
    def test_probe_forbidden(self):self.assertEqual(minimax_regret(P,3,action_costs=[0,0,1],budget=0)['summary']['bounds'],[Q(3,2)]*2)
    def test_probe_budget(self):self.assertEqual(minimax_regret(P,3,action_costs=[0,0,1],budget=1)['summary']['bounds'],[Q(1,4)]*2)
    def test_infeasible_budget(self):
        with self.assertRaises(ValueError):minimax_regret(M,2,action_costs=[1,2],budget=1)
    def test_profile(self):
        j=minimax_regret([coin(0),coin('1/2'),coin(1)],2,profile=True);self.assertEqual(j['summary']['levels'],[[0,0],[Q(1,2)]*2,[Q(1,2)]*2]);self.assertEqual(j['summary']['certificates'],7)
    def test_discount(self):
        j=minimax_regret(M,4,discount='3/4');self.assertEqual(j['summary']['bounds'],symmetric_bandit_regret(4,'1/4','3/4')['summary']['bounds'])
    def test_infinite_discount(self):
        j=discounted_regret(M,5,'1/2');r=verify_job(j);self.assertEqual(r['tail'],Q(1,16));v=symmetric_bandit_regret(50,'1/4','1/2')['summary']['bounds'][0];self.assertLessEqual(r['bounds'][0],v);self.assertGreaterEqual(r['bounds'][1],v)
    def test_hidden_adaptation(self):self.assertEqual(minimax_regret([hidden(),hidden(True)],3)['summary']['bounds'],[Q(1,4)]*2)
    def test_brute_bayes(self):
        s=prepare([hidden(),hidden(True)],2);trees=[[a,[[b,[None,None]],[c,[None,None]]]] for a,b,c in product(range(2),repeat=3)]
        for i in range(9):
            p=[Q(i,8),1-Q(i,8)];D,t=bayes(s,p);self.assertEqual(D,min(sum(x*y for x,y in zip(p,evaluate(s,z))) for z in trees));self.assertEqual(D,sum(x*y for x,y in zip(p,evaluate(s,t))))
    def test_open_loop_brute(self):
        s=prepare(M,3);p=[Q(1,3),Q(2,3)];self.assertEqual(bayes(s,p,True)[0],min(sum(x*y for x,y in zip(p,evaluate(s,list(t),True))) for t in product(range(2),repeat=3)))
    def test_roundtrip(self):
        j=minimax_regret(M,3,profile=True);self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_bad_prior(self):
        j=minimax_regret(M,1);j['subproblems']['0,1']['adaptive']['prior']=[1,1];self.assertRaises(ValueError,verify_job,j)
    def test_bad_policy(self):
        j=minimax_regret(M,1);j['subproblems']['0,1']['adaptive']['policies'][0][0]=99;self.assertRaises(ValueError,verify_job,j)
    def test_bad_summary(self):
        j=minimax_regret(M,1);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_bad_budget_policy(self):
        s=prepare(P,1,action_costs=[0,0,1],budget=0);self.assertRaises(ValueError,evaluate,s,[2,[None,None]])
    def test_invalid_loss(self):
        m=coin(1);m['losses'][0]=[2];self.assertRaises(ValueError,minimax_regret,[m],1)
    def test_round_limit(self):
        r=minimax_regret(M,4,rounds=1)['summary']['bounds'];self.assertLessEqual(r[0],Q(37,64));self.assertGreaterEqual(r[1],Q(37,64))
    def test_continuous_constant(self):self.assertEqual(continuous_regret([M[0],M[0]],1,2,2)['summary']['bounds'],[0,0])
    def test_continuous_refine(self):
        a=continuous_regret([coin(0),coin(1)],1,4,2)['summary'];b=continuous_regret([coin(0),coin(1)],1,16,2)['summary'];self.assertLess(b['regret_radius'],a['regret_radius']);self.assertEqual(b['bounds'][0],Q(1,2))
    def test_continuous_cover(self):
        V=[coin(0),coin(1)];s=prepare(V,2);B,_=cover(s,1,4);T=[0,[[0,[None,None]],[1,[None,None]]]]
        for j in range(33):
            x=Q(j,32);y=Q(round(x*4),4);ss=prepare([interpolate(s['models'],[x]),interpolate(s['models'],[y])],2);a,b=evaluate(ss,T);self.assertLessEqual(abs(a-b),B);a,b=oracles(ss);self.assertLessEqual(abs(a-b),B)
    def test_grid_tamper(self):
        j=continuous_regret([coin(0),coin(1)],1,2,1);j['model']['grid']=3;self.assertRaises(ValueError,verify_job,j)
    def test_formula_vs_dp(self):
        for d,h in product([Q(0),Q(1,8),Q(1,4),Q(1,2)],range(4)):
            ms=[coin(Q(1,2)+d),coin(Q(1,2)-d)];self.assertEqual(minimax_regret(ms,h)['summary']['bounds'],symmetric_bandit_regret(h,d)['summary']['bounds'])
    def test_bandit_zero_gap(self):self.assertEqual(symmetric_bandit_regret(100,0)['summary']['bounds'],[0,0])
    def test_bandit_perfect(self):self.assertEqual(symmetric_bandit_regret(100,'1/2')['summary']['bounds'],[Q(1,2)]*2)
    def test_bernstein_polynomial(self):
        from math import comb
        for h in range(9):
            c=coeffs(h,Q(3,4))
            for i in range(9):
                u=Q(i,8);v=sum(x*comb(h,k)*u**k*(1-u)**(h-k) for k,x in enumerate(c));self.assertEqual(v,symmetric_bandit_regret(h,u/2,'3/4')['summary']['bounds'][0])
    def test_continuous_bandit_exact(self):self.assertEqual(continuous_symmetric_bandit(2)['summary']['bounds'],[Q(1,2)]*2)
    def test_continuous_bandit_witness(self):
        r=continuous_symmetric_bandit(8,splits=16)['summary'];self.assertEqual(r['bounds'][0],symmetric_bandit_regret(8,r['witness_gap'])['summary']['bounds'][0]);self.assertLess(r['bounds'][1]-r['bounds'][0],Q(1,10000))
    def test_continuous_bandit_samples(self):
        r=continuous_symmetric_bandit(12,splits=16)['summary'];self.assertTrue(all(symmetric_bandit_regret(12,Q(i,64))['summary']['bounds'][0]<=r['bounds'][1] for i in range(33)))
    def test_rate(self):self.assertEqual(bandit_rate(10000)['summary']['bounds'],[Q(25,2),101])
    def test_rate_small(self):
        for h in range(1,17):
            l,u=bandit_rate(h)['summary']['bounds'];a,b=continuous_symmetric_bandit(h,splits=8)['summary']['bounds'];self.assertLessEqual(l,a);self.assertGreaterEqual(u,b)
    def test_rate_tamper(self):
        j=bandit_rate(100);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)

if __name__=='__main__':unittest.main()
