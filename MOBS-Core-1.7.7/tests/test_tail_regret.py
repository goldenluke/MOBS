from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
import unittest,json
from mobs.tail_regret import *
from mobs.tail_regret_contract import TailGame
from mobs.regret_contract import prepare,evaluate
from mobs.regret_benchmark import coin,hidden,costly_probe
from mobs.nonstationary_benchmark import mode_catalog
from mobs.tail_regret_benchmark import rare_model,forced_model
from mobs.verify import verify_job
from mobs.protocol import canonical
M=[coin('3/4'),coin('1/4')];B=[coin(0,True),coin(1,True)]
class TailTests(unittest.TestCase):
    def test_empty(self):self.assertEqual(tail_regret(M,0)['summary']['bounds'],[0,0])
    def test_negative_threshold(self):self.assertEqual(tail_regret(M,0,threshold=-1)['summary']['bounds'],[1,1])
    def test_one_step(self):self.assertEqual(tail_regret(M,1)['summary']['bounds'],[Q(1,2)]*2)
    def test_strict_tie(self):self.assertEqual(tail_regret(M,1,threshold='1/2')['summary']['bounds'],[0,0])
    def test_one_step_excess(self):self.assertEqual(tail_regret(M,1,objective='excess')['summary']['bounds'],[Q(1,4)]*2)
    def test_rare_risk(self):
        r=tail_regret([rare_model()],1,threshold='3/20')['summary'];self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['mean_regrets'],[Q(1,10)])
    def test_quantile_rare_95(self):self.assertEqual(quantile_regret([rare_model()],1,alpha='1/20')['summary']['bounds'],[Q(1,10)]*2)
    def test_quantile_rare_90(self):self.assertEqual(quantile_regret([rare_model()],1,alpha='1/10')['summary']['bounds'],[Q(-1,10)]*2)
    def test_forced_mean_zero(self):
        r=tail_regret([forced_model()],8,threshold=1)['summary'];self.assertEqual(r['mean_regrets'],[0]);self.assertEqual(r['bounds'],[Q(1,10)]*2)
    def test_independent(self):self.assertEqual(tail_regret([forced_model()],3,reference='independent_oracle')['summary']['bounds'],[Q(9,100)]*2)
    def test_three_profile(self):self.assertEqual(tail_regret(mode_catalog(3),1,profile=True)['summary']['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_blind(self):self.assertEqual(tail_regret(B,3,threshold=1)['summary']['bounds'],[Q(1,2)]*2)
    def test_probe(self):
        P=[costly_probe(0),costly_probe(1)];self.assertEqual(tail_regret(P,3,threshold='1/4',action_costs=[0,0,1],budget=1)['summary']['bounds'],[0,0]);self.assertEqual(tail_regret(P,3,threshold='1/4',action_costs=[0,0,1],budget=0)['summary']['bounds'],[Q(1,2)]*2)
    def test_hidden_law_independent_path_enumeration(self):
        s=prepare([hidden(),hidden(True)],2,discount='3/4');g=TailGame(s);tree=[0,[[0,[None,None]],[1,[None,None]]]]
        for i,m in enumerate(s['models']):
            d=defaultdict(Q)
            for x,y,z,o1,o2 in product(range(2),repeat=5):
                a=tree[1][o1][0];prob=m['initial'][x]*m['rows'][x][o1*2+y]*m['rows'][a*2+y][o2*2+z];loss=m['losses'][0][x]+Q(3,4)*m['losses'][a][y];d[loss]+=prob
            self.assertEqual(g.laws(tree)[i],sorted((z,p) for z,p in d.items() if p));self.assertEqual(sum(z*p for z,p in g.laws(tree)[i]),evaluate(s,tree)[i])
    def test_exhaustive_bayes(self):
        g=TailGame(prepare([hidden(),hidden(True)],2));trees=[[a,[[b,[None,None]],[c,[None,None]]]] for a,b,c in product(range(2),repeat=3)]
        for p,u,obj in product([Q(1,3),Q(1,2),Q(2,3)],[-1,0,Q(1,2),1],['tail','excess']):
            D,t=g.best([p,1-p],u,obj);self.assertEqual(D,min(sum(w*v for w,v in zip([p,1-p],g.values(t,u,obj))) for t in trees))
    def test_exhaustive_open_loop(self):
        g=TailGame(prepare(M,3));p=[Q(2,3),Q(1,3)];D,t=g.best(p,Q(1,2),open_loop=True);self.assertEqual(D,min(sum(w*v for w,v in zip(p,g.values(list(t),Q(1,2),'tail',True))) for t in product(range(2),repeat=3)))
    def test_exhaustive_minimax_lp(self):
        import numpy as np
        from scipy.optimize import linprog
        g=TailGame(prepare([hidden(),hidden(True)],2));trees=[[a,[[b,[None,None]],[c,[None,None]]]] for a,b,c in product(range(2),repeat=3)];V=np.array([g.values(t,0,'tail') for t in trees],dtype=float).T;m=len(trees);lp=linprog([0]*m+[1],A_ub=np.c_[V,-np.ones(2)],b_ub=[0,0],A_eq=[[1]*m+[0]],b_eq=[1],bounds=[(0,None)]*(m+1));self.assertTrue(lp.success);D,U=tail_regret(g.ms,2)['summary']['bounds'];self.assertAlmostEqual(float(D),lp.fun);self.assertEqual(D,U)
    def test_monotonic(self):
        vals=[tail_regret(M,3,threshold=Q(i,2))['summary']['bounds'][0] for i in range(4)];self.assertEqual(vals,sorted(vals,reverse=True))
    def test_quantile_boundary(self):
        j=quantile_regret(M,4,alpha='1/4');q=j['summary']['bounds'][1];self.assertLessEqual(tail_regret(M,4,threshold=q)['summary']['bounds'][1],Q(1,4))
    def test_quantile_zero_alpha(self):self.assertEqual(quantile_regret(B,1,alpha=0)['summary']['bounds'],[1,1])
    def test_quantile_interrupted(self):
        j=quantile_regret(M,4,alpha='1/4',rounds=1);v=quantile_regret(M,4,alpha='1/4')['summary']['bounds'][0];self.assertLessEqual(j['summary']['bounds'][0],v);self.assertGreaterEqual(j['summary']['bounds'][1],v)
    def test_discounted(self):
        r=discounted_quantile_regret(M,3,discount='1/2')['summary'];self.assertEqual(r['tail'],Q(1,4));self.assertEqual(r['bounds'][1]-r['finite_bounds'][1],Q(1,4))
    def test_nonstationary(self):self.assertEqual(nonstationary_tail_regret(mode_catalog(),2,max_switches=1)['summary']['bounds'],[Q(3,4)]*2)
    def test_nonstationary_quantile(self):self.assertEqual(nonstationary_tail_regret(mode_catalog(),2,max_switches=1,alpha=0)['summary']['bounds'],[2,2])
    def test_continuous_constant(self):self.assertEqual(continuous_tail_regret([forced_model(),forced_model()],1,2,2)['summary']['bounds'],[Q(1,10)]*2)
    def test_continuous_shift(self):
        r=continuous_tail_regret([coin(0),coin(1)],1,4,2,threshold='1/2')['summary'];self.assertGreater(r['threshold_shift'],0);self.assertLessEqual(r['bounds'][0],r['bounds'][1])
    def test_continuous_sample_policy(self):
        from mobs.regret_continuous import interpolate
        j=continuous_tail_regret([coin(0),coin(1)],1,4,2,threshold='1/2');r=j['summary'];inner=j['upper_job'];c=inner['subproblems']['0,1,2,3,4']['adaptive'];V=j['model']['vertices']
        for i in range(17):
            g=TailGame(prepare([interpolate(V,[Q(i,16)])],2));p=sum(w*g.values(t,Q(1,2),'tail')[0] for w,t in zip(c['weights'],c['policies']));self.assertLessEqual(p,r['bounds'][1])
    def test_concentration(self):
        r=regret_concentration([1]*100)['summary'];self.assertEqual(r['radii'][0]['log_bound'],5);self.assertGreaterEqual(r['bounds'][1]**2,250)
    def test_anytime(self):
        r=regret_concentration([1]*20,anytime=True)['summary'];self.assertLessEqual(sum(x['alpha'] for x in r['radii']),Q(1,20))
    def test_zero_range(self):self.assertEqual(regret_concentration([0,0])['summary']['bounds'],[0,0])
    def test_roundtrip(self):
        for j in [tail_regret(M,3,profile=True),quantile_regret(M,2),continuous_tail_regret([coin(0),coin(1)],1,2,1),nonstationary_tail_regret(mode_catalog(),2),regret_concentration([1,2])]:self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_bad_prior(self):
        j=tail_regret(M,1);j['subproblems']['0,1']['adaptive']['prior']=[1,1];self.assertRaises(ValueError,verify_job,j)
    def test_bad_policy(self):
        j=tail_regret(M,1);j['subproblems']['0,1']['adaptive']['policies'][0][0]=99;self.assertRaises(ValueError,verify_job,j)
    def test_bad_summary(self):
        j=tail_regret(M,1);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_bad_null_branch(self):
        g=TailGame(prepare([coin(1)],2));self.assertRaises(ValueError,g.laws,[0,[[99,[None,None]],[0,[None,None]]]])
    def test_bad_quantile(self):
        j=quantile_regret(M,1);j['checks']=[];self.assertRaises(ValueError,verify_job,j)
    def test_bad_grid(self):
        j=continuous_tail_regret([coin(0),coin(1)],1,2,1);j['model']['grid']=3;self.assertRaises(ValueError,verify_job,j)
    def test_bad_paths(self):
        j=nonstationary_tail_regret(mode_catalog(),2);j['paths'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_bad_alpha(self):self.assertRaises(ValueError,quantile_regret,M,1,1)
    def test_bad_reference(self):self.assertRaises(ValueError,tail_regret,M,1,reference='unknown')
    def test_bad_budget(self):self.assertRaises(ValueError,tail_regret,M,2,action_costs=[1,2],budget=1)
if __name__=='__main__':unittest.main()
