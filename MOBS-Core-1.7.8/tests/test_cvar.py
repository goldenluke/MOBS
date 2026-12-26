from fractions import Fraction as Q
from itertools import product
import unittest,random,json
from mobs.cvar import minimax_cvar,continuous_cvar,discounted_cvar,nonstationary_cvar
from mobs.cvar_contract import cvar_law,common_risk,CVaRGame,stoploss
from mobs.cvar_benchmark import mixture_gap_models
from mobs.regret_benchmark import coin,hidden,costly_probe
from mobs.tail_regret_benchmark import rare_model,forced_model
from mobs.nonstationary_benchmark import mode_catalog
from mobs.regret_contract import prepare
from mobs.verify import verify_job
from mobs.protocol import canonical
B=[coin('3/4'),coin('1/4')]
class CVaRTests(unittest.TestCase):
    def test_fractional_atom(self):
        x=cvar_law([[0,'9/10'],[1,'1/10']],'1/5');self.assertEqual(x['value'],Q(1,2));self.assertEqual(x['threshold'],0);self.assertEqual(x['tail_law'],[[0,Q(1,2)],[1,Q(1,2)]])
    def test_alpha_one(self):self.assertEqual(cvar_law([[-2,'1/4'],[3,'3/4']],1)['value'],Q(7,4))
    def test_alpha_small(self):self.assertEqual(cvar_law([[-2,'1/4'],[3,'3/4']],'1/100')['value'],3)
    def test_negative_law(self):self.assertEqual(cvar_law([[-1,1]])['value'],-1)
    def test_duplicate_atoms(self):self.assertEqual(cvar_law([[0,'1/2'],[1,'1/4'],[1,'1/4']],'3/4')['value'],Q(2,3))
    def test_invalid_law(self):
        for law in ([[0,'1/2']],[[0,2],[1,-1]],[]):
            with self.assertRaises(ValueError):cvar_law(law)
    def test_invalid_alpha(self):
        for a in [0,-1,2]:
            with self.assertRaises(ValueError):cvar_law([[0,1]],a)
    def test_variational_identity_random(self):
        rng=random.Random(17)
        for _ in range(60):
            z=list(range(-3,4));w=[rng.randrange(1,9) for _ in z];law=list(zip(z,[Q(x,sum(w)) for x in w]));a=Q(rng.randrange(1,11),10);r=cvar_law(law,a)
            self.assertEqual(r['value'],min(stoploss(law,t,a) for t in z));self.assertEqual(sum(w for _,w in r['tail_law']),1);self.assertTrue(all(v<=p/a for (_,v),(_,p) in zip(r['tail_law'],law)))
    def test_distribution_mixture_not_convex(self):
        a=[(Q(-3,4),Q(1,4)),(Q(1,4),Q(3,4))];b=[(Q(-1,4),Q(3,4)),(Q(3,4),Q(1,4))];mix=[(z,p/2) for z,p in a+b]
        self.assertEqual(cvar_law(mix,'1/2')['value'],Q(3,8));self.assertEqual(cvar_law(a,'1/2')['value'],Q(1,4));self.assertEqual(cvar_law(b,'1/2')['value'],Q(1,4))
    def test_common_exact_crossing(self):
        a=[(Q(-3,4),Q(1,4)),(Q(1,4),Q(3,4))];b=[(Q(-1,4),Q(3,4)),(Q(3,4),Q(1,4))];self.assertEqual(common_risk([a,b],Q(1,2)),(Q(3,8),0,[Q(1,2)]*2))
    def test_common_random_exhaustive_crossings(self):
        rng=random.Random(27)
        for _ in range(30):
            laws=[]
            for i in range(3):
                z=sorted(rng.sample(range(-5,6),3));w=[rng.randrange(1,6) for _ in z];laws.append(list(zip(z,[Q(x,sum(w)) for x in w])))
            a=Q(rng.randrange(1,6),5);pts=sorted({Q(z) for law in laws for z,p in law});cand=set(pts)
            for l,h in zip(pts,pts[1:]):
                vs=[stoploss(law,l,a) for law in laws];ds=[(stoploss(law,h,a)-v)/(h-l) for law,v in zip(laws,vs)]
                for i,j in product(range(3),repeat=2):
                    if ds[i]!=ds[j]:
                        t=l+(vs[j]-vs[i])/(ds[i]-ds[j]);
                        if l<=t<=h:cand.add(t)
            v,t,p=common_risk(laws,a);self.assertEqual(v,min(max(stoploss(law,t,a) for law in laws) for t in cand));self.assertEqual(sum(p),1)
    def test_empty(self):self.assertEqual(minimax_cvar(B,0)['summary']['bounds'],[0,0])
    def test_rare(self):self.assertEqual(minimax_cvar([rare_model()],1)['summary']['bounds'],[Q(1,10)]*2)
    def test_loss(self):self.assertEqual(minimax_cvar([rare_model()],1,target='loss')['summary']['bounds'],[Q(1,5)]*2)
    def test_mean(self):self.assertEqual(minimax_cvar(B,4,alpha=1)['summary']['bounds'],[Q(37,64)]*2)
    def test_mean_mixture(self):self.assertEqual(minimax_cvar(B,3,alpha=1,aggregation='mixture')['summary']['bounds'],[Q(1,2)]*2)
    def test_forced(self):self.assertEqual(minimax_cvar([forced_model()],8)['summary']['bounds'],[Q(36,5)]*2)
    def test_forced_atom(self):self.assertEqual(minimax_cvar([forced_model()],3,alpha='1/5')['summary']['bounds'],[Q(6,5)]*2)
    def test_independent(self):self.assertEqual(minimax_cvar([forced_model()],3,alpha='1/5',reference='independent_oracle')['summary']['bounds'],[Q(27,20)]*2)
    def test_scenario_gap(self):self.assertEqual(minimax_cvar(mixture_gap_models(),1,alpha='1/2')['summary']['bounds'],[Q(1,4)]*2)
    def test_mixture_gap(self):
        r=minimax_cvar(mixture_gap_models(),1,alpha='1/2',aggregation='mixture',profile=True)['summary'];self.assertEqual(r['bounds'],[Q(3,8)]*2);self.assertEqual(r['thresholds'],[0]);self.assertEqual(r['levels'],[[Q(1,4)]*2,[Q(3,8)]*2])
    def test_randomization(self):self.assertEqual(minimax_cvar(mode_catalog(),1,alpha='3/4')['summary']['bounds'],[Q(2,3)]*2)
    def test_adaptive(self):
        r=minimax_cvar(B,4,alpha='1/2',compare_open_loop=True)['summary'];self.assertEqual(r['bounds'],[Q(29,32)]*2);self.assertEqual(r['open_loop_bounds'],[1,1])
    def test_hidden_bayes_exhaustive(self):
        g=CVaRGame(prepare([hidden(),hidden(True)],2),'1/2');trees=[[a,[[b,[None,None]],[c,[None,None]]]] for a,b,c in product(range(2),repeat=3)]
        for p in [Q(1,3),Q(1,2),Q(2,3)]:
            for intervals in [[(Q(-1),Q(1))]*2,[(Q(0),Q(0)),(Q(1,2),Q(1))]]:
                d,_=g.lower_best([p,1-p],intervals);want=min(sum(w*x for w,x in zip([p,1-p],g.row(g.regret_laws(tree),intervals))) for tree in trees);self.assertEqual(d,want)
    def test_full_threshold_lp_independent(self):
        import numpy as np
        from scipy.optimize import linprog
        g=CVaRGame(prepare(B,2),'3/4');trees=[[a,[[b,[None,None]],[c,[None,None]]]] for a,b,c in product(range(2),repeat=3)];laws=[g.regret_laws(t) for t in trees];best=float('inf')
        for ts in product(*g.supports):
            M=np.array([[float(stoploss(law[i],ts[i],g.alpha)) for law in laws] for i in range(2)]);m=len(trees);r=linprog([0]*m+[1],A_ub=np.c_[M,-np.ones(2)],b_ub=[0,0],A_eq=[[1]*m+[0]],b_eq=[1],bounds=[(0,None)]*m+[(None,None)],method='highs');self.assertTrue(r.success);best=min(best,r.fun)
        d,u=minimax_cvar(B,2,alpha='3/4')['summary']['bounds'];self.assertAlmostEqual(float(d),best);self.assertEqual(d,u)
    def test_probe(self):self.assertEqual(minimax_cvar([costly_probe(0),costly_probe(1)],3,alpha='1/2',action_costs=[0,0,1],budget=1)['summary']['bounds'],[Q(1,4)]*2)
    def test_no_probe(self):self.assertEqual(minimax_cvar([costly_probe(0),costly_probe(1)],3,alpha='1/2',action_costs=[0,0,1],budget=0)['summary']['bounds'],[2,2])
    def test_truncation(self):
        d,u=minimax_cvar(B,4,alpha='1/2',max_nodes=1,rounds=1)['summary']['bounds'];self.assertLessEqual(d,Q(29,32));self.assertGreaterEqual(u,Q(29,32))
    def test_nonstationary(self):self.assertEqual(nonstationary_cvar(mode_catalog(),3,max_switches=1,alpha='1/2')['summary']['bounds'],[Q(7,4)]*2)
    def test_continuous_constant(self):self.assertEqual(continuous_cvar([forced_model()]*2,1,2,2,alpha='1/2',aggregation='mixture')['summary']['bounds'],[Q(1,5)]*2)
    def test_continuous_mean_radius(self):
        r=continuous_cvar([coin(0),coin(1)],1,4,2,alpha=1)['summary'];self.assertEqual(r['radius'],2*r['uniform_loss_error']);self.assertLessEqual(r['bounds'][0],r['bounds'][1])
    def test_continuous_tail_radius(self):
        r=continuous_cvar([coin(0),coin(1)],1,4,2,alpha='1/2')['summary'];self.assertEqual(r['radius'],3*r['uniform_loss_error'])
    def test_discounted(self):self.assertEqual(discounted_cvar(B,4,alpha='1/2')['summary']['bounds'],[Q(3,8),Q(5,8)])
    def test_roundtrip(self):
        j=minimax_cvar(mixture_gap_models(),1,alpha='1/2',aggregation='mixture',profile=True);self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_tamper_summary(self):
        j=minimax_cvar(B,1,alpha='1/2');j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_prior(self):
        j=minimax_cvar(B,1,alpha='1/2');j['subproblems']['0,1']['adaptive']['partition']['prior']=[1,1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_partition(self):
        j=minimax_cvar(B,1,alpha='1/2');j['subproblems']['0,1']['adaptive']['partition']['children'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_policy(self):
        j=minimax_cvar(B,1,alpha='1/2');j['subproblems']['0,1']['adaptive']['policies'][0][0]=99
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_prior_aggregation(self):
        j=minimax_cvar(B,1,alpha='1/2');j['subproblems']['0,1']['adaptive']['mixture_prior']=['1/2','1/2']
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_grid(self):
        j=continuous_cvar([coin(0),coin(1)],1,2,1,alpha=1);j['model']['grid']=3
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_paths(self):
        j=nonstationary_cvar(mode_catalog(),2,max_switches=1,alpha=1);j['paths'].pop()
        with self.assertRaises(ValueError):verify_job(j)
if __name__=='__main__':unittest.main()
