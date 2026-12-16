import unittest, json, copy, random
from fractions import Fraction as Q
from itertools import product
from mobs.global_average import *
from mobs.global_average_benchmark import *
from mobs.global_average_contract import vertices, forest_polynomial, ratio_eval, risk_stats, fm, box_mean, probability_box, setup
from mobs.structural_multiworld_contract import induced, dyn_spec, fixed_result, spec, payoff, dot
from mobs.asymptotic_contract import markov_gain_bias, recurrent
from mobs.controller_synthesis_contract import hit
from mobs.nested_cvar_contract import rho
from mobs.protocol import canonical
from mobs.verify import verify_job

class GlobalAverageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(v) for k,v in cls.jobs.items()}
    def eq(self,k,m,M):
        self.assertEqual(self.r[k]['minimum'],[Q(m)]*2);self.assertEqual(self.r[k]['maximum'],[Q(M)]*2)
    def test_parity_stage(self):self.eq('parity-stage',0,'1/2')
    def test_parity_limit(self):self.eq('parity-limit',0,0)
    def test_parity_tail(self):self.eq('parity-tail',0,0)
    def test_parity_cvar(self):self.eq('parity-cvar',0,0)
    def test_reset_stage(self):self.eq('reset-stage',0,1)
    def test_reset_limit(self):self.eq('reset-limit',0,0)
    def test_reset_difference(self):self.eq('reset-difference',0,0)
    def test_constrained(self):self.eq('reset-constrained','1/3','1/3')
    def test_alternating(self):self.eq('alternating','1/2','1/2')
    def test_context(self):self.eq('single-context',0,0)
    def test_nonattainment(self):self.eq('nonattainment',0,1);self.assertEqual(self.r['nonattainment']['minimum_attainment'],'not_attained')
    def test_supremum_not_attained(self):self.eq('nonattainment-negated',-1,0);self.assertEqual(self.r['nonattainment-negated']['maximum_attainment'],'not_attained')
    def test_feasible_not_endpoint(self):self.assertEqual(self.r['nonattainment']['best_feasible_minimum']['value'],Q(1,4))
    def test_endpoint_jump(self):self.assertEqual(self.r['nonattainment']['charts'][0]['minimum'],[1,1]);self.assertEqual(self.r['nonattainment']['charts'][-1]['endpoint_limits'],[0,Q(1,3)])
    def test_interior_coarse(self):self.assertEqual(self.r['product-two-coarse']['maximum'],[Q(1,12),Q(1,9)])
    def test_interior_exact(self):self.eq('product-two-refined',0,'1/12');self.assertEqual(self.r['product-two-refined']['best_feasible_maximum']['weights'],[Q(1,2)]*2)
    def test_multivariate_refinement(self):
        a=self.r['product-three-coarse']['maximum'];b=self.r['product-three-refined']['maximum'];self.assertEqual(a,[Q(1,108),Q(1,60)]);self.assertEqual(b,[Q(1,108),Q(29,3072)]);self.assertLess(b[1]-b[0],a[1]-a[0])
    def test_directional_global(self):self.eq('directional-log',0,1)
    def test_directional_chart(self):
        a=self.r['directional-coarse']['charts'][-1];b=self.r['directional-log']['charts'][-1];self.assertLess(b['sample_minimum'],a['sample_minimum']);self.assertGreater(b['sample_maximum'],a['sample_maximum'])
    def test_multichain_mean(self):self.eq('multichain-mean','1/4','3/4')
    def test_multichain_cvar(self):self.eq('multichain-cvar','1/2',1)
    def test_multichain_tail(self):self.eq('multichain-tail','1/4','3/4')
    def test_multichain_excess(self):self.eq('multichain-excess','1/8','3/8')
    def test_endogenous(self):self.assertEqual(self.r['endogenous-lockin']['result']['maximum'],[0,0])
    def test_fm_feasible(self):
        rows=[([1,1],3),([-1,0],-1),([0,-1],-1)];x=fm(rows,2);self.assertTrue(all(dot(a,x)<=b for a,b in rows))
    def test_fm_infeasible(self):self.assertIsNone(fm([([1],0),([-1],-1)],1))
    def test_fm_unknown(self):self.assertIs(fm([([1],0),([-1],-1)],1,cap=1),False)
    def test_box_mean_vertices(self):
        v=[Q(-1),Q(2),Q(3)];lo=[Q(1),Q(0),Q(1,3)];hi=[Q(1),Q(2),Q(1)];vs=[dot(v,w)/sum(w) for w in product(*zip(lo,hi))];self.assertEqual(box_mean(v,lo,hi,False),min(vs));self.assertEqual(box_mean(v,lo,hi,True),max(vs))
    def test_cvar_box(self):
        v=[Q(0),Q(1)];lo=[Q(1,4)]*2;hi=[Q(3,4)]*2;self.assertEqual(probability_box(v,lo,hi,False,Q(1,2)),Q(1,2));self.assertEqual(probability_box(v,lo,hi,True,Q(1,2)),1)
    def test_vertices(self):
        T,A,b,E,t,_=spec(binary(2));self.assertEqual(vertices(A,b),[(Q(0),Q(1,2),Q(1,2),Q(0)),(Q(1,2),Q(0),Q(0),Q(1,2))])
    def test_infeasible(self):
        with self.assertRaises(ValueError):structural_global_average(binary(2),reset(2),[1,0,0,0],constraints=[mismatch(0,1,0),mismatch(0,1,1)])
    def test_bad_alpha(self):
        with self.assertRaises(ValueError):parametric_global_average(*multichain(),criterion='limit_cvar',alpha=0)
    def test_bad_depth(self):
        with self.assertRaises(ValueError):parametric_global_average(*product_two(),depth=9)
    def test_bad_kernel(self):
        P,R,mu=product_two();P[0][0]=[0]*5
        with self.assertRaises(ValueError):parametric_global_average(P,R,mu)
    def test_bad_criterion(self):
        with self.assertRaises(ValueError):parametric_global_average(*product_two(),criterion='bad')
    def test_bad_vertex_count(self):
        with self.assertRaises(ValueError):parametric_global_average([[[1]]]*7,[[0,1]],[1])
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['global-average/nonattainment']);j['summary']['minimum_attainment']='attained'
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_chart(self):
        j=copy.deepcopy(self.jobs['global-average/product-three-refined']);j['summary']['charts'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_constraint(self):
        j=copy.deepcopy(self.jobs['global-average/reset-constrained']);j['model']['constraints'][0]['target']='1/2'
        with self.assertRaises(ValueError):verify_job(j)
    def test_roundtrip_all(self):
        for k,j in self.jobs.items():self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_random_forest_independent(self):
        rng=random.Random(40)
        for _ in range(30):
            Ps=[]
            for k in range(3):
                P=[]
                for i in range(3):
                    x=[rng.randrange(4) for _ in range(3)];x=x if sum(x) else [1,0,0];P.append([Q(a,sum(x)) for a in x])
                Ps.append(P)
            R=[[Q(rng.randrange(3),2),Q(rng.randrange(3),2)] for i in range(3)];mu=[Q(1,3)]*3
            for J in [(0,),(1,2),(0,1,2)]:
                ws=[Q(1,len(J))]*len(J);P=[[sum(ws[k]*Ps[j][x][y] for k,j in enumerate(J)) for y in range(3)] for x in range(3)]
                for crit in ['average_stage','limit','limit_cvar']:
                    p=forest_polynomial([Ps[j] for j in J],mu,R,crit,'difference',Q(0));v=risk_stats(ratio_eval(p['terms'],ws),crit,'difference',Q(0),p['components'],Q(1,2));
                    if crit=='average_stage':actual=dot(mu,markov_gain_bias(P,[r[0]-r[1] for r in R])[0])
                    else:
                        g=markov_gain_bias(P,[r[0]-r[1] for r in R])[0];Cs=recurrent(P);w=[dot(mu,hit(P,C)) for C in Cs];z=[g[C[0]] for C in Cs];actual=dot(w,z) if crit=='limit' else rho(w,z,Q(1,2))
                    self.assertEqual(v,actual)
    def test_sample_global_cover(self):
        P,R,mu=product_three();r=self.r['product-three-refined']
        for i in range(9):
            for j in range(9-i):
                w=[Q(i,8),Q(j,8),Q(8-i-j,8)];v=Q(1,4)*w[0]*w[1]*w[2];self.assertTrue(r['minimum'][0]<=v<=r['maximum'][1])
    def test_alpha_one(self):
        r=verify_job(parametric_global_average(*multichain(),criterion='limit_cvar',alpha=1));self.assertEqual(r['minimum'],self.r['multichain-mean']['minimum']);self.assertEqual(r['maximum'],self.r['multichain-mean']['maximum'])
    def test_nonattainment_formula(self):
        Ps,R,mu=nonattainment()
        for t in [Q(1,1000),Q(1,10),Q(1,2),Q(1)]:
            P=[[(1-t)*a+t*b for a,b in zip(x,y)] for x,y in zip(*Ps)];self.assertEqual(dot(mu,markov_gain_bias(P,[Q(r[0]) for r in R])[0]),t/(1+2*t))
    def test_tail_atom(self):
        j=parametric_global_average([[[1]]],[[Q(1,2),0]],[1],criterion='limit',objective='tail',threshold='1/2');self.assertEqual(verify_job(j)['maximum'],[0,0])
if __name__=='__main__':unittest.main()
