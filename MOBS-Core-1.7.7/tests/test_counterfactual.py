import unittest,json,random,copy
from fractions import Fraction as Q
from itertools import product
from mobs.counterfactual import (counterfactual_transport as tr,counterfactual_process as proc,counterfactual_regret as regret,counterfactual_quantile as quant,counterfactual_profile as profile,counterfactual_cvar_transport as cvar)
from mobs.counterfactual_contract import transport,transport_check,tail_cuts,law_problem,fixed_joint,PairEvaluator,chain
from mobs.counterfactual_benchmark import delayed_randomness,jobs
from mobs.endogenous_benchmark import lockin_models,state_models
from mobs.endogenous_tail_benchmark import tied_oracles
from mobs.endogenous_tail import endogenous_tail_regret
from mobs.nonstationary_benchmark import mode_catalog
from mobs.regret_benchmark import coin
from mobs.tail_regret_benchmark import forced_model
from mobs.protocol import canonical
from mobs.verify import verify_job
B=[[0,'1/2'],[1,'1/2']]
R=[[0,'9/10'],[1,'1/10']]

def bounds(j):return verify_job(j)['bounds']

class TestCounterfactual(unittest.TestCase):
    def test_binary(self):
        r=verify_job(tr(B,B));self.assertEqual(r['bounds'],[0,Q(1,2)]);self.assertEqual(r['independent'],Q(1,4));self.assertEqual(r['comonotone'],0)
    def test_rare(self):self.assertEqual(bounds(tr(R,R)),[0,Q(1,10)])
    def test_heterogeneous(self):self.assertEqual(bounds(tr([[0,'1/3'],[1,'2/3']],[[0,'3/4'],[1,'1/4']])),[Q(5,12),Q(2,3)])
    def test_mean(self):self.assertEqual(bounds(tr(B,R,objective='mean')),[Q(2,5)]*2)
    def test_excess(self):self.assertEqual(bounds(tr(B,B,threshold='1/4',objective='excess')),[0,Q(3,8)])
    def test_strict_atom(self):self.assertEqual(bounds(tr(B,B,threshold=1)),[0,0])
    def test_negative_threshold(self):self.assertEqual(bounds(tr(B,B,threshold='-1/2')),[Q(1,2),1])
    def test_constant(self):self.assertEqual(bounds(tr([[3,1]],[[2,1]])),[1,1])
    def test_merged_atoms(self):self.assertEqual(bounds(tr([[0,'1/4'],[0,'1/4'],[1,'1/2'],[2,0]],B)),[0,Q(1,2)])
    def test_signed_losses(self):self.assertEqual(bounds(tr([[-2,1]],[[-3,1]],objective='mean')),[1,1])
    def test_random_transport_independent_lp(self):
        import numpy as np
        from scipy.optimize import linprog
        rng=random.Random(32)
        for _ in range(40):
            n=rng.randrange(2,6);m=rng.randrange(2,6);P=[rng.randrange(0,8) for i in range(n)];S=[rng.randrange(0,8) for j in range(m)];P[0]+=1;S[0]+=1;p=[Q(x,sum(P)) for x in P];q=[Q(x,sum(S)) for x in S];c=[[Q(rng.randrange(-15,16),rng.randrange(1,5)) for j in q] for i in p]
            A=np.array([[int(k//m==i) for k in range(n*m)] for i in range(n)]+[[int(k%m==j) for k in range(n*m)] for j in range(m)])
            for sense,sign in [('min',1),('max',-1)]:
                t=transport(p,q,c,sense);lp=linprog(sign*np.array(c,float).ravel(),A_eq=A,b_eq=np.array(p+q,float),bounds=(0,None),method='highs');self.assertTrue(lp.success);self.assertAlmostEqual(float(t['value']),sign*lp.fun,places=9)
    def test_random_tail_cuts(self):
        rng=random.Random(33)
        for _ in range(60):
            n=rng.randrange(1,6);m=rng.randrange(1,6);p=[rng.randrange(1,5) for i in range(n)];q=[rng.randrange(1,5) for j in range(m)];l=[[rng.randrange(-3,4),Q(x,sum(p))] for x in p];r=[[rng.randrange(-3,4),Q(x,sum(q))] for x in q];u=Q(rng.randrange(-6,7),2);j=tr(l,r,u);a,b,_,_,_=law_problem(l,r,u);self.assertEqual(bounds(j),tail_cuts(a,b,u))
    def test_corrupt_primal(self):
        j=tr(B,B);j['certificate']['max']['plan'][0][0]+=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_corrupt_dual(self):
        j=tr(B,B);j['certificate']['min']['dual'][0][0]+=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_corrupt_summary(self):
        j=tr(B,B);j['summary']['bounds'][1]=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_invalid_law(self):
        with self.assertRaises(ValueError):tr([[0,'1/2']],B)
        with self.assertRaises(ValueError):tr([[0,2],[1,-1]],B)
    def test_cvar(self):self.assertEqual(bounds(cvar(B,B,alpha='1/4')),[0,1])
    def test_cvar_alpha_one(self):self.assertEqual(bounds(cvar(B,R,alpha=1)),[Q(2,5)]*2)
    def test_cvar_fractional_atom(self):self.assertEqual(bounds(cvar(B,B,alpha='3/4')),[0,Q(1,3)])
    def test_cvar_reject(self):
        with self.assertRaises(ValueError):cvar(B,B,alpha=0)
    def test_cvar_convex_order_against_transport(self):
        rng=random.Random(34)
        for _ in range(20):
            l=sorted([[rng.randrange(-4,5),Q(1,3)] for i in range(3)]);r=sorted([[rng.randrange(-4,5),Q(1,4)] for i in range(4)]);p=tuple(x[1] for x in l);q=tuple(x[1] for x in r)
            for u in (-2,0,2):
                c=[[max(0,x-y-u) for y,_ in r] for x,_ in l];lo=transport(p,q,c,'min')['value'];hi=transport(p,q,c,'max')['value'];f=fixed_joint(p,q,'shared_uniform');g=fixed_joint(p,q[::-1],'shared_uniform');self.assertEqual(lo,sum(f[i][j]*c[i][j] for i in range(3) for j in range(4)));self.assertEqual(hi,sum(g[i][j]*c[i][3-j] for i in range(3) for j in range(4)))
    def test_delayed(self):
        l,r=delayed_randomness();s=verify_job(proc(l,r,initial='shared'))['couplings'];self.assertEqual(s['terminal'],[0,Q(1,2)]);self.assertEqual(s['causal'],[Q(1,4)]*2)
    def test_delayed_excess(self):
        l,r=delayed_randomness();s=verify_job(proc(l,r,initial='shared',objective='excess',threshold='1/4'))['couplings'];self.assertEqual(s['terminal'],[0,Q(3,8)]);self.assertEqual(s['causal'],[Q(3,16)]*2)
    def test_delayed_mean(self):
        l,r=delayed_randomness();s=verify_job(proc(l,r,objective='mean'))['couplings'];self.assertTrue(all(b==[0,0] for b in s.values()))
    def test_synchronous(self):
        l,_=delayed_randomness();s=verify_job(proc(l,l))['couplings'];self.assertEqual(s['shared_uniform'],[0,0]);self.assertEqual(s['causal'],[0,Q(1,2)])
    def test_common_initial(self):
        l={'initial':['1/2','1/2'],'losses':[[0,1]],'transitions':[]};r=verify_job(proc(l,l,initial='shared'));self.assertTrue(all(x==[0,0] for x in r['couplings'].values()))
    def test_common_initial_incompatible(self):
        l={'initial':[1,0],'losses':[[0,1]],'transitions':[]};r=l|{'initial':[0,1]}
        with self.assertRaises(ValueError):proc(l,r,initial='shared')
    def test_invalid_chain(self):
        l,r=delayed_randomness();r['transitions'][0]=[['1/2']]
        with self.assertRaises(ValueError):proc(l,r)
    def test_causal_dp_binary_extremes(self):
        # Independent exhaustive vertex enumeration of each local 2x2 coupling.
        rng=random.Random(35)
        for _ in range(16):
            def make():
                p=Q(rng.randrange(1,4),4);q=Q(rng.randrange(1,4),4);return {'initial':[1],'losses':[[0],[0,1],[0,1]],'transitions':[[[p,1-p]],[[q,1-q],[1-q,q]]]}
            l,r=make(),make();u=Q(rng.randrange(-2,4),2);a,b=chain(l),chain(r)
            def rec(a,b,z,sense):
                z=z+a[0]-b[0];A=a[1];B=b[1]
                if not A:return Q(int(z>u))
                if len(A)==len(B)==1:return rec(A[0][1],B[0][1],z,sense)
                p,q=A[0][0],B[0][0];c=[[rec(x,y,z,sense) for _,y in B] for _,x in A];vals=[]
                for t in (max(0,p+q-1),min(p,q)):vals.append(t*c[0][0]+(p-t)*c[0][1]+(q-t)*c[1][0]+(1-p-q+t)*c[1][1])
                return sense(vals)
            self.assertEqual(verify_job(proc(l,r,u))['couplings']['causal'],[rec(a,b,0,min),rec(a,b,0,max)])
    def test_lockin(self):self.assertEqual(bounds(regret(lockin_models(),3,timing='post',max_switches=0)),[Q(1,2)]*2)
    def test_lockin_quantile(self):self.assertEqual(bounds(quant(lockin_models(),3,timing='post',max_switches=0,alpha='1/20')),[3,3])
    def test_quantile_boundary(self):self.assertEqual(bounds(quant(lockin_models(),3,timing='post',max_switches=0,alpha='1/2')),[0,0])
    def test_quantile_incomplete(self):
        j=quant(lockin_models(),3,timing='post',max_switches=0,max_adversaries=1);r=verify_job(j);self.assertFalse(r['complete']);self.assertLessEqual(r['bounds'][0],3);self.assertGreaterEqual(r['bounds'][1],3)
    def test_rare_shared(self):self.assertEqual(bounds(regret([forced_model()],3,initial_coupling='shared')),[0,0])
    def test_rare_free(self):self.assertEqual(bounds(regret([forced_model()],3,initial_coupling='free')),[Q(1,10)]*2)
    def test_independent_reduces_to_prior_module(self):
        for models,h,ref in [([forced_model()],3,'first_optimal'),([tied_oracles()],1,'worst_optimal'),([coin('3/4'),coin('1/4')],2,'first_optimal')]:
            kw=dict(timing='post',threshold=0);a=regret(models,h,initial_coupling='free',coupling='independent',reference=ref,**kw);b=endogenous_tail_regret(models,h,reference='independent_oracle' if ref=='first_optimal' else 'independent_worst_optimal',**kw);self.assertEqual(bounds(a),bounds(b))
    def test_shared_uniform_identity(self):self.assertEqual(bounds(regret([forced_model()],3,coupling='shared_uniform',initial_coupling='free')),[0,0])
    def test_oracle_tie(self):
        self.assertEqual(bounds(regret([tied_oracles()],1,reference='first_optimal')),[0,0]);self.assertEqual(bounds(regret([tied_oracles()],1,reference='worst_optimal')),[Q(1,4)]*2)
    def test_hidden_state(self):self.assertEqual(bounds(regret(state_models(),2,state_information=True,threshold='1/2')),[Q(1,2)]*2)
    def test_mean_equivalence(self):
        for mode in ('terminal','causal','shared_uniform','independent'):self.assertEqual(bounds(regret(mode_catalog(),2,timing='post',objective='mean',coupling=mode)),[Q(5,4)]*2)
    def test_profile(self):self.assertEqual(verify_job(profile(mode_catalog(3),1,timing='post'))['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_profile_tamper(self):
        j=profile(mode_catalog(),1,timing='post');j['subproblems'].pop('0')
        with self.assertRaises(ValueError):verify_job(j)
    def test_limited(self):
        j=regret(lockin_models(),3,timing='post',max_switches=0,max_adversaries=1);r=verify_job(j);self.assertFalse(r['complete']);self.assertEqual(r['bounds'],[0,1])
    def test_budget(self):self.assertEqual(bounds(regret(mode_catalog(),2,timing='post',action_costs=[0,1],budget=0)),[0,0])
    def test_primal_tamper(self):
        j=regret(lockin_models(),2,timing='post');j['certificate']['learner_weights'][0]+=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_dual_tamper(self):
        j=regret(lockin_models(),2,timing='post');j['certificate']['rows'][0]=-1
        with self.assertRaises(ValueError):verify_job(j)
    def test_quantile_tamper(self):
        j=quant(lockin_models(),2,timing='post');j['points']+=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_roundtrip_all(self):
        for name,j in jobs().items():
            with self.subTest(name=name):self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json.loads(canonical(j)))))
