import copy,json,unittest
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from mobs.endogenous_tail import (endogenous_tail_regret as tail,endogenous_quantile_regret as quantile,endogenous_tail_profile as profile,endogenous_tail_lockin as lockin,endogenous_discounted_quantile as dq,endogenous_discounted_tail as dt,propose_matrix)
from mobs.endogenous_tail_contract import CausalTailGame,spec
from mobs.endogenous_cvar import endogenous_cvar as cvar
from mobs.endogenous_cvar_contract import CausalCVaR
from mobs.endogenous_benchmark import lockin_models,state_models
from mobs.endogenous_tail_benchmark import tied_oracles,mixture_gap_models
from mobs.nonstationary_benchmark import mode_catalog
from mobs.regret_benchmark import coin
from mobs.tail_regret_benchmark import forced_model
from mobs.endogenous import endogenous_game
from mobs.endogenous_contract import actions,allowed_modes
from mobs.verify import verify_job
from mobs.protocol import canonical


def raw_trees(g):
    """Unpruned enumeration on tiny controls, independent of support quotient."""
    s=g.s
    if g.paths is not None:return g.paths
    def rec(h,b,last,S,V):
        if not h:return [None]
        acts=actions(s,h,b);modes=allowed_modes(s,g.D,last,S,V)
        def kids(a,j,ss,vv):return [list(t) for t in product(rec(h-1,b-g.costs[a],j,ss,vv),repeat=g.O)]
        def slots(items):
            ar=[None]*g.A
            for a,v in zip(acts,items):ar[a]=v
            return ar
        groups=[]
        if s['timing']=='pre':
            for j,ss,vv in modes:
                for cs in product(*(kids(a,j,ss,vv) for a in acts)):groups.append([j,slots(cs)])
        else:
            for cs in product(*([[j,t] for j,ss,vv in modes for t in kids(a,j,ss,vv)] for a in acts)):groups.append(slots(cs))
        return [list(t) for t in product(groups,repeat=g.n if s['state_information'] else 1)]
    return rec(s['horizon'],s['budget'],None,s['max_switches'],s['variation'])


class EndogenousTailTests(unittest.TestCase):
    def bounds(self,j):return verify_job(j)['bounds']
    def exact(self,j,v):self.assertEqual(self.bounds(j),[Q(v)]*2)
    def reject(self,j):
        with self.assertRaises((ValueError,TypeError,KeyError,IndexError)):verify_job(j)
    def test_oblivious_prediction(self):self.exact(tail(mode_catalog(),2,threshold=1,timing='oblivious'),'1/4')
    def test_pre_prediction(self):self.exact(tail(mode_catalog(),2,threshold=1,timing='pre'),'1/4')
    def test_post_prediction(self):self.exact(tail(mode_catalog(),2,threshold=1,timing='post'),'1/2')
    def test_state_information(self):
        self.exact(tail(state_models(),2,threshold='1/2'),'1/4')
        self.exact(tail(state_models(),2,threshold='1/2',state_information=True),'1/2')
    def test_noisy(self):
        M=[coin('3/4'),coin('1/4')];self.exact(tail(M,2,threshold='1/4',timing='pre'),'3/4');self.exact(tail(M,2,threshold='1/4',timing='post'),'13/16')
    def test_variation(self):self.exact(tail([coin('3/4'),coin('1/4')],2,threshold='1/4',timing='post',variation='1/4'),'4/7')
    def test_lockin(self):self.exact(tail(lockin_models(),3,timing='post',max_switches=0),'1/2')
    def test_lockin_pre(self):self.exact(tail(lockin_models(),3,timing='pre',max_switches=0),0)
    def test_lockin_exogenous(self):self.exact(tail(lockin_models(),3,timing='oblivious',max_switches=0),0)
    def test_lockin_excess(self):self.exact(tail(lockin_models(),3,timing='post',max_switches=0,threshold=1,objective='excess'),1)
    def test_lockin_quantile(self):self.exact(quantile(lockin_models(),3,timing='post',max_switches=0,alpha='1/4'),3)
    def test_quantile_equal_atom(self):self.exact(quantile(lockin_models(),3,timing='post',max_switches=0,alpha='1/2'),0)
    def test_quantile_zero_failure(self):self.exact(quantile(lockin_models(),2,timing='post',max_switches=0,alpha=0),2)
    def test_strict_threshold(self):self.exact(tail(lockin_models(),2,timing='post',max_switches=0,threshold=2),0)
    def test_negative_threshold(self):self.exact(tail(lockin_models(),2,timing='post',max_switches=0,threshold=-1),1)
    def test_tied_expected(self):self.exact(tail([tied_oracles()],1),0)
    def test_tied_independent(self):self.exact(tail([tied_oracles()],1,reference='independent_oracle'),'1/4')
    def test_tied_worst(self):self.exact(tail([tied_oracles()],1,reference='independent_worst_optimal'),'1/3')
    def test_ties_mean(self):
        for ref in ('expected_oracle','independent_oracle','independent_worst_optimal'):self.exact(tail([tied_oracles()],1,reference=ref,objective='mean'),0)
    def test_rare(self):self.exact(tail([forced_model()],3),'1/10')
    def test_independent_rare(self):self.exact(tail([forced_model()],3,reference='independent_oracle'),'9/100')
    def test_rare_quantile(self):self.exact(quantile([forced_model()],3,alpha='1/20'),'27/10')
    def test_negative_quantile(self):self.exact(quantile([forced_model()],3,alpha='1/10'),'-3/10')
    def test_cardinal_profile(self):self.assertEqual(verify_job(profile(mode_catalog(3),1,timing='post'))['levels'],[[Q(0)]*2,[Q(1,2)]*2,[Q(2,3)]*2])
    def test_budget(self):self.exact(tail(mode_catalog(),2,timing='post',action_costs=[0,1],budget=0),0)
    def test_mean_matches_inherited(self):
        for timing in ('oblivious','pre','post'):
            a=tail(mode_catalog(),2,timing=timing,objective='mean');b=endogenous_game(mode_catalog(),2,timing=timing,objective='policy_regret');self.assertEqual(self.bounds(a),self.bounds(b))
    def test_mean_law_matches_original_forward(self):
        g=CausalTailGame(spec(state_models(),2,state_information=True))
        for t in g.trees:
            self.assertEqual([sum(z*p for z,p in l) for l in g.law_vector(t)],g.cost_vector(t))
    def test_reachability_quotient_pre(self):
        g=CausalTailGame(spec(mode_catalog(),2,timing='pre'));raw=raw_trees(g)
        self.assertGreater(len(raw),len(g.trees));self.assertEqual({g.law_vector(t) for t in raw},{g.law_vector(t) for t in g.trees})
    def test_reachability_quotient_post(self):
        g=CausalTailGame(spec(mode_catalog(),2,timing='post'));raw=raw_trees(g)
        self.assertEqual(len(raw),1024);self.assertEqual(len(g.trees),64);self.assertEqual({g.law_vector(t) for t in raw},{g.law_vector(t) for t in g.trees})
    def test_reachability_quotient_state(self):
        # one stage with initially impossible physical state
        M=state_models();M=[m|{'initial':[1,0]} for m in M];g=CausalTailGame(spec(M,1,state_information=True));raw=raw_trees(g)
        self.assertGreater(len(raw),len(g.trees));self.assertEqual({g.law_vector(t) for t in raw},{g.law_vector(t) for t in g.trees})
    def test_hidden_loss_not_observed(self):
        g=CausalTailGame(spec([forced_model()],3));self.assertEqual(g.law_vector(g.trees[0]),(((Q(0),Q(9,10)),(Q(3),Q(1,10))),))
    def test_independent_convolution(self):
        g=CausalTailGame(spec([forced_model()],3,reference='independent_oracle'));self.assertEqual(g.rows[0][0],((Q(-3),Q(9,100)),(Q(0),Q(82,100)),(Q(3),Q(9,100))))
    def test_envelope_matches_full_absolute_loss(self):
        for timing in ('oblivious','pre','post'):
            g=CausalTailGame(spec(mode_catalog(),2,timing=timing));w=[Q(1,len(g.P))]*len(g.P)
            for obj,u in [('tail',Q(1)),('excess',Q(1,2)),('mean',Q(0))]:
                exact=max(sum(a*g.payoff(l,u,obj) for a,l in zip(w,g.law_vector(t))) for t in g.trees)
                self.assertEqual(g.loss_envelope(w,u,obj)[0],exact)
    def test_envelope_state_partition(self):
        g=CausalTailGame(spec(state_models(),2,state_information=True));w=[Q(1)]
        self.assertEqual(g.loss_envelope(w,Q(1),'tail')[0],max(g.payoff(g.law_vector(t)[0],Q(1),'tail') for t in g.trees))
    def test_incomplete_scan(self):
        j=tail(lockin_models(),3,timing='post',max_switches=0,max_adversaries=1);r=verify_job(j);self.assertFalse(r['complete']);self.assertEqual(r['bounds'],[0,1]);self.assertEqual(r['scanned_upper'],0)
    def test_incomplete_but_closed(self):
        j=tail([forced_model()]*2,3,max_adversaries=1,threshold=1);r=verify_job(j);self.assertFalse(r['complete']);self.assertEqual(r['bounds'],[Q(1,10)]*2);self.assertEqual(r['upper_method'],'loss_envelope')
    def test_incomplete_quantile(self):
        j=quantile(lockin_models(),3,timing='post',max_switches=0,max_adversaries=1,alpha='1/4');D,U=self.bounds(j);self.assertLessEqual(D,3);self.assertGreaterEqual(U,3)
    def test_matrix_independent_exhaustive_lp(self):
        # Directly optimize over all unpruned raw strategies via scipy,
        # without the proposed solver's law-bank deduplication.
        import numpy as np
        from scipy.optimize import linprog
        g=CausalTailGame(spec(mode_catalog(),2,timing='pre'));M=[]
        for t in raw_trees(g):
            laws=g.law_vector(t);C=min(sum(z*p for z,p in l) for l in laws);M.append([sum(p for z,p in l if z-C>1) for l in laws])
        A=np.array(M,dtype=float);n=len(g.P);lp=linprog([0]*n+[1],A_ub=np.c_[A,-np.ones(len(M))],b_ub=np.zeros(len(M)),A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(0,None)]*(n+1),method='highs');self.assertTrue(lp.success);self.assertAlmostEqual(lp.fun,float(self.bounds(tail(mode_catalog(),2,threshold=1))[0]))
    def test_analytic_lockin(self):
        r=verify_job(lockin(1000,3,threshold=100,alpha='1/20'));self.assertEqual(r['bounds'],[Q(2,3)]*2);self.assertEqual(r['quantile_bounds'],[1000]*2);self.assertEqual(r['mean_bounds'],[Q(2000,3)]*2);self.assertEqual(r['excess_bounds'],[600]*2)
    def test_analytic_lockin_discount(self):
        r=verify_job(lockin(3,2,discount='1/2',alpha='1/2'));self.assertEqual(r['quantile_bounds'],[0,0]);self.assertEqual(r['mean_bounds'],[Q(7,8)]*2)
    def test_discounted_quantile(self):self.assertEqual(self.bounds(dq(lockin_models(),3,timing='post',max_switches=0,alpha='1/4')),[Q(3,2),Q(2)])
    def test_discounted_tail(self):self.exact(dt(lockin_models(),3,timing='post',max_switches=0,threshold='1/2'),'1/2')
    def test_cvar_scenario(self):self.exact(cvar(lockin_models(),3,timing='post',max_switches=0,alpha='3/4'),2)
    def test_cvar_mixture(self):self.exact(cvar(lockin_models(),3,timing='post',max_switches=0,alpha='3/4',aggregation='mixture'),2)
    def test_cvar_mean_limit(self):self.exact(cvar(lockin_models(),3,timing='post',max_switches=0,alpha=1),'3/2')
    def test_cvar_interrupted(self):
        D,U=self.bounds(cvar(lockin_models(),3,timing='post',max_switches=0,alpha='3/4',max_nodes=1));self.assertLess(D,2);self.assertEqual(U,2)
    def test_cvar_aggregation_gap(self):
        self.exact(cvar(mixture_gap_models(),1,alpha='1/2'),'1/4')
        self.exact(cvar(mixture_gap_models(),1,alpha='1/2',aggregation='mixture'),'3/8')
    def test_frozen_counterfactual_is_wrong(self):
        # A fixed causal rule sends action 0 to a good mode and action 1 to a bad one.
        g=CausalTailGame(spec(lockin_models(),3,timing='post',max_switches=0))
        row=next(laws for laws in (g.law_vector(t) for t in g.trees) if min(l[0][0] for l in laws)==0 and max(l[0][0] for l in laws)==3)
        self.assertEqual(min(l[0][0] for l in row),0)
        self.assertEqual(max(l[0][0] for l in row),3)
        frozen=CausalTailGame(spec([lockin_models()[1]],3,timing='oblivious'))
        self.assertTrue(all(l==((Q(0),Q(1)),) for l in frozen.rows[0]))
    def test_cvar_ties(self):self.exact(cvar([tied_oracles()],1,reference='independent_worst_optimal',alpha='1/2'),'1/2')
    def test_cvar_incomplete(self):
        D,U=self.bounds(cvar(lockin_models(),3,timing='post',max_switches=0,alpha='3/4',max_adversaries=1));self.assertLessEqual(D,2);self.assertGreaterEqual(U,2)
    def test_json_round_trip(self):
        for j in (tail(mode_catalog(),2,timing='post'),quantile([forced_model()],3),profile(mode_catalog(3),1,timing='post'),cvar(lockin_models(),3,timing='post',max_switches=0,alpha='3/4',aggregation='mixture'),dq(lockin_models(),3,timing='post',max_switches=0)):
            self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json.loads(canonical(j)))))
    def test_tamper_weights(self):
        j=tail(mode_catalog(),2);j['certificate']['learner_weights'][0]+=1;self.reject(j)
    def test_tamper_prior(self):
        j=tail(mode_catalog(),2);j['certificate']['rows'][0]=999;self.reject(j)
    def test_tamper_complete(self):
        j=tail(lockin_models(),3,timing='post',max_switches=0,max_adversaries=1);j['summary']['complete']=True;self.reject(j)
    def test_tamper_oracle(self):
        j=tail([tied_oracles()],1,reference='independent_oracle');j['summary']['worst_scanned_oracle_plan']=1;self.reject(j)
    def test_tamper_tree(self):
        j=tail(mode_catalog(),2,timing='post');j['summary']['worst_scanned_adversary']=[];self.reject(j)
    def test_tamper_threshold(self):
        j=tail(mode_catalog(),2,threshold=1);j['threshold']=3;self.reject(j)
    def test_tamper_quantile(self):
        j=quantile([forced_model()],3);j['checks'][0]['index']=999;self.reject(j)
    def test_tamper_profile(self):
        j=profile(mode_catalog(3),1,timing='post');del j['subproblems']['0'];self.reject(j)
    def test_tamper_cvar_partition(self):
        j=cvar(lockin_models(),3,timing='post',max_switches=0,alpha='3/4');j['certificate']['partition']['children'].pop();self.reject(j)
    def test_tamper_discount_shift(self):
        j=dt(lockin_models(),3,timing='post',max_switches=0);j['threshold']+=1;self.reject(j)
    def test_invalid_parameters(self):
        for kwargs in ({'reference':'shared_noise'},{'max_adversaries':0},{'state_information':True,'timing':'oblivious'},{'max_switches':-1}):
            with self.assertRaises(ValueError):tail(mode_catalog(),2,**kwargs)
    def test_infinite_contract(self):
        with self.assertRaises(ValueError):dq(lockin_models(),2,reference='independent_oracle')
        with self.assertRaises(ValueError):dq(lockin_models(),2,action_costs=[1,1])
    def test_quantile_invalid_alpha(self):
        with self.assertRaises(ValueError):quantile(lockin_models(),2,alpha=1)

if __name__=='__main__':unittest.main()
