from fractions import Fraction as Q
from itertools import product
from copy import deepcopy
import json,unittest
from mobs.nonstationary import (nonstationary_regret,nonstationary_filter,nonstationary_replan,drift_windows,nonstationary_blocks,perfect_tracking)
from mobs.nonstationary_contract import path_contract,lift,metric,tracking_future,tracking_change_probability,sqrt_up,log2ceil
from mobs.nonstationary_continuous import continuous_drift_regret,setup
from mobs.nonstationary_benchmark import mode_catalog
from mobs.regret_benchmark import coin,hidden,costly_probe
from mobs.regret_contract import prepare,evaluate
from mobs.verify import verify_job
from mobs.protocol import canonical

M=mode_catalog();C=[coin('3/4'),coin('1/4')]
class NonstationaryTests(unittest.TestCase):
    def test_paths_exact_enumeration(self):
        for h in range(1,5):
            for s in range(h):
                _,p,_=path_contract(M,h,s)
                self.assertEqual(p,[list(x) for x in product(range(2),repeat=h) if sum(a!=b for a,b in zip(x,x[1:]))<=s])
    def test_zero_variation(self):self.assertEqual(path_contract(M,4,variation=0)[1],[[0]*4,[1]*4])
    def test_fractional_variation(self):
        s,p,d=path_contract(C,3,variation='1/2');self.assertEqual(d[0][1],Q(1,2));self.assertEqual(len(p),6)
    def test_identical_regime_switch(self):self.assertEqual(len(path_contract([M[0],M[0]],3,variation=0)[1]),8)
    def test_no_silent_truncation(self):
        with self.assertRaises(ValueError):path_contract(M,7)
    def test_invalid_budget(self):
        with self.assertRaises(ValueError):path_contract(M,2,max_switches=2)
    def test_clock_preserves_state(self):
        # A regime change is not a reset. A flip at t=0 puts state 1 in layer 1.
        ms=path_contract([hidden(True),hidden()],2)[0]['models'];m=lift(ms,[0,1],initial=[1,0]);self.assertEqual(m['rows'][0],[0,0,0,1,0,0,0,0]);self.assertEqual(m['initial'],[1,0,0,0])
    def test_clock_loss_time(self):
        s=path_contract(M,2)[0];m=lift(s['models'],[0,1]);r=prepare([m],2);self.assertEqual(evaluate(r,[0,0],True),[1]);self.assertEqual(evaluate(r,[0,1],True),[0])
    def test_lift_limit(self):
        with self.assertRaises(ValueError):lift(path_contract([hidden()],7)[0]['models'],[0]*7)
    def test_no_switch(self):self.assertEqual(nonstationary_regret(M,3,max_switches=0)['summary']['bounds'],[Q(1,2)]*2)
    def test_one_switch(self):self.assertEqual(nonstationary_regret(M,3,max_switches=1)['summary']['bounds'],[Q(5,4)]*2)
    def test_unrestricted(self):self.assertEqual(nonstationary_regret(M,3)['summary']['bounds'],[Q(3,2)]*2)
    def test_open_loop(self):self.assertEqual(nonstationary_regret(M,3,max_switches=0,compare_open_loop=True)['summary']['open_loop_bounds'],[Q(3,2)]*2)
    def test_profile(self):
        r=nonstationary_regret(M,2,profile=True)['summary'];self.assertEqual(r['levels'][0],[0,0]);self.assertEqual(r['levels'][-1],[1,1])
    def test_discount(self):self.assertEqual(nonstationary_regret(M,3,max_switches=1,discount='1/2')['summary']['bounds'],[Q(13,16)]*2)
    def test_tampered_paths(self):
        j=nonstationary_regret(M,2);j['paths'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_lift(self):
        j=nonstationary_regret(M,2);j['finite_job']['model']['models'][0]['losses'][0][0]=Q(1,2)
        with self.assertRaises(ValueError):verify_job(j)
    def test_filter_current_vs_future(self):
        j=nonstationary_filter(M,3,[['0','0']],max_switches=1);r=j['summary'];self.assertEqual(r['survivors'],[0,1,2]);self.assertEqual(r['next_modes'],[0,1]);self.assertEqual(r['predictive']['0'],[[0,1],[0,1]])
    def test_filter_stationary(self):
        r=nonstationary_filter(M,3,[['0','0']],max_switches=0)['summary'];self.assertEqual(r['next_modes'],[0]);self.assertEqual(r['posterior'],[1,0])
    def test_filter_hidden(self):
        j=nonstationary_filter([hidden(True)],2,[['b','1']],max_switches=0);self.assertEqual(j['summary']['state_bounds'],[[0,0],[1,1]])
    def test_filter_impossible(self):
        with self.assertRaises(ValueError):nonstationary_filter([M[0]],2,[['0','1']])
    def test_filter_invalid_prior(self):
        with self.assertRaises(ValueError):nonstationary_filter(M,2,[],max_switches=0,prior=[1,0])
    def test_filter_anytime_exact_enumeration(self):
        h=4;alpha=Q(1,5);s,P,_=path_contract(C,h,max_switches=1)
        for i,p in enumerate(P):
            fail=Q(0)
            for bits in product(['0','1'],repeat=h):
                # Adaptive action based on previous bit, same rule under all models.
                a='a';w=[]
                for o in bits:w.append([a,o]);a='a' if o=='0' else 'b'
                r=nonstationary_filter(C,h,w,max_switches=1,alpha=alpha)['summary'];prob=r['prefix'][-1]['likelihoods'][i]
                if i not in r['survivors']:fail+=prob
            self.assertLessEqual(fail,alpha)
    def test_replan(self):
        f=nonstationary_filter(M,3,[['0','0']],max_switches=1);self.assertEqual(nonstationary_replan(f)['summary']['bounds'],[Q(3,4)]*2)
    def test_replan_terminal(self):
        f=nonstationary_filter(M,1,[['0','0']]);
        with self.assertRaises(ValueError):nonstationary_replan(f)
    def test_window_missing(self):
        r=drift_windows(1,2,10,[None]*10,[0]*10)['summary']['rows'][0];self.assertEqual(r['radius'],1);self.assertEqual(r['visits'],0)
    def test_window_stable(self):
        r=drift_windows(1,2,100,[[0,0],[0,1]]*50,[0]*100)['summary']['rows'][0];self.assertEqual(r['visits'],100);self.assertEqual(r['empirical'],[Q(1,2)]*2);self.assertIsNone(r['stationarity_alarm'])
    def test_window_detect(self):
        r=drift_windows(1,2,200,[[0,0]]*100+[[0,1]]*100,[0]*200)['summary']['rows'][0];self.assertEqual(r['stationarity_alarm']['split'],100);self.assertGreater(r['stationarity_alarm']['excess'],0)
    def test_window_drift(self):
        r=drift_windows(1,2,200,[[0,0]]*100+[[0,1]]*100,[0]*99+[1]+[0]*100)['summary']['rows'][0];self.assertEqual(r['start'],100);self.assertEqual(r['empirical'],[0,1]);self.assertEqual(r['bias'],0)
    def test_window_last_increment(self):
        r=drift_windows(1,2,100,[[0,0]]*100,[0]*99+[1])['summary']['rows'][0];self.assertEqual(r['radius'],1)
    def test_window_default_unknown_drift(self):self.assertEqual(drift_windows(1,2,20,[[0,0]]*20)['summary']['rows'][0]['radius'],1)
    def test_window_bad_log(self):
        with self.assertRaises(ValueError):drift_windows(1,2,10,[[1,0]])
    def test_sqrt_outward(self):
        for i in range(1,100):
            q=Q(i,137);r=sqrt_up(q);self.assertGreaterEqual(r*r,q);self.assertLess((r-Q(1,10**9))**2,q)
    def test_log_upper(self):
        for i in range(1,100):
            q=Q(i,3)+1;k=log2ceil(q);self.assertLessEqual(q,2**k);self.assertGreater(q,Q(2)**(k-1))
    def test_blocks_fixed(self):self.assertEqual(nonstationary_blocks([4,4],mode='fixed')['summary']['bounds'],[Q(37,32)]*2)
    def test_blocks_rate(self):self.assertEqual(nonstationary_blocks([100]*10)['summary']['bounds'],[Q(25,2),110])
    def test_tracking_against_general_solver(self):
        for h in range(1,4):
            for s in range(h):self.assertEqual(perfect_tracking(h,s)['summary']['bounds'],nonstationary_regret(M,h,max_switches=s)['summary']['bounds'])
        self.assertEqual(perfect_tracking(2,1,3)['summary']['bounds'],nonstationary_regret(mode_catalog(3),2,max_switches=1)['summary']['bounds'])
    def test_tracking_bellman(self):
        for m in range(2,6):
            for r in range(1,10):
                for s in range(1,r+1):
                    A=tracking_future(r-1,s,m);B=tracking_future(r-1,s-1,m);p=tracking_change_probability(r,s,m);v=tracking_future(r,s,m)
                    self.assertEqual(p+A,v);self.assertEqual(1-p/(m-1)+B,v);self.assertTrue(0<=p<=1)
    def test_tracking_large(self):
        r=perfect_tracking(1000,10)['summary'];self.assertLess(r['bounds'][0],Q(21,2));self.assertGreater(r['bounds'][0],10)
    def test_tracking_unrestricted(self):self.assertEqual(perfect_tracking(1000,999)['summary']['bounds'],[500,500])
    def test_continuous_grid_cover(self):
        spec,ms,p,q,outer,B,r=setup([coin(0),coin(1)],1,4,2,'1/4');self.assertEqual(outer,Q(1,2));self.assertTrue(all(x in q for x in p));self.assertEqual(len(q),19)
    def test_continuous_refine(self):
        a=continuous_drift_regret([coin(0),coin(1)],1,2,2,'1/4')['summary'];b=continuous_drift_regret([coin(0),coin(1)],1,6,2,'1/4')['summary'];self.assertEqual(a['bounds'],[Q(1,2),2]);self.assertEqual(b['bounds'],[Q(1,2),1])
    def test_continuous_constant(self):self.assertEqual(continuous_drift_regret([coin('3/4')]*2,1,2,2,0)['summary']['bounds'],[0,0])
    def test_continuous_path_coverage(self):
        j=continuous_drift_regret([coin(0),coin(1)],1,2,2,0);j['outer_paths'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_roundtrip(self):
        for j in [nonstationary_regret(M,2),nonstationary_filter(M,2,[]),drift_windows(1,2,10,[]),nonstationary_blocks([2],mode='fixed'),perfect_tracking(20,3),continuous_drift_regret([coin(0),coin(1)],1,2,2,0)]:
            self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_summary_tamper(self):
        j=perfect_tracking(4,1);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
