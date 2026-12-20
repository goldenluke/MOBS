from fractions import Fraction as Q
from itertools import product,combinations
from copy import deepcopy
from math import comb
import json,unittest
from mobs.protocol import canonical
from mobs.verify import verify_job
from mobs.change_detection import minimax_change_detection,exchangeable_change_detection
from mobs.change_detection_contract import prepare,controlled_tv,evaluate,best_response,exchangeable_nulls
from mobs.change_detection_benchmark import binary_scenarios,sensor_scenarios,hidden_scenarios
from mobs.change_nonparametric import (hypergeom,p_value,conditional_split_test,permutation_change_scan,change_scan_power)

class ChangeDetectionTests(unittest.TestCase):
    def solve(self,scenarios,H,**kw):
        j=minimax_change_detection(scenarios,H,**kw);return verify_job(json.loads(canonical(j)))
    def test_perfect(self):self.assertEqual(self.solve(binary_scenarios(0,1,3),3,alpha=0)['bounds'],[0,0])
    def test_noisy(self):self.assertEqual(self.solve(binary_scenarios('1/4','3/4',3,[2]),3,alpha='1/4')['bounds'],[Q(1,2)]*2)
    def test_invisible(self):
        r=self.solve(hidden_scenarios(),3,alpha='1/4');self.assertEqual(r['bounds'],[Q(3,2)]*2);self.assertEqual(r['tv'][0]['tv'],[0,0])
    def test_weak(self):self.assertEqual(self.solve(binary_scenarios('1/2','51/100',3,[2]),3,alpha='1/20')['bounds'],[Q(949,500)]*2)
    def test_identical(self):self.assertEqual(self.solve(binary_scenarios('1/2','1/2',3,[2]),3,alpha='1/4')['bounds'],[Q(3,2)]*2)
    def test_profile(self):
        r=self.solve(binary_scenarios('1/4','3/4',3),3,alpha='1/4',profile=True);self.assertEqual(r['levels'],[[Q(3,4)]*2,[Q(19,17)]*2,[Q(19,17)]*2])
    def test_sensors(self):
        r=self.solve(sensor_scenarios(),2,alpha=0,profile=True);self.assertEqual(r['levels'],[[0,0],[Q(1,2)]*2])
    def test_budget(self):
        r=self.solve(sensor_scenarios(),2,alpha=0,action_costs=[1,1],budget=1,profile=True);self.assertEqual(r['levels'],[[0,0],[1,1]])
    def test_no_acquisition(self):self.assertEqual(self.solve(sensor_scenarios(),2,alpha='1/4',action_costs=[1,1],budget=0)['bounds'],[2,2])
    def test_miss(self):self.assertEqual(self.solve(binary_scenarios('1/4','3/4',2,[1]),2,alpha='1/4',criterion='miss')['bounds'],[Q(1,4)]*2)
    def test_alpha_zero(self):self.assertEqual(self.solve(binary_scenarios('1/4','3/4',2),2,alpha=0)['bounds'],[2,2])
    def test_alpha_one(self):self.assertEqual(self.solve(binary_scenarios('1/2','1/2',2,[1]),2,alpha=1)['bounds'],[0,0])
    def test_interrupted_valid(self):
        r=self.solve(binary_scenarios('1/4','3/4',3),3,alpha='1/4',rounds=1);self.assertLessEqual(r['bounds'][0],Q(19,17));self.assertGreaterEqual(r['bounds'][1],Q(19,17));self.assertLessEqual(max(r['false_alarms']),Q(1,4))
    def test_tv_pair(self):
        s=prepare(binary_scenarios('1/4','3/4',3,[2]),3)
        self.assertEqual([controlled_tv(s,0,1,t) for t in range(4)],[0,0,Q(1,2),Q(1,2)])
    def test_tv_budget(self):
        s=prepare(sensor_scenarios(),2,action_costs=[1,1],budget=0);self.assertEqual(controlled_tv(s,0,1,2),0)
    def test_exact_dp_against_exhaustive(self):
        def trees(h):
            if h==0:return [None,'alarm']
            return [None,'alarm']+[[0,list(c)] for c in product(trees(h-1),repeat=2)]
        s=prepare(binary_scenarios('1/4','3/4',2),2,alpha='1/4');P=trees(2);p=[Q(2,3),Q(1,3)];mu=[Q(1,2),Q(3,5),Q(4,7)]
        values=[evaluate(s,t) for t in P]
        brute=min(sum(x*y for x,y in zip(p,L))+sum(x*y for x,y in zip(mu,F)) for L,F in values)
        self.assertEqual(best_response(s,p,mu)[0],brute)
    def test_minimax_against_exhaustive_lp(self):
        import numpy as np
        from scipy.optimize import linprog
        def trees(h):return [None,'alarm'] if h==0 else [None,'alarm']+[[0,list(c)] for c in product(trees(h-1),repeat=2)]
        for p,q in [('1/3','2/3'),('1/4','3/4'),('1/5','4/5'),('1/2','3/4')]:
            s=prepare(binary_scenarios(p,q,2),2,alpha='1/4');v=[evaluate(s,t) for t in trees(2)];n=len(v)
            L=np.array([x[0] for x in v],dtype=float).T;F=np.array([x[1] for x in v],dtype=float).T
            z=linprog([0]*n+[1],A_ub=np.r_[np.c_[L,-np.ones(2)],np.c_[F,np.zeros(3)]],b_ub=[0,0,.25,.25,.25],A_eq=[[1]*n+[0]],b_eq=[1],bounds=[(0,None)]*(n+1),method='highs')
            self.assertTrue(z.success);r=self.solve(binary_scenarios(p,q,2),2,alpha='1/4');self.assertLessEqual(float(r['bounds'][0])-1e-8,z.fun);self.assertGreaterEqual(float(r['bounds'][1])+1e-8,z.fun)
    def test_invalid_alpha(self):
        with self.assertRaises(ValueError):minimax_change_detection(binary_scenarios(0,1,2),2,alpha='3/2')
    def test_invalid_change(self):
        s=binary_scenarios(0,1,2);s[1]['change']=0
        with self.assertRaises(ValueError):minimax_change_detection(s,2)
    def test_missing_null(self):
        with self.assertRaises(ValueError):minimax_change_detection(binary_scenarios(0,1,2)[1:],2)
    def test_invalid_kernel(self):
        s=binary_scenarios(0,1,2);s[0]['models'][0]['rows']=[[1,1]]
        with self.assertRaises(ValueError):minimax_change_detection(s,2)
    def test_invalid_policy(self):
        s=prepare(sensor_scenarios(),2,action_costs=[1,1],budget=0)
        with self.assertRaises(ValueError):evaluate(s,[0,[None,None]])
    def test_tamper_summary(self):
        j=minimax_change_detection(binary_scenarios(0,1,2),2);j['summary']['bounds']=[0,1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_false_alarm(self):
        j=minimax_change_detection(binary_scenarios(0,1,2),2,alpha=0);c=next(iter(j['subproblems'].values()));c['policies']=['alarm'];c['weights']=[1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_prior(self):
        j=minimax_change_detection(binary_scenarios(0,1,2),2);next(iter(j['subproblems'].values()))['prior']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_dual(self):
        j=minimax_change_detection(binary_scenarios(0,1,2),2);next(iter(j['subproblems'].values()))['multipliers']=[-1,0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_coverage(self):
        j=minimax_change_detection(binary_scenarios(0,1,2),2,profile=True);j['subproblems'].pop('1')
        with self.assertRaises(ValueError):verify_job(j)
    def test_exchangeable(self):
        r=verify_job(exchangeable_change_detection(binary_scenarios(0,1,4,[3])[1:],4,alpha='1/6'));self.assertEqual(r['bounds'],[Q(1,3)]*2);self.assertEqual(r['null_orbits'],5)
    def test_exchangeable_smaller_alpha(self):
        r=verify_job(exchangeable_change_detection(binary_scenarios(0,1,4,[3])[1:],4,alpha='1/20'));self.assertEqual(r['bounds'],[Q(3,2)]*2)
    def test_exchangeable_miss(self):
        r=verify_job(exchangeable_change_detection(binary_scenarios(0,1,4,[3])[1:],4,alpha='1/6',criterion='miss'));self.assertEqual(r['bounds'],[0,0])
    def test_urn_orbits(self):
        from mobs.pomdp_contract import matrix,vm
        H=5
        for K,z in enumerate(exchangeable_nulls(H)):
            for w in product(range(2),repeat=H):
                v=z['models'][0]['initial'];
                for t,o in enumerate(w):v=vm(v,matrix(z['models'][t],'a',str(o)))
                self.assertEqual(sum(v),Q(1,comb(H,K)) if sum(w)==K else 0)
    def test_exchangeable_tamper(self):
        j=exchangeable_change_detection(binary_scenarios(0,1,3,[2])[1:],3);j['finite_job']['model']['scenarios'].pop(0)
        with self.assertRaises(ValueError):verify_job(j)

class NonparametricTests(unittest.TestCase):
    def test_hypergeom(self):
        for n in range(1,6):
            for m in range(1,6):
                for K in range(n+m+1):
                    rows,den=hypergeom(n,m,K);self.assertEqual(sum(c for u,c in rows),den)
    def test_exact_permutation_enumeration(self):
        n,m=3,4;T=n+m
        for K in range(T+1):
            xs=[sum(j>=n for j in S) for S in combinations(range(T),K)]
            for x in set(xs):
                p=Q(sum(abs(T*u-m*K)>=abs(T*x-m*K) for u in xs),len(xs));self.assertEqual(p_value(n,m,K,x),p)
    def test_p_superuniform(self):
        # All margins up to 10 observations; all possible p-value thresholds.
        for n in range(1,6):
            for m in range(1,6):
                for K in range(n+m+1):
                    rows,den=hypergeom(n,m,K);p=[p_value(n,m,K,u) for u,c in rows]
                    for a in p:self.assertLessEqual(sum(Q(c,den) for v,(u,c) in zip(p,rows) if v<=a),a)
    def test_conditional_exact_size(self):
        for n in range(1,5):
            for m in range(1,5):
                for K in range(n+m+1):
                    for direction in ['up','down']:
                        x=max(0,K-n);r=verify_job(conditional_split_test(n,m,K,x,'1/7',direction));self.assertEqual(r['conditional_size'],Q(1,7))
    def test_conditional_monotone(self):
        r=verify_job(conditional_split_test(4,5,4,2,'1/7','up'));q=[v for u,v in r['rule']];self.assertEqual(q,sorted(q))
    def test_conditional_ump_exhaustive_lp(self):
        import numpy as np
        from scipy.optimize import linprog
        for odds in [Q(2),Q(5),Q(10)]:
            rows,den=hypergeom(3,4,3);r=verify_job(conditional_split_test(3,4,3,2,'1/5'));alt=[Q(c)*odds**u for u,c in rows];s=sum(alt);alt=[x/s for x in alt];power=sum(v*x for (_,v),x in zip(r['rule'],alt))
            lp=linprog([-float(x) for x in alt],A_ub=[[c/den for u,c in rows]],b_ub=[.2],bounds=[(0,1)]*len(rows),method='highs');self.assertTrue(lp.success);self.assertAlmostEqual(float(power),-lp.fun)
    def test_scan_stable(self):self.assertIsNone(verify_job(permutation_change_scan([0,1]*20,2))['alarm_time'])
    def test_scan_abrupt(self):self.assertEqual(verify_job(permutation_change_scan([0]*20+[1]*20,2))['alarm_time'],32)
    def test_scan_prefix(self):self.assertEqual(verify_job(permutation_change_scan([0]*20+[1]*20,2,mode='prefix'))['alarm_time'],27)
    def test_scan_prefix_consistency(self):
        data=[0]*20+[1]*20;r=verify_job(permutation_change_scan(data,2))
        for t in [12,20,31,32,40]:self.assertEqual(verify_job(permutation_change_scan(data[:t],2))['history'],[x for x in r['history'] if x['time']<=t])
    def test_alpha_spending(self):
        r=verify_job(permutation_change_scan([0,1]*20,2));self.assertEqual(r['spent_alpha'],Q(1,20)*(1-Q(1,40)));self.assertLess(r['spent_alpha'],r['anytime_false_alarm_bound'])
    def test_sparse_checks(self):
        r=verify_job(permutation_change_scan([0,1]*20,2,checks=[5,10,40]));self.assertEqual(r['spent_alpha'],Q(1,20)*sum(Q(1,t*(t-1)) for t in (5,10,40)))
    def test_categorical(self):
        r=verify_job(permutation_change_scan([0]*30+[2]*30,3));self.assertIsNotNone(r['alarm_time'])
    def test_power(self):self.assertTrue(verify_job(change_scan_power(2,1000,2000,1))['target_power_certified'])
    def test_power_weak(self):self.assertFalse(verify_job(change_scan_power(4,100,200,'1/10'))['target_power_certified'])
    def test_power_exact_deterministic(self):
        r=verify_job(change_scan_power(2,1000,2000,1));self.assertLessEqual(Q(2,comb(2000,1000)),r['p_upper_on_good_event'])
    def test_invalid_checks(self):
        with self.assertRaises(ValueError):permutation_change_scan([0,1,0],2,checks=[3,2])
    def test_invalid_data(self):
        with self.assertRaises(ValueError):permutation_change_scan([0,2],2)
    def test_invalid_counts(self):
        with self.assertRaises(ValueError):conditional_split_test(2,2,1,2)
    def test_tamper_scan(self):
        j=permutation_change_scan([0,1]*5,2);j['summary']['alarm_time']=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_power(self):
        j=change_scan_power(2,100,200,1);j['summary']['target_power_certified']=not j['summary']['target_power_certified']
        with self.assertRaises(ValueError):verify_job(j)
if __name__=='__main__':unittest.main()
