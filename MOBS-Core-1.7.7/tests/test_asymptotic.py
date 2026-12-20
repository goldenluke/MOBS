import unittest,copy
from fractions import Fraction as Q
from random import Random
from itertools import combinations
from mobs.asymptotic import robust_average,asymptotic_profile,robust_tail
from mobs.asymptotic_contract import (markov_gain_bias,prepare_average,check_robust_tail,span,blind_phase_data,matmul,identity,period,recurrent)
from mobs.asymptotic_benchmark import slow_segment,calibration_controller,aggregate_control
from mobs.infinite_cardinal import aggregate_policies,coefficient
from mobs.infinite_benchmark import blind,reveal_after,reveal_before,memory
from mobs.robust_infinite_benchmark import calibrated,noisy_reveal
from mobs.robust_infinite_contract import mix
from mobs.verify_infinite import tail_values
from mobs.verify import verify_job
from mobs.infinite_contract import dot,multiply
from mobs.protocol import canonical,json_loads
from mobs.profile_contract import key
from mobs.verify_asymptotic import discount_law,aggregate

I=[[1,0],[0,1]];R=[[Q(1,2)]*2 for _ in range(2)]

class AverageTests(unittest.TestCase):
    def check(self,m,v):
        j=robust_average(**m);r=verify_job(json_loads(canonical(j)));self.assertEqual(r['bounds'],[Q(v),Q(v)]);return j
    def test_multichain_gain(self):
        P=[[Q(1),Q(0),Q(0)],[Q(0),Q(1),Q(0)],[Q(1,3),Q(2,3),Q(0)]];g,h=markov_gain_bias(P,[Q(0),Q(1),Q(2)]);self.assertEqual(g,[0,1,Q(2,3)]);self.assertTrue(all(g[i]+h[i]==[0,1,2][i]+dot(P[i],h) for i in range(3)))
    def test_periodic_gain(self):
        P=[[Q(0),Q(1)],[Q(1),Q(0)]];g,h=markov_gain_bias(P,[Q(0),Q(1)]);self.assertEqual(g,[Q(1,2)]*2);self.assertEqual(period(P,recurrent(P)[0]),2)
    def test_random_markov_bounds(self):
        rng=Random(1620)
        for _ in range(30):
            P=[]
            for i in range(3):
                a=[rng.randint(0,4) for j in range(3)];a[0]+=not sum(a);P.append([Q(v,sum(a)) for v in a])
            r=[Q(rng.randint(0,8),4) for i in range(3)];g,h=markov_gain_bias(P,r);w=[Q(1),Q(0),Q(0)];v=Q(0);T=20
            for _ in range(T):v+=dot(w,r);w=multiply(w,P)
            self.assertLessEqual(abs(v/T-g[0]),span(h)/T)
    def test_static(self):self.check(dict(models=[blind(I)],g=[0,1]),'1/2')
    def test_transient(self):self.check(dict(models=[blind([[0,1],[0,1]])],g=[0,1]),0)
    def test_phase(self):
        j=self.check(dict(models=[blind([[0,1],[1,0]])],g=[0,1]),'1/2');self.assertEqual(j['summary']['phase_count'],2)
    def test_phase_two_models(self):self.check(dict(models=[blind(I),blind([[0,1],[1,0]])],g=[0,1],initial=[[1,0]]),'1/4')
    def test_phase_wrong_factorization(self):
        s,G,*_=prepare_average([reveal_after(R)],[0,1]);self.assertIsNone(blind_phase_data(s,G))
    def test_reveal(self):self.check(dict(models=[reveal_after(R)],g=[0,1],controllers=memory()),0)
    def test_reset(self):self.check(dict(models=[reveal_before(R)],g=[0,1],controllers=memory()),'1/2')
    def test_cost(self):self.check(dict(models=[blind(R,'1/3')],g=[2,2],gamma='1/2'),'1/6')
    def test_tv(self):self.check(dict(models=[reveal_after(R)],g=[0,1],controllers=memory(),ambiguity='tv',radius='1/4',witnesses=[noisy_reveal(Q(1,4))]),'1/4')
    def test_tv_missing_witness(self):
        j=robust_average([reveal_after(R)],[0,1],controllers=memory(),ambiguity='tv',radius='1/4');self.assertEqual(verify_job(j)['bounds'],[0,Q(1,4)])
    def test_calibration(self):self.check(dict(models=[calibrated(0),calibrated(1)],g=[0,1],horizon=2,controllers=calibration_controller()),0)
    def test_rectangular_calibration(self):self.check(dict(models=[calibrated(0),calibrated(1)],g=[0,1],ambiguity='rectangular',horizon=2,controllers=calibration_controller()),'1/2')
    def test_segment_nonuniform(self):
        j=self.check(slow_segment(),0);self.assertEqual(j['summary']['method'],'persistent segment support envelope');self.assertIsNone(j['summary']['bias_span_upper']);s,G,_,_,C=prepare_average(**slow_segment());A,B=s['models'];T=C[0]
        for b in [Q(2,3),Q(3,4),Q(9,10),Q(99,100)]:
            t=(1-b)/b;M=mix(A,B,t);z=tail_values(M,s['g'],s['s'],b,0,[T])[0][0];self.assertEqual((1-b)*z,Q(1,4))
    def test_wrong_phase_prior(self):
        j=robust_average([blind(I)],[0,1]);j['certificate']['prior'][0]=Q(2)
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_gain(self):
        j=robust_average([reveal_after(R)],[0,1],ambiguity='tv',radius='1/4',controllers=memory());j['certificate']['tails'][0]['gain'][0]=Q(-1)
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_bias(self):
        j=robust_average([reveal_after(R)],[0,1],ambiguity='tv',radius='1/4',controllers=memory());j['certificate']['tails'][0]['bias'][0]+=10
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_genie(self):
        j=robust_average([reveal_after(R)],[0,1],controllers=memory());j['certificate']['genie'][0]['gain']=[Q(1)]*2
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_row(self):
        j=robust_average([reveal_after(R)],[0,1],ambiguity='tv',radius=0,controllers=memory());j['certificate']['tails'][0]['rows'][0]=[Q(1),Q(0),Q(0),Q(0)]
        with self.assertRaises(ValueError):verify_job(j)
    def test_wrong_summary(self):
        j=robust_average([blind(I)],[0,1]);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_profile(self):
        j=asymptotic_profile(dict(models=[blind(I)],g=[0,1]),discounts=['1/2']);r=verify_job(j);self.assertEqual([x['bounds'] for x in r['levels']],[[0,0],[Q(1,2)]*2]);self.assertEqual(r['critical_order'],[2,2]);self.assertEqual(r['discounted_normalized'][0]['bounds'],[Q(1,2)]*2)
    def test_discount_bridge(self):
        j=asymptotic_profile(dict(models=[reveal_after(R)],g=[0,1],controllers=memory(),ambiguity='tv',radius='1/4',witnesses=[noisy_reveal(Q(1,4))]),discounts=['1/2','3/4']);r=verify_job(j);self.assertEqual([z['bounds'] for z in r['discounted_normalized']],[[Q(3,8)]*2,[Q(5,16)]*2]);self.assertTrue(r['discounted_normalized'][0]['bridge'])
    def test_sparse_transfer(self):
        j=asymptotic_profile(dict(models=[blind(I)],g=[0,1],initial=[[Q(i,29),1-Q(i,29)] for i in range(30)]),full=False);r=verify_job(j);self.assertEqual(r['subfamilies'],1);self.assertEqual(r['levels'][1]['bounds'],[Q(1,2)]*2);self.assertEqual(r['critical_order'],[1,2])
    def test_missing_subfamily(self):
        j=asymptotic_profile(dict(models=[blind(I)],g=[0,1]));j['subproblems'].pop('0')
        with self.assertRaises(ValueError):verify_job(j)
    def test_discount_law(self):self.assertEqual(discount_law(2,5,Q(3,4),Q(1),Q(1,2),blind(I)),Q(1,8))
    def test_coefficients(self):self.assertEqual(coefficient(4,6,2,3,separable=True),Q(1,10));self.assertEqual(coefficient(4,6,2,2),0);self.assertEqual(coefficient(6,6,4,8),1)
    def test_aggregation_vector(self):
        m=aggregate_control();j=aggregate_policies(**m);r=verify_job(json_loads(canonical(j)));self.assertEqual(r['coefficient'],Q(1,10));self.assertGreaterEqual(r['capacity_sum'],1)
    def test_aggregation_independent_inequality(self):
        for n,k,q,r in [(5,2,1,1),(6,4,2,2),(7,5,2,3),(6,6,3,2)]:
            m=aggregate_control(n,k,q,r);j=aggregate_policies(**m);c=j['certificate'];from math import comb
            w=Q(1,comb(n-2*q,k-2*q))
            for i in range(n):
                for e in range(q):
                    for h in range(3):
                        for g in m['targets']:
                            L=c['weights'][e]*sum(abs(x-y) for x,y in zip(c['decoders'][e][h],g));U=sum(w*m['policies'][key(J)]['weights'][e]*sum(abs(x-y) for x,y in zip(m['policies'][key(J)]['decoders'][e][h],g)) for J in combinations(range(n),k) if i in J);self.assertLessEqual(L,U)
    def test_aggregation_wrong_decoder(self):
        j=aggregate_policies(**aggregate_control());j['certificate']['decoders'][0][0][0]=Q(10)
        with self.assertRaises(ValueError):verify_job(j)
    def test_aggregation_wrong_weights(self):
        j=aggregate_policies(**aggregate_control());j['certificate']['weights'][0]=Q(2)
        with self.assertRaises(ValueError):verify_job(j)
    def test_aggregation_missing(self):
        m=aggregate_control();m['policies'].pop(next(iter(m['policies'])))
        with self.assertRaises(ValueError):aggregate_policies(**m)
    def test_aggregation_too_small_k(self):
        with self.assertRaises(ValueError):aggregate_policies(**aggregate_control(5,3,2,1))
    def test_uniform_segment_not_assumed(self):
        j=robust_average(**slow_segment());r=verify_job(j);self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['uniform_average_bounds'],[0,1]);self.assertIsNone(r['uniform_time_allowance'])
    def test_uniform_controller_bound(self):
        j=robust_average([reveal_after(R)],[0,1],controllers=memory());r=verify_job(j);self.assertEqual(r['uniform_average_bounds'],[0,0]);self.assertGreaterEqual(r['uniform_time_allowance'],1)
    def test_profile_json_roundtrip(self):
        j=asymptotic_profile(dict(models=[blind(I)],g=[0,1],initial=[[Q(1,3),Q(2,3)],[Q(2,3),Q(1,3)]]),discounts=['3/4']);self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
