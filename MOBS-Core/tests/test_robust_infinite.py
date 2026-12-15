import unittest
from copy import deepcopy
from fractions import Fraction as Q
from mobs.robust_infinite import robust_infinite, robust_tails
from mobs.robust_infinite_benchmark import calibrated,noisy_reveal,jobs
from mobs.infinite_benchmark import blind,reveal_after,memory
from mobs.robust_infinite_contract import prepare,flat,row_choice,continuity
from mobs.verify_robust_infinite import worst,check_tails,policy_value,lower
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads
from mobs.infinite_contract import dot
from mobs.verify_infinite import tail_values

class RobustInfinite(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.J=jobs()
    def get(self,k):return self.J['robust-infinite/'+k]
    def bounds(self,k):return verify_job(self.get(k))['bounds']
    def test_known(self):self.assertEqual(self.bounds('reveal-known'),[Q(1,2)]*2)
    def test_zero_tv(self):self.assertEqual(self.bounds('tv-zero'),self.bounds('reveal-known'))
    def test_noisy(self):self.assertEqual(self.bounds('tv-noisy-reveal'),[Q(5,4)]*2)
    def test_witness_effect(self):self.assertEqual(self.bounds('tv-no-witness'),[Q(1,2),Q(5,4)])
    def test_blind_reset(self):self.assertEqual(self.bounds('tv-blind-reset'),[Q(2)]*2)
    def test_persistent(self):self.assertEqual(self.bounds('fixed-calibration'),[Q(7,8)]*2)
    def test_rectangular(self):self.assertEqual(self.bounds('rectangular-calibration'),[Q(2)]*2)
    def test_segment_mesh(self):
        for k,v in [(2,Q(7,5)),(8,Q(19,17)),(32,Q(67,65))]:self.assertEqual(self.bounds('segment-calibration-grid-'+str(k)),[Q(1),v])
    def test_discount_zero(self):self.assertEqual(self.bounds('discount-zero'),[Q(1,2)]*2)
    def test_constant(self):self.assertEqual(self.bounds('constant-target-cost'),[Q(2,3)]*2)
    def test_before_after(self):self.assertEqual(self.bounds('rectangular-before-after'),[Q(2)]*2)
    def test_all_roundtrip(self):
        for j in self.J.values():self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json_loads(canonical(j)))))
    def test_tail_tamper(self):
        j=deepcopy(self.get('tv-noisy-reveal'));j['certificate']['tails'][0]=[0]*len(j['certificate']['tails'][0]);self.assertRaises(ValueError,verify_job,j)
    def test_policy_tamper(self):
        j=deepcopy(self.get('fixed-calibration'));j['certificate']['policy'][0][0]+=1;self.assertRaises(ValueError,verify_job,j)
    def test_prior_tamper(self):
        j=deepcopy(self.get('tv-noisy-reveal'));j['certificate']['prior'][0]=-1;self.assertRaises(ValueError,verify_job,j)
    def test_summary_tamper(self):
        j=deepcopy(self.get('tv-noisy-reveal'));j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_invalid_witness(self):
        j=deepcopy(self.get('tv-noisy-reveal'));j['model']['radius']=[Q(0)]*2;self.assertRaises(ValueError,verify_job,j)
    def test_invalid_alignment(self):
        j=deepcopy(self.get('fixed-calibration'));j['model']['models'][1]['calibrate']['cost']=1;self.assertRaises(ValueError,verify_job,j)
    def test_invalid_discount(self):
        self.assertRaises(ValueError,robust_infinite,[blind([[1]])],[0],discount=1)
    def test_invalid_grid(self):
        self.assertRaises(ValueError,robust_infinite,[calibrated(0),calibrated(1)],[0,1],ambiguity='segment',grid=0)
    def test_tv_support_independent(self):
        j=self.get('tv-noisy-reveal');spec,*_=prepare(**j['model'])
        for v in ([0,1,2,3],[3,0,1,2],[-2,0,1,7],[2]*4):
            for x in range(2):self.assertEqual(worst(spec,'a',x,v),dot(row_choice(spec,'a',x,v),v))
    def test_tail_zero_radius(self):
        j=self.get('tv-zero');spec,G,nodes,choices,C=prepare(**j['model']);ts,eq=check_tails(spec,C,j['certificate']['tails']);self.assertEqual(eq,len(C));self.assertEqual(ts,tail_values(G[0],spec['g'],spec['s'],spec['discount'],spec['gamma'],C))
    def test_tail_super_solution(self):
        j=self.get('tv-noisy-reveal');spec,G,nodes,choices,C=prepare(**j['model']);cap=Q(4);vs=[[cap]*(len(T['memory'])*2) for T in C];_,eq=check_tails(spec,C,vs);self.assertLess(eq,len(C))
    def test_continuous_bound(self):
        j=self.get('segment-calibration-grid-8');spec,G,nodes,choices,C=prepare(**j['model']);self.assertEqual(continuity(spec),Q(2,17))
        # Independent evaluations at off-grid points must respect the coupling certificate.
        from mobs.robust_infinite_contract import mix
        p=j['certificate']['policy'];U=j['summary']['bounds'][1]
        for t in [Q(1,7),Q(5,13),Q(11,17)]:
            B=mix(*spec['models'],t);v=tail_values(B,spec['g'],spec['s'],spec['discount'],spec['gamma'],C)
            self.assertLessEqual(max(policy_value(spec,nodes,choices,p,v,B)),U)
    def test_blind_static_relaxation(self):
        spec,G,nodes,_,_=prepare([blind([[1,0],[0,1]])],[0,1],discount='3/4',horizon=1)
        self.assertEqual(lower(spec,G,nodes,[Q(1,2)]*2),(Q(1,2),Q(3,2)))
    def test_two_actions_cost(self):
        R=[[Q(1,2)]*2 for _ in range(2)];A=blind(R,0);A['reveal']=reveal_after(R,Q(1,8))['a']
        C=[dict(initial=i,memory=[dict(action='reveal',estimate=j,next={'0':0,'1':1}) for j in range(2)]) for i in range(2)]
        j=robust_infinite([A],[0,1],discount='1/2',gamma=1,horizon=2,controllers=C,ambiguity='tv',radius=0);D,U=verify_job(j)['bounds'];self.assertLessEqual(D,U);self.assertLess(U,Q(1))
