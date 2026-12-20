import unittest,json,copy
from fractions import Fraction as Q
from itertools import product
from mobs.temporal_structural_benchmark import *
from mobs.temporal_structural_contract import model_data,block_lp,prefix_data,source_eval,stationary_cocycle
from mobs.protocol import canonical
from mobs.verify import verify_job

class TemporalStructuralTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(j) for k,j in cls.jobs.items()}
    def extrema(self,key,lo,hi):
        r=self.r[key];self.assertEqual(r['minimum'],[Q(lo)]*2);self.assertEqual(r['maximum'],[Q(hi)]*2)
    def test_marginal_prefix(self):self.extrema('lag-marginal-prefix','1/8','5/8')
    def test_stationary_prefix(self):self.extrema('lag-stationary-prefix','1/8','5/8')
    def test_conditional_prefix(self):self.extrema('lag-conditional-prefix','3/8','3/8')
    def test_fixed_correlation(self):self.extrema('lag-fixed-correlation','1/4','1/4')
    def test_discounted_refinement(self):
        a=self.r['lag-discounted-coarse'];b=self.r['lag-discounted-fine'];self.assertEqual(b['tail_mass'],Q(1,256));self.assertLess(b['minimum'][1]-b['minimum'][0],a['minimum'][1]-a['minimum'][0]);self.assertEqual(b['minimum'],[Q(1,8),Q(33,256)]);self.assertEqual(b['maximum'],[Q(95,256),Q(3,8)])
    def test_stationary_discounted(self):self.assertEqual(self.r['lag-discounted-stationary']['maximum'],[Q(23,64),Q(3,8)])
    def test_discounted_cvar(self):self.assertEqual(self.r['lag-discounted-cvar']['maximum'],[Q(7,16),Q(1,2)])
    def test_cvar(self):self.extrema('lag-cvar','1/4','3/4')
    def test_terminal(self):self.extrema('lag-terminal',0,1)
    def test_crossing(self):self.assertEqual(self.r['lag-crossing']['maximum'],[Q(1,2),1])
    def test_crossing_exact(self):self.extrema('lag-crossing-exact',0,0)
    def test_average_marginal(self):self.extrema('lag-average-marginal',0,1)
    def test_average_stationary(self):self.extrema('lag-average-stationary',0,1)
    def test_average_conditional(self):self.extrema('lag-average-conditional','1/2','1/2')
    def test_sources(self):
        for k,v in [('lag-iid',Q(1,2)),('lag-persistent',0),('lag-alternating',1),('lag-block-extension',Q(1,4))]:self.assertEqual(self.r[k]['value'],v)
    def test_limit_cvar_differs_from_stage(self):self.assertEqual(self.r['lag-limit-cvar']['value'],0)
    def test_parity_prefix(self):self.extrema('parity-stationary-prefix',0,'1/2')
    def test_parity_conditional(self):self.extrema('parity-conditional-average',0,1);self.assertEqual(self.r['parity-conditional-average']['enumerated_policies'],16)
    def test_parity_marginal(self):self.extrema('parity-marginal-average',0,1)
    def test_stationary_cocycle(self):self.extrema('parity-stationary-average',0,'1/2');self.assertEqual(self.r['parity-stationary-average']['stationary_cocycle']['flip_types'],[0,1,1,0])
    def test_transient_source(self):self.assertEqual(self.r['parity-transient-source']['value'],1)
    def test_triangle(self):self.assertEqual(self.r['triangle-audit']['bounds'],[Q(1,3)]*2)
    def test_triangle_profile(self):self.assertEqual(self.r['triangle-profile']['levels'],[[0,0],[0,0],[Q(1,3)]*2])
    def test_endogenous(self):self.assertEqual(self.r['endogenous-lockin']['result']['minimum'],[1,1])
    def test_all_roundtrip(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(verify_job(j)))
    def test_stationary_source_preserves_full_block(self):
        j=self.jobs['temporal/lag-fixed-correlation'];s=stationary_block_source(j);p=list(map(Q,j['checks']['maximum']['x']));W=list(product(range(2),repeat=4));q=list(map(Q,s['initial']));n=len(q)
        for word,mass in zip(W,p):
            v=q[:]
            for f in word:v=[sum(v[i]*Q(s['emissions'][i][f])*Q(s['next'][i][f][k]) for i in range(n)) for k in range(n)]
            self.assertEqual(sum(v),mass)
    def test_independent_analytic_prefix(self):
        for H in range(2,7):
            j=temporal_structural_prefix(*lag(),H,mode='conditional');self.assertEqual(j['summary']['minimum'],[Q(H-1,2*H)]*2)
    def test_complement_word_mixture(self):
        # For each deterministic binary schedule, mix with its complement.
        # This preserves every one-time Bernoulli marginal exactly.
        j=self.jobs['temporal/lag-marginal-prefix'];_,W,A,b,L,c,_=prefix_data(j);vals=[]
        for w in W:
            z=tuple(1-x for x in w);p=[Q(int(v==w)+int(v==z),2) for v in W];self.assertTrue(all(dot(a,p)==v for a,v in zip(A,b)));vals.append(dot(p,c))
        self.assertEqual((min(vals),max(vals)),(Q(1,8),Q(5,8)))
    def test_nonstationary_source_rejected(self):
        P=(binary(2),parity(),[1,0,0,0]);self.assertRaises(ValueError,temporal_structural_source,*P,transient_mismatch(),mode='stationary')
    def test_conditional_source_rejected(self):self.assertRaises(ValueError,temporal_structural_source,*lag(),persistent(),mode='conditional')
    def test_marginal_drift_rejected(self):
        s=persistent();s['next']=[[[1,0],[1,0]],[[1,0],[1,0]]];self.assertRaises(ValueError,temporal_structural_source,*lag(),s)
    def test_lag_event_rejected(self):self.assertRaises(ValueError,temporal_structural_source,*lag(),persistent(),mode='stationary',events=[flip_event(1)])
    def test_event_mode_rejected(self):self.assertRaises(ValueError,temporal_structural_prefix,*lag(),3,events=[flip_event(1)])
    def test_word_cap(self):self.assertRaises(ValueError,temporal_structural_prefix,*lag(),16)
    def test_tamper_primal(self):
        j=copy.deepcopy(self.jobs['temporal/lag-stationary-prefix']);j['checks']['maximum']['x'][0]=2;self.assertRaises(ValueError,verify_job,j)
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['temporal/lag-average-marginal']);j['summary']['maximum']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_thresholds(self):
        j=copy.deepcopy(self.jobs['temporal/lag-cvar']);j['minimum_checks'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['temporal/triangle-profile']);j['checks'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_tamper_endogenous(self):
        j=copy.deepcopy(self.jobs['temporal/endogenous-lockin']);j['inner']['model']['worlds'][0]['losses'][0]=Q(1,3);self.assertRaises(ValueError,verify_job,j)
    def test_signed_discounted(self):
        M,W,I=lag();W[0]['losses']=[0,0];W[1]['losses']=[1]*4;j=temporal_structural_discounted(M,W,I,3,objective='difference');self.assertEqual(j['summary']['minimum'],[-1,-1]);self.assertEqual(j['summary']['maximum'],[-1,-1])
    def test_initial_independence(self):
        M=binary(1);W=reset(2);W[1]['contexts']=[0,0];I=['1/2',0,0,'1/2'];j=temporal_structural_prefix(M,W,I,3);self.assertEqual(j['summary']['maximum'],[0,0])
    def test_audit_coherent(self):self.assertEqual(temporal_structural_audit(*lag(),2,[flip_event('1/3')])['summary']['status'],'coherent')
    def test_periodic_witness(self):
        r=self.r['lag-average-stationary']['periodic'];self.assertEqual(sum(p for w,p in r['maximum_witness']),1)
    def test_cvar_expectation(self):
        j=temporal_structural_cvar(*lag(),4,alpha=1,criterion='average_stage');self.assertEqual(j['summary']['minimum'],[Q(1,8)]*2);self.assertEqual(j['summary']['maximum'],[Q(5,8)]*2)
if __name__=='__main__':unittest.main()
