import unittest
from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
from random import Random
from mobs.pomdp import fit_pomdp,pomdp_model_analysis,pomdp_order_scan,as_active_model,_em,pomdp_recovery
from mobs.pomdp_contract import (model,prepare,root,tighten,point,split,interval_forward,interval_likelihood,likelihood,reference_prefix,confidence,equivalence,predictive_rank,functional,_product_cap,validate_candidate,uniform,forward,center_box,witness_values)
from mobs.pomdp_benchmark import A,O,blind,visible,delayed,coin,jobs
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads

class TestPOMDP(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs();cls.r={k:verify_job(json_loads(canonical(j))) for k,j in cls.jobs.items()}
    def test_bernoulli(self):self.assertEqual(self.r['pomdp/bernoulli']['bounds'],[Q(27,256)]*2)
    def test_bernoulli_posterior(self):self.assertEqual(self.r['pomdp/bernoulli']['posterior_bounds'],[[1,1]])
    def test_empty(self):self.assertEqual(self.r['pomdp/empty-log']['bounds'],[1,1])
    def test_unknown_order(self):self.assertEqual(self.r['pomdp/unknown-order']['possible_orders'],[2])
    def test_unknown_order_exclusion(self):self.assertEqual(self.r['pomdp/unknown-order']['excluded_orders'],[1])
    def test_deterministic_actions(self):self.assertEqual(self.r['pomdp/deterministic-actions']['bounds'],[1,1])
    def test_hidden_seed(self):self.assertEqual(self.r['pomdp/alternating-hidden']['bounds'],[1,1])
    def test_hidden_no_seed(self):self.assertEqual(self.r['pomdp/hidden-no-seed']['bounds'],[1,1])
    def test_mixed_bound(self):
        L,U=self.r['pomdp/mixed-hidden']['bounds'];self.assertLessEqual(L,U);self.assertEqual(U,Q(1,27));self.assertGreater(L,Q(36,1000))
    def test_equivalence(self):self.assertTrue(equivalence(blind(),blind(True))['equivalent'])
    def test_different_order_equivalence(self):self.assertTrue(equivalence(blind(),coin(1))['equivalent'])
    def test_obstruction(self):self.assertEqual(self.r['pomdp/blind-obstruction']['cardinal_lower'],[0,Q(1,2),Q(1,2)])
    def test_delay(self):
        r=equivalence(delayed(3),delayed(4));self.assertFalse(r['equivalent']);self.assertEqual(len(r['witness']),3);self.assertNotEqual(*r['probabilities']);self.assertLessEqual(len(r['witness']),r['length_bound'])
    def test_rank_blind(self):self.assertEqual(predictive_rank(blind(True))['predictive_rank'],1)
    def test_rank_visible(self):self.assertEqual(predictive_rank(visible(True))['predictive_rank'],2)
    def test_rank_delayed(self):self.assertEqual(predictive_rank(delayed(4))['predictive_rank'],4)
    def test_rank_bounds(self):
        for m in (blind(),visible(True),delayed(3)):
            r=predictive_rank(m);self.assertLessEqual(r['predictive_rank'],min(r['reachable_rank'],r['observable_rank'],r['states']))
    def test_labels(self):
        m=deepcopy(visible(True));m['initial']=m['initial'][::-1];m['rows']=[[r[1],r[0],r[3],r[2]] for r in m['rows'][::-1]];self.assertTrue(equivalence(visible(True),m)['equivalent'])
    def test_kernel_reject(self):
        m=blind();m['rows'][0][0]=2
        with self.assertRaises(ValueError):model(m)
    def test_invalid_target(self):
        with self.assertRaises(ValueError):functional(blind(),dict(kind='entry',action='a',state=-1,observation='0',next_state=0))
    def test_invalid_trace(self):
        with self.assertRaises(ValueError):fit_pomdp(1,A,O,[[['b','0']]])
    def test_waterfill(self):self.assertEqual(_product_cap([3,1],[Q(0)]*2,[Q(1)]*2),Q(27,256))
    def test_waterfill_clipped(self):self.assertEqual(_product_cap([3,1],[Q(0)]*2,[Q(1,2),Q(1)]),Q(1,16))
    def test_waterfill_unused(self):self.assertEqual(_product_cap([2,1],[Q(0)]*2,[Q(1,4),Q(1,4)]),Q(1,64))
    def test_waterfill_lower(self):self.assertEqual(_product_cap([3,1],[Q(0),Q(1,2)],[Q(1)]*2),Q(1,16))
    def test_interval_points(self):
        rng=Random(99);s=prepare(2,A,O,[[['a','0'],['a','1']],[['a','1'],['a','1']]],splits=0);b=tighten(root(s))
        for _ in range(40):
            v,r,j=max((u-l,r,j) for r,(a,z) in enumerate(b) for j,(l,u) in enumerate(zip(a,z)));b=split(b,r,j)[rng.randrange(2)];m=point(s,b);L,p,_=likelihood(m,s['episodes']);(lo,hi),prefix=interval_likelihood(s,b);self.assertLessEqual(lo,L);self.assertLessEqual(L,hi)
            for x,(l,u) in zip(p,prefix):self.assertLessEqual(l,x);self.assertLessEqual(x,u)
            for ep in s['episodes']:
                w=forward(m,ep);(a,z),(l,u)=interval_forward(s,b,ep);self.assertTrue(all(x<=y<=v for x,y,v in zip(a,w,z)));self.assertLessEqual(l,sum(w));self.assertLessEqual(sum(w),u)
    def test_exact_single_box(self):
        m=model(visible(True));s=prepare(2,A,O,[[['a','1'],['a','0']]],initial=m['initial']);b=[(r,r) for r in [m['initial']]+m['rows']];self.assertEqual(interval_likelihood(s,b)[0],(1,1))
    def test_confidence_coverage_exhaustive(self):
        # Predictable adaptive actions and all 2^7 observation paths.
        m=model(dict(n_states=1,actions=['a','b'],observations=O,initial=[1],rows=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]]));bad=Q(0);total=Q(0);ref=Q(0)
        for z in product(O,repeat=7):
            w=[[('a' if i==0 or z[i-1]=='0' else 'b'),o] for i,o in enumerate(z)];s=prepare(1,m['actions'],O,[w],alpha='1/5',splits=0);L,p,_=likelihood(m,[w]);r=reference_prefix(s);total+=L;ref+=r[-1]
            if any(x<s['alpha']*y for x,y in zip(p,r)):bad+=L
        self.assertEqual(total,1);self.assertEqual(ref,1);self.assertLessEqual(bad,Q(1,5))
    def test_posterior_predictive_enclosure(self):
        m=model(coin(Q(3,4)));j=self.jobs['pomdp/bernoulli'];s=j['spec'];L,p,_=likelihood(m,s['episodes']);self.assertTrue(all(x>=s['alpha']*y for x,y in zip(p,reference_prefix(s))));a,b=self.r['pomdp/bernoulli']['predictive_bounds'][0];self.assertLessEqual(a,Q(3,4));self.assertGreaterEqual(b,Q(3,4))
    def test_tamper_summary(self):
        j=deepcopy(self.jobs['pomdp/bernoulli']);j['summary']['bounds'][1]=0
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_split(self):
        j=deepcopy(self.jobs['pomdp/bernoulli']);j['splits'][0][0]=999999
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_equivalence(self):
        j=deepcopy(self.jobs['pomdp/blind-obstruction']);j['summary']['pairs'][0]['equivalent']=False
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_order(self):
        j=deepcopy(self.jobs['pomdp/unknown-order']);j['summary']['possible_orders']=[1]
        with self.assertRaises(ValueError):verify_job(j)
    def test_convert(self):
        m=visible(True);a=as_active_model(m);self.assertEqual(a['a']['outcomes']['1'][0],[0,1])
    def test_em_candidate(self):
        s=prepare(2,A,O,[[['a','0'],['a','1']]],splits=0);m=uniform(2,A,O);x=_em(s,m,5);validate_candidate(s,x);self.assertGreaterEqual(likelihood(x,s['episodes'])[0],likelihood(m,s['episodes'])[0])
    def test_json(self):
        for j in self.jobs.values():self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json_loads(canonical(j)))))
    def test_zero_split(self):
        r=verify_job(fit_pomdp(2,A,O,[[['a','0'],['a','1']]],splits=0,restarts=0));self.assertEqual(r['leaves'],1);self.assertLessEqual(*r['bounds'])
    def test_unknown_initial(self):
        j=self.jobs['pomdp/empty-log'];self.assertIsNone(j['spec']['initial']);self.assertEqual(self.r['pomdp/empty-log']['row_bounds'][0],[[0,1],[0,1]])

    def test_mixed_exact(self):self.assertEqual(self.r['pomdp/mixed-exact']['bounds'],[Q(1,27)]*2)
    def test_simplex_center(self):
        r,a=center_box([[0,1]]*3,True);self.assertEqual(r,Q(2,3));self.assertEqual(a,[Q(1,3)]*3)
    def test_box_center(self):self.assertEqual(center_box([[Q(1,4),Q(3,4)],[0,1]]),(Q(1,2),[Q(1,2)]*2))
    def test_recovery_empty(self):
        r=self.r['pomdp/recovery-no-data'];self.assertTrue(r['nonempty_witnessed']);self.assertEqual(r['recovery']['posterior_bounds']['bounds'],[Q(1,2)]*2);self.assertEqual(r['recovery']['predictive_bounds']['bounds'],[Q(1,2)]*2)
    def test_recovery_bernoulli(self):
        r=self.r['pomdp/recovery-bernoulli']['recovery'];self.assertEqual(r['posterior_bounds']['bounds'],[0,0]);self.assertLessEqual(*r['predictive_bounds']['bounds'])
    def test_recovery_hidden(self):
        r=self.r['pomdp/recovery-hidden']['recovery'];a=r['posterior_bounds']['estimate'];self.assertEqual(sum(a),1);self.assertLessEqual(*r['posterior_bounds']['bounds'])
    def test_recovery_tamper(self):
        j=deepcopy(self.jobs['pomdp/recovery-no-data']);j['summary']['recovery']['posterior_bounds']['bounds'][1]=0
        with self.assertRaises(ValueError):verify_job(j)
    def test_recovery_reject(self):
        with self.assertRaises(ValueError):pomdp_recovery(self.jobs['pomdp/bernoulli'],[coin(0)])

if __name__=='__main__':unittest.main()
