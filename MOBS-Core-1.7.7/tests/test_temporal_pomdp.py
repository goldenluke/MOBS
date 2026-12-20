import unittest,json,itertools,random,copy
from fractions import Fraction as Q
from mobs.temporal_pomdp import (fit_temporal_pomdp,temporal_pomdp_switch_scan,temporal_pomdp_order_scan,temporal_pomdp_equivalence,temporal_pomdp_recovery,temporal_bernoulli_rate)
from mobs.temporal_pomdp_contract import (prepare,validate,root,tighten,split,constrain,point,drift,drift_lower,drift_upper,likelihood,forward,interval_forward,interval_likelihood,reference_prefix,equivalence,smoothing_box)
from mobs.temporal_pomdp_benchmark import binary_data,blind_models
from mobs.verify import verify_job
from mobs.protocol import canonical

A=['a'];O=['0','1']
class TemporalPOMDPTests(unittest.TestCase):
    def fit(self,**kw):return fit_temporal_pomdp(**(dict(n_states=1,actions=A,observations=O,horizon=2,episodes=binary_data(),splits=0)|kw))
    def test_unrestricted(self):self.assertEqual(verify_job(self.fit())['bounds'],[1,1])
    def test_stationary(self):self.assertEqual(verify_job(self.fit(blocks=[0,0]))['bounds'],[Q(1,65536)]*2)
    def test_zero_drift(self):
        r=verify_job(self.fit(variation=0,splits=8));self.assertEqual(r['bounds'],[Q(1,65536)]*2);self.assertTrue(r['confidence_empty_certified']);self.assertEqual(r['effective_dimension'],1);self.assertEqual(verify_job(self.fit(variation=0,episodes=[]))['variation_bounds'],[0,0])
    def test_drift(self):
        j=self.fit(episodes=binary_data(1),variation='1/2',splits=128);r=verify_job(j);self.assertEqual(r['bounds'][0],Q(9,16));self.assertGreaterEqual(r['bounds'][1],Q(9,16));self.assertLess(r['bounds'][1],Q(3,5));self.assertEqual(r['candidate_variation'],Q(1,2))
    def test_drift_pruning(self):
        s=prepare(1,A,O,2,[],variation='1/4');b=tighten(root(s));b[1]=([Q(3,4),0],[1,Q(1,4)]);b[2]=([0,Q(3,4)],[Q(1,4),1]);self.assertEqual(drift_lower(s,b),Q(1,2));self.assertIsNone(constrain(s,b))
    def test_zero_drift_intersection(self):
        s=prepare(1,A,O,2,[],variation=0);b=tighten(root(s));b[1]=([Q(3,4),0],[1,Q(1,4)]);c=constrain(s,b);self.assertEqual(c[1],c[2]);self.assertEqual(drift_upper(s,c),0)
    def test_drift_reject_candidate(self):
        with self.assertRaises(ValueError):self.fit(variation=0,candidates=[dict(initial=[1],rows=[[1,0],[0,1]])])
    def test_offsets(self):self.assertEqual(verify_job(self.fit(episodes=[[['a','0']],[['a','1']]],starts=[0,1]))['bounds'],[1,1])
    def test_future_clock(self):
        with self.assertRaises(ValueError):self.fit(queries=[[['a','1']]])
    def test_offset_outside(self):
        with self.assertRaises(ValueError):self.fit(starts=[1]*8)
    def test_shared_blocks(self):
        j=self.fit(horizon=3,blocks=[7,9,7]);self.assertEqual(j['spec']['blocks'],[0,1,0]);self.assertEqual(verify_job(j)['parameter_dimension'],2)
    def test_switch_scan(self):
        j=temporal_pomdp_switch_scan(1,A,O,2,binary_data(),1,splits=0);self.assertEqual(verify_job(j)['not_excluded_partitions'],[[0,1]])
    def test_switch_coverage(self):
        j=temporal_pomdp_switch_scan(1,A,O,2,binary_data(),1,splits=0);j['fits'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_order_scan(self):
        j=temporal_pomdp_order_scan([1,2],A,O,2,binary_data(),blocks=[0,0],splits=0);self.assertEqual(verify_job(j)['not_excluded_orders'],[2]);self.assertEqual(verify_job(j)['bounds'],[1,1])
    def test_order_alignment(self):
        j=temporal_pomdp_order_scan([1,2],A,O,2,binary_data(),blocks=[0,0],splits=0);j['fits'][1]=self.fit(n_states=2)
        with self.assertRaises(ValueError):verify_job(j)
    def test_blind_equivalence(self):
        r=verify_job(temporal_pomdp_equivalence(2,A,['o'],2,blind_models()));self.assertTrue(r['equivalent']);self.assertEqual(r['variation_values'],[0,1]);self.assertEqual(r['variation_minimax_radius'],Q(1,2))
    def test_late_distinction(self):
        r=verify_job(temporal_pomdp_equivalence(1,A,O,8,[dict(initial=[1],rows=[[1,0]]*8),dict(initial=[1],rows=[[1,0]]*7+[[0,1]])]));self.assertFalse(r['equivalent']);self.assertEqual(len(r['word']),8);self.assertNotEqual(*r['probabilities'])
    def test_time_relabel(self):
        # At t=1 relabel state 0 and 1, transform incoming/outgoing transitions accordingly.
        m=dict(initial=[1,0],rows=[[1,0,0,0],[0,0,0,1],[1,0,0,0],[0,0,0,1]])
        q=dict(initial=[1,0],rows=[[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,0,0,0]])
        self.assertTrue(verify_job(temporal_pomdp_equivalence(2,A,O,2,[m,q]))['equivalent'])
    def test_recovery_future(self):
        j=self.fit(episodes=[[['a','0']]],queries=[[['a','1']]]);w=[dict(initial=[1],rows=[[1,0],[i,1-i]]) for i in (0,1)]
        r=verify_job(temporal_pomdp_recovery(j,w))['recovery'];self.assertEqual(r['predictive_bounds']['bounds'],[Q(1,2)]*2)
    def test_recovery_hidden(self):
        f=fit_temporal_pomdp(2,A,['o'],2,[],splits=0);w=[dict(initial=[i,1-i],rows=m['rows']) for i in (0,1) for m in blind_models()]
        r=verify_job(temporal_pomdp_recovery(f,w))['recovery'];self.assertEqual(r['posterior_bounds']['bounds'],[Q(1,2)]*2);self.assertEqual(r['variation_bounds']['bounds'],[Q(1,2)]*2)
    def test_recovery_reject_witness(self):
        f=self.fit()
        with self.assertRaises(ValueError):temporal_pomdp_recovery(f,[dict(initial=[1],rows=[[0,1],[1,0]])])
    def test_no_data(self):self.assertEqual(verify_job(self.fit(n_states=2,episodes=[]))['bounds'],[1,1])
    def test_smoothing_known(self):
        s=prepare(2,A,O,2,[[['a','0'],['a','1']]],initial=[1,0]);m=dict(initial=[Q(1),Q(0)],rows=[[Q(0),Q(1),Q(0),Q(0)],[Q(1),Q(0),Q(0),Q(0)],[Q(1),Q(0),Q(0),Q(0)],[Q(0),Q(0),Q(1),Q(0)]])
        b=[(r,r) for r in [m['initial']]+m['rows']];self.assertEqual(smoothing_box(s,b,s['episodes'][0],0,Q(1),Q(1)),[[(1,1),(0,0)],[(0,0),(1,1)],[(1,1),(0,0)]])
    def test_bernoulli_one(self):self.assertEqual(verify_job(temporal_bernoulli_rate([1]*1000))['bounds'],[Q(1,16)]*2)
    def test_bernoulli_none(self):self.assertEqual(verify_job(temporal_bernoulli_rate([0,0]))['bounds'],[Q(1,4)]*2)
    def test_bernoulli_square(self):self.assertEqual(verify_job(temporal_bernoulli_rate([4]))['bounds'],[Q(1,36)]*2)
    def test_bernoulli_irrational(self):
        l,u=verify_job(temporal_bernoulli_rate([2]))['bounds'];self.assertTrue(l<u);self.assertTrue((3-4*l)**2>=8>=(3-4*u)**2);self.assertLess(u-l,Q(1,10**12))
    def test_roundtrip(self):
        j=self.fit(splits=4);self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json.loads(canonical(j)))))
    def test_tampered_summary(self):
        j=self.fit();j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_split(self):
        j=self.fit(splits=4);j['splits'][0][0]=99
        with self.assertRaises(ValueError):verify_job(j)
    def test_random_boxes(self):
        rng=random.Random(123);s=prepare(2,['a','b'],O,3,[[['a','0'],['b','1']],[['b','1'],['a','0']]],starts=[0,1]);b=tighten(root(s))
        for j in range(30):
            r=rng.randrange(1,len(b));i=rng.randrange(4)
            if b[r][0][i]<b[r][1][i]:b=rng.choice([v for v in split(b,r,i) if v is not None])
            m=point(s,b);D,p,_=likelihood(s,m);U,pp=interval_likelihood(s,b);self.assertLessEqual(D,U)
            self.assertTrue(all(l<=x<=u for x,(l,u) in zip(p,pp)));self.assertLessEqual(drift_lower(s,b),drift(s,m['rows']));self.assertLessEqual(drift(s,m['rows']),drift_upper(s,b))
    def test_confidence_adaptive_enumeration(self):
        # One path, action chosen from previous observation; exact probability of ever excluding true model.
        h=5;alpha=Q(1,4);acts=['a','b'];p=[[Q(1,4),Q(3,4)] if t%2 else [Q(3,4),Q(1,4)] for t in range(h*2)];mass=Q(0);total=Q(0)
        for bits in itertools.product(O,repeat=h):
            E=[[acts[0] if i==0 else acts[int(bits[i-1])],o] for i,o in enumerate(bits)];s=prepare(1,acts,O,h,[E],alpha=alpha,splits=0);m=dict(initial=[Q(1)],rows=p);D,L,_=likelihood(s,m);total+=D
            if any(v<alpha*q for v,q in zip(L,reference_prefix(s))):mass+=D
        self.assertEqual(total,1);self.assertLessEqual(mass,alpha)
    def test_equivalence_exhaustive(self):
        rng=random.Random(123);s=prepare(2,A,O,3,[])
        for i in range(12):
            def model():return dict(initial=[Q(1,2)]*2,rows=[[Q(int(j==k)) for j in range(4)] for k in [rng.randrange(4) for _ in range(6)]])
            m1=model();m2=m1 if i%3==0 else model();r=equivalence(s,m1,m2)
            equal=all(sum(forward(s,m1,[["a",o] for o in w],0))==sum(forward(s,m2,[["a",o] for o in w],0)) for t in range(1,4) for w in itertools.product(O,repeat=t));self.assertEqual(r['equivalent'],equal)

if __name__=='__main__':unittest.main()
