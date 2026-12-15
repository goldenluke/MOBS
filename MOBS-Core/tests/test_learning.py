import unittest,copy
from fractions import Fraction as Q
from mobs.learning import learn_kernel,learn_catalog
from mobs.learning_contract import radius,count_events,count_model,distinguish
from mobs.learning_benchmark import perfect,coin,noisy
from mobs.robust_infinite_benchmark import calibrated
from mobs.infinite_benchmark import blind,memory
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads

class Learning(unittest.TestCase):
    def test_radius_outward(self):
        for N in (1,100,1000,10000):
            for anytime in (False,True):
                r=radius(N,4,2,Q(1,20),anytime);v=Q(2)*(N*(N+1) if anytime else 1)*20;b=0
                while 2**b<v:b+=1
                self.assertTrue(r==1 or 2*N*r*r>=4+b)
                if r<1:self.assertLess(2*N*(r-Q(1,10**9))**2,4+b)
    def test_radius_no_data(self):self.assertEqual(radius(0,4,2,Q(1,20),True),1)
    def test_single_category(self):self.assertEqual(radius(0,1,1,Q(1,20),True),0)
    def test_fixed_vs_anytime(self):self.assertLess(radius(1000,4,2,Q(1,20),False),radius(1000,4,2,Q(1,20),True))
    def test_counts(self):
        _,_,_,A,r,rows=count_model(perfect(100,True),[0,1],Q(1,20),True)
        self.assertEqual(A['a']['outcomes']['0'][0],[1,0]);self.assertEqual(A['a']['outcomes']['0'][1],[Q(1,4)]*2);self.assertEqual(r[1],1)
    def test_events(self):
        C=count_events({'a':dict(cost=1,observations=['0','1'])},2,[['a',0,'0',0],['a',0,'0',0],['a',1,'1',1]])
        self.assertEqual(C['a']['outcomes']['0'][0],[2,0]);self.assertEqual(C['a']['outcomes']['1'][1],[0,1])
    def test_bad_event(self):
        with self.assertRaises(ValueError):count_events({'a':dict(cost=0,observations=['0'])},2,[['a',2,'0',0]])
    def test_invalid_counts(self):
        C=perfect(1);C['a']['outcomes']['0'][0][0]=-1
        with self.assertRaises(ValueError):learn_kernel(C,[0,1])
    def test_invalid_alpha(self):
        with self.assertRaises(ValueError):learn_kernel(perfect(1),[0,1],alpha=0)
    def test_action_envelope(self):
        C=perfect(10000);C['b']=perfect(0)['a'];r=verify_job(learn_kernel(C,[0,1]));self.assertEqual(r['state_radii'],[1,1])
    def test_finite(self):
        r=verify_job(learn_kernel(perfect(1000),[0,1],plan=dict(mode='finite')));self.assertEqual(r['planning']['bounds'],[r['state_radii'][0]]*2)
    def test_finite_no_data(self):self.assertEqual(verify_job(learn_kernel(perfect(0),[0,1],plan=dict(mode='finite')))['true_policy_upper'],Q(1,2))
    def test_noisy(self):
        r=verify_job(learn_kernel(noisy(1000),[0,1],plan=dict(mode='finite')));self.assertEqual(r['true_policy_upper'],Q(1,8)+r['state_radii'][0])
    def test_infinite(self):
        r=verify_job(learn_kernel(perfect(10000),[0,1],plan=dict(mode='infinite',horizon=1,controllers=memory())));self.assertEqual(r['true_policy_upper'],Q(1,2)+r['state_radii'][0])
    def test_serialized(self):
        o=learn_kernel(perfect(100),[0,1],plan=dict(mode='finite'));self.assertEqual(canonical(verify_job(json_loads(canonical(o)))),canonical(o['summary']))
    def test_tamper_radius(self):
        o=learn_kernel(perfect(100),[0,1]);o['summary']['state_radii'][0]=0
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_plan(self):
        o=learn_kernel(perfect(100),[0,1],plan=dict(mode='finite'));o['downstream']=learn_kernel(perfect(1000),[0,1],plan=dict(mode='finite'))['downstream']
        with self.assertRaises(ValueError):verify_job(o)
    def test_catalog_calibration(self):
        r=verify_job(learn_catalog([calibrated(0),calibrated(1)],[0,1],training_initial=['1/2','1/2'],episodes=[[['calibrate','0']]],plan=dict(mode='finite',profile=False)));self.assertEqual(r['retained'],[0]);self.assertEqual(r['true_policy_upper'],0)
    def test_catalog_likelihood(self):
        r=verify_job(learn_catalog([coin(Q(3,4)),coin(Q(1,4))],[0,1],training_initial=[1,0],episodes=[[['a','0']]*2,[['a','0']]*3]));self.assertEqual(r['trace'][-1]['likelihood'],[Q(3,4)**5,Q(1,4)**5]);self.assertEqual(r['retained'],[0])
    def test_catalog_equivalence(self):
        A=blind([[Q(1),Q(0)],[Q(0),Q(1)]]);B=blind([[Q(0),Q(1)],[Q(1),Q(0)]])
        r=verify_job(learn_catalog([A,B],[0,1],training_initial=[1,0],episodes=[[['a','*']]*8]));self.assertEqual(r['retained'],[0,1]);self.assertTrue(r['identifiability'][0]['equivalent'])
    def test_catalog_distinguishable(self):
        r=verify_job(learn_catalog([calibrated(0),calibrated(1)],[0,1],training_initial=['1/2','1/2'],episodes=[]));d=r['identifiability'][0];self.assertFalse(d['equivalent']);self.assertNotEqual(*d['probabilities'])
    def test_catalog_delayed_distinguish(self):
        # one step emits the old state, deterministic state movement differs
        from mobs.infinite_benchmark import reveal_before
        A=reveal_before([[1,0],[0,1]]);B=reveal_before([[0,1],[1,0]])
        r=verify_job(learn_catalog([A,B],[0,1],training_initial=[1,0],episodes=[]));self.assertEqual(len(r['identifiability'][0]['word']),2)
    def test_catalog_impossible(self):
        A=blind([[1,0],[0,1]]);B=blind([[0,1],[1,0]])
        for M in (A,B):M['a']['outcomes']['z']=[[0,0],[0,0]]
        r=verify_job(learn_catalog([A,B],[0,1],training_initial=[1,0],episodes=[[['a','z']]],plan=dict(mode='finite')));self.assertEqual(r['status'],'empty');self.assertIsNone(r['planning'])
    def test_catalog_bad_symbol(self):
        with self.assertRaises(ValueError):learn_catalog([coin(Q(1,2))],[0,1],training_initial=[1,0],episodes=[[['a','z']]])
    def test_catalog_tamper(self):
        o=learn_catalog([coin(Q(3,4)),coin(Q(1,4))],[0,1],training_initial=[1,0],episodes=[[['a','0']]*5]);o['summary']['retained']=[1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_catalog_forward_mass(self):
        from mobs.infinite_benchmark import reveal_before
        o=learn_catalog([reveal_before([[1,0],[0,1]]),reveal_before([[0,1],[1,0]])],[0,1],training_initial=['1/2','1/2'],episodes=[[['a','0'],['a','1']]])
        self.assertEqual(o['summary']['trace'][-1]['likelihood'],[0,Q(1,2)])
