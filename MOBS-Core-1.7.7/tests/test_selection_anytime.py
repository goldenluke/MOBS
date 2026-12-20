import unittest
from copy import deepcopy
from fractions import Fraction as Q
from mobs.selection_anytime import confidence_radius,anytime_profile,verify_anytime_profile
from mobs.selection_obstruction import selection_job,verify_selection_job
from mobs.selection_anytime_controls import case,loss,kernel

class AnytimeTests(unittest.TestCase):
    def run_case(self,p):
        z=anytime_profile(**p);self.assertEqual(z,verify_anytime_profile(result=z,**p));return z
    def test_alpha_spending(self):
        for n in (1,2,5,100,10000,10**8):
            r,h=confidence_radius(n,12,'1/20');self.assertLessEqual(Q(24,2**h),Q(1,20*n*(n+1)))
            self.assertTrue(r==1 or 2*n*r*r>=h)
    def test_zero_count(self):self.assertEqual(confidence_radius(0,2),(Q(1),None))
    def test_pair_stop(self):
        z=self.run_case(case());self.assertEqual(z['status'],'above_threshold');self.assertGreater(z['unused_batches'],0)
        self.assertGreater(z['looks'][-1]['target_interval'][0],Q(1,10))
    def test_collective(self):
        z=self.run_case(case('collective'));self.assertEqual(z['status'],'above_threshold');self.assertGreater(z['looks'][-1]['collective_excess'][0],Q(1,10));self.assertEqual(z['looks'][-1]['critical_order_lower'],3)
    def test_small_risk(self):self.assertEqual(self.run_case(case('zero'))['status'],'at_or_below_threshold')
    def test_unknown_kernel(self):
        z=self.run_case(case(unknown=True));self.assertEqual(z['status'],'above_threshold');self.assertTrue(all(r['target_interval'][0]<=Q(1,4)<=r['target_interval'][1] for r in z['looks']))
    def test_known_kernel(self):
        z=self.run_case(case());self.assertTrue(all(r['target_interval'][0]<=Q(1,2)<=r['target_interval'][1] for r in z['looks']))
    def test_empty(self):
        p=case();p.update(events=[],looks=[0]);z=self.run_case(p);self.assertEqual(z['status'],'sampling_exhausted_inconclusive');self.assertEqual(z['looks'][0]['target_interval'],[0,1])
    def test_insufficient(self):
        p=case();p.update(events=p['events'][:4],looks=[0,4]);self.assertEqual(self.run_case(p)['status'],'sampling_exhausted_inconclusive')
    def test_precision(self):
        p=case();p.update(threshold=None,precision='1/10');self.assertEqual(self.run_case(p)['status'],'precision_reached')
    def test_nested_intervals(self):
        z=self.run_case(case());rows=z['looks'];self.assertTrue(all(x['target_interval'][0]<=y['target_interval'][0]<=y['target_interval'][1]<=x['target_interval'][1] for x,y in zip(rows,rows[1:])))
    def test_unequal_counts(self):
        p=case();p.update(events=[loss(0,0,0,0,100),loss(1,0,0,1,500)],looks=[0,1,2]);z=self.run_case(p);self.assertEqual(z['looks'][-1]['loss_counts'],[[[100,0]],[[500,0]]])
    def test_inconsistent(self):
        p=case();p.update(events=[loss(0,0,0,0,10000),loss(0,0,0,1,100000)],looks=[0,1,2],threshold=None);self.assertEqual(self.run_case(p)['status'],'inconsistent_confidence_set')
    def test_invalid_event(self):
        for e in (loss(0,0,0,2,2),loss(0,0,0,0,0),loss(3,0,0,0,1),kernel(0,[[0,1]])):
            p=case();p.update(events=[e],looks=[1]);self.assertRaises(ValueError,anytime_profile,**p)
    def test_bad_looks(self):
        p=case();p['looks']=[0,1];self.assertRaises(ValueError,anytime_profile,**p)
    def test_tamper(self):
        p=case();z=anytime_profile(**p)
        for key,value in [('stop_draws',0),('status','at_or_below_threshold')]:
            b=deepcopy(z);b[key]=value;self.assertRaises(ValueError,verify_anytime_profile,result=b,**p)
        b=deepcopy(z);b['looks'][0]['lower_game']['records'][0]['prior']=[0];self.assertRaises(ValueError,verify_anytime_profile,result=b,**p)
    def test_tamper_data(self):
        p=case();z=anytime_profile(**p);p['events'][0]['runs'][0][1]=11;self.assertRaises(ValueError,verify_anytime_profile,result=z,**p)
    def test_job(self):
        p=case();o=selection_job('selection_obstruction_anytime',**p);r=verify_selection_job(o);self.assertGreater(r['certificates'],0);self.assertEqual(r['certificates'],r['exact'])
    def test_one_action(self):
        p=dict(n=2,m=1,q=1,events=[],looks=[0],bound=1,K=[[1],[1]],threshold=0);z=self.run_case(p);self.assertEqual(z['status'],'at_or_below_threshold')
    def test_raw(self):
        p=case();p.update(regret=False,threshold=None,events=[],looks=[0]);z=self.run_case(p);self.assertEqual(z['looks'][0]['profile'][0]['upper'],1)
