import unittest
from copy import deepcopy
from fractions import Fraction as Q
from mobs.selection_controlled_acquisition import controlled_acquisition,verify_controlled_acquisition,_construct
from mobs.selection_controlled_controls import setup_case

class ControlledAcquisitionTests(unittest.TestCase):
    def check(self,p,value):
        z=controlled_acquisition(**p); self.assertEqual(z['certificate']['lower'],value); self.assertEqual(z['certificate']['upper'],value); self.assertTrue(z['certificate']['exact']); self.assertEqual(verify_controlled_acquisition(result=z,**p),z); return z
    def test_prepare(self):
        z=self.check(setup_case(),0); self.assertEqual(z['support'][0]['tree']['query'],0)
    def test_one_query(self):self.check(setup_case(horizon=1),50)
    def test_budget(self):self.check(setup_case(budget=1),50)
    def test_cost(self):self.check(setup_case(eta=1),2)
    def test_repeat(self):self.check(setup_case('repeat',eta=1),2)
    def test_destroy(self):
        z=self.check(setup_case('destroy',eta=1),1); self.assertEqual(z['support'][0]['tree']['query'],1)
    def test_robust(self):self.check(setup_case(uncertain=True),50)
    def test_horizon_zero(self):self.check(setup_case(horizon=0),50)
    def test_budget_zero(self):self.check(setup_case(budget=0),50)
    def test_missing_row(self):
        p=setup_case(); p['models'][0][0]['transitions'].pop(0)
        with self.assertRaisesRegex(ValueError,'missing reachable'):controlled_acquisition(**p)
    def test_bad_probability(self):
        p=setup_case(); p['models'][0][0]['transitions'][0]['probabilities']=[0]
        with self.assertRaises(ValueError):controlled_acquisition(**p)
    def test_duplicate_row(self):
        p=setup_case(); t=p['models'][0][0]['transitions'];t.append(deepcopy(t[0]))
        with self.assertRaises(ValueError):controlled_acquisition(**p)
    def test_tamper_tree(self):
        p=setup_case(); z=controlled_acquisition(**p);z['support'][0]['tree']={'action':0}
        with self.assertRaises(ValueError):verify_controlled_acquisition(result=z,**p)
    def test_tamper_prior(self):
        p=setup_case();z=controlled_acquisition(**p);z['certificate']['prior']=[1,1]
        with self.assertRaises(ValueError):verify_controlled_acquisition(result=z,**p)
    def test_caps(self):
        for arg in ['max_work','max_states','max_trees']:
            with self.subTest(arg=arg),self.assertRaises(ValueError):controlled_acquisition(**setup_case(),**{arg:1})
    def test_zero_cost_finite(self):
        p=setup_case();p.update(costs=[0,0],budget=0);self.check(p,0)
    def test_fractional_noise(self):
        p=setup_case(horizon=1);p['models'][0][0]['transitions'][1]['probabilities']=['3/4','1/4'];p['models'][1][0]['transitions'][1]['probabilities']=['1/4','3/4'];self.check(p,25)
    def test_raw_loss(self):
        p=setup_case(horizon=0);p['models'][0][0]['losses']=[3,103];p['models'][1][0]['losses']=[103,3];p['regret']=False;self.check(p,53)
    def test_reachable_only(self):
        p=setup_case('destroy'); self.check(p,0)
