import unittest,copy
from fractions import Fraction as Q
from mobs.selection_sequential import *
from mobs.selection_obstruction import selection_job,verify_selection_job
from mobs.acquisition_cad import acquisition_cad_eliminate,verify_acquisition_cad
from mobs.exact_real_contract import var,atom

class Sequential(unittest.TestCase):
    def pair(self,**kw):
        return dict(outcomes=[[0],[1]],K=['3/4 1/4'.split(),'1/4 3/4'.split()],costs=[0],losses=[[0,1],[1,0]],budget=0,**kw)
    def test_noise(self):
        p=self.pair();r=noisy_acquisition(**p);self.assertEqual(r['certificate']['lower'],Q(1,4));self.assertTrue(r['certificate']['exact']);self.assertEqual(r,verify_noisy_acquisition(result=r,**p))
    def test_zero_budget(self):
        p=self.pair();p['costs']=[1];self.assertEqual(noisy_acquisition(**p)['certificate']['upper'],Q(1,2))
    def test_cost(self):
        p=self.pair();p.update(costs=['1/8'],budget=1);self.assertEqual(noisy_acquisition(**p)['certificate']['upper'],Q(3,8))
    def test_perfect(self):
        p=self.pair();p['K']=[[1,0],[0,1]];self.assertEqual(noisy_acquisition(**p)['certificate']['upper'],0)
    def test_correlated_repeat(self):
        p=self.pair();p.update(outcomes=[[0,0],[1,1]],costs=[0,0]);self.assertEqual(noisy_acquisition(**p)['certificate']['upper'],Q(1,4))
    def test_bad_kernel(self):
        p=self.pair();p['K']=[[1,1],[0,1]]
        with self.assertRaises(ValueError):noisy_acquisition(**p)
    def test_tamper(self):
        p=self.pair();r=noisy_acquisition(**p);r['support'][0]['probability']=0
        with self.assertRaises(ValueError):verify_noisy_acquisition(result=r,**p)
    def test_cap(self):
        with self.assertRaises(ValueError):noisy_acquisition(**self.pair(max_trees=1))
    def population(self,n):
        return dict(counts=[[3*n,n],[n,3*n]],samples=[[[[int(i!=a)]*n for a in range(2)] for x in range(2)] for i in range(2)],bound=1)
    def test_joint(self):
        p=self.population(1000);r=unknown_kernel_profile(**p);self.assertGreater(r['profile'][-1]['lower'],0);self.assertLessEqual(r['profile'][-1]['lower'],Q(1,4));self.assertGreaterEqual(r['profile'][-1]['upper'],Q(1,4));self.assertEqual(r,verify_unknown_kernel_profile(result=r,**p))
    def test_small(self):
        self.assertEqual(unknown_kernel_profile(**self.population(1))['profile'][-1]['lower'],0)
    def test_joint_tamper(self):
        p=self.population(10);r=unknown_kernel_profile(**p);r['kernel_lower'][0][0]=1
        with self.assertRaises(ValueError):verify_unknown_kernel_profile(result=r,**p)
    def test_job(self):
        self.assertEqual(verify_selection_job(selection_job('selection_obstruction_noisy',**self.pair()))['exact'],1)
    def model(self):
        return selection_job('selection_obstruction_noisy',outcomes=[[0],[1]],K=[[1,0],[0,1]],costs=[0],losses=[[0,1,1,1],[1,0,1,1]],budget=0)
    def test_cad(self):
        j=acquisition_cad_eliminate(1,atom(var(1,0),'eq'),self.model(),['has_equality']);self.assertEqual(j['decision']['routes'][0],'partial');self.assertTrue(verify_acquisition_cad(j)['truth'])
    def test_cad_tamper(self):
        j=acquisition_cad_eliminate(1,atom(var(1,0),'eq'),self.model(),['has_equality']);j['decision']['cost']=1
        with self.assertRaises(ValueError):verify_acquisition_cad(j)
    def test_fallback(self):
        j=acquisition_cad_eliminate(2,atom(var(2,0),'eq'),self.model(),['dimension']);self.assertTrue(j['decision']['fallback']);self.assertTrue(verify_acquisition_cad(j)['truth'])

    def test_probe_acquisition(self):
        from mobs.acquisition_cad import acquisition_cad_after_probe,verify_acquisition_cad_probe
        j=acquisition_cad_after_probe(2,atom(var(2,0),'ge'),self.model(),['has_equality'])
        self.assertIsNotNone(j['tail']);self.assertTrue(verify_acquisition_cad_probe(j)['truth'])
    def test_probe_conclusion(self):
        from mobs.acquisition_cad import acquisition_cad_after_probe,verify_acquisition_cad_probe
        j=acquisition_cad_after_probe(1,atom(var(1,0),'eq'),self.model(),['has_equality'],probe_route='integral')
        self.assertIsNone(j['tail']);self.assertTrue(verify_acquisition_cad_probe(j)['truth'])
    def test_probe_tamper(self):
        from mobs.acquisition_cad import acquisition_cad_after_probe,verify_acquisition_cad_probe
        j=acquisition_cad_after_probe(2,atom(var(2,0),'ge'),self.model(),['has_equality']);j['tail']=None
        with self.assertRaises(ValueError):verify_acquisition_cad_probe(j)
