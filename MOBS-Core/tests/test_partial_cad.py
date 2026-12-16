import unittest,copy
from unittest.mock import patch
from mobs.partial_cad import *
from mobs.partial_cad_benchmark import cases
from mobs.partial_cad_contract import reorder
from mobs.cad_contract import raw_eliminate
from mobs.cad import cad_eliminate,cad_optimize
from mobs.verify import verify_job
from mobs.exact_real_contract import var,atom,conj,disj,plus,times,const
from mobs.protocol import canonical

class PartialCADTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases=cases();cls.jobs={}
    def get(self,k):
        if k not in self.jobs:
            c=self.cases[k];self.jobs[k]=globals()[c['kind']](**{a:b for a,b in c.items() if a!='kind'})
        return self.jobs[k]
    def test_early_constant(self):
        r=self.get('constant-dead-projection')['summary'];self.assertTrue(r['truth']);self.assertEqual(sum(r['cells_per_level']),0);self.assertEqual(r['projection_polynomials'],0)
    def test_early_contradiction(self):
        r=self.get('early-contradiction')['summary'];self.assertIs(r['truth'],False);self.assertEqual(sum(r['cells_per_level']),3)
    def test_early_exists(self):self.assertTrue(self.get('early-existential')['summary']['truth'])
    def test_early_forall(self):self.assertFalse(self.get('early-universal')['summary']['truth'])
    def test_budget(self):self.assertEqual(self.get('budget')['summary']['status'],'unknown')
    def test_nullification(self):self.assertGreater(self.get('nullification')['summary']['nullifications'],0)
    def test_degree_drop(self):self.assertGreater(self.get('degree-drop')['summary']['degree_drops'],0)
    def test_collective(self):
        r=self.get('collective')['summary'];self.assertEqual(r['value'],{'polynomial':[1,-8,4],'root':1});self.assertLess(sum(r['elimination']['cells_per_level']),2715)
    def test_open(self):self.assertEqual(self.get('open-irrational')['summary']['attainment'],'not_attained')
    def test_infinity(self):self.assertEqual(self.get('infinity-path')['summary']['attainment'],'not_attained')
    def test_unbounded(self):self.assertEqual(self.get('unbounded')['summary']['status'],'unbounded')
    def test_empty(self):self.assertEqual(self.get('empty')['summary']['status'],'infeasible')
    def test_profile(self):self.assertEqual(self.get('profile')['summary']['levels'],['compatible','compatible','incompatible'])
    def test_quantified_optimum(self):self.assertEqual(self.get('quantified-optimum')['summary']['value'],{'rational':1})
    def test_ordering(self):
        x,y,z=[var(3,i) for i in range(3)];f=conj(atom(times(x,x)),atom(y),atom(z));r=raw_eliminate(3,f,[dict(kind='exists',variables=[0,1]),dict(kind='forall',variables=[2])]);self.assertEqual(reorder(r,'sparse_first')[0],[1,0,2])
    def test_replay(self):self.assertEqual(canonical(verify_job(self.get('collective'))),canonical(self.get('collective')['summary']))
    def test_tamper_cell(self):
        j=copy.deepcopy(self.get('square-root-qe'));j['certificate']['cells'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_proof(self):
        j=copy.deepcopy(self.get('early-existential'));j['certificate']['proof'][0]['visited']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_roots(self):
        j=copy.deepcopy(self.get('square-root-qe'));j['certificate']['proof'][0]['roots']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_formula(self):
        j=copy.deepcopy(self.get('square-root-qe'));j['summary']['formula']={'op':'true'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_invalid_strategy(self):
        with self.assertRaises(ValueError):partial_cad_eliminate(1,{'op':'true'},strategy='random')
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.Backend',side_effect=RuntimeError('Z3 disabled')) if hasattr(__import__('mobs.exact_real_backend',fromlist=['Backend']),'Backend') else patch('ctypes.CDLL',side_effect=RuntimeError('Z3 disabled')):
            self.assertTrue(partial_cad_eliminate(1,atom(var(1,0)))['summary']['truth'])
    def test_free_order(self):self.assertEqual(self.get('reordered-free')['summary']['free_variables'],[1,0])
    def test_full_mode(self):self.assertEqual(self.get('no-pruning')['summary']['statistics']['skipped_siblings'],0)

def comparison(name):
    def test(self):
        c=self.cases[name];a={k:v for k,v in c.items() if k!='kind'};r=self.get(name)['summary'];full=cad_eliminate(**a)['summary'];self.assertEqual(r['truth'],full['truth']);self.assertEqual(canonical(r['formula']),canonical(full['formula']));self.assertLessEqual(sum(r['cells_per_level']),sum(full['cells_per_level']))
    return test
for n in ('square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true'):
    setattr(PartialCADTests,'test_compare_'+n.replace('-','_'),comparison(n))
