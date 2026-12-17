import unittest,copy
from fractions import Fraction as Q
from mobs.internal_cad_learning import *
from mobs.internal_cad_acquisition import internal_cad_eliminate
from mobs.partial_cad import partial_cad_eliminate
from mobs.cad import cad_eliminate
from mobs.exact_real_contract import var,atom,plus,const
from mobs.verify import verify_job

class InternalLearningTests(unittest.TestCase):
    def job(self,**kw):return learned_internal_cad_eliminate(1,atom(plus(var(1,0),const(1,-2))),**kw)
    def test_replay(self):self.assertEqual(verify_job(self.job()),self.job()['summary'])
    def test_seed(self):self.assertEqual(canonical(self.job(seed=8)),canonical(self.job(seed=8)))
    def test_probability(self):
        for e in ('0','1/5','1'):
            for r in self.job(epsilon=e)['certificate']['trace']:
                self.assertEqual(sum(map(Q,r['probabilities'].values())),1);self.assertEqual(r['propensity'],r['probabilities'][r['action']]);self.assertGreater(Q(r['propensity']),0)
    def test_update(self):
        m=snapshot();j=self.job(model=m,epsilon='0');n=update_internal_policy(j);self.assertEqual(m,snapshot());self.assertEqual(n['episodes'],1);self.assertEqual(sum(v['n'] for row in n['table'].values() for v in row.values()),len(j['certificate']['trace']))
    def test_selected_only(self):
        j=self.job(epsilon='0');m=update_internal_policy(j);self.assertTrue(all(len(row)==1 for row in m['table'].values()))
    def test_no_queries(self):
        j=self.job(max_queries=0);b=partial_cad_eliminate(**j['model']['raw']);self.assertEqual(j['certificate']['cad'],b['certificate']);self.assertEqual(j['certificate']['trace'],[])
    def test_unknown(self):
        j=self.job(limits={'max_work':1});self.assertEqual(j['summary']['exact'],0);self.assertEqual(j['summary']['status'],'unknown');verify_job(j)
    def test_failure_credit(self):
        for limit in range(2,25):
            j=self.job(limits={'max_work':limit})
            if j['summary']['status']=='unknown' and j['certificate']['trace']:
                self.assertEqual(set(j['certificate']['credits']),{'1'});return
        self.fail('no interrupted trace')
    def test_frozen_greedy(self):
        j=self.job(epsilon='0');r=j['certificate']['trace'][0];m=snapshot();m['table'][r['context']]={'sectors_first':{'n':20,'loss':'0'},'sections_first':{'n':20,'loss':'20'}}
        k=self.job(epsilon='0',model=m);self.assertEqual(k['certificate']['trace'][0]['action'],'sectors_first');self.assertEqual(k['summary']['truth'],j['summary']['truth'])
    def test_corruption(self):
        j=self.job()
        for key,value in [('action','bogus'),('propensity','1/99'),('work',-1),('context','other')]:
            k=copy.deepcopy(j);k['certificate']['trace'][0][key]=value
            with self.assertRaises(ValueError):update_internal_policy(k)
        k=copy.deepcopy(j);k['certificate']['updated_model']['episodes']=99
        with self.assertRaises(ValueError):update_internal_policy(k)
    def test_snapshot_reject(self):
        for model in ({'schema':'wrong','episodes':0,'table':{}},{'schema':SCHEMA,'episodes':0,'table':{'lifting|x':{'zero_first':{'n':1,'loss':'2'}}}}):
            with self.assertRaises(ValueError):self.job(model=model)
    def test_bad_config(self):
        for kw in ({'epsilon':'2'},{'seed':-1},{'work_scale':0}):
            with self.assertRaises(ValueError):self.job(**kw)
    def test_comparison(self):
        for n in range(-3,4):
            f=atom(plus(var(1,0),const(1,n)))
            j=learned_internal_cad_eliminate(1,f,epsilon='1',seed=n+3);b=cad_eliminate(1,f)
            self.assertEqual(j['summary']['truth'],b['summary']['truth']);self.assertEqual(j['summary']['exact'],1)
    def test_repeated_training(self):
        m=snapshot()
        for seed in range(5):m=update_internal_policy(self.job(model=m,seed=seed,epsilon='1'))
        self.assertEqual(m['episodes'],5)
