import unittest,copy
from fractions import Fraction as Q
from mobs.internal_cad_minimax import internal_cad_minimax,verify_internal_cad_minimax,execute_synthesized,verify_synthesized_execution
from mobs.verify import verify_job
from mobs.exact_real_contract import var,atom,plus,const,times
from mobs.cad import cad_eliminate
from mobs.partial_cad import partial_cad_eliminate
from mobs.protocol import canonical

def instance(rel='eq',k=1):
    x=var(1,0);return dict(dimension=1,formula=atom(plus(times(x,x),const(1,-k)),rel))

def trio():return [instance(r) for r in ('eq','gt','lt')]

class InternalMinimaxTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.j=internal_cad_minimax(trio(),exhaustive=True,regret=True)
    def test_exact_regret(self):
        j=self.j;self.assertEqual(j['summary']['lower'],Q(29,5));self.assertEqual(j['summary']['upper'],Q(29,5));self.assertEqual(j['summary']['best_pure'],12)
    def test_policy(self):self.assertEqual(self.j['certificate']['policy'],[[Q(1,4),Q(7,20),Q(2,5)]])
    def test_dual(self):self.assertEqual(self.j['certificate']['prior'],[Q(2,5),Q(7,20),Q(1,4)])
    def test_exhaustive(self):
        c=self.j['certificate'];self.assertEqual(c['losses'],[[14,10,22],[22,18,10],[10,22,14]]);self.assertEqual(self.j['summary']['replayed_runs'],12)
        self.assertEqual(len({next(iter(col['policy'])) for col in c['columns']}),1)
    def test_absolute(self):self.assertEqual(internal_cad_minimax(trio(),exhaustive=True)['summary']['upper'],Q(79,5))
    def test_catalog(self):
        ps=[{'lifting|*':a} for a in ('zero_first','sections_first','sectors_first')];k=internal_cad_minimax(trio(),ps,regret=True);self.assertEqual(k['summary']['upper'],self.j['summary']['upper'])
    def test_verify(self):self.assertEqual(verify_job(self.j),self.j['summary'])
    def test_tamper(self):
        for field in ('losses','columns','policy','prior'):
            k=copy.deepcopy(self.j);k['certificate'][field].pop()
            with self.assertRaises(ValueError):verify_internal_cad_minimax(k)
    def test_summary_tamper(self):
        k=copy.deepcopy(self.j);k['summary']['upper']=0
        with self.assertRaises(ValueError):verify_job(k)
    def test_run_cap(self):
        with self.assertRaisesRegex(ValueError,'budget'):internal_cad_minimax(trio(),exhaustive=True,max_runs=3)
    def test_zero_queries(self):
        j=internal_cad_minimax(trio(),exhaustive=True,max_queries=0);self.assertEqual(j['summary']['policies'],1)
        for raw,r in zip(trio(),j['certificate']['columns'][0]['runs']):self.assertEqual(r['certificate'],partial_cad_eliminate(**raw)['certificate'])
    def test_inconclusive(self):
        j=internal_cad_minimax([instance()|{'limits':{'max_work':1}}],exhaustive=True,failure_penalty=100);self.assertEqual(j['summary']['conclusive_runs'],0);self.assertGreaterEqual(j['summary']['upper'],100);verify_job(j)
    def test_truth(self):
        for i,raw in enumerate(trio()):
            b=cad_eliminate(**raw)['summary']['truth']
            for col in self.j['certificate']['columns']:self.assertEqual(col['runs'][i]['summary']['truth'],b)
    def test_sample_replay(self):
        a=execute_synthesized(self.j,instance(),seed=12);self.assertEqual(canonical(a),canonical(execute_synthesized(self.j,instance(),seed=12)));verify_synthesized_execution(self.j,instance(),a)
        a['propensity']='0'
        with self.assertRaises(ValueError):verify_synthesized_execution(self.j,instance(),a)
    def test_invalid(self):
        for opts in ({'policies':[{'lifting|*':'wrong'}]},{'exhaustive':True,'policies':[{}]},{'policies':[{},{}]},{'exhaustive':True,'failure_penalty':0}):
            with self.assertRaises(ValueError):internal_cad_minimax(trio(),**opts)
    def test_multilevel(self):
        from mobs.exact_real_contract import conj
        raw=dict(dimension=2,formula=conj(atom(plus(var(2,0),const(2,-1))),atom(plus(var(2,1),var(2,0)))));j=internal_cad_minimax([raw],exhaustive=True,max_queries=2,max_runs=100);self.assertGreater(j['summary']['policies'],3);verify_job(j)
