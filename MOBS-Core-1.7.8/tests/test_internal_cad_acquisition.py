import unittest,copy
from mobs.internal_cad_acquisition import internal_cad_eliminate,verify_internal_cad
from mobs.partial_cad import partial_cad_eliminate
from mobs.cad import cad_eliminate
from mobs.partial_cad_benchmark import cases
from mobs.exact_real_contract import var,atom,plus,const
from mobs.protocol import canonical
from mobs.verify import verify_job

class InternalAcquisitionTests(unittest.TestCase):
    def case(self,n,**opts):
        raw={k:v for k,v in cases()[n].items() if k!='kind'}
        return internal_cad_eliminate(**(raw|opts))
    def test_projection(self):
        j=self.case('square-root-qe');self.assertEqual(j['certificate']['trace'][0]['action'],'degree_first')
    def test_lifting(self):
        j=self.case('degree-drop');self.assertTrue(any(e['features'].get('degree_drops',0)>0 for e in j['certificate']['trace']))
    def test_history(self):
        j=self.case('degree-drop');self.assertTrue(any(e['features'].get('previous_decisive') for e in j['certificate']['trace']))
    def test_sectors(self):
        j=internal_cad_eliminate(1,atom(plus(var(1,0),const(1,-2)),'gt'),quantifiers=[dict(kind='forall',variables=[0])]);self.assertEqual(j['certificate']['trace'][0]['action'],'sectors_first');self.assertFalse(j['summary']['truth'])
    def test_sections(self):
        j=internal_cad_eliminate(1,atom(plus(var(1,0),const(1,-2))));self.assertEqual(j['certificate']['trace'][0]['action'],'sections_first');self.assertTrue(j['summary']['truth'])
    def test_zero(self):
        j=internal_cad_eliminate(1,atom(var(1,0)));self.assertEqual(j['certificate']['trace'][0]['action'],'zero_first')
    def test_no_queries_baseline(self):
        for n in ('degree-drop','square-root-qe','budget'):
            j=self.case(n,max_queries=0);raw=j['model']['raw'];base=partial_cad_eliminate(**raw)
            self.assertEqual(j['certificate']['cad'],base['certificate']);self.assertEqual({k:v for k,v in j['summary'].items() if k!='acquisition'},base['summary']);self.assertEqual(j['certificate']['trace'],[])
    def test_budget(self):
        j=self.case('degree-drop',max_queries=1);self.assertEqual(j['summary']['acquisition']['queries'],1);self.assertGreater(j['summary']['acquisition']['fallback']['lifting'],0)
    def test_disabled(self):
        j=self.case('degree-drop',projection=False,lifting=False);self.assertEqual(j['certificate']['trace'],[])
    def test_work_limit(self):
        j=self.case('degree-drop',limits={'max_work':1});self.assertEqual(j['summary']['status'],'unknown');self.assertEqual(j['summary']['exact'],0);verify_job(j)
    def test_cell_limit(self):
        j=self.case('budget');self.assertIsNone(j['certificate']['cad']);self.assertEqual(j['summary']['exact'],0);verify_job(j)
    def test_replay(self):
        j=self.case('square-root-qe');self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
    def test_tampering(self):
        for part in ('action','features','work'):
            j=self.case('square-root-qe');j['certificate']['trace'][0][part]=None
            with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_proof(self):
        j=self.case('degree-drop');j['certificate']['cad']['proof'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tampered_summary(self):
        j=self.case('degree-drop');j['summary']['formula']={'op':'false'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_bad_config(self):
        for opt in ({'max_queries':-1},{'max_queries':True},{'lifting':1}):
            with self.assertRaises(ValueError):self.case('degree-drop',**opt)
    def test_crosscheck(self):
        for n in ('square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true'):
            with self.subTest(n=n):
                j=self.case(n);a=cad_eliminate(**j['model']['raw']);self.assertEqual(j['summary']['status'],'eliminated');self.assertEqual(canonical(j['summary']['formula']),canonical(a['summary']['formula']));self.assertEqual(j['summary']['truth'],a['summary']['truth']);self.assertEqual(canonical(j['certificate']['cad']['projection']),canonical(a['certificate']['projection']))
