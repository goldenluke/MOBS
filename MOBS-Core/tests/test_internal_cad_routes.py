import unittest
from mobs.internal_cad_routes import internal_cad_routes
from mobs.equational_cad_benchmark import cases as ec_cases
from mobs.local_cad_benchmark import cases as local_cases
from mobs.equational_cad_contract import run as ec
from mobs.local_cad_contract import run as local
from mobs.partial_cad import partial_cad_eliminate
from mobs.exact_real_contract import conj,disj
from mobs.protocol import canonical
from mobs.verify import verify_job
FIELDS={'dimension','formula','quantifiers','free_variables','limits'}
def args(route,name):
    c=(ec_cases if route=='equational' else local_cases)()[name]
    return {k:v for k,v in c.items() if k in FIELDS}|dict(route=route,options={k:v for k,v in c.items() if k not in FIELDS|{'kind'}})
def make(route,name,**kw):
    a=args(route,name);a['options'].update(kw.pop('options',{}));return internal_cad_routes(**(a|kw))
def baseline(j):
    m=j['model'];return (ec if m['route']=='equational' else local)(m['raw'],**m['options'])[:2]
def equivalent(a,b,d):
    if not d:return a==b
    f=disj(conj(a,{'op':'not','arg':b}),conj(b,{'op':'not','arg':a}))
    return partial_cad_eliminate(d,f)['summary']['truth'] is False
class Routes(unittest.TestCase):
    def test_ec_top(self):
        j=make('equational','square-root-qe');self.assertTrue(any(t['action']=='ec_degree_first' for t in j['certificate']['trace']));self.assertEqual(j['summary']['equational']['mode'],'reduced')
    def test_ec_sections(self):
        j=make('equational','square-root-qe');self.assertTrue(any(t['phase']=='lifting' for t in j['certificate']['trace']));self.assertTrue(any(x['reason']=='equational_sections' for x in j['certificate']['cad']['proof']))
    def test_ec_nullification(self):
        j=make('equational','nullification');self.assertEqual(j['summary']['equational']['mode'],'fallback');self.assertTrue(equivalent(j['summary']['formula'],baseline(j)[0]['formula'],2))
    def test_ec_no_guard(self):
        j=make('equational','unprotected-disjunction');self.assertEqual(j['summary']['equational']['mode'],'fallback')
    def test_ec_unknown(self):
        j=make('equational','nullification-required');self.assertEqual(j['summary']['exact'],0);self.assertIsNone(j['summary']['truth'])
    def test_ec_zero_budget(self):self.zero('equational','square-root-qe')
    def test_local_zero_budget(self):self.zero('local','guarded-connected')
    def zero(self,route,name):
        j=make(route,name,max_queries=0);r,c=baseline(j);self.assertEqual(j['certificate']['trace'],[]);self.assertEqual(canonical(c),canonical(j['certificate']['cad']));self.assertEqual(canonical(r),canonical({k:v for k,v in j['summary'].items() if k!='acquisition'}))
    def test_local_components(self):
        j=make('local','independent-six');self.assertTrue(any(t['phase']=='local' for t in j['certificate']['trace']));self.assertTrue(j['summary']['truth'])
    def test_local_guard(self):
        j=make('local','guarded-connected');self.assertTrue(equivalent(j['summary']['formula'],baseline(j)[0]['formula'],1))
    def test_local_budget_shared(self):
        j=make('local','shared-parameter-five',max_queries=2);self.assertEqual(j['summary']['acquisition']['queries'],2)
    def test_local_fallback(self):
        j=make('local','safe-fallback');self.assertEqual(j['summary']['mode'],'fallback');self.assertTrue(equivalent(j['summary']['formula'],baseline(j)[0]['formula'],1))
    def test_local_partial(self):
        j=make('local','partial-backend');self.assertTrue(any(t['phase']=='lifting' for t in j['certificate']['trace']))
    def test_local_disabled(self):
        j=make('local','independent-six',local_queries=False);self.assertEqual(j['summary']['acquisition']['local_queries'],0)
    def test_replay(self):
        for route,name in [('local','guarded-connected'),('equational','square-root-qe')]:
            j=make(route,name);self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
    def test_tamper_trace(self):
        j=make('equational','square-root-qe');j['certificate']['trace'][0]['action']='canonical';self.assertRaises(ValueError,verify_job,j)
    def test_tamper_local(self):
        j=make('local','independent-six');t=next(t for t in j['certificate']['trace'] if t['phase']=='local');t['permutation'].reverse();self.assertRaises(ValueError,verify_job,j)
    def test_tamper_proof(self):
        j=make('equational','square-root-qe');j['certificate']['cad']['proof'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_invalid_budget(self):self.assertRaises(ValueError,make,'local','independent-six',max_queries=-1)
    def test_invalid_strategy(self):self.assertRaises(ValueError,make,'equational','square-root-qe',options={'strategy':'ordered'})
