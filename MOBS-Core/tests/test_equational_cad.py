import copy
import unittest
from fractions import Fraction as Q
from unittest.mock import patch
from mobs import equational_cad as ec, partial_cad as pc
from mobs.equational_cad_benchmark import cases
from mobs.equational_cad_contract import guards
from mobs.exact_real_contract import atom,conj,disj,var,const,plus,times,poly
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job


def execute(name, reduced=True, **kwargs):
    c=cases()[name];args={k:v for k,v in c.items() if k!='kind'};args.update(kwargs)
    if not reduced:args.pop('fallback',None)
    return getattr(ec if reduced else pc,c['kind'] if reduced else c['kind'].replace('equational_','partial_'))(**args)


def eval_formula(f,values):
    op=f['op']
    if op=='atom':
        from math import prod
        v=sum(c*prod(x**k for x,k in zip(values,e)) for e,c in poly(f['poly'],len(values)).items());r=f['relation']
        return {'eq':v==0,'ne':v!=0,'gt':v>0,'ge':v>=0,'lt':v<0,'le':v<=0}[r]
    if op=='not':return not eval_formula(f['arg'],values)
    if op in ('true','false'):return op=='true'
    vs=[eval_formula(a,values) for a in f['args']]
    return all(vs) if op=='and' else any(vs) if op=='or' else not vs[0] or vs[1]


class EC(unittest.TestCase):
    def summary(self,name,**kw):return execute(name,**kw)['summary']
    def formula(self,name,**kw):return self.summary(name,**kw)['formula']
    def check(self,name,values,predicate):
        f=self.formula(name)
        for v in values:self.assertEqual(eval_formula(f,v),predicate(*v),(name,v))
    def test_sqrt(self):self.check('square-root-qe',[(Q(i),) for i in range(-3,4)],lambda x:x>=0)
    def test_quadratic(self):self.check('quadratic-parameters',[(Q(i),Q(j)) for i in range(-3,4) for j in range(-3,4)],lambda a,b:(a!=0 and b*b-4*a>=0) or (a==0 and b!=0))
    def test_nullification(self):
        r=self.summary('nullification');self.assertEqual(r['equational']['mode'],'fallback');self.assertIn('nullified',r['equational']['fallback_reason'])
        self.check('nullification',[(Q(i),Q(j)) for i in range(-2,3) for j in range(-2,3)],lambda x,y:x!=0 or y==0)
    def test_content_nullification(self):
        r=self.summary('content-nullification');self.assertEqual(r['equational']['mode'],'fallback');self.assertIn('content',r['equational']['fallback_reason']);self.check('content-nullification',[(Q(i),) for i in range(-2,3)],lambda x:x==0)
    def test_non_ec_nullification(self):
        r=self.summary('non-ec-nullification');self.assertEqual(r['equational']['mode'],'reduced');f=r['formula'];self.assertTrue(eval_formula(f,[Q(0),Q(0)]));self.assertFalse(eval_formula(f,[Q(0),Q(-1)]));self.assertTrue(eval_formula(f,[Q(1),Q(-1)]))
    def test_non_ec_degree_drop(self):self.check('non-ec-degree-drop',[(Q(i),) for i in range(-3,4)],lambda x:True)
    def test_degree_drop(self):self.check('degree-drop',[(Q(i),) for i in range(-3,4)],lambda x:True)
    def test_repeated(self):self.check('repeated-roots',[(Q(i),) for i in range(-3,4)],lambda x:x<0)
    def test_common_root(self):self.check('common-root',[(Q(i),) for i in range(-3,4)],lambda x:x==1)
    def test_shared_root_change(self):self.check('shared-root-change',[(Q(i),) for i in range(-3,4)],lambda x:x>=0)
    def test_conjugates(self):self.assertFalse(self.summary('conjugate-filter')['truth'])
    def test_tower(self):self.assertTrue(self.summary('irrational-tower')['truth'])
    def test_universal_guard(self):self.check('universal-guard',[(Q(i),) for i in range(-3,4)],lambda x:x<=0)
    def test_universal_true(self):self.check('universal-true',[(Q(i),) for i in range(-3,4)],lambda x:True)
    def test_three_blocks(self):self.assertTrue(self.summary('three-blocks')['truth'])
    def test_forall_exists_false(self):self.assertFalse(self.summary('forall-exists-false')['truth'])
    def test_forall_exists_true(self):self.assertTrue(self.summary('forall-exists-true')['truth'])
    def test_exists_forall_false(self):self.assertFalse(self.summary('exists-forall-false')['truth'])
    def test_disjunctive(self):
        r=self.summary('disjunctive-product');self.assertEqual(r['equational']['statistics']['ec_factors'],2);self.assertEqual(r['formula'],{'op':'true'})
    def test_unguarded(self):self.assertEqual(self.summary('unprotected-disjunction')['equational']['mode'],'fallback')
    def test_negated_disequality(self):self.check('negated-disequality',[(Q(i),) for i in range(-3,4)],lambda x:x>=0)
    def test_nullification_required(self):self.assertEqual(self.summary('nullification-required')['status'],'unknown')
    def test_guard_required(self):self.assertEqual(self.summary('guard-required')['status'],'unknown')
    def test_empty_roots(self):
        r=self.summary('univariate-no-real-root');self.assertFalse(r['truth']);self.assertEqual(r['cells_per_level'],[0])
    def test_free_only(self):self.assertEqual(self.summary('free-only')['equational']['mode'],'fallback')
    def test_reordered_free(self):self.check('reordered-free',[(Q(i),Q(j)) for i in range(-2,3) for j in range(-2,3)],lambda b,a:a>=b)
    def test_sparse_order(self):self.assertTrue(self.summary('sparse-order')['truth'])
    def test_no_pruning(self):self.assertEqual(self.summary('no-pruning')['equational']['mode'],'reduced')
    def test_optimum(self):self.assertEqual(self.summary('irrational-optimum')['value'],{'polynomial':[-2,0,0,0,1],'root':2})
    def test_circle(self):self.assertEqual(self.summary('circle-maximum')['value'],{'polynomial':[-2,0,1],'root':2})
    def test_nonattainment(self):self.assertEqual(self.summary('infinity-path')['attainment'],'not_attained')
    def test_profile(self):self.assertEqual(self.summary('profile')['levels'],['compatible','compatible','incompatible'])
    def test_linear_reduction(self):
        r=self.summary('linear-crossings');b=self.summary('linear-crossings',reduced=False);self.assertLess(r['projection_polynomials'],b['projection_polynomials']);self.assertLess(sum(r['cells_per_level']),sum(b['cells_per_level']));self.assertGreater(r['equational']['statistics']['omitted_pairs'],0)
        for x in range(-10,11):self.assertEqual(eval_formula(r['formula'],[Q(x)]),eval_formula(b['formula'],[Q(x)]))
    def test_tight_budget(self):self.assertEqual(self.summary('dense-tight-projection')['formula'],{'op':'true'});self.assertEqual(self.summary('dense-tight-projection',reduced=False)['status'],'unknown')
    def test_cell_budget(self):self.assertEqual(self.summary('budget')['status'],'unknown')
    def test_exact_replay(self):
        j=execute('universal-guard');self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
    def test_tamper_projection(self):
        j=execute('linear-crossings');j['certificate']['projection'][0].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_guard(self):
        j=execute('square-root-qe');j['summary']['equational']['guard'][0]['coefficient']=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_sector(self):
        j=execute('square-root-qe');n=next(n for n in j['certificate']['proof'] if n['reason']=='equational_sections');n['outside_truth']=True
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_sections(self):
        j=execute('square-root-qe');n=next(n for n in j['certificate']['proof'] if n['reason']=='equational_sections' and n['roots']);n['roots'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_fallback(self):
        j=execute('nullification');j['summary']['equational']['mode']='reduced'
        with self.assertRaises(ValueError):verify_job(j)
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.run',side_effect=AssertionError('Z3 forbidden')):
            self.assertTrue(verify_job(execute('irrational-tower'))['truth'])
    def test_guard_logic(self):
        x,y=var(2,0),var(2,1);self.assertFalse(guards(disj(atom(x),atom(y,'gt')),2));self.assertTrue(guards(disj(atom(x),atom(y)),2));self.assertTrue(guards({'op':'not','arg':atom(x,'ne')},2))
    def test_bad_option(self):
        with self.assertRaises(ValueError):execute('square-root-qe',fallback='yes')

if __name__=='__main__':unittest.main()
