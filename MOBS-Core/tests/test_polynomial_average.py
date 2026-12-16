"""Support-stratified exact polynomial Markov synthesis controls."""
import unittest,copy,json
from fractions import Fraction as Q
from unittest.mock import patch
from random import Random
from mobs.polynomial_average import *
from mobs.polynomial_average_benchmark import cases,jobs,two_state,box,nonattainment,directional,persistent,shared,irrational
from mobs.polynomial_average_contract import rational_truth,eval_poly,entry,dynamic_compile,compare
from mobs.exact_real_contract import *
from mobs.verify import verify_job
from mobs.protocol import canonical

class PolynomialAverage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs()
    def job(self,name):return copy.deepcopy(self.jobs['polynomial-average/'+name])
    def result(self,name):return self.jobs['polynomial-average/'+name]['summary']
    def value(self,name,sense):return self.result(name)[sense]['value']
    def check_range(self,name,lo,hi):
        self.assertEqual(self.value(name,'minimum'),{'rational':Q(lo)});self.assertEqual(self.value(name,'maximum'),{'rational':Q(hi)})
    def test_all_replay(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(j)),canonical(j['summary']))
    def test_no_z3(self):
        with patch('mobs.exact_real_backend.backend',side_effect=AssertionError('Z3 forbidden')):
            for name in ('quadratic-parity','nonattainment','irrational-interior','dynamic-independent','persistent-cvar'):verify_job(self.job(name))
    def test_parity(self):self.check_range('quadratic-parity',0,Q(1,2))
    def test_parity_support(self):self.assertEqual(self.result('quadratic-parity')['strata'],2)
    def test_nonattainment(self):self.check_range('nonattainment',0,1);self.assertEqual(self.result('nonattainment')['minimum']['attainment'],'not_attained')
    def test_nonattainment_fixed(self):self.assertEqual(self.result('nonattainment-fixed')['value'],Q(1,5));self.assertEqual(self.result('nonattainment-zero')['value'],1)
    def test_directional(self):self.check_range('directional',0,1);self.assertEqual(self.result('directional')['strata'],4)
    def test_directional_open(self):
        self.check_range('directional-open',0,1)
        self.assertEqual([self.result('directional-open')[s]['attainment'] for s in ('minimum','maximum')],['not_attained']*2)
    def test_irrational(self):self.assertEqual(self.value('irrational-interior','maximum'),{'polynomial':[2,-4,1],'root':1})
    def test_irrational_optimizer(self):
        from mobs.cad import cad_eliminate
        x=var(1,0);fs=[x['formula'] for x in self.result('irrational-interior')['optimizer_regions']['maximum']]
        f=disj(*fs);bad=conj(f,atom(plus(scale(times(x,x),8),const(1,-1)),'ne'))
        self.assertFalse(verify_job(cad_eliminate(1,bad))['truth']);self.assertTrue(verify_job(cad_eliminate(1,f))['truth'])
    def test_persistent_mean(self):self.check_range('persistent-mean',0,Q(1,4))
    def test_persistent_cvar(self):self.check_range('persistent-cvar',0,Q(1,2))
    def test_persistent_tail(self):self.check_range('persistent-tail',0,Q(1,4))
    def test_persistent_excess(self):self.check_range('persistent-excess',0,Q(1,8))
    def test_alpha_one(self):self.check_range('persistent-alpha-one',0,Q(1,4))
    def test_strict_atom(self):self.check_range('strict-tail-atom',0,0)
    def test_changing_order(self):self.check_range('multiclass-changing-order',Q(1,2),1)
    def test_signed(self):self.check_range('signed-limit',-1,Q(-1,2))
    def test_stage_vs_limit(self):self.check_range('stage-spread',1,1);self.check_range('limit-spread',0,0)
    def test_absorption(self):self.check_range('transient-absorption',0,1)
    def test_lower_dimension(self):self.check_range('lower-dimensional-domain',0,Q(1,2))
    def test_disconnected(self):self.check_range('disconnected-domain',0,Q(1,2))
    def test_invalid(self):self.assertEqual(self.result('invalid-kernel')['status'],'invalid_kernel');self.assertIsNotNone(self.result('invalid-kernel')['invalid_parameter'])
    def test_invalid_initial(self):self.assertEqual(self.result('invalid-initial')['status'],'invalid_kernel')
    def test_empty(self):self.assertEqual(self.result('empty-domain')['status'],'infeasible')
    def test_unbounded(self):self.assertEqual(self.result('unbounded-reward')['maximum']['status'],'unbounded');self.assertEqual(self.result('unbounded-reward')['minimum']['attainment'],'not_attained')
    def test_budget(self):self.assertEqual(self.result('budget')['status'],'unknown');self.assertEqual(self.result('budget')['exact'],0)
    def test_stratum_budget(self):self.assertEqual(self.result('stratum-budget')['status'],'unknown')
    def test_bivariate_budget(self):self.assertEqual(self.result('bivariate-interior-budget')['status'],'unknown')
    def test_shared(self):self.check_range('shared-dynamic',0,Q(1,4))
    def test_dynamic_multiblock(self):self.check_range('dynamic-multiblock',0,1)
    def test_dynamic_independent(self):self.check_range('dynamic-independent',0,1)
    def test_dynamic_multiworld(self):self.check_range('dynamic-multiworld',1,1)
    def test_dynamic_parity(self):self.check_range('dynamic-parity',0,Q(1,2))
    def test_dynamic_periodic(self):self.check_range('dynamic-alternating',Q(1,2),Q(1,2))
    def test_dynamic_restricted(self):self.check_range('dynamic-constrained',Q(3,16),Q(3,16))
    def test_regret(self):self.check_range('regret-limit',Q(3,4),1)
    def test_optimizer_region_rational(self):
        rs=self.result('shared-dynamic')['optimizer_regions']['maximum'];self.assertTrue(any(rational_truth(r['formula'],[Q(1,2)]) for r in rs));self.assertFalse(any(rational_truth(r['formula'],[Q(1,3)]) for r in rs))
    def test_optimizer_nonattained(self):self.assertEqual(self.result('directional-open')['optimizer_regions'],{'minimum':[],'maximum':[]})
    def test_optimizer_union(self):
        rs=self.result('directional')['optimizer_regions']['minimum'];self.assertTrue(any(rational_truth(r['formula'],[Q(0),Q(0)]) for r in rs));self.assertTrue(any(rational_truth(r['formula'],[Q(0),Q(1)]) for r in rs))
    def test_rational_reference(self):
        rng=Random(432);m=self.job('directional')['model'];d=m['dimension'];P=m['transitions'];proof=self.job('directional')['certificate']
        for _ in range(30):
            x=[Q(rng.randrange(11),10),Q(rng.randrange(11),10)];v=fixed(m,x)['value'];mask=[[i,j] for i in range(2) for j in range(2) if i!=j and eval_poly(entry(P[i][j],d),x)>0];s=next(s for s in proof['strata'] if s['support']==mask)
            for p in s['pieces']:
                if all(rational_truth(f,x) for f in p['conditions']):self.assertEqual(v,eval_poly(entry(p['value']['numerator'],d),x)/eval_poly(entry(p['value']['denominator'],d),x))
    def test_rational_risk_reference(self):
        rng=Random(45)
        for name in ('persistent-cvar','multiclass-changing-order','persistent-tail','persistent-excess','signed-limit','regret-limit'):
            j=self.job(name);m=j['model'];s=j['certificate']['strata'][0]
            for _ in range(10):
                x=[Q(rng.randrange(21),20)];v=fixed(m,x)['value'];hits=0
                for p in s['pieces']:
                    if all(rational_truth(f,x) for f in p['conditions']):
                        hits+=1;self.assertEqual(v,eval_poly(entry(p['value']['numerator'],1),x)/eval_poly(entry(p['value']['denominator'],1),x))
                self.assertGreater(hits,0)
    def test_dynamic_compile_matches_fixed(self):
        from mobs.dynamic_causal_contract import Model
        j=self.job('shared-dynamic');m,_=dynamic_compile(j['model']);M=Model(j['model']['graph'],j['model']['worlds']);P,mu,R=M.chain([[Q(1,3),Q(2,3)]],j['model']['scores']);self.assertEqual(fixed(m,[Q(1,3)])['value'],Q(2,9));self.assertEqual(sum(p*r[0] for p,r in zip(mu,R)),Q(2,9))
    def test_mutate_support(self):
        j=self.job('quadratic-parity');j['certificate']['strata'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutate_stationary(self):
        j=self.job('nonattainment');j['certificate']['strata'][-1]['stationary'][0][0]['numerator']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutate_root(self):
        j=self.job('irrational-interior');j['summary']['maximum']['value']['root']=2
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutate_domain(self):
        j=self.job('nonattainment');j['model']['domain']={'op':'true'}
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutate_compiled_dynamic(self):
        j=self.job('shared-dynamic');j['certificate']['compiled_model']['initial'][0]=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_mutate_optimizer(self):
        j=self.job('shared-dynamic');j['summary']['optimizer_regions']['maximum']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_roundtrip(self):
        j=self.job('dynamic-independent');self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_wrong_point(self):
        m=self.job('directional')['model']
        with self.assertRaises(ValueError):fixed(m,[1,2])
    def test_invalid_alpha(self):
        with self.assertRaises(ValueError):polynomial_average(**persistent(),alpha=0)
    def test_invalid_dimension(self):
        with self.assertRaises(ValueError):polynomial_average(**(persistent()|{'dimension':0}))
    def test_bad_objective(self):
        with self.assertRaises(ValueError):polynomial_average(**persistent(),objective='spread')
    def test_piece_cap(self):
        j=polynomial_average(**persistent(),criterion='limit_cvar',max_pieces=1);self.assertEqual(j['summary']['status'],'unknown')
    def test_algebraic_order(self):self.assertLess(compare({'polynomial':[2,-4,1],'root':1},{'rational':Q(3,5)}),0)
    def test_strict_threshold_jump(self):
        x=var(1,0);j=polynomial_average(1,box(1),[[1]],[1],[[ser(x)]],criterion='limit_tail',threshold='1/2');self.assertEqual(j['summary']['minimum']['value']['rational'],0);self.assertEqual(j['summary']['maximum']['value']['rational'],1);self.assertFalse(any(rational_truth(r['formula'],[Q(1,2)]) for r in j['summary']['optimizer_regions']['maximum']))

if __name__=='__main__':unittest.main()
