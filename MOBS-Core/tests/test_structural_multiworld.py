import unittest,copy,json,random
from fractions import Fraction as Q
from mobs.structural_multiworld_benchmark import *
from mobs.verify import verify_job
from mobs.protocol import canonical
from mobs.structural_multiworld_contract import affine,cover_data,induced,dyn_spec
from mobs.infinite_endogenous_benchmark import uniform_controller

class StructuralTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(v) for k,v in cls.jobs.items()}
    def eq(self,k,x):self.assertEqual(self.r[k]['bounds'],[Q(x)]*2)
    def test_triangle(self):self.eq('triangle-audit','1/3');self.assertEqual(self.r['triangle-audit']['status'],'incoherent')
    def test_profile(self):self.assertEqual(self.r['triangle-profile']['levels'],[[0,0],[0,0],[Q(1,3)]*2]);self.assertEqual(self.r['triangle-profile']['first_proven_inconsistent'],3)
    def test_odd_cycle(self):self.eq('odd-cycle-five','1/5')
    def test_even_cycle(self):self.eq('even-cycle-four',0)
    def test_consistency(self):self.eq('consistent-triangle',0);self.assertEqual(self.r['consistent-triangle']['status'],'coherent')
    def test_sum(self):self.assertEqual(self.r['triangle-sum']['maximum'],[2,2])
    def test_game(self):self.eq('triangle-game','2/3');self.assertEqual(self.r['triangle-game']['weights'],[Q(1,3)]*3)
    def test_game_interval(self):l,h=self.r['triangle-game-truncated']['bounds'];self.assertLessEqual(l,Q(2,3));self.assertGreaterEqual(h,Q(2,3))
    def test_constrained(self):self.assertEqual(self.r['triangle-constrained']['minimum'],[2,2])
    def test_cvar(self):self.assertEqual(self.r['triangle-cvar']['maximum'],[2,2]);self.assertEqual(self.r['paired-cvar']['maximum'],[Q(1,3)]*2)
    def test_mean(self):self.assertEqual(self.r['paired-mean']['maximum'],[0,0])
    def test_pairwise_not_identifying(self):self.assertEqual(self.r['independent-pairs-not-identifying']['maximum'],[Q(1,4)]*2)
    def test_same_context(self):self.assertEqual(self.r['same-context']['discounted_stage_risk'],0)
    def test_iid_limit(self):self.assertEqual(self.r['iid-anti']['limit_risk'],0);self.assertEqual(self.r['iid-anti']['average_stage_risk'],Q(1,2))
    def test_iid_discount(self):self.assertEqual(self.r['iid-anti']['discounted_stage_risk'],Q(1,4));self.assertEqual(self.r['iid-same']['discounted_stage_risk'],0)
    def test_three(self):self.assertEqual(self.r['iid-three']['average_stage_risk'],Q(3,4))
    def test_persistent_limit(self):self.assertEqual(self.r['persistent-limit']['maximum'],[Q(1,2)]*2)
    def test_persistent_discount(self):self.assertEqual(self.r['persistent-discount']['maximum'],[Q(1,4)]*2)
    def test_persistent_average(self):self.assertEqual(self.r['persistent-average']['maximum'],[Q(1,2)]*2)
    def test_dynamic_reset(self):self.assertEqual(self.r['dynamic-reset']['maximum']['fixed_iid_bounds'],[Q(1,4)]*2)
    def test_dynamic_gap(self):r=self.r['dynamic-alternating'];self.assertEqual(r['maximum']['adaptive_rectangular_bounds'],[Q(1,2)]*2);self.assertEqual(r['maximum']['fixed_iid_bounds'][0],Q(1,3));self.assertEqual(r['minimum']['fixed_iid_bounds'][1],Q(1,6))
    def test_global_cover(self):r=self.r['global-alternating-fine'];self.assertEqual(r['affine_dimension'],1);self.assertEqual(r['minimum'],[Q(3,22),Q(1,6)]);self.assertLess(r['maximum'][1],Q(1,2))
    def test_global_refinement(self):a=self.r['global-alternating-coarse'];b=self.r['global-alternating-fine'];self.assertLess(b['max_cell_error'],a['max_cell_error']);self.assertLessEqual(a['minimum'][0],b['minimum'][0]);self.assertGreaterEqual(a['maximum'][1],b['maximum'][1])
    def test_singleton(self):r=self.r['global-singleton'];self.assertEqual(r['affine_dimension'],0);self.assertEqual(r['maximum'],[Q(1,4)]*2)
    def test_endogenous(self):self.assertEqual(self.r['endogenous-lockin']['result']['maximum']['fixed_iid_bounds'],[0,0])
    def test_initial(self):self.assertEqual(self.r['endogenous-independent']['result']['maximum']['fixed_iid_bounds'],[Q(1,2)]*2);self.assertEqual(self.r['endogenous-shared']['result']['maximum']['fixed_iid_bounds'],[0,0])
    def test_frechet(self):
        rng=random.Random(39)
        for _ in range(12):
            p,q=[Q(rng.randrange(11),10) for _ in range(2)];r=verify_job(structural_bounds([[1-p,p],[1-q,q]],[0,0,0,1]));self.assertEqual(r['minimum'],[max(0,p+q-1)]*2);self.assertEqual(r['maximum'],[min(p,q)]*2)
    def test_cvar_negative(self):self.assertEqual(verify_job(structural_cvar([[1]],[-1],alpha='1/5'))['maximum'],[-1,-1])
    def test_bad_marginal(self):
        with self.assertRaises(ValueError):structural_audit([[1,1]])
    def test_empty_marginal(self):
        with self.assertRaises(ValueError):structural_audit([[]])
    def test_bad_event(self):
        with self.assertRaises(ValueError):structural_audit(binary(2),[dict(scope=[0,1],event=[[2,0]],target=1)])
    def test_duplicate_event(self):
        with self.assertRaises(ValueError):structural_audit(binary(2),[dict(scope=[0],event=[[1],[1]],target=1)])
    def test_invalid_support(self):
        with self.assertRaises(ValueError):structural_fixed(binary(2),reset(2),[1,0,0,0],[1,0,0,0])
    def test_infeasible_static(self):
        with self.assertRaises(ValueError):structural_bounds(binary(3),triangle_cost(),cycle(3))
    def test_alpha(self):
        with self.assertRaises(ValueError):structural_cvar(binary(2),[0]*4,alpha=0)
    def test_stochastic_adapter_reject(self):
        M=constant_modes();r=lockin_rules()[0]
        with self.assertRaises(ValueError):structural_endogenous(M,r,[uniform_controller(2),constant_controller(2,0)])
    def test_tamper_primal(self):
        j=copy.deepcopy(self.jobs['structural/triangle-audit']);j['certificate']['x'][0]=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['structural/triangle-audit']);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_dual(self):
        j=copy.deepcopy(self.jobs['structural/triangle-audit']);j['certificate']['z'][0]=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['structural/triangle-profile']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_cover(self):
        j=copy.deepcopy(self.jobs['structural/global-alternating-fine']);j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_cvar(self):
        j=copy.deepcopy(self.jobs['structural/paired-cvar']);j['minimum_checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_dynamic(self):
        j=copy.deepcopy(self.jobs['structural/dynamic-reset']);j['maximum']['rows'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_endogenous(self):
        j=copy.deepcopy(self.jobs['structural/endogenous-lockin']);j['inner']['model']['worlds'][0]['losses'][0]=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_roundtrip(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json.loads(canonical(j)))))
    def test_order_invariance(self):self.assertEqual(verify_job(structural_audit(binary(3),list(reversed(cycle(3)))))['bounds'],[Q(1,3)]*2)
    def test_negative_difference(self):
        m=[[1]];w=[dict(contexts=[0],next=[[0]],losses=[i]) for i in (0,1)];r=verify_job(structural_dynamic_bounds(m,w,[1],objective='difference'));self.assertEqual(r['maximum']['fixed_iid_bounds'],[-1,-1])
    def test_affine(self):
        T,A,b,*_=spec(binary(2));free,a,B=affine(A,b);self.assertEqual(len(free),1)
        for z in (Q(0),Q(1,4),Q(1,2)):
            p=[x+r[0]*z for x,r in zip(a,B)];self.assertEqual([dot(r,p) for r in A],b)
