import unittest,copy
from fractions import Fraction as Q
from mobs.nonrectangular import nonrectangular_robust
from mobs.nonrectangular_benchmark import interior,interior_cost
from mobs.nonrectangular_contract import prepare_segment,mix,polynomials,bernstein,split,envelope
from mobs.conditional_contract import master
from mobs.verify_expected import policy_values
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads
from mobs.conditional import conditional_robust
from mobs.conditional_benchmark import reveal

class SegmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.kw=dict(trees=[interior(0),interior(1)],g=[[0],[1]],initial=[[1,0]])
        cls.job=nonrectangular_robust(**cls.kw)
    def test_interior(self):
        r=verify_job(self.job);self.assertEqual(r['bounds'],[Q(1,4)]*2);self.assertEqual(r['endpoint_bounds'],[0,0])
    def test_round_limit(self):
        self.assertEqual(verify_job(nonrectangular_robust(**self.kw,rounds=1))['bounds'],[0,Q(1,4)])
    def test_rectangular_gap(self):
        r=verify_job(conditional_robust(**self.kw,ambiguity='rectangular'));self.assertEqual(r['bounds'],[Q(1,2)]*2)
    def test_vector(self):
        r=verify_job(nonrectangular_robust(**(self.kw|{'g':[[0,0],[1,1]]})));self.assertEqual(r['bounds'],[Q(1,2)]*2)
    def test_cubic(self):
        r=verify_job(nonrectangular_robust(**(self.kw|{'trees':[interior(0,2),interior(1,2)]}),splits=12));l,u=r['bounds'];self.assertLessEqual(l,Q(4,27));self.assertGreaterEqual(u,Q(4,27));self.assertLess(u-l,Q(1,10000))
    def test_cost_infeasible(self):
        r=verify_job(nonrectangular_robust(**(self.kw|{'trees':[interior_cost(0),interior_cost(1)]}),expected_budget='1/8'));self.assertEqual(r['status'],'infeasible');self.assertEqual(r['subproblem_reports']['0']['violation_lower'],Q(1,8))
    def test_cost_tight(self):
        r=verify_job(nonrectangular_robust(**(self.kw|{'trees':[interior_cost(0),interior_cost(1)]}),expected_budget='1/4'));self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['subproblem_reports']['0']['cost_envelopes'][0]['upper'],Q(1,4))
    def test_serialization(self):
        self.assertEqual(canonical(verify_job(self.job)),canonical(verify_job(json_loads(canonical(self.job)))))
    def test_parameter_tampering(self):
        j=copy.deepcopy(self.job);j['subproblems']['0']['parameters'][-1]=Q(2)
        with self.assertRaises(ValueError):verify_job(j)
    def test_omitted_endpoint(self):
        j=copy.deepcopy(self.job);j['subproblems']['0']['parameters'].pop(0)
        with self.assertRaises(ValueError):verify_job(j)
    def test_policy_tampering(self):
        j=copy.deepcopy(self.job);j['subproblems']['0']['policy'][0]=[Q(0)]
        with self.assertRaises(ValueError):verify_job(j)
    def test_summary_tampering(self):
        j=copy.deepcopy(self.job);j['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_missing_subfamily(self):
        j=copy.deepcopy(self.job);j['subproblems'].clear()
        with self.assertRaises(ValueError):verify_job(j)
    def test_mix_values(self):
        spec,ts,a=prepare_segment(**self.kw);p=self.job['subproblems']['0']['policy'];R,C=polynomials(spec,ts,a,p,(0,))
        for t in [Q(i,20) for i in range(21)]:
            rr,cc=policy_values(master(spec,[mix(ts,t)],a,(0,)),p)
            self.assertEqual(rr,[sum(v*t**k for k,v in enumerate(R[0]))]);self.assertEqual(cc,[sum(v*t**k for k,v in enumerate(C[0]))])
    def test_bernstein(self):
        self.assertEqual(bernstein([0,1,-1]),[0,Q(1,2),0]);l,r=split(bernstein([0,1,-1]));self.assertEqual(l[-1],Q(1,4));self.assertEqual(max(l+r),Q(1,4))
    def test_envelope_zero_split(self):
        z=envelope([Q(0),Q(1),Q(-1)],0,0);self.assertEqual((z['lower'],z['upper']),(0,Q(1,2)))
    def test_envelope_refinement(self):
        p=[Q(0),Q(1),Q(-2),Q(1)];a=envelope(p,1,0);b=envelope(p,10,0);self.assertLessEqual(a['lower'],b['lower']);self.assertGreaterEqual(a['upper'],b['upper']);self.assertLessEqual(b['lower'],Q(4,27));self.assertGreaterEqual(b['upper'],Q(4,27))
    def test_affine(self):
        z=envelope([Q(1,4),Q(-1,8)],0,0);self.assertEqual(z['lower'],z['upper']);self.assertEqual(z['theta'],0)
    def test_invalid_split(self):
        with self.assertRaises(ValueError):nonrectangular_robust(**self.kw,splits=-1)
    def test_invalid_parameter(self):
        _,ts,_=prepare_segment(**self.kw)
        with self.assertRaises(ValueError):mix(ts,Q(-1,10))
    def test_budget_structural(self):
        r=verify_job(nonrectangular_robust(trees=[reveal(0),reveal(Q(1,4))],g=[[0],[1]],path_budget=0));self.assertEqual(r['status'],'infeasible');self.assertEqual(r['certificates'],0)
    def test_nonprofile(self):
        r=verify_job(nonrectangular_robust(trees=[reveal(0),reveal(Q(1,4))],g=[[0],[1]],profile=False));self.assertEqual(r['bounds'],[Q(1,4)]*2);self.assertEqual(r['subfamilies'],1)
