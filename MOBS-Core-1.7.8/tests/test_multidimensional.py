import unittest,copy
from fractions import Fraction as Q
from itertools import product
from mobs.multidimensional_contract import (const,add,mul,evaluate,indices,parse_poly,tensor_bernstein,tensor_split,envelope,prepare_multi,mix,polynomials,tensor_weights)
from mobs.multidimensional_benchmark import models,term,event
from mobs.multidimensional import multidimensional_robust as solve
from mobs.polynomial_certificate import verify_upper
from mobs.polynomial_propose import propose_upper
from mobs.conditional_contract import master
from mobs.verify_expected import policy_values
from mobs.verify import verify_job
from mobs.protocol import canonical,json_loads

class Multidimensional(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.M=models();cls.J={k:solve(**v) for k,v in cls.M.items()}
    def test_quartic(self):self.assertEqual(self.J['interior-quartic']['summary']['bounds'],[Q(1,16)]*2)
    def test_interrupted(self):self.assertEqual(self.J['interrupted-master']['summary']['bounds'],[0,Q(1,16)])
    def test_vector(self):self.assertEqual(self.J['interior-vector']['summary']['bounds'],[Q(1,8)]*2)
    def test_triangle(self):
        a=self.J['triangle-domain'];self.assertEqual(a['summary']['bounds'],[Q(1,4)]*2);self.assertIn('positivity_proofs',a['subproblems']['0'])
    def test_disconnected(self):
        a=self.J['disconnected-domain']['summary']['bounds'];self.assertLessEqual(a[0],Q(3,64));self.assertGreaterEqual(a[1],Q(3,64));self.assertLess(a[1],Q(1,16))
    def test_cost_infeasible(self):self.assertEqual(self.J['cost-infeasible']['summary']['status'],'infeasible')
    def test_cost_tight(self):self.assertEqual(self.J['cost-tight']['summary']['bounds'],[0,0])
    def test_one_dimension(self):self.assertEqual(self.J['one-dimensional']['summary']['bounds'],[Q(1,4)]*2)
    def test_structural(self):self.assertEqual(self.J['structural']['summary']['status'],'infeasible')
    def test_signed_weights(self):self.assertEqual(self.J['polynomial-weights']['summary']['bounds'],[Q(1,4)]*2)
    def test_three_dimensions(self):self.assertEqual(self.J['three-dimensional']['summary']['bounds'],[Q(1,2)]*2)
    def test_serialized(self):
        for k,a in self.J.items():self.assertEqual(canonical(verify_job(json_loads(canonical(a)))),canonical(a['summary']),k)
    def test_witness_outside(self):
        a=copy.deepcopy(self.J['triangle-domain']);a['subproblems']['0']['parameters'][-1]=[1,1]
        with self.assertRaises(ValueError):verify_job(a)
    def test_seed_outside(self):
        with self.assertRaises(ValueError):solve(**(self.M['triangle-domain']|dict(seeds=[[1,1]])))
    def test_invalid_sum(self):
        m=copy.deepcopy(self.M['polynomial-weights']);m['parameter_weights'][0][0]['coefficient']=2
        with self.assertRaises(ValueError):solve(**m)
    def test_invalid_probability(self):
        m=self.M['polynomial-weights']|dict(parameter_weights=[[term((0,0),1),term((1,0),-8)],[term((1,0),8)]],degrees=[1,0])
        with self.assertRaises(ValueError):solve(**m)
    def test_invalid_policy(self):
        a=copy.deepcopy(self.J['interior-quartic']);a['subproblems']['0']['policy'][0]=[2]
        with self.assertRaises(ValueError):verify_job(a)
    def test_invalid_positivity(self):
        a=copy.deepcopy(self.J['triangle-domain']);a['subproblems']['0']['positivity_proofs'][0][0]['terms'][0]['weight']=0
        with self.assertRaises(ValueError):verify_job(a)
    def test_invalid_summary(self):
        a=copy.deepcopy(self.J['interior-quartic']);a['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(a)
    def test_basis_partition(self):
        for x in product([Q(0),Q(1,3),Q(1)],repeat=3):
            w=tensor_weights([2,1,2],x);self.assertEqual(sum(w),1);self.assertTrue(min(w)>=0)
    def test_polynomial_evaluation(self):
        for k in ['interior-quartic','polynomial-weights','cost-tight','three-dimensional']:
            spec,ts,a=prepare_multi(**self.M[k]);J=tuple(range(len(spec['initial'])));c=self.J[k]['subproblems'][','.join(map(str,J))];p=c['policy'];R,C=polynomials(spec,ts,a,p,J)
            for x in product([Q(0),Q(1,3),Q(1)],repeat=len(spec['degrees'])):
                r,z=policy_values(master(spec,[mix(spec,ts,x)],a,J),p);self.assertEqual(r,[evaluate(v,x) for v in R]);self.assertEqual(z,[evaluate(v,x) for v in C])
    def test_tensor_subdivision(self):
        p={(2,1):Q(-3),(0,2):Q(2),(1,0):Q(4)};T=tensor_bernstein(p,2);L,R=tensor_split(T,0)
        for x,y in product([Q(0),Q(1,3),Q(2,3),Q(1)],repeat=2):
            for B,z in [(T,x),(L,x/2),(R,(1+x)/2)]:
                w=tensor_weights(B[0],[x,y]);self.assertEqual(sum(t*v for t,v in zip(w,[B[1][k] for k in indices(B[0])])),evaluate(p,[z,y]))
    def test_polynomial_sos(self):
        p={(1,1):Q(1)};g=[{(0,0):Q(1),(1,0):Q(-1),(0,1):Q(-1)}];x=[Q(1,2)]*2;c=propose_upper(p,g,x,Q(1,4));self.assertIsNotNone(c);self.assertTrue(verify_upper(p,g,[x],c['upper'],c['terms'])['exact'])
    def test_boundary_only(self):
        # No dyadic point belongs to x=1/3; rational seed is indispensable.
        G=[{(1,):Q(1),(0,):Q(-1,3)},{(1,):Q(-1),(0,):Q(1,3)}];p={(1,):Q(1)};v=envelope(p,G,[(Q(1,3),)],32,Q(1,10**6));self.assertEqual(v['lower'],Q(1,3));self.assertGreaterEqual(v['upper'],Q(1,3));self.assertLess(v['upper']-Q(1,3),Q(1,1000))
    def test_box_bounds(self):
        p={(1,1):Q(1),(2,1):Q(-1),(1,2):Q(-1),(2,2):Q(1)};a=envelope(p,[],[(Q(0),Q(0))],0,0);b=envelope(p,[],[(Q(0),Q(0))],4,0);self.assertGreater(a['upper'],b['upper']);self.assertEqual(b['upper'],Q(1,16))
    def test_smooth_and_l2(self):
        from mobs.smooth import smooth_robust
        from mobs.l2 import l2_robust
        m=self.M['interior-quartic'];b={k:v for k,v in m.items() if k not in ('degrees','seeds')};b.update(ambiguity='multidimensional',multi={k:m[k] for k in ('degrees','seeds')},box=[[0,1]],resolution=2,refinement_rounds=2)
        self.assertEqual(verify_job(smooth_robust(**b))['bounds'],[Q(15,256)]*2);self.assertEqual(verify_job(l2_robust(**b))['bounds'],[Q(1,16)]*2)
    def test_probability_certificate(self):
        from mobs.multidimensional_benchmark import jobs
        a=jobs()['multidimensional/squared-kernel'];self.assertEqual(verify_job(a)['bounds'],[Q(1,2)]*2)
        z=copy.deepcopy(a);z['model']['probability_proofs'][0]['terms'][0]['weight']=0
        with self.assertRaises(ValueError):verify_job(z)
    def test_signed_domain(self):
        from mobs.nonrectangular_benchmark import chain
        g=[term((0,0),1),term((1,0),-2)];m=dict(trees=[chain([[[1,0],[1,0]]]),chain([[[0,1],[0,1]]])],g=[[0],[1]],degrees=[1,0],parameter_weights=[g,[term((1,0),2)]],constraints=[g],seeds=[[0,0]],profile=False)
        self.assertEqual(solve(**m)['summary']['bounds'],[Q(1,2)]*2)
        with self.assertRaises(ValueError):solve(**(m|dict(constraints=[])))
    def test_cardinal(self):
        from mobs.robust_cardinal import robust_cardinal_law
        r=verify_job(robust_cardinal_law(dict(kind='multidimensional_robust',**self.M['polynomial-weights'])));self.assertEqual(r['bounds'],[Q(1,4)]*2);self.assertEqual(r['support_limit'],2)

if __name__=='__main__':unittest.main()
