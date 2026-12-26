import unittest,copy,json,random
from fractions import Fraction as Q
from itertools import product
from mobs.joint_structural_benchmark import *
from mobs.joint_structural_contract import Game,plans,lp_summary,iid_summary
from mobs.protocol import canonical
from mobs.verify import verify_job

class JointStructuralTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.r={k.split('/',1)[1]:verify_job(j) for k,j in cls.jobs.items()}
    def eq(self,k,v,field='bounds'):self.assertEqual(self.r[k][field],[Q(v)]*2)
    def test_reveal(self):self.eq('reveal',0)
    def test_open_loop(self):self.eq('open-loop','1/4')
    def test_hidden(self):self.eq('hidden','1/4')
    def test_reset_average(self):self.eq('reset-average',0)
    def test_reset_hidden(self):self.eq('reset-hidden','1/4')
    def test_reset_conditional(self):self.eq('reset-conditional','1/4')
    def test_reset_discounted(self):self.eq('reset-discounted','1/6')
    def test_block_reset(self):self.eq('block-reset','1/4');self.assertEqual(self.r['block-reset']['boundary_states'],[(0,0)])
    def test_block_nonreset(self):self.assertEqual(self.r['block-nonreset']['bounds'],[Q(3,16),Q(3,4)])
    def test_marginal(self):self.eq('flip-marginal','1/4')
    def test_stationary(self):self.eq('flip-stationary','1/4')
    def test_conditional(self):self.eq('flip-conditional','1/4')
    def test_iid(self):self.eq('flip-iid','1/4')
    def test_factor(self):self.eq('flip-factor','1/4','cooperative')
    def test_shared(self):self.eq('flip-shared',0)
    def test_anticorrelation(self):self.eq('flip-anticorrelation',0)
    def test_gain_risk(self):self.eq('flip-gain-risk','1/4')
    def test_tail(self):self.eq('flip-tail','1/8')
    def test_cooperative(self):self.eq('flip-marginal',0,'cooperative')
    def test_pure(self):self.eq('flip-marginal','1/2','pure_minimax')
    def test_informed_convex(self):self.eq('flip-marginal','1/4','informed')
    def test_nonconvex_minimax(self):self.eq('nonconvex-fine','1/6')
    def test_nonconvex_informed(self):self.eq('nonconvex-fine','1/12','informed')
    def test_nonconvex_pure(self):self.eq('nonconvex-fine','1/3','pure_minimax')
    def test_nonconvex_cooperative(self):self.eq('nonconvex-fine',0,'cooperative')
    def test_nonconvex_factor(self):self.eq('nonconvex-factor','1/12')
    def test_nonconvex_temporal(self):self.eq('nonconvex-marginal','1/6','informed')
    def test_nonconvex_reset(self):self.eq('nonconvex-reset','1/6')
    def test_refinement(self):self.assertLess(self.r['nonconvex-fine']['informed'][1],self.r['nonconvex-coarse']['informed'][1])
    def test_discounted(self):self.assertEqual(self.r['discounted-2']['bounds'],[0,Q(1,4)]);self.assertEqual(self.r['discounted-3']['bounds'],[Q(1,8),Q(1,4)])
    def test_profile(self):self.assertEqual(self.r['profile']['levels'],[[0,0],[0,0],[Q(1,2)]*2]);self.assertEqual(self.r['profile']['collective_excess'],[Q(1,2)]*2)
    def test_policy_tree_count(self):self.assertEqual(len(plans(2,2,2,False,None)),8);self.assertEqual(len(plans(2,2,2,True,None)),4)
    def test_joint_private_histories(self):
        M,W,I=reveal();W[1]=copy.deepcopy(W[0]);I=[1]+[0]*8
        j=joint_structural(M,W,I,2);self.assertEqual(verify_job(j)['policy_count'],64);self.assertEqual(verify_job(j)['bounds'],[0,0])
    def test_point_polynomial_independent(self):
        g=Game(self.jobs['joint/nonconvex-fine']['model']);rng=random.Random(43)
        for i in range(20):
            t=Q(rng.randrange(21),20);q=g.law(((1-t,t),));d=q[1]+q[2];r=g.values(((1-t,t),));self.assertEqual(set(r),{d*d/3,(1-d)**2/3})
    def test_bernstein_enclosure(self):
        g=Game(self.jobs['joint/nonconvex-fine']['model']);w=[Q(1,len(g.P))]*len(g.P)
        for cell in g.cells(['']):
            l,h,u=g.cell_ranges(cell,w)
            for t in [Q(i,7) for i in range(8)]:
                p=(tuple((1-t)*x+t*y for x,y in zip(*cell[0])),);r=g.values(p);self.assertTrue(all(a<=x<=b for a,x,b in zip(l,r,h)));self.assertLessEqual(dot(w,r),u)
    def test_factor_cover_multidimensional(self):
        # Two variable independent groups: four response contexts.
        M,W,I=flip();M=binary(4);W[1]['contexts']=[[2]]*3
        j=joint_structural(M,W,I,2,mode='factored_iid',groups=[[0,1],[2,3]],depth=2);r=verify_job(j);self.assertLessEqual(r['bounds'][0],Q(1,4));self.assertGreaterEqual(r['bounds'][1],Q(1,4))
    def test_negative_table(self):
        M,W,I=flip();C=[[-1,-1]]*9;r=verify_job(joint_structural_discounted(M,W,I,2,objective='table',cost_table=C));self.assertEqual(r['bounds'],[-1,-1])
    def test_reset_reject(self):
        with self.assertRaises(ValueError):joint_structural_reset_average(*nonreset(),2)
    def test_stationary_reset_reject(self):
        with self.assertRaises(ValueError):joint_structural_reset_average(*flip(),2,mode='stationary')
    def test_factor_cross_constraint(self):
        with self.assertRaises(ValueError):joint_structural(*flip(),2,mode='factored_iid',groups=[[0],[1]],constraints=[constraint(0)])
    def test_invalid_groups(self):
        with self.assertRaises(ValueError):joint_structural(*flip(),2,mode='factored_iid',groups=[[0],[0]])
    def test_invalid_transition(self):
        M,W,I=flip();W[0]['next'][0]=[[[1,9],[2,0]]]*2
        with self.assertRaises(ValueError):joint_structural(M,W,I,2)
    def test_policy_limit(self):
        with self.assertRaises(ValueError):plans(4,4,4,False,None)
    def test_tamper_prior(self):
        j=copy.deepcopy(self.jobs['joint/flip-marginal']);j['certificate']['prior']=[0]*len(j['certificate']['prior'])
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_cover(self):
        j=copy.deepcopy(self.jobs['joint/nonconvex-fine']);j['certificate']['splits'].remove('')
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_per_policy(self):
        j=copy.deepcopy(self.jobs['joint/flip-marginal']);j['certificate']['minimum'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=copy.deepcopy(self.jobs['joint/profile']);j['subproblems'].pop('0')
        with self.assertRaises((ValueError,KeyError)):verify_job(j)
    def test_tamper_summary(self):
        j=copy.deepcopy(self.jobs['joint/nonconvex-fine']);j['summary']['informed']=[0,0]
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_block(self):
        j=copy.deepcopy(self.jobs['joint/block-nonreset']);j['summary']['boundary_states']=[]
        with self.assertRaises(ValueError):verify_job(j)
    def test_json_roundtrip(self):
        for k,j in self.jobs.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(verify_job(j)))
