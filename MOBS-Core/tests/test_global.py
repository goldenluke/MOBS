import copy,unittest
from fractions import Fraction as Q
from mobs.global_capacity import global_capacity
from mobs.verify import verify_job
from mobs.global_contract import LP,root_box,split_box,center,qbounds

class GlobalCapacity(unittest.TestCase):
    I=[[1,0,0],[0,1,0],[0,0,1]];G=[[0,1,0],[0,0,1]];E=[[Q(1,2),Q(1,2)],[1,0],[0,1]]
    def small(self,**kw):return global_capacity([self.I],self.G,2,encoders=[self.E],geometry=False,**kw)
    def test_one_state(self):self.assertEqual(verify_job(global_capacity([self.I],self.G,1))['bounds'],[Q(1,2)]*2)
    def test_identity(self):self.assertEqual(verify_job(global_capacity([self.I],self.G,3))['bounds'],[0,0])
    def test_stochastic_strict(self):
        r=verify_job(self.small(max_nodes=1,deterministic_reference=True));self.assertEqual(r['deterministic_bounds'],[Q(1,2)]*2);self.assertEqual(r['bounds'],[0,Q(1,3)]);self.assertEqual(r['status'],'interval')
    def test_geometry(self):
        r=verify_job(global_capacity([self.I],self.G,2,encoders=[self.E],deterministic_reference=True,max_nodes=1));self.assertEqual(r['bounds'],[Q(1,3)]*2);self.assertEqual(r['deterministic_bounds'],[Q(1,2)]*2);self.assertEqual(r['geometric_lower'],Q(1,3))
    def test_branch(self):
        r=verify_job(self.small(max_nodes=127));self.assertEqual(r['status'],'epsilon_optimal');self.assertGreater(r['bounds'][0],0);self.assertLessEqual(r['gap'],Q(1,100));self.assertGreater(r['nodes'],1)
    def test_phase_one(self):
        r=verify_job(global_capacity([[[1],[1]]],[[0,1]],1,beta=0,max_nodes=1));self.assertEqual(r['status'],'infeasible');self.assertEqual(r['phase_one_duals'],1)
    def test_structural(self):
        r=verify_job(global_capacity([self.I],self.G,2,beta=0));self.assertEqual(r['status'],'infeasible');self.assertEqual(r['structural_groups'],3)
    def test_phase_swap(self):
        P=[[[1,0],[0,1]],[[0,1],[1,0]]];r=verify_job(global_capacity(P,[[0,1]],2,objective='obstruction',alpha=0,beta=0));self.assertEqual(r['bounds'],[Q(1,2)]*2)
    def test_degradation(self):
        P=[[[1,0],[0,1]],[[0,1],[1,0]]];r=verify_job(global_capacity(P,[[0,1]],1,objective='obstruction',alpha='1/2',beta='1/2'));self.assertEqual(r['bounds'],[0,0])
    def test_zero_span(self):self.assertEqual(verify_job(global_capacity([self.I],[[3,3,3]],2))['bounds'],[0,0])
    def test_weighted(self):
        r=verify_job(global_capacity([[[1],[1]]],[[0,3]],1,scales=[[1,2]]));self.assertEqual(r['bounds'],[1,1])
    def test_invalid(self):
        for kw in ({'states':0},{'beta':-1},{'objective':'bad'},{'max_nodes':0},{'tolerance':-1}):
            args=dict(phases=[self.I],functions=self.G,states=2);args.update(kw)
            with self.assertRaises(ValueError):global_capacity(**args)
    def test_negative_dual(self):
        o=self.small(max_nodes=1);o['nodes']['R']['dual']=[[0,-1]]
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_lower(self):
        o=self.small(max_nodes=1);o['nodes']['R']['lower']=1
        with self.assertRaises(ValueError):verify_job(o)
    def test_missing_branch(self):
        o=self.small(max_nodes=3);del o['nodes']['R1']
        with self.assertRaises(ValueError):verify_job(o)
    def test_invalid_split(self):
        o=self.small(max_nodes=3);o['nodes']['R']['split'][1]=0
        with self.assertRaises(ValueError):verify_job(o)
    def test_false_infeasible(self):
        o=self.small(max_nodes=1);o['nodes']['R']['kind']='infeasible'
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_phase_one(self):
        o=global_capacity([[[1],[1]]],[[0,1]],1,beta=0,max_nodes=1);o['nodes']['R']['phase_one']=[]
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_structure(self):
        o=global_capacity([self.I],self.G,2,beta=0);o['structure']['groups']=[[0],[1,2]]
        with self.assertRaises(ValueError):verify_job(o)
    def test_fake_encoder(self):
        o=self.small(max_nodes=1);o['candidates'][0]['E'][0]=[1,1]
        with self.assertRaises(ValueError):verify_job(o)
    def test_reference_coverage(self):
        o=self.small(max_nodes=1,deterministic_reference=True);o['candidates'].pop(4)
        with self.assertRaises(ValueError):verify_job(o)
    def test_false_summary(self):
        o=self.small(max_nodes=1);o['status']='optimal'
        with self.assertRaises(ValueError):verify_job(o)
    def test_rational_box_dual(self):
        # min x s.t. x>=1/3. Any nonnegative multiplier is a valid lower bound.
        p=LP();x=p.var(0,1,1);p.le([(x,-1)],-Q(1,3));self.assertEqual(p.lower([1]),Q(1,3));self.assertLessEqual(p.lower([Q(99,100)]),Q(1,3))
    def test_box_bounds(self):
        b=root_box(1,2);a,c=split_box(b,0,Q(1,4));self.assertEqual(qbounds([[[1]]],a,2),[[[(0,Q(1,4)),(Q(3,4),1)]]]);self.assertEqual(sum(center(c,2)[0]),1)
