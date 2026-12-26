import copy, unittest
from fractions import Fraction as Q
from itertools import product
from mobs.selection_robust_sequential import *
from mobs.selection_obstruction import selection_job,verify_selection_job

X=[[0],[1]]
def model(p,l):return dict(kernel=p,losses=l)
def pair():return [[model(['3/4','1/4'],[0,1])],[model(['1/4','3/4'],[1,0])]]
def ambiguous():return [r+[model(list(reversed(r[0]['kernel'])),r[0]['losses'])] for r in pair()]
def boxes():return [dict(kernel_lower=['2/3','1/6'],kernel_upper=['5/6','1/3'],loss_lower=[0,1],loss_upper=['1/4',1]),dict(kernel_lower=['1/6','2/3'],kernel_upper=['1/3','5/6'],loss_lower=[1,0],loss_upper=[1,'1/4'])]

class RobustSequential(unittest.TestCase):
    def test_nominal(self):
        z=robust_acquisition(X,pair(),[0],budget=0);self.assertEqual(z['certificate']['upper'],Q(1,4));self.assertTrue(z['certificate']['exact'])
    def test_ambiguity(self):
        z=robust_acquisition(X,ambiguous(),[0],budget=0);self.assertEqual(z['certificate']['upper'],Q(1,2));self.assertTrue(z['certificate']['exact']);self.assertEqual(z,verify_robust_acquisition(X,ambiguous(),[0],z,budget=0))
    def test_budget(self):
        self.assertEqual(robust_acquisition(X,pair(),[1],budget=0)['certificate']['upper'],Q(1,2))
    def test_cost(self):
        self.assertEqual(robust_acquisition(X,pair(),['1/8'],budget=1)['certificate']['upper'],Q(3,8))
    def test_correlated(self):
        self.assertEqual(robust_acquisition([[0,0],[1,1]],pair(),[0,0],budget=0)['certificate']['upper'],Q(1,4))
    def test_box(self):
        z=robust_box_acquisition(X,boxes(),[0],budget=0);self.assertEqual(z['certificate']['upper'],Q(1,3));self.assertTrue(z['certificate']['exact']);self.assertEqual(z,verify_robust_box_acquisition(X,boxes(),[0],z,budget=0))
    def test_vertex(self):
        v=simplex_box_vertices([0,0,0],['1/2','1/2',1]);self.assertEqual(set(map(tuple,v)),{(0,0,1),(0,Q(1,2),Q(1,2)),(Q(1,2),0,Q(1,2)),(Q(1,2),Q(1,2),0)})
    def test_fixed(self):
        self.assertEqual(simplex_box_vertices(['1/2','1/2'],['1/2','1/2']),[[Q(1,2),Q(1,2)]])
    def test_infeasible(self):
        with self.assertRaises(ValueError):simplex_box_vertices([0,0],['1/4','1/4'])
    def test_cap(self):
        with self.assertRaises(ValueError):simplex_box_vertices([0]*5,[1]*5,max_models=5)
        with self.assertRaises(ValueError):robust_acquisition(X,ambiguous(),[0],budget=0,max_models=1)
        with self.assertRaises(ValueError):robust_acquisition(X,pair(),[0],budget=0,max_trees=1)
    def test_loss_regret_extremes(self):
        # For all action mixes on a grid, compare reduction against every corner.
        b=dict(kernel_lower=[1],kernel_upper=[1],loss_lower=[0,1,2],loss_upper=[3,4,5]); ms=box_models([b])[0]
        for a in range(5):
            for c in range(5-a):
                p=[Q(a,4),Q(c,4),Q(4-a-c,4)]
                val=lambda l:sum(x*y for x,y in zip(p,l))-min(l)
                self.assertEqual(max(val(m['losses']) for m in ms),max(val(l) for l in product(*zip(b['loss_lower'],b['loss_upper']))))
    def test_raw(self):
        z=robust_box_acquisition([[]],[dict(kernel_lower=[1],kernel_upper=[1],loss_lower=[1,0],loss_upper=[3,2])],[],budget=0,regret=False);self.assertEqual(z['certificate']['upper'],2)
    def test_tamper(self):
        z=robust_acquisition(X,ambiguous(),[0],budget=0)
        for field in ('worst_models','model_ids','support','nature_support'):
            t=copy.deepcopy(z);t[field]=[]
            with self.assertRaises(ValueError):verify_robust_acquisition(X,ambiguous(),[0],t,budget=0)
        t=copy.deepcopy(z);t['certificate']['upper']=0
        with self.assertRaises(ValueError):verify_robust_acquisition(X,ambiguous(),[0],t,budget=0)
    def test_malformed(self):
        with self.assertRaises(ValueError):robust_acquisition(X,[[model([1,1],[0,1])]], [0],budget=0)
        with self.assertRaises(ValueError):robust_acquisition(X,[[]],[0],budget=0)
    def confidence(self,n):return dict(outcomes=X,counts=[[3*n,n],[n,3*n]],samples=[[[0]*n,[1]*n],[[1]*n,[0]*n]],costs=[0],bound=1,budget=0)
    def test_confidence(self):
        p=self.confidence(1000);z=robust_confidence_acquisition(**p);self.assertEqual(z['confidence'],Q(19,20));self.assertGreaterEqual(z['guaranteed_policy_upper'],Q(1,4));self.assertLess(z['guaranteed_policy_upper'],Q(1,2));self.assertLessEqual(z['true_optimum_interval'][0],Q(1,4));self.assertEqual(z,verify_robust_confidence_acquisition(result=z,**p))
    def test_small_confidence(self):
        z=robust_confidence_acquisition(**self.confidence(1));self.assertEqual(z['true_optimum_interval'][0],0);self.assertEqual(z['guaranteed_policy_upper'],Q(1,2))
    def test_invalid_samples(self):
        p=self.confidence(1);p['samples'][0][0]=[2]
        with self.assertRaises(ValueError):robust_confidence_acquisition(**p)
    def test_confidence_tamper(self):
        p=self.confidence(10);z=robust_confidence_acquisition(**p);z['confidence']=1
        with self.assertRaises(ValueError):verify_robust_confidence_acquisition(result=z,**p)
    def test_dispatch(self):
        for k,p in [('robust_acquisition',dict(outcomes=X,models=ambiguous(),costs=[0],budget=0)),('robust_box',dict(outcomes=X,boxes=boxes(),costs=[0],budget=0)),('robust_confidence',self.confidence(1000))]:
            v=verify_selection_job(selection_job('selection_obstruction_'+k,**p));self.assertEqual(v['exact'],v['certificates'])
    def test_coupled_catalog_not_product(self):
        # The observation reveals which loss vector applies. Breaking the
        # coupling enlarges uncertainty and destroys the guarantee.
        ms=[[model([1,0],[0,1]),model([0,1],[1,0])]]
        z=robust_acquisition(X,ms,[0],budget=0)
        self.assertEqual(z['certificate']['upper'],0)
        b=[dict(kernel_lower=[0,0],kernel_upper=[1,1],loss_lower=[0,0],loss_upper=[1,1])]
        self.assertEqual(robust_box_acquisition(X,b,[0],budget=0)['certificate']['upper'],Q(1,2))
    def test_nested_uncertainty(self):
        tight=[dict(kernel_lower=r[0]['kernel'],kernel_upper=r[0]['kernel'],loss_lower=r[0]['losses'],loss_upper=r[0]['losses']) for r in pair()]
        self.assertEqual(robust_box_acquisition(X,tight,[0],budget=0)['certificate']['upper'],Q(1,4))
        self.assertGreaterEqual(robust_box_acquisition(X,boxes(),[0],budget=0)['certificate']['lower'],Q(1,4))
    def test_adaptive_gate_uncertain_scale(self):
        Y=list(product(range(2),repeat=3));ms=[]
        for i,(g,a,b) in enumerate(Y):
            wrong=int((b if g else a)==0)
            ms.append([model([int(i==j) for j in range(len(Y))],[scale*int(j==wrong) for j in range(2)]) for scale in (50,100)])
        z=robust_acquisition(Y,ms,[1]*3,budget=2,max_trees=100000)
        self.assertEqual(z['certificate']['upper'],2)
        self.assertTrue(z['certificate']['exact'])
        self.assertEqual(z,verify_robust_acquisition(Y,ms,[1]*3,z,budget=2,max_trees=100000))
