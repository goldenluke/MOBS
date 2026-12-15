import copy,itertools,unittest
from fractions import Fraction as Q
from mobs.experiments import histogram,repeated,robust,allocation
from mobs.verify_experiments import convolution_histogram
from mobs.verify import verify_job
from mobs.core import solve
from mobs.common import tv,tv_radius

class Iteration(unittest.TestCase):
    def test_histogram_independent(self):
        K=[[Q(1,3),Q(2,3),0],[0,Q(1,2),Q(1,2)]]
        for r in range(1,6):self.assertEqual(histogram(K,r),convolution_histogram(K,r))
    def test_histogram_known(self):
        H,P=histogram([[Q(1,2),Q(1,2)]],2)
        self.assertEqual(H,[(0,2),(1,1),(2,0)]);self.assertEqual(P,[[Q(1,4),Q(1,2),Q(1,4)]])
    def test_repeat_monotonic(self):
        z=repeated([[Q(3,4),Q(1,4)],[Q(1,2),Q(1,2)],[Q(1,4),Q(3,4)]],[0,Q(1,2),1],draws=[1,2,3,4,5]);v=verify_job(z)
        self.assertEqual([x['report']['empirical']['risk'][0] for x in v['items']],[Q(1,3),Q(1,4),Q(1,4),Q(25,112),Q(125,656)])
        self.assertEqual(v['monotonicity_confirmed'],12)
    def test_repeat_tamper(self):
        z=repeated([[1,0],[0,1]],[0,1],draws=[1,2]);z['items'][1]['histograms'][0]=(1,1)
        with self.assertRaises(ValueError):verify_job(z)
    def test_counts_tamper(self):
        z=repeated([[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]],[0,1],draws=[1,2],counts=[[3,1],[1,3]]);z['counts'][0]=[2,2]
        with self.assertRaises(ValueError):verify_job(z)
    def test_product_radius_tamper(self):
        z=repeated([[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)]],[0,1],draws=[1,2],counts=[[300,100],[100,300]]);z['items'][1]['report']['radii']=[0,0]
        with self.assertRaises(ValueError):verify_job(z)
    def test_row_robust(self):
        z=verify_job(robust([[1,0],[1,0],[0,1]],[0,1,2],[1,1,10],radii=[Q(1,100),Q(1,100),Q(1,2)],threshold=Q(2,5)))
        self.assertEqual(z['robust']['risk'],[Q(49,100),Q(1,2)]);self.assertEqual(z['uniform']['risk'],[Q(2,5),Q(3,5)]);self.assertEqual(z['robust']['status'],'above');self.assertEqual(z['uniform']['status'],'inconclusive')
    def test_perturbation_grid(self):
        K=[[Q(3,4),Q(1,4)],[Q(1,2),Q(1,2)],[Q(1,4),Q(3,4)]];g=[0,1,2];s=[1,2,3];R=[Q(1,8)]*3
        v=verify_job(robust(K,g,s,R));L,U=v['robust']['risk']
        for ds in itertools.product([-Q(1,8),0,Q(1,8)],repeat=3):
            H=[[row[0]+d,row[1]-d] for row,d in zip(K,ds)];self.assertTrue(all(t<=r for t,r in zip(tv(K,H),R)));z=solve(H,g,s);self.assertLessEqual(L,z['D']);self.assertLessEqual(z['U'],U)
    def test_allocation_bruteforce(self):
        g=[0,Q(1,2),1];s=[1,2,4];B=20;m=2;z=verify_job(allocation(g,s,m,B));w=[Q(1),Q(1,4),Q(1,4)]
        vals=[max(wi*tv_radius(ni,m,3,Q(1,20)) for wi,ni in zip(w,(a,b,B-a-b))) for a in range(1,B-1) for b in range(1,B-a)]
        self.assertEqual(z['optimal_radius'],min(vals))
    def test_allocation_bad(self):
        z=allocation([0,Q(1,2),1],[1,4,2],m=4,budget=3000);z['allocation']=[1000]*3
        with self.assertRaises(ValueError):verify_job(z)
    def test_zero_span(self):
        z=verify_job(allocation([0,0],budget=10));self.assertEqual(z['optimal_radius'],0)
    def test_histogram_limit(self):
        with self.assertRaises(ValueError):histogram([[Q(1,10)]*10],100)
if __name__=='__main__':unittest.main()
