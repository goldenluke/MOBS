import copy,itertools,unittest
from fractions import Fraction as Q
from mobs.vector import audit,hypergraph
from mobs.verify import verify_job
from mobs.core import solve
from mobs.vector_contract import norm_facets

class Vector(unittest.TestCase):
    def test_scalar_equivalence(self):
        K=[[Q(3,4),Q(1,4)],[Q(1,4),Q(3,4)],[1,0]];g=[0,2,1];s=[1,2,3]
        v=verify_job(audit(K,[[x] for x in g],s));z=solve(K,g,s);self.assertEqual(v['risk'],[z['D'],z['U']])
    def test_norms(self):
        K=[[1],[1]];g=[[0,0],[2,4]]
        for norm,target in [('l1',3),('linf',2),('polyhedral',3)]:
            z=verify_job(audit(K,g,norm=norm,directions=[[1,0],[0,1],[1,1]] if norm=='polyhedral' else None));self.assertEqual(z['risk'],[target,target])
    def test_norm_span(self):
        with self.assertRaises(ValueError):norm_facets(2,'polyhedral',[[1,0],[2,0]])
    def test_translated_hinge(self):
        F=[[[[1,0],-1],[[-1,0],-1],[[0,0],0]]]*2
        z=verify_job(audit([[1],[1]],[[0,0],[4,0]],facets=F));self.assertEqual(z['risk'],[1,1])
    def test_extremals(self):
        from math import comb
        for r,n in [(1,4),(2,5),(3,5),(4,6)]:
            z=verify_job(hypergraph(n,r,[(T,1) for T in itertools.combinations(range(n),r+1)]));P=[Q(comb(k-1,r),r+1) if k>r else Q(0) for k in range(1,n+1)];self.assertEqual(z['profile'],[[x,x] for x in P]);self.assertEqual(z['envelope'],P);self.assertEqual(z['max_positive_support'],r+1)
    def test_weighted(self):
        z=verify_job(hypergraph(4,2,[((0,1,2),2),((1,2,3),4)],[1,2,1,3]));self.assertEqual(z['density'],[0,0,Q(2,3),Q(6,7)])
    def test_tamper_dual(self):
        x=audit([[1],[1]],[[0,0],[2,4]]);x['certs']['0,1']['z'][0]=tuple(x['certs']['0,1']['z'][0][:-1])+(Q(1,99),)
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_action(self):
        x=audit([[1],[1]],[[0,0],[2,4]]);x['certs']['0,1']['a'][0][0]=99
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_component(self):
        x=audit([[1],[1]],[[0,0],[2,4]]);x['graphs'][-1]['components'][0]['weight']+=1
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_coverage(self):
        x=audit([[1],[1]],[[0,0],[2,4]]);x['graphs'].pop()
        with self.assertRaises(ValueError):verify_job(x)
    def test_tamper_hypergraph(self):
        x=hypergraph(3,2,[((0,1,2),1)]);x['edges'][0]=((0,1,2),2)
        with self.assertRaises(ValueError):verify_job(x)
    def test_global(self):
        z=verify_job(audit([[1],[1]],[[0,0],[2,4]],mode='global'));self.assertEqual(z['risk'],[3,3]);self.assertNotIn('profile',z)
    def test_zero_normalization(self):
        with self.assertRaises(ValueError):audit([[1]],[[0,0]],facets=[[[[1,0],1],[[0,0],0]]])
    def test_interval(self):
        x=audit([[1],[1]],[[0,0],[2,4]],mode='global');c=x['certs']['0,1'];c['a'][0]=[0,0];c['U']=6;z=verify_job(x);self.assertEqual(z['risk'],[3,6]);self.assertEqual(z['exact'],0)
    def test_separable(self):
        z=verify_job(audit([[1]]*3,[[0,0],[1,2],[2,0]],norm='l1'));self.assertEqual(z['separable_proved'],1)
    def test_private_observations(self):
        z=verify_job(audit([[1,0],[0,1]],[[0,0],[2,4]],norm='linf'));self.assertEqual(z['risk'],[0,0])
if __name__=='__main__':unittest.main()
