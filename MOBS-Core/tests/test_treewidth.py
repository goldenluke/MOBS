import unittest,random,copy
from itertools import combinations
from fractions import Fraction as Q
from mobs.treewidth_profile import treewidth_density_profile as tw,verify_treewidth_profile,contract
from mobs.treewidth_transfer import treewidth_vector_profile,treewidth_witness_profile,realization,verify_treewidth_witness
from mobs.sparse_robust import sparse_robust_profile as sp,run_model,verify_sparse_robust,restrict,hull_check
from mobs.treewidth_benchmark import sparse_models,path_edges,mixtures
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job

def exhaustive(n,E,W):
    out=[];best=Q(0)
    for k in range(1,n+1):
        for J in combinations(range(n),k):
            z=set(J);best=max(best,sum(Q(w) for T,w in E if set(T)<=z)/sum(Q(W[i]) for i in J))
        out.append(best)
    return out

class TreewidthTests(unittest.TestCase):
    def test_random_exhaustive(self):
        rng=random.Random(16018)
        for t in range(32):
            n=rng.randint(2,8);E=[]
            for r in (1,2,3):
                for T in combinations(range(n),r):
                    if rng.random()<.19:E.append((T,Q(rng.randint(0,5),rng.randint(1,3))))
            W=[Q(rng.randint(1,5),rng.randint(1,3)) for _ in range(n)] if t%2 else [1]*n
            self.assertEqual(tw(n,E,W)['summary']['levels'],exhaustive(n,E,W))
    def test_path_scale(self):
        n=120;r=tw(n,path_edges(n))['summary'];self.assertEqual(r['treewidth_upper'],1);self.assertEqual(r['levels'],[Q(k-1,k) for k in range(1,n+1)]);self.assertEqual(r['dp_calls_verifier'],1)
    def test_cycle(self):
        n=20;r=tw(n,path_edges(n)+[((0,n-1),1)])['summary'];self.assertEqual(r['treewidth_upper'],2);self.assertEqual(r['levels'],[Q(k-1,k) for k in range(1,n)]+[Q(1)])
    def test_triples(self):
        n=20;r=tw(n,[((i,i+1,i+2),1) for i in range(n-2)])['summary'];self.assertEqual(r['treewidth_upper'],2);self.assertEqual(r['levels'],[Q(max(k-2,0),k) for k in range(1,n+1)])
    def test_disconnected(self):
        E=[((0,1,2),3),((3,4),2),((5,),1)];W=[1,2,1,3,1,2,1];self.assertEqual(tw(7,E,W)['summary']['levels'],exhaustive(7,E,W))
    def test_empty(self):self.assertEqual(tw(4,[])['summary']['levels'],[0]*4)
    def test_singleton(self):self.assertEqual(tw(1,[((0,),Q(3,4))],[Q(3,2)])['summary']['levels'],[Q(1,2)])
    def test_supplied(self):self.assertEqual(tw(4,path_edges(4),bags=[[0,1],[1,2],[2,3]],links=[[0,1],[1,2]])['summary']['levels'][-1],Q(3,4))
    def test_bad_running_intersection(self):
        with self.assertRaises(ValueError):tw(3,[],bags=[[0,1],[1,2],[0,2]],links=[[0,1],[1,2]])
    def test_bad_edge_coverage(self):
        with self.assertRaises(ValueError):tw(3,[((0,2),1)],bags=[[0,1],[1,2]],links=[[0,1]])
    def test_bad_tree(self):
        with self.assertRaises(ValueError):tw(4,[],bags=[[0],[1],[2],[3]],links=[[0,1],[1,2],[0,2]])
    def test_bad_weights(self):
        with self.assertRaises(ValueError):tw(2,[((0,1),-1)])
        with self.assertRaises(ValueError):tw(2,[],[0,1])
    def test_bad_witness(self):
        j=tw(5,path_edges(5));j['levels'][2]['witness']=[0,2,4]
        with self.assertRaises(ValueError):verify_treewidth_profile(j)
    def test_bad_summary(self):
        j=tw(5,path_edges(5));j['summary']['treewidth_upper']=0
        with self.assertRaises(ValueError):verify_treewidth_profile(j)
    def test_roundtrip(self):
        j=tw(5,path_edges(5),[1,2,3,4,5]);self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))
    def test_realization(self):
        from mobs.vector import hypergraph
        E=[((0,1,2),Q(2,3)),((1,2,3),Q(4,3))];W=[1,2,1,1];j=treewidth_vector_profile(4,2,E,W);v=verify_job(hypergraph(4,2,E,W));self.assertEqual(j['summary']['levels'],v['density']);m=realization(j);self.assertTrue(all(sum(row)==1 and min(row)>=0 for row in m['K']))
    def test_wrong_uniform(self):
        with self.assertRaises(ValueError):treewidth_vector_profile(4,2,path_edges(4))
    def test_robust_packing(self):
        from mobs.robust_cardinal import robust_cardinal_law
        from mobs.robust_cardinal_benchmark import models
        s=robust_cardinal_law(models()['star-global-only']);j=treewidth_witness_profile(s);self.assertGreater(j['summary']['levels'][1]['density_lower'],0);self.assertEqual(verify_job(j),j['summary'])
        j['density']['edges']=[]
        with self.assertRaises(ValueError):verify_treewidth_witness(j)
    def test_budget_packing(self):
        from mobs.robust_cardinal import robust_cardinal_law
        from mobs.robust_cardinal_benchmark import models
        j=treewidth_witness_profile(robust_cardinal_law(models()['budget-correction']));self.assertGreaterEqual(j['summary']['budget_shift'],0)
    def test_coupling_packing(self):
        from mobs.coupling import optimal_witness_coupling
        from mobs.coupling_benchmark import tilt_control
        j=treewidth_witness_profile(optimal_witness_coupling(model=tilt_control()));self.assertTrue(j['summary']['levels'][-1]['lower']<=Q(1,2))

class SparseRobustTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.m=sparse_models()
    def test_scale(self):
        r=sp(self.m['vector-fixed-30'])['summary'];self.assertEqual(r['solves'],31);self.assertEqual(r['critical_order'],[2,2]);self.assertEqual(r['levels'][0]['bounds'],[Q(28,29)]*2)
    def test_rank_one(self):self.assertEqual(sp(self.m['vector-rank-one'])['summary']['solves'],1)
    def test_tv(self):
        r=sp(self.m['tv-vector-12'])['summary'];self.assertEqual(r['bounds'],[Q(1,2)]*2);self.assertEqual(r['solves'],1)
    def test_full_comparisons(self):
        for k in ('rectangle','persistent','segment','multidimensional','wasserstein','kl-interval','smooth-vector','l2-algebraic','l2-robust','budget-conflict','budget-heterogeneous','structural'):
            m=self.m[k];a=sp(m)['summary'];b=run_model(m['kind'],{x:y for x,y in m.items() if x!='kind'}|{'profile':True})['summary']['profile']['levels']
            for x,y in zip(a['levels'],b):
                if x['status']=='infeasible':self.assertEqual(y['status'],'infeasible',k)
                elif y['status']=='infeasible':self.assertIsNone(x['bounds'][1],k)
                else:
                    l,u=x['bounds'];p,q=y['bounds'];self.assertTrue(q is None or l<=q,k);self.assertTrue(u is None or p<=u,k)
                    if y['status']=='optimal' and x['status']=='optimal':self.assertEqual(l,p,k)
    def test_infinite(self):
        r=sp(self.m['infinite-tv'])['summary'];self.assertEqual(r['bounds'],[Q(1)]*2);self.assertEqual(r['critical_order'],[2,2])
    def test_infeasible(self):self.assertEqual(sp(self.m['budget-conflict'])['summary']['infeasibility_order'],[2,2])
    def test_structural(self):self.assertEqual(sp(self.m['structural'])['summary']['solves'],1)
    def test_limits(self):
        r=sp(self.m['vector-fixed-30'],max_solves=1,max_candidates=1)['summary'];self.assertEqual(r['solves'],1);self.assertEqual(r['levels'][0]['status'],'interval');self.assertEqual(r['levels'][-1]['status'],'optimal')
    def test_hull_budget(self):
        j=sp(self.m['budget-heterogeneous']);self.assertGreaterEqual(len(j['summary']['hull_representatives']),2)
    def test_hull_tamper(self):
        j=sp(self.m['vector-fixed-30'],max_solves=1);j['hull']['0']={'29':1}
        with self.assertRaises(ValueError):verify_sparse_robust(j)
    def test_summary_tamper(self):
        j=sp(self.m['vector-fixed-30'],max_solves=1);j['summary']['saturation_cap']=1
        with self.assertRaises(ValueError):verify_sparse_robust(j)
    def test_restriction_tamper(self):
        j=sp(self.m['rectangle']);k=next(iter(j['subproblems']));j['subproblems'][k]['model']['gamma']=1
        with self.assertRaises(ValueError):verify_sparse_robust(j)
    def test_reuse(self):
        j=sp(self.m['rectangle']);z=sp(global_job=j['global_job']);self.assertEqual(j['summary'],z['summary'])
    def test_roundtrip(self):
        j=sp(self.m['rectangle']);self.assertEqual(canonical(verify_job(json_loads(canonical(j)))),canonical(j['summary']))

if __name__=='__main__':unittest.main()
