import copy,itertools,unittest
from fractions import Fraction as Q
from mobs.dynamic import dynamic
from mobs.dynamic_contract import contract,structure,lift_static
from mobs.dynamic_benchmark import jobs,wait,reveal_before,reveal_after,leaf,moving_context
from mobs.adaptive_benchmark import dependent_tree,branch_tree
from mobs.adaptive import adaptive
from mobs.verify import verify_job
from mobs.verify_dynamic import evaluate

class Dynamic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs()
    def report(self,k):return verify_job(self.jobs['dynamic/'+k])
    def test_timing(self):
        for e in (Q(0),Q(1,4),Q(1,2)):
            self.assertEqual(self.report('observe-before-'+str(e))['bounds'],[e,e]);self.assertEqual(self.report('observe-after-'+str(e))['bounds'],[0,0])
    def test_information_ages(self):self.assertEqual(self.report('forced-reset')['bounds'],[Q(1,2)]*2)
    def test_stop(self):self.assertEqual(self.report('optional-reset')['bounds'],[0,0]);self.assertEqual(self.report('optional-reset')['expected_cost'],[1,1])
    def test_known_initial(self):self.assertEqual(self.report('known-initial-forced-drift')['bounds'],[Q(1,4)]*2);self.assertEqual(self.report('known-initial-stop')['bounds'],[0,0])
    def test_moving(self):
        r=self.report('moving-context');self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['open_loop_bounds'],[Q(1,4)]*2);self.assertEqual(r['adaptivity_gain'],[Q(1,4)]*2)
    def test_penalty(self):self.assertEqual(self.report('moving-context-penalized')['bounds'],[Q(1,8)]*2)
    def test_static_embedding(self):
        for t,g,s,b,gamma in [(dependent_tree(),[0,3],[2,5],2,Q(1,20)),(branch_tree(),[0,1,0,1],None,2,0)]:
            a=verify_job(adaptive(t,g,s,budget=b,gamma=gamma,compare_open_loop=True));d=verify_job(dynamic(lift_static(t,len(g)),g,s,budget=b,gamma=gamma,compare_open_loop=True))
            for k in ['bounds','open_loop_bounds','adaptivity_gain']:self.assertEqual(a[k],d[k])
    def test_control(self):self.assertEqual(self.report('controlled-reset')['bounds'],[Q(1,8)]*2);self.assertEqual(self.report('controlled-reset')['risk'],[0,0])
    def test_initial_mixture(self):self.assertEqual(self.report('initial-mixture')['bounds'],[Q(1,3)]*2)
    def test_over_budget(self):self.assertEqual(self.report('over-budget')['status'],'infeasible')
    def test_no_common(self):self.assertEqual(self.report('no-common-schedule')['open_loop_status'],'infeasible')
    def test_invalid_kernel(self):
        for x in [-1,2]:
            t=reveal_before(Q(1,4));t['actions']['observe-and-transition']['outcomes'][0]['M'][0][0]=x
            with self.assertRaises(ValueError):dynamic(t,[0,1],budget=1)
    def test_initial_invalid(self):
        with self.assertRaises(ValueError):dynamic(leaf(),[0,1],initial=[[1,1]])
    def test_tamper(self):
        for field,val in [('prior',[1,1,1,1]),('policy',[])]:
            o=copy.deepcopy(self.jobs['dynamic/moving-context']);o['certificate'][field]=val
            with self.assertRaises(ValueError):verify_job(o)
        o=copy.deepcopy(self.jobs['dynamic/moving-context']);o['certificate']['evaluation']['bellman'][0]=1
        with self.assertRaises(ValueError):verify_job(o)
        o=copy.deepcopy(self.jobs['dynamic/moving-context']);o['open_loop']['schedules'].pop()
        with self.assertRaises(ValueError):verify_job(o)
        o=copy.deepcopy(self.jobs['dynamic/over-budget']);o['budget']=1
        with self.assertRaises(ValueError):verify_job(o)
    def test_interval(self):
        o=dynamic(leaf(),[0,1]);_,t,g,s,I,b,gamma=contract(o['tree'],o['g'],o['s'],o['initial'],o['budget'],o['gamma']);c=o['certificate'];c['prior']=[1,0];c['evaluation']=evaluate(structure(t),g,s,I,gamma,c['policy'],c['prior']);r=verify_job(o);self.assertEqual(r['bounds'],[0,Q(1,2)]);self.assertEqual(r['status'],'interval')
    def test_bellman_enumeration(self):
        # Enumerate pure policy vectors using direct conditional expectations, independent of LP and mass recursion.
        def vectors(t,g,s,gamma):
            n=len(g);out=[]
            if t['stop']:out.extend(tuple(abs(x-y)/z for y,z in zip(g,s)) for x in sorted(set(g)))
            for a in t['actions'].values():
                for ch in itertools.product(*(vectors(o['next'],g,s,gamma) for o in a['outcomes'])):
                    out.append(tuple(gamma*a['cost']+sum(sum(w*v for w,v in zip(o['M'][i],r)) for o,r in zip(a['outcomes'],ch)) for i in range(n)))
            return out
        for name in ['observe-before-1/4','controlled-reset','moving-context','static-embedding']:
            o=self.jobs['dynamic/'+name];_,t,g,s,I,b,gamma=contract(o['tree'],o['g'],o['s'],o['initial'],o['budget'],o['gamma']);c=o['certificate'];p=c['prior'];w=[sum(p[i]*I[i][j] for i in range(len(I))) for j in range(len(g))];self.assertEqual(min(sum(a*b for a,b in zip(w,v)) for v in vectors(t,g,s,gamma)),c['evaluation']['D'])
    def test_budget_monotone(self):
        vals=[verify_job(dynamic(moving_context(),[0,1,0,1],budget=b))['bounds'][0] for b in range(3)];self.assertEqual(vals,[Q(1,2),Q(1,2),0])
    def test_zero_branch_structural(self):
        t={'stop':False,'actions':{'a':{'cost':0,'outcomes':[{'M':[[1,0],[0,1]],'next':leaf()},{'M':[[0,0],[0,0]],'next':wait(0)}]}}};self.assertEqual(verify_job(dynamic(t,[0,1],budget=0))['status'],'infeasible')
if __name__=='__main__':unittest.main()
