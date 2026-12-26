import copy,unittest,itertools
from fractions import Fraction as Q
from mobs.adaptive import adaptive
from mobs.adaptive_benchmark import branch_tree,choice_tree,dependent_tree,leaf,test,action,jobs
from mobs.adaptive_contract import contract,flatten,fixed_schedules
from mobs.verify_adaptive import evaluate
from mobs.verify import verify_job

class Adaptive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.jobs=jobs();cls.control=cls.jobs['adaptive/context-budget-2']
    def test_context(self):
        r=verify_job(self.control);self.assertEqual(r['bounds'],[0,0]);self.assertEqual(r['open_loop_bounds'],[Q(1,4)]*2);self.assertEqual(r['adaptivity_gain'],[Q(1,4)]*2)
    def test_budget_monotone(self):
        self.assertEqual([verify_job(self.jobs[f'adaptive/context-budget-{b}'])['bounds'][0] for b in range(3)],[Q(1,2),Q(1,2),0])
    def test_price(self):
        self.assertEqual([verify_job(self.jobs[f'adaptive/context-cost-{b}'])['bounds'][0] for b in ['1/16','1/4','1']],[Q(1,8),Q(1,2),Q(1,2)])
    def test_expected_cost(self):self.assertEqual(verify_job(self.control)['expected_cost'],[2]*4)
    def test_randomized(self):self.assertEqual(verify_job(self.jobs['adaptive/randomized-choice'])['bounds'],[Q(1,3)]*2)
    def test_dependent(self):self.assertEqual(verify_job(self.jobs['adaptive/dependent'])['bounds'],[Q(3,16)]*2)
    def test_scales(self):
        r=verify_job(self.jobs['adaptive/heterogeneous']);self.assertEqual(r['bounds'],[Q(111,400)]*2);self.assertEqual(r['adaptivity_gain'],[Q(77,5200)]*2)
    def test_stop(self):self.assertEqual(verify_job(self.jobs['adaptive/stop-only'])['bounds'],[1,1])
    def test_tamper_prior(self):
        o=copy.deepcopy(self.control);o['certificate']['prior']=[1,1,0,0]
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_policy(self):
        o=copy.deepcopy(self.control);o['certificate']['policy'][0]['act']['probe']=2
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_bellman(self):
        o=copy.deepcopy(self.control);o['certificate']['evaluation']['bellman'][0]=1
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_schedule(self):
        o=copy.deepcopy(self.control);o['open_loop']['schedules'].pop()
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_kernel(self):
        o=copy.deepcopy(self.control);o['tree']['actions']['probe']['outcomes'][0]['p'][0]=Q(1,2)
        with self.assertRaises(ValueError):verify_job(o)
    def test_forced_over_budget(self):
        with self.assertRaises(ValueError):adaptive({'stop':False,'actions':{'A':test([1,0],2)}},[0,1],budget=1)
    def test_forced_continuation(self):
        t={'stop':False,'actions':{'A':test([1,0],2)}};r=verify_job(adaptive(t,[0,1],budget=2,gamma=Q(1,4),compare_open_loop=True));self.assertEqual(r['bounds'],[Q(1,2)]*2);self.assertEqual(r['expected_cost'],[2,2])
    def test_no_common_schedule(self):
        t={'stop':False,'actions':{'p':action(0,([1,0],{'stop':False,'actions':{'A':test([1,0])}}),([0,1],{'stop':False,'actions':{'B':test([1,0])}}))}}
        self.assertEqual(verify_job(adaptive(t,[0,1],budget=1))['bounds'],[0,0]);self.assertEqual(fixed_schedules(contract(t,[0,1],None,1,0)[1]),[])
        with self.assertRaises(ValueError):adaptive(t,[0,1],budget=1,compare_open_loop=True)
    def test_interval(self):
        o=copy.deepcopy(self.jobs['adaptive/stop-only']);_,t,g,s,b,gamma=contract(o['tree'],o['g'],o['s'],o['budget'],o['gamma']);c=o['certificate'];c['prior']=[1,0];c['evaluation']=evaluate(flatten(t,len(g)),g,s,gamma,c['policy'],c['prior']);r=verify_job(o);self.assertEqual(r['status'],'interval');self.assertEqual(r['bounds'],[0,1])
    def test_bellman_vs_pure_enumeration(self):
        # Independent direct enumeration of conditional statewise risk vectors for pure plans.
        def vectors(t,g,s,gamma):
            n=len(g);out=[]
            if t['stop']:out.extend(tuple(abs(x-y)/z for y,z in zip(g,s)) for x in sorted(set(g)))
            for a in t['actions'].values():
                for children in itertools.product(*(vectors(o['next'],g,s,gamma) for o in a['outcomes'])):
                    out.append(tuple(gamma*a['cost']+sum(o['p'][i]*r[i] for o,r in zip(a['outcomes'],children)) for i in range(n)))
            return out
        for name in ['adaptive/randomized-choice','adaptive/heterogeneous','adaptive/context-budget-2']:
            o=self.jobs[name];_,t,g,s,b,gamma=contract(o['tree'],o['g'],o['s'],o['budget'],o['gamma']);c=o['certificate'];V=vectors(t,g,s,gamma);p=c['prior'];self.assertEqual(min(sum(a*b for a,b in zip(p,r)) for r in V),c['evaluation']['D'])
            if name=='adaptive/randomized-choice':self.assertEqual(min(max(r) for r in V),1)
    def test_depth_six(self):
        t=leaf()
        for _ in range(6):t={'stop':False,'actions':{'a':action(0,([1,1],t))}}
        self.assertEqual(verify_job(adaptive(t,[0,1],budget=0,compare_open_loop=True))['bounds'],[Q(1,2)]*2)
    def test_zero_probability_structural_prune(self):
        t={'actions':{'a':action(0,([1,1],leaf()),([0,0],{'stop':False,'actions':{'b':test([1,0],2)}}))}}
        self.assertEqual(verify_job(adaptive(t,[0,1],budget=1))['nodes'],1)
