import unittest, copy, random
from fractions import Fraction as Q
from itertools import product
from mobs.conditional import conditional_robust as solve
from mobs.conditional_contract import prepare,master,rows,row,max_tv,tv,rebuild
from mobs.verify_conditional import adversary,robust_values,tv_upper
from mobs.verify_expected import policy_values
from mobs.verify import verify_job
from mobs.conditional_benchmark import reveal,correlated,branch_cost
from mobs.dynamic_benchmark import reveal_before
from mobs.expected_benchmark import optional
from mobs.protocol import canonical,json_loads

class ConditionalTests(unittest.TestCase):
    def runmodel(self,trees,**kw):return solve(trees,kw.pop('g',[[0],[1]]),**kw)
    def report(self,*a,**kw):return verify_job(self.runmodel(*a,**kw))
    def test_fixed_correlation(self):self.assertEqual(self.report([correlated(0),correlated(1)],ambiguity='fixed')['bounds'],[0,0])
    def test_rectangular_correlation(self):self.assertEqual(self.report([correlated(0),correlated(1)],ambiguity='rectangular')['bounds'],[Q(1,2)]*2)
    def test_tv_zero(self):self.assertEqual(self.report([reveal()],ambiguity='tv',radius=0)['bounds'],[0,0])
    def test_tv_quarter(self):self.assertEqual(self.report([reveal()],ambiguity='tv',radius='1/4')['bounds'],[Q(1,4)]*2)
    def test_tv_half(self):self.assertEqual(self.report([reveal()],ambiguity='tv',radius='1/2')['bounds'],[Q(1,2)]*2)
    def test_tv_drift(self):self.assertEqual(self.report([reveal_before(Q(1,4))],ambiguity='tv',radius='1/8')['bounds'],[Q(3,8)]*2)
    def test_tv_vector(self):self.assertEqual(self.report([reveal()],g=[[0,0],[1,1]],ambiguity='tv',radius='1/4')['bounds'],[Q(1,2)]*2)
    def test_expected_budget(self):
        r=self.report([optional()],ambiguity='tv',radius='1/4',expected_budget='1/2');self.assertEqual(r['bounds'],[Q(3,8)]*2);self.assertEqual(r['subproblem_reports']['0,1']['expected_cost'],[Q(1,2)]*2)
    def test_budget_infeasible(self):
        r=self.report([branch_cost()],ambiguity='tv',radius='1/4',expected_budget='1/8');self.assertEqual(r['status'],'infeasible');self.assertEqual(r['nominal_bounds'],[Q(1,2)]*2);self.assertEqual(r['subproblem_reports']['0,1']['violation_lower'],Q(1,8))
    def test_budget_tight(self):
        r=self.report([branch_cost()],ambiguity='tv',radius='1/4',expected_budget='1/4');self.assertEqual(r['status'],'optimal');self.assertEqual(r['subproblem_reports']['0,1']['expected_cost'],[Q(1,4)]*2)
    def test_interval(self):self.assertEqual(self.report([reveal()],ambiguity='tv',radius='1/4',rounds=1)['bounds'],[0,Q(1,4)])
    def test_structural(self):self.assertEqual(self.report([reveal()],path_budget=0)['status'],'infeasible')
    def test_profile(self):
        r=self.report([reveal()],ambiguity='tv',radius='1/4');self.assertEqual(r['profile']['levels'][0]['bounds'],[Q(1,4)]*2);self.assertEqual(r['robustness_price'],[[Q(1,4)]*2]*2)
    def test_no_profile(self):self.assertEqual(self.report([reveal()],profile=False)['subfamilies'],1)
    def test_json_roundtrip(self):
        o=self.runmodel([reveal()],ambiguity='tv',radius='1/4');self.assertEqual(canonical(verify_job(json_loads(canonical(o)))),canonical(o['summary']))
    def test_outside_ball(self):
        o=self.runmodel([reveal()],ambiguity='tv',radius='1/4');o['subproblems']['0,1']['witnesses'][-1]=reveal(Q(1,2))
        with self.assertRaises(ValueError):verify_job(o)
    def test_bad_policy(self):
        o=self.runmodel([reveal()],ambiguity='tv',radius='1/4');o['subproblems']['0,1']['policy'][0]=[Q(2)]
        with self.assertRaises(ValueError):verify_job(o)
    def test_bad_summary(self):
        o=self.runmodel([reveal()],ambiguity='tv',radius='1/4');o['summary']['bounds']=[0,0]
        with self.assertRaises(ValueError):verify_job(o)
    def test_bad_dual(self):
        o=self.runmodel([reveal()],ambiguity='tv',radius='1/4');o['subproblems']['0,1']['master']['prior']=[0]*len(o['subproblems']['0,1']['master']['prior'])
        with self.assertRaises(ValueError):verify_job(o)
    def test_missing_subfamily(self):
        o=self.runmodel([reveal()]);del o['subproblems']['0']
        with self.assertRaises(ValueError):verify_job(o)
    def test_structure(self):
        with self.assertRaises(ValueError):self.runmodel([reveal(),optional()])
    def test_invalid_radius(self):
        with self.assertRaises(ValueError):self.runmodel([reveal()],ambiguity='tv',radius='5/4')
    def test_outside_rectangle(self):
        o=self.runmodel([reveal(),reveal(Q(1,2))],ambiguity='rectangular');o['subproblems']['0,1']['witnesses'].append(reveal(Q(3,4)))
        with self.assertRaises(ValueError):verify_job(o)
    def test_tv_greedy_grid(self):
        # Exhaust all rational simplex points of denominator four. The ball has grid vertices.
        grid=[tuple(Q(x,4) for x in a) for a in product(range(5),repeat=3) if sum(a)==4];count=0
        for p in grid:
            for r in [Q(0),Q(1,4),Q(1,2),Q(1)]:
                for v in [(0,1,3),(3,-1,0),(2,2,2)]:
                    z=max_tv(p,v,r);actual=sum(a*b for a,b in zip(z,v));ref=max(sum(a*b for a,b in zip(q,v)) for q in grid if tv(p,q)<=r);self.assertEqual(actual,ref);self.assertEqual(tv_upper(p,v,r),ref);count+=1
        self.assertEqual(count,180)
    def test_rectangular_enumeration(self):
        # 64 deterministic assignments for a 2-stage, 2-state tree; compare fixed policy values.
        spec,ts,a=prepare([correlated(0),correlated(1)],[[0],[1]],ambiguity='rectangular');ss=rows(ts);base=ss[0];keys=[];opts=[]
        for h,node in enumerate(base):
            for name in node['actions']:
                for x in range(2):keys.append((h,name,x));opts.append(sorted(set(row(s,h,name,x) for s in ss)))
        o=self.runmodel([correlated(0),correlated(1)],ambiguity='fixed');p=o['subproblems']['0,1']['policy'];R,C,_=robust_values(spec,ts,a,p,[0,1]);allR=[]
        for u in product(*opts):
            tr=rebuild(base,ss,dict(zip(keys,u)),2);v,c=policy_values(master(spec,[tr],a,[0,1]),p);allR.append(v)
        self.assertEqual(len(allR),64);self.assertEqual(R,[max(v[i] for v in allR) for i in range(2)])
    def test_coupling(self):
        r=self.report([correlated(0),correlated(1)],ambiguity='rectangular');self.assertEqual(r['coupling']['depth'],2);self.assertEqual(r['coupling']['trajectory_tv'],1)
    def test_adversarial_cut_monotonic(self):
        a=self.report([reveal()],ambiguity='tv',radius='1/4',rounds=1);b=self.report([reveal()],ambiguity='tv',radius='1/4',rounds=8);self.assertLess(a['bounds'][0],b['bounds'][0]);self.assertEqual(a['bounds'][1],b['bounds'][1])

if __name__=='__main__':unittest.main()
