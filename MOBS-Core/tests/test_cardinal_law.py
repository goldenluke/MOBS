import copy,unittest
from fractions import Fraction as Q
from mobs.cardinal_law import cardinal_law
from mobs.cardinal_benchmark import jobs,rank_one_menu
from mobs.verify import verify_job
from mobs.verify_cardinal_law import ratio,separated_ratio,balanced_edges,couple,affine_hull,effective_dimension,plan_count,plans
from mobs.protocol import canonical,json_loads
from mobs.dynamic_contract import lift_static

class CardinalLaw(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs=jobs();cls.R={k:verify_job(v) for k,v in cls.jobs.items()}
    def r(self,k):return self.R['cardinal-law/'+k]
    def w(self,k):
        r=self.r(k);return r['witnesses'][','.join(map(str,range(r['scenario_count'])))]
    def test_even_threshold(self):
        for n in (4,6):
            r=self.r('collision-'+str(n));self.assertEqual(r['plan_count'],n//2);self.assertEqual(r['critical_order'],[n,n]);self.assertEqual([x['bounds'] for x in r['levels']],[[0,0]]*(n-1)+[[Q(1,n)]*2]);self.assertEqual(self.w('collision-'+str(n))['size_weights'],{str(n):Q(1,n)})
    def test_odd_threshold(self):
        r=self.r('collision-5-odd');self.assertEqual(r['plan_count'],3);self.assertEqual([x['bounds'] for x in r['levels']],[[0,0]]*4+[[Q(1,5)]*2])
    def test_static_law(self):
        r=self.r('star-5');self.assertEqual(r['plan_count'],1);self.assertEqual([a['binomial'] for a in r['laws'] if a['ell']==5],[Q(k,8) for k in range(5)])
    def test_coupled_improvement(self):
        r=self.r('menu-6');a=next(a for a in r['laws'] if (a['k'],a['ell'])==(2,6));self.assertEqual((a['binomial'],a['coupled'],a['explicit'],a['restricted_bayes']),(0,Q(7,32),Q(5,9),Q(2,3)))
    def test_cost_singletons(self):self.assertEqual(self.w('moving-context')['bayes'],Q(1,8))
    def test_dynamic_singletons(self):self.assertEqual(self.w('aging')['size_weights'],{'1':Q(1,4)})
    def test_helly_effective(self):
        r=self.r('menu-6');self.assertEqual((r['policy_dimension'],r['effective_dimension'],r['helly_order'],r['critical_order']),(9,3,4,[3,3]))
    def test_rank_one(self):
        r=self.r('rank-one-menu');self.assertEqual((r['policy_dimension'],r['effective_dimension'],r['helly_order'],r['critical_order']),(11,1,2,[2,2]))
    def test_infeasibility(self):
        r=self.r('budget-conflict');self.assertEqual(r['infeasibility_order'],[2,2]);self.assertEqual(r['helly_order'],2);self.assertIsNone(r['plan_count'])
    def test_expected_no_multiplicative(self):
        r=self.r('expected');self.assertTrue(all(a['binomial'] is None and a['additive'] is None for a in r['laws']))
    def test_infinite_additive(self):
        r=self.r('infinite');self.assertEqual(r['loss_bound'],4);self.assertEqual(r['helly_order'],2);self.assertEqual(r['rank_order'],2);self.assertEqual(r['laws'][-1]['additive'],Q(7,8))
    def test_rank_infinite_mixtures(self):
        from mobs.infinite_benchmark import blind
        model=dict(kind='infinite',actions=blind([[1,0],[0,1]]),g=[0,1],initial=[[Q(i,3),Q(3-i,3)] for i in range(4)],discount=Q(1,2),horizon=2)
        r=verify_job(cardinal_law(model));self.assertEqual(r['refined_critical_order'],[2,2]);self.assertEqual((r['initial_rank'],r['helly_order'],r['rank_order'],r['saturation_order']),(2,3,2,2));self.assertIsNone(r['effective_dimension'])
    def test_rank_budget(self):
        r=self.r('budget-conflict');self.assertEqual(r['rank_infeasibility_order'],2);self.assertEqual(r['saturation_order'],2)
    def test_dense_prior_compression(self):
        from mobs.verify_cardinal_law import compress
        I=[[Q(i,5),Q(5-i,5)] for i in range(6)];w=compress([Q(1,6)]*6,I);self.assertLessEqual(sum(x>0 for x in w),2);self.assertEqual(sum(w),1);self.assertEqual(sum(a*r[0] for a,r in zip(w,I)),Q(1,2))
    def test_dense_dual_preserves_bellman(self):
        from mobs.dynamic_contract import contract,structure
        from mobs.verify_dynamic import evaluate
        from mobs.verify_profile import summarize as profile_summary
        from mobs.verify_cardinal_law import summarize as law_summary
        o=copy.deepcopy(self.jobs['cardinal-law/rank-one-menu']);p=o['profile'];j=p['subproblems']['0,1,2,3,4,5'];c=j['certificate']
        _,t,g,s,I,_,gamma=contract(j['tree'],j['g'],j['s'],j['initial'],j['budget'],j['gamma']);c['prior']=[Q(1,6)]*6;c['evaluation']=evaluate(structure(t),g,s,I,gamma,c['policy'],c['prior']);self.assertEqual(c['evaluation']['D'],Q(1,2))
        p['summary']=profile_summary(p);o['summary']=law_summary(o);r=verify_job(o);z=r['compressed_duals']['0,1,2,3,4,5'];self.assertEqual(z['before'],6);self.assertLessEqual(z['after'],2);self.assertEqual(z['lower'],Q(1,2))
    def test_cost_compression(self):
        from mobs.verify_cardinal_law import compress
        I=[[Q(i,5),Q(5-i,5),Q(i*i,25)] for i in range(6)];w=compress([Q(1,3)]*6,I);self.assertLessEqual(sum(x>0 for x in w),3);self.assertEqual(sum(w),2);self.assertEqual(sum(a*r[-1] for a,r in zip(w,I)),Q(11,15))
    def test_separated_improvement(self):self.assertEqual((ratio(4,20,4),separated_ratio(4,20,2)),(Q(1,969),Q(1,38)))
    def test_coefficients(self):
        for n in range(2,41):
            for q in range(1,6):
                seq=[ratio(k,n,min(n,2*q)) for k in range(1,n+1)];sep=[separated_ratio(k,n,q) for k in range(1,n+1)]
                self.assertEqual(seq[-1],1);self.assertEqual(seq,sorted(seq));self.assertEqual(sep,sorted(sep));self.assertTrue(all(0<=x<=1 for x in seq+sep))
    def test_pairing(self):
        E,B=balanced_edges(([[[Q(1,2),Q(1,2)],[0,1]]],[0,0]),[0,1],[1,1],[Q(1,2)]*2,0);self.assertEqual((E,B),({3:Q(1,4)},Q(1,4)))
    def test_coupling_overlap(self):self.assertEqual(couple([({1:Q(1,2),3:Q(1,2)},Q(1)),({2:Q(1,2),6:Q(1,2)},Q(1))],Q(1)),{3:Q(1,2),7:Q(1,2)})
    def test_roundtrip(self):
        o=self.jobs['cardinal-law/menu-6'];self.assertEqual(canonical(verify_job(json_loads(canonical(o)))),canonical(o['summary']))
    def test_tamper_weights(self):
        o=copy.deepcopy(self.jobs['cardinal-law/collision-4']);o['summary']['witnesses']['0,1,2,3']['union_weights']['0,1,2,3']=0
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_count(self):
        o=copy.deepcopy(self.jobs['cardinal-law/collision-4']);o['summary']['plan_count']=1
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_law(self):
        o=copy.deepcopy(self.jobs['cardinal-law/menu-6']);o['summary']['laws'][0]['coupled']=1
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_rank(self):
        o=copy.deepcopy(self.jobs['cardinal-law/rank-one-menu']);o['summary']['effective_dimension']=0
        with self.assertRaises(ValueError):verify_job(o)
    def test_tamper_profile(self):
        o=copy.deepcopy(self.jobs['cardinal-law/menu-6']);del o['profile']['subproblems']['0']
        with self.assertRaises(ValueError):verify_job(o)
    def test_plan_limit(self):
        tree=lift_static({'stop':True,'actions':{str(j):{'cost':1,'outcomes':[{'p':[1,1],'next':{'stop':True}}]} for j in range(129)}},2)
        r=verify_job(cardinal_law(dict(kind='dynamic',tree=tree,g=[0,1],budget=1)));self.assertEqual(r['plan_count'],129);self.assertEqual(r['coupling_status'],'plan_limit');self.assertEqual(r['witnesses'],{});self.assertEqual(r['effective_dimension'],1)
