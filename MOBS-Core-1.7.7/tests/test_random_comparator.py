import unittest,json,copy,random
from fractions import Fraction as Q
from mobs.random_comparator import *
from mobs.random_comparator_contract import Pair,mixture_chain,parse,law
from mobs.random_comparator_benchmark import constant,absorbing,simultaneous,delayed,iid,alternating,tied
from mobs.nonstationary_benchmark import mode_catalog
from mobs.verify import verify_job
from mobs.protocol import canonical

class RandomComparatorTests(unittest.TestCase):
    def get(self,*args,**kwargs):return verify_job(random_comparator_limit(*args,**kwargs))
    def test_absorbing(self):
        r=self.get(absorbing(),absorbing());self.assertEqual(r['terminal_extrema'],[0,Q(1,2)]);self.assertEqual(r['causal_maximum']['bounds'],[Q(1,2)]*2)
    def test_shared(self):self.assertEqual(self.get(absorbing(),absorbing(),initial='shared')['causal_maximum']['bounds'],[0,0])
    def test_independent(self):self.assertEqual(self.get(absorbing(),absorbing(),initial='independent')['causal_maximum']['bounds'],[Q(1,4)]*2)
    def test_fixed_modes(self):self.assertEqual(self.get(absorbing(),absorbing())['fixed'],{'independent':Q(1,4),'shared_uniform':0})
    def test_rare(self):self.assertEqual(self.get(absorbing('1/10'),absorbing('1/10'))['causal_maximum']['bounds'],[Q(1,10)]*2)
    def test_delayed(self):
        r=self.get(simultaneous(),delayed());self.assertEqual(r['terminal_extrema'],[0,Q(1,2)]);self.assertEqual(r['causal_minimum']['bounds'],[Q(1,4)]*2);self.assertEqual(r['causal_maximum']['bounds'],[Q(1,4)]*2)
    def test_simultaneous(self):self.assertEqual(self.get(simultaneous(),simultaneous())['causal_maximum']['bounds'],[Q(1,2)]*2)
    def test_incomplete(self):self.assertEqual(self.get(simultaneous(),simultaneous(),iterations=0)['causal_maximum']['bounds'],[Q(1,4),Q(1,2)])
    def test_mean(self):self.assertEqual(self.get(constant('1/4'),constant('3/4'),objective='mean')['expected_difference'],Q(-1,2))
    def test_excess(self):self.assertEqual(self.get(simultaneous(),delayed(),objective='excess',threshold='1/4')['causal_maximum']['bounds'],[Q(3,16)]*2)
    def test_periodic(self):self.assertEqual(self.get(alternating(),constant('1/2'))['left_gain_law'],((Q(1,2),Q(1)),))
    def test_strict_threshold(self):self.assertEqual(self.get(constant(1),constant(0),threshold=1)['causal_maximum']['bounds'],[0,0])
    def test_quantile(self):self.assertEqual(verify_job(random_comparator_quantile(simultaneous(),delayed()))['bounds'],[1,1])
    def test_quantile_atom(self):self.assertEqual(verify_job(random_comparator_quantile(absorbing(),absorbing(),alpha='1/4',coupling='independent'))['bounds'],[0,0])
    def test_negative_quantile(self):self.assertEqual(verify_job(random_comparator_quantile(constant(0),constant(1)))['bounds'],[-1,-1])
    def test_mixture(self):self.assertEqual(self.get(constant('1/2'),mixture_chain([constant(0),constant(1)],['1/4','3/4']))['causal_maximum']['bounds'],[Q(1,4)]*2)
    def test_cvar_free(self):
        r=verify_job(random_comparator_cvar(absorbing(),absorbing(),alpha='3/4'));self.assertEqual(r['minimum'],[0,0]);self.assertEqual(r['maximum'],[Q(1,3)]*2)
    def test_cvar_delayed(self):
        r=verify_job(random_comparator_cvar(simultaneous(),delayed(),alpha='1/2'));self.assertEqual(r['minimum'],[Q(1,2)]*2);self.assertEqual(r['maximum'],[Q(1,2)]*2)
    def test_cvar_shared(self):self.assertEqual(verify_job(random_comparator_cvar(absorbing(),absorbing(),initial='shared'))['maximum'],[0,0])
    def test_cvar_mean(self):self.assertEqual(verify_job(random_comparator_cvar(constant(0),constant(1),alpha=1))['maximum'],[-1,-1])
    def test_cvar_incomplete(self):
        r=verify_job(random_comparator_cvar(simultaneous(),simultaneous(),iterations=0,max_thresholds=1));self.assertLessEqual(r['maximum'][0],1);self.assertGreaterEqual(r['maximum'][1],1)
    def test_discounted_mean(self):self.assertEqual(verify_job(random_comparator_discounted(constant(1),constant('1/2'),1,objective='mean'))['extrema']['max'],[1,1])
    def test_discounted_tail(self):self.assertEqual(verify_job(random_comparator_discounted(constant(1),constant(0),5,threshold=1))['extrema']['max'],[1,1])
    def test_discounted_excess(self):
        r=verify_job(random_comparator_discounted(constant(1),constant(0),5,objective='excess',threshold=1));l,h=r['extrema']['max'];self.assertLessEqual(l,1);self.assertGreaterEqual(h,1)
    def test_uniform_constant(self):self.assertEqual(verify_job(random_comparator_uniform(constant('1/2'),constant('1/2'),[1,10**12]))['upper_bounds'],[0,0])
    def test_uniform_iid(self):
        r=verify_job(random_comparator_uniform(iid(),iid(),[100,10**6,10**12]));self.assertEqual(r['gain_difference'],0);self.assertLess(r['upper_bounds'][-1]/10**12,Q(1,1000))
    def test_uniform_periodic(self):
        r=verify_job(random_comparator_uniform(alternating(),constant('1/2'),[10,100]));self.assertEqual(r['bias_oscillation'],Q(1,2))
    def test_uniform_reject_multichain(self):
        with self.assertRaises(ValueError):random_comparator_uniform(absorbing(),absorbing(),[10])
    def test_crossing_positive(self):self.assertEqual(verify_job(random_comparator_crossing(constant(1),constant(0),4,slope='1/2'))['infinite_extrema']['max'],[1,1])
    def test_crossing_negative(self):self.assertEqual(verify_job(random_comparator_crossing(constant(0),constant(1),4))['infinite_extrema']['max'],[0,0])
    def test_crossing_rare(self):
        r=verify_job(random_comparator_crossing(absorbing('1/10'),absorbing('1/10'),1,intercept=1));self.assertEqual(r['finite_extrema'],[0,0]);self.assertEqual(r['infinite_extrema']['max'],[Q(1,10)]*2)
    def test_crossing_affine(self):
        r=verify_job(random_comparator_crossing(iid(),constant('1/2'),12,intercept=4,slope='1/4'));self.assertEqual(r['finite_extrema'],[0,0]);self.assertEqual(r['late_crossing_upper'],Q(1,16))
    def test_synthesis(self):self.assertEqual(verify_job(random_comparator_synthesis(mode_catalog()))['bounds'],[Q(1,2)]*2)
    def test_synthesis_memory(self):self.assertEqual(verify_job(random_comparator_synthesis(mode_catalog(),memory=2,reference='first_optimal'))['bounds'],[0,0])
    def test_synthesis_grid(self):self.assertEqual(verify_job(random_comparator_synthesis(mode_catalog(),denominator=2,threshold='3/4'))['bounds'],[0,0])
    def test_synthesis_specified(self):self.assertEqual(verify_job(random_comparator_synthesis(mode_catalog(),reference='specified',reference_weights=[['1/2','1/2']]*2))['bounds'],[Q(1,4)]*2)
    def test_synthesis_worst_oracle(self):
        a=verify_job(random_comparator_synthesis([tied()],reference='worst_optimal',initial='independent'))['bounds'];b=verify_job(random_comparator_synthesis([tied()],reference='random_optimal',initial='independent'))['bounds'];self.assertGreaterEqual(a[0],b[1])
    def test_profile(self):self.assertEqual(verify_job(random_comparator_profile(mode_catalog(3)))['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_invalid_marginal(self):
        a=copy.deepcopy(absorbing());a['transitions'][0]=[0,0]
        with self.assertRaises(ValueError):self.get(a,a)
    def test_bad_initial(self):
        with self.assertRaises(ValueError):self.get(absorbing(),absorbing(),initial=[[1,0],[0,0]])
    def test_invalid_controller_coverage(self):
        with self.assertRaises(ValueError):random_comparator_synthesis(mode_catalog(),memory=2,max_controllers=1)
    def test_tamper_rows(self):
        j=random_comparator_limit(simultaneous(),simultaneous());j['certificate']['max'][0][0]=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_summary(self):
        j=random_comparator_limit(absorbing(),absorbing());j['summary']['expected_difference']=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_quantile(self):
        j=random_comparator_quantile(absorbing(),absorbing());j['checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_cvar(self):
        j=random_comparator_cvar(absorbing(),absorbing());j['minimum_checks'].pop()
        with self.assertRaises(ValueError):verify_job(j)
    def test_tamper_profile(self):
        j=random_comparator_profile(mode_catalog());j['subproblems'].pop('0')
        with self.assertRaises((ValueError,KeyError)):verify_job(j)
    def test_json_roundtrip(self):
        j=random_comparator_limit(simultaneous(),delayed());self.assertEqual(canonical(verify_job(j)),canonical(verify_job(json.loads(canonical(j)))))
    def test_binary_transport_random(self):
        # Independent analytical Frechet bounds for 30 one-shot absorption problems.
        rng=random.Random(2026)
        for _ in range(30):
            p,q=Q(rng.randrange(11),10),Q(rng.randrange(11),10)
            a,b=absorbing(p),absorbing(q);r=self.get(a,b)
            self.assertEqual(r['causal_minimum']['bounds'],[max(0,p-q)]*2)
            self.assertEqual(r['causal_maximum']['bounds'],[min(p,1-q)]*2)
    def test_transient_binary_vertex_enumeration(self):
        # One simultaneous draw: enumerate two feasible transport vertices explicitly.
        for p in [Q(1,4),Q(1,2),Q(3,4)]:
            for q in [Q(1,4),Q(3,4)]:
                a,b=simultaneous(),simultaneous();a['transitions'][0]=[0,1-p,p];b['transitions'][0]=[0,1-q,q];r=self.get(a,b)
                v=[p-z for z in [max(0,p+q-1),min(p,q)]]
                self.assertEqual(r['causal_maximum']['bounds'],[max(v)]*2);self.assertEqual(r['causal_minimum']['bounds'],[min(v)]*2)
    def test_reward_chain(self):
        M=tied();c={'initial':0,'nodes':[{'action':['1/2','1/2'],'update':[[[1]],[[1]]]}]};C=controller_reward_chain(M,c);P,r,p=parse(C);self.assertEqual(sorted(r),[0,Q(1,2),Q(1,2),1]);self.assertEqual(sum(x*w for x,w in law(P,r,p)[0]),Q(1,2));self.assertEqual(len(P),4)
    def test_periodic_uniform_improved(self):
        r=verify_job(random_comparator_uniform(alternating(),constant('1/2'),[10,100]));self.assertEqual(r['martingale_width'],0);self.assertEqual(r['upper_bounds'],[Q(1,2)]*2)
if __name__=='__main__':unittest.main()
