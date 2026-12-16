import unittest,json,copy
from fractions import Fraction as Q
from itertools import product
from mobs.controller_synthesis import *
from mobs.controller_synthesis_contract import (menu,chain,hit,metric,matrices,deterministic,grid_setup,distributions,verify)
from mobs.controller_synthesis_benchmark import hazard,rare,hazard_tradeoff
from mobs.nonstationary_benchmark import mode_catalog
from mobs.undiscounted_benchmark import periodic,iid
from mobs.protocol import canonical
from mobs.verify import verify_job

class ControllerSynthesisTests(unittest.TestCase):
    def setUp(self):self.M=mode_catalog()
    def runjob(self,f=synthesize_controller,models=None,**kw):
        j=f(self.M if models is None else models,**kw);r=verify_job(j);self.assertEqual(canonical(r),canonical(j['summary']));return r
    def test_memoryless(self):self.assertEqual(self.runjob()['bounds'],[Q(1,2)]*2)
    def test_pure(self):self.assertEqual(self.runjob(mix=False)['bounds'],[1,1])
    def test_memory_two(self):
        r=self.runjob(memory=2);self.assertEqual(r['bounds'],[0,0]);self.assertTrue(r['unrestricted_optimal'])
    def test_grid_size(self):
        r=self.runjob(memory=2);self.assertEqual(r['labelled_grid_size'],64);self.assertEqual(r['controllers_evaluated'],50)
    def test_partial(self):
        r=self.runjob(memory=2,max_controllers=1);self.assertFalse(r['enumeration_complete']);self.assertEqual(r['bounds'],[0,Q(1,2)])
    def test_discount(self):self.assertEqual(self.runjob(objective='discounted',memory=2)['bounds'],[Q(1,20)]*2)
    def test_discount_global(self):self.assertTrue(self.runjob(objective='discounted',memory=2)['unrestricted_optimal'])
    def test_discount_continuous_bounds(self):
        r=self.runjob(objective='discounted',denominator=8,discount='1/2');self.assertEqual(r['discounted_rounding_error'],Q(2,9));self.assertEqual(r['continuous_memory_bounds'],[Q(5,18),Q(1,2)])
    def test_average_regret(self):self.assertEqual(self.runjob(objective='average_regret')['bounds'],[Q(1,2)]*2)
    def test_oracle(self):self.assertEqual(self.runjob(objective='average_regret',memory=2)['oracle_upper'],[0,0])
    def test_partial_oracle(self):
        r=self.runjob(objective='average_regret',memory=2,max_controllers=1);self.assertEqual(r['oracle_lower'],[0,0]);self.assertEqual(r['bounds'],[0,Q(1,2)])
    def test_tail_private(self):self.assertEqual(self.runjob(objective='limit_tail',threshold='3/4')['bounds'],[Q(1,2)]*2)
    def test_tail_behavioral(self):self.assertEqual(self.runjob(objective='limit_tail',threshold='3/4',denominator=2)['bounds'],[0,0])
    def test_tail_strict(self):self.assertEqual(self.runjob(objective='limit_tail',threshold='1/2',denominator=2)['bounds'],[0,0])
    def test_tail_below(self):self.assertEqual(self.runjob(objective='limit_tail',threshold='1/3',denominator=2)['bounds'],[Q(1,2)]*2)
    def test_rare_tail(self):self.assertEqual(self.runjob(models=[rare()],objective='limit_regret',threshold='1/2')['bounds'],[Q(1,10)]*2)
    def test_rare_mean(self):self.assertEqual(self.runjob(models=[rare()],objective='average')['bounds'],[Q(1,10)]*2)
    def test_safety(self):self.assertEqual(self.runjob(models=[hazard()],objective='safety',bad_states=[1])['bounds'],[0,0])
    def test_safety_robust(self):self.assertEqual(self.runjob(models=hazard_tradeoff(),objective='safety',bad_states=[1],denominator=2)['bounds'],[Q(1,2)]*2)
    def test_safety_initial(self):self.assertEqual(self.runjob(models=[rare()],objective='safety',bad_states=[1])['bounds'],[Q(1,10)]*2)
    def test_safety_empty(self):self.assertEqual(self.runjob(models=[rare()],objective='safety')['bounds'],[0,0])
    def test_hit_singular(self):self.assertEqual(hit([[1,0],[0,1]],[1]),[0,1])
    def test_hit_nontrivial(self):self.assertEqual(hit([[Q(1,2),Q(1,4),Q(1,4)],[0,1,0],[0,0,1]],[1]),[Q(1,2),1,0])
    def test_periodic_gain(self):self.assertEqual(self.runjob(models=[periodic()])['bounds'],[Q(1,2)]*2)
    def test_periodic_tail(self):self.assertEqual(self.runjob(models=[periodic()],objective='limit_tail',threshold='1/2')['bounds'],[0,0])
    def test_switching(self):self.assertEqual(self.runjob(synthesize_switching)['bounds'],[1,1])
    def test_switching_memory(self):self.assertEqual(self.runjob(synthesize_switching,memory=2)['bounds'],[1,1])
    def test_switching_safety(self):self.assertEqual(self.runjob(synthesize_switching,models=hazard_tradeoff(),objective='safety',bad_states=[1])['bounds'],[1,1])
    def test_switching_discounted(self):self.assertEqual(self.runjob(synthesize_switching,objective='discounted')['bounds'],[1,1])
    def test_uniform(self):self.assertEqual(self.runjob(synthesize_uniform)['bounds'],[1,1])
    def test_uniform_memory(self):
        r=self.runjob(synthesize_uniform,memory=2);self.assertEqual(r['bounds'],[0,0]);self.assertTrue(r['sublinear_certified']);self.assertEqual(r['uniform_certificate']['upper_bounds'],[1,1,1])
    def test_uniform_periodic(self):self.assertTrue(self.runjob(synthesize_uniform,models=[periodic()])['sublinear_certified'])
    def test_uniform_iid(self):self.assertTrue(self.runjob(synthesize_uniform,models=[iid()])['sublinear_certified'])
    def test_uniform_rare(self):self.assertFalse(self.runjob(synthesize_uniform,models=[rare()])['sublinear_certified'])
    def test_uniform_switching(self):self.assertEqual(self.runjob(synthesize_uniform,switching=True)['bounds'],[1,1])
    def test_memory_profile(self):self.assertEqual(self.runjob(controller_memory_profile)['levels'],[[Q(1,2)]*2,[0,0]])
    def test_regret_profile_no_nesting(self):self.assertFalse(self.runjob(controller_memory_profile,objective='average_regret')['nested_risk_classes'])
    def test_cardinal_profile(self):self.assertEqual(self.runjob(controller_cardinal_profile,models=mode_catalog(3),objective='average_regret')['levels'],[[0,0],[Q(1,2)]*2,[Q(2,3)]*2])
    def test_roundtrip(self):
        j=synthesize_controller(self.M,memory=2);self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_tamper_weights(self):
        j=synthesize_controller(self.M);j['weights']=[1,1];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_prior(self):
        j=synthesize_controller(self.M);j['prior']=[-1,2];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_report(self):
        j=synthesize_controller(self.M);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_switching_index(self):
        j=synthesize_switching(self.M);j['controller_index']=100;self.assertRaises(ValueError,verify_job,j)
    def test_tamper_uniform_binding(self):
        j=synthesize_uniform(self.M);j['potential_certificate']['controller']['actions']=[1];self.assertRaises(ValueError,verify_job,j)
    def test_tamper_memory_profile(self):
        j=controller_memory_profile(self.M);j['levels'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_tamper_cardinal(self):
        j=controller_cardinal_profile(self.M);del j['subproblems']['0'];self.assertRaises(ValueError,verify_job,j)
    def test_invalid_memory(self):self.assertRaises(ValueError,synthesize_controller,self.M,memory=5)
    def test_invalid_denominator(self):self.assertRaises(ValueError,synthesize_controller,self.M,denominator=0)
    def test_invalid_bad(self):self.assertRaises(ValueError,synthesize_controller,self.M,objective='safety',bad_states=[2])
    def test_distributions(self):self.assertEqual(len(distributions(3,3)),10)
    def test_grid_random_update(self):
        M=[periodic()];ms,cs,total,complete=menu(M,2,2,4096);self.assertTrue(complete);self.assertEqual(total,9);self.assertTrue(any(Q(1,2) in row for c in cs for nd in c['nodes'] for a in nd['update'] for row in a));
        for c in cs:
            P,r,mu=chain(ms[0],c);self.assertTrue(all(sum(row)==1 for row in P));self.assertEqual(metric(P,r,mu,'average',Q(1,2),0,[],2),Q(1,2))
    def test_independent_labelled_enumeration(self):
        # Independently evaluate all 64 deterministic two-node labelled controllers.
        from mobs.undiscounted_contract import controller_data
        from mobs.asymptotic_contract import markov_gain_bias
        vals=set()
        for a in product(range(2),repeat=2):
            for u in product(range(2),repeat=4):
                P,r,_=controller_data(self.M,dict(actions=list(a),next=[list(u[:2]),list(u[2:])],initial=0));vals.add(tuple(markov_gain_bias(p,c)[0][0] for p,c in zip(P,r)))
        data=matrices(dict(models=self.M,memory=2,denominator=1,max_controllers=4096,objective='average',discount='9/10',threshold=0,bad_states=None,mix=True));self.assertEqual(vals,set(zip(*data[-1])))
    def test_safety_discontinuity(self):
        # An arbitrarily small positive probability of risky action still hits
        # the bad absorbing state almost surely, unlike the zero-risk row.
        M=hazard();ms,cs,_,_=menu([M],1,8,4096)
        for c in cs:
            P,r,mu=chain(ms[0],c);v=metric(P,r,mu,'safety',Q(1,2),0,[1],2);self.assertEqual(v,int(c['nodes'][0]['action'][1]>0))

if __name__=='__main__':unittest.main()
