import copy,unittest
from fractions import Fraction as Q
from itertools import combinations
from mobs.coupling_contract import (fixed_contract,check_fixed,product_value,objective,lp_contract,check_lp,check_full,harmonic,reduced_plans,check_tilt)
from mobs.coupling import solve_fixed,solve_lp,solve_full,optimal_witness_coupling,solve_tilt
from mobs.coupling_benchmark import models
from mobs.protocol import canonical,json_loads
from mobs.verify import verify_job

class TransportTests(unittest.TestCase):
    def test_fixed_product_strict(self):
        E=[{'3':Q(1,2),'12':Q(1,2)}]*2;L=fixed_contract(E,4);c=objective(L,2,4);p=product_value(L,c);z=solve_fixed(L,c);D,U,m=check_fixed(L,c,z);self.assertEqual((p,D,U,m),(Q(1,6),Q(1,3),Q(1,3),Q(1)))
    def test_fixed_every_order(self):
        E=[{'3':Q(1,3),'5':Q(2,3)},{'3':Q(1,2),'6':Q(1,2)}];L=fixed_contract(E,3)
        for k in range(1,4):
            c=objective(L,k,3);a,b,m=check_fixed(L,c,solve_fixed(L,c));self.assertEqual(a,b);self.assertGreaterEqual(a,product_value(L,c))
    def test_fixed_tamper(self):
        L=fixed_contract([{'1':Q(1)}]*2,2);c=objective(L,1,2);z=solve_fixed(L,c);z['primal']={}
        with self.assertRaises(ValueError):check_fixed(L,c,z)
    def test_fixed_dual_tamper(self):
        L=fixed_contract([{'1':Q(1)}]*2,2);c=objective(L,1,2);z=solve_fixed(L,c);z['potentials']=[0,0]
        with self.assertRaises(ValueError):check_fixed(L,c,z)
    def test_joint_and_full(self):
        t={1:Q(0),2:Q(0),3:Q(1,2),4:Q(0),5:Q(1,2),6:Q(1,2),7:Q(1)};L=lp_contract([t,t],3,2,'coupling');c=objective(L,2,3);z=solve_lp(L,c);a,b,m=check_lp(L,c,z);self.assertEqual((a,b),(Q(1,2),Q(1,2)));self.assertEqual(m,1)
        zz=solve_full(L,c,Q(1),z['primal']);self.assertEqual(check_full(L,c,Q(1),zz),(Q(1,2),Q(1,2),Q(1)))
    def test_full_tamper(self):
        t={1:Q(1),2:Q(1),3:Q(1)};L=lp_contract([t,t],2,2,'coupling');c=objective(L,1,2);z=solve_lp(L,c);zz=solve_full(L,c,Q(1),z['primal']);zz['primal']={}
        with self.assertRaises(ValueError):check_full(L,c,Q(1),zz)
    def test_full_dual_tamper(self):
        t={1:Q(1),2:Q(1),3:Q(1)};L=lp_contract([t,t],2,2,'coupling');c=objective(L,1,2);z=solve_lp(L,c);zz=solve_full(L,c,Q(1),z['primal']);zz['mass_potential']=-100;zz['dual']={}
        with self.assertRaises(ValueError):check_full(L,c,Q(1),zz)
    def test_primal_capacity_tamper(self):
        L=lp_contract([{1:Q(1)}],1,1,'coupling');z={'primal':{'0':'2'},'dual':{'0':'1'}}
        with self.assertRaises(ValueError):check_lp(L,[Q(1)],z)
    def test_dual_cover_tamper(self):
        L=lp_contract([{1:Q(1)}],1,1,'coupling');z={'primal':{},'dual':{}}
        with self.assertRaises(ValueError):check_lp(L,[Q(1)],z)
    def test_zero_mass(self):
        L=lp_contract([{1:Q(0)}],1,1,'coupling');z=solve_lp(L,[]);self.assertEqual(check_lp(L,[],z),(0,0,0))
    def test_harmonic_unequal(self):
        # Four slots, two plans. Individual full Bayes values 1 and 3.
        t=[{15:Q(1)},{15:Q(3)}];z,alloc=harmonic(t,[Q(1,4)]*4,4,1,4);self.assertEqual((z,alloc),(Q(1,4),[2,2])) # old separated: 1/6
    def test_harmonic_allocations(self):
        for h in range(4,9):
            for k in range(4,h+1):
                t=[{(1<<h)-1:Q(1)},{(1<<h)-1:Q(3)}];v,a=harmonic(t,[Q(1,h)]*h,h,1,k);b=max(1/(Q(h-1,j-1)+Q(h-1,3*(k-j-1))) for j in range(2,k-1));self.assertEqual(v,b)
    def test_reduced_envelope(self):
        a={1:Q(0),2:Q(0),3:Q(1)};b={1:Q(1),2:Q(2),3:Q(4)};self.assertEqual(reduced_plans([a,b]),[0])
    def test_tilt_negative_net(self):
        t=[{1:Q(1),2:Q(0),3:Q(1)},{1:Q(0),2:Q(2),3:Q(2)}];lam=[Q(1,2)]*2;off=[Q(1,4),Q(1,4)];z=solve_tilt(t,lam,off,3);self.assertGreaterEqual(check_tilt(t,lam,off,3,z),Q(1,2))
    def test_tilt_tamper(self):
        with self.assertRaises(ValueError):check_tilt([{1:Q(1)}],[Q(1)],[Q(0)],1,{'0':'2'})

class CouplingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs={k:optimal_witness_coupling(model=v) for k,v in models().items()}
    def r(self,k):return self.jobs[k]['summary']
    def test_tilt_improves(self):
        r=self.r('tilt-global');s=r['sources'][-1]['levels'][2];self.assertEqual((s['direct'],s['tilted'],r['levels'][2]['lower']),(Q(1,3),Q(2,5),Q(2,5)));self.assertEqual(s['risk_coefficient'],Q(4,5));self.assertEqual(self.r('tilt-full')['levels'][2]['lower'],Q(1,2))
    def test_menu_transport(self):
        s=self.r('menu-global-only')['sources'][-1];z=s['levels'][1];self.assertEqual((z['product'],z['fixed'],z['full_joint']),(Q(409,621),[Q(23,27)]*2,[Q(23,27)]*2));self.assertEqual(len(s['active']),3);self.assertEqual(len(s['effective_plans']),1)
    def test_dominated_plan(self):self.assertEqual(len(self.r('dominated-plan')['sources'][-1]['effective_plans']),2)
    def test_sharp(self):self.assertEqual([v['lower'] for v in self.r('sharp-fixed-two-models')['levels']],[0,0,0,Q(1,4)])
    def test_sharp_continuous(self):self.assertEqual([v['lower'] for v in self.r('sharp-continuous')['levels']],[0,0,0,Q(1,4)])
    def test_vector(self):self.assertEqual(self.r('sharp-vector')['bounds'],[Q(1,6)]*2)
    def test_budget(self):self.assertEqual(self.r('budget-correction')['levels'][-1]['lower'],Q(3,8));self.assertTrue(self.r('budget-conflict')['levels'][-1]['infeasible'])
    def test_budget_interior(self):self.assertTrue(self.r('continuous-budget')['levels'][0]['infeasible'])
    def test_kl_interval(self):self.assertLess(*self.r('kl-reverse')['bounds']);self.assertLess(*self.r('kl-forward')['bounds'])
    def test_wasserstein(self):self.assertEqual(self.r('wasserstein')['bounds'],[Q(1,4)]*2)
    def test_multidimensional(self):self.assertEqual(self.r('multidimensional')['bounds'],[Q(1,4)]*2)
    def test_smooth(self):self.assertEqual(self.r('smooth-quadratic-coarse')['bounds'],[Q(1,4)]*2);self.assertFalse(self.r('smooth-quadratic-coarse')['sources'][-1]['table_exact']);self.assertEqual(self.r('smooth-sharp-vector')['bounds'],[Q(1,9)]*2)
    def test_l2(self):self.assertFalse(self.r('l2-tv-vector')['sources'][-1]['table_exact']);self.assertEqual(self.r('l2-tetrahedron')['optimization_certificates'],0)
    def test_structural(self):self.assertEqual(self.r('structural')['law_status'],'structural_infeasible')
    def test_tamper_full_mass(self):
        z=copy.deepcopy(self.jobs['menu-global-only']);s=next(iter(z['sources'].values()));s['full'][1]['primal']={}
        with self.assertRaises(ValueError):verify_job(z)
    def test_tamper_summary(self):
        z=copy.deepcopy(self.jobs['tilt-global']);z['summary']['levels'][0]['lower']=Q(1)
        with self.assertRaises(ValueError):verify_job(z)
    def test_tamper_tilt(self):
        z=copy.deepcopy(self.jobs['tilt-global']);s=next(iter(z['sources'].values()));s['tilts']['1']={'0':Q(2)}
        with self.assertRaises(ValueError):verify_job(z)
    def test_tamper_sources(self):
        z=copy.deepcopy(self.jobs['tilt-global']);z['sources']={}
        with self.assertRaises(ValueError):verify_job(z)
    def test_roundtrip(self):
        for k in ('menu-global-only','tilt-global','smooth-quadratic-coarse','l2-tv-vector','budget-conflict'):
            z=self.jobs[k];self.assertEqual(canonical(verify_job(json_loads(canonical(z)))),canonical(z['summary']))
    def test_reuse(self):
        z=self.jobs['tilt-global'];v=optimal_witness_coupling(robust=z['robust']);self.assertEqual(canonical(v),canonical(z))
    def test_without_tilts(self):
        z=optimal_witness_coupling(robust=self.jobs['tilt-global']['robust'],tilt=False);self.assertEqual(z['summary']['levels'][2]['lower'],Q(1,3))
