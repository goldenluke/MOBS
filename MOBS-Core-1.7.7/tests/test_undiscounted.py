"""Independent small-tree checks, analytic controls and certificate corruption."""
import unittest,json,itertools,copy,random
from fractions import Fraction as Q
from mobs.undiscounted import *
from mobs.undiscounted_contract import CrossingGame,epoch_radius,ceil_log2,sqrt_up,controller_data
from mobs.undiscounted_benchmark import iid,periodic,ctl
from mobs.regret_benchmark import coin,costly_probe,hidden
from mobs.tail_regret_benchmark import forced_model
from mobs.nonstationary_benchmark import mode_catalog
from mobs.regret_contract import prepare
from mobs.protocol import canonical
from mobs.verify import verify_job

M=[coin('3/4'),coin('1/4')]
def plans(A,O,H):
    if H==0:return [None]
    return [[a,list(cs)] for a in range(A) for cs in itertools.product(plans(A,O,H-1),repeat=O)]

def brute(m,p,boundary,base):
    n=m['n_states'];O=len(m['observations']);H=len(boundary)
    def rec(t,x,z,p,hit):
        if t==H:return Q(hit)
        a,cs=p;z+=Q(m['losses'][a][x]);hit=hit or z-base[t]>Q(boundary[t]);return sum(Q(m['rows'][a*n+x][o*n+y])*rec(t+1,y,z,cs[o],hit) for o in range(O) for y in range(n) if Q(m['rows'][a*n+x][o*n+y]))
    return sum(Q(w)*rec(0,x,Q(0),p,False) for x,w in enumerate(m['initial']))

class TestUndiscounted(unittest.TestCase):
    def check(self,job):return verify_job(json.loads(canonical(job)))
    def test_bandit(self):
        r=self.check(anytime_regret(M,4,['1/2']*4,compare_open_loop=True));self.assertEqual(r['bounds'],[Q(1,4)]*2);self.assertEqual(r['open_loop_bounds'],[Q(1,2)]*2)
    def test_profile(self):self.assertEqual(self.check(anytime_regret(M,2,[0,0],profile=True))['levels'],[[0,0],[Q(1,2)]*2])
    def test_boundary_strict(self):self.assertEqual(self.check(anytime_regret(M,1,['1/2']))['bounds'],[0,0])
    def test_early(self):self.assertEqual(self.check(anytime_regret(M,4,[0,2,3,4]))['bounds'],[Q(1,2)]*2)
    def test_terminal(self):self.assertEqual(self.check(anytime_regret(M,4,[1,2,3,'1/2']))['bounds'],[Q(1,4)]*2)
    def test_negative(self):self.assertEqual(self.check(anytime_regret([coin(1)],1,[-1]))['bounds'],[1,1])
    def test_forced(self):self.assertEqual(self.check(anytime_regret([forced_model()],4,[0,1,2,3]))['bounds'],[Q(1,10)]*2)
    def test_persistent(self):self.assertEqual(self.check(undiscounted_persistent('1/10',[0]*1000))['bounds'],[Q(1,10)]*2)
    def test_persistent_negative(self):self.assertEqual(self.check(undiscounted_persistent('1/10',[-1]))['bounds'],[1,1])
    def test_persistent_equal(self):self.assertEqual(self.check(undiscounted_persistent('1/10',['9/10','9/5']))['bounds'],[0,0])
    def test_lockin(self):self.assertEqual(self.check(undiscounted_lockin(3,[1,1,3]))['bounds'],[Q(2,3)]*2)
    def test_lockin_negative(self):self.assertEqual(self.check(undiscounted_lockin(2,[-1,2]))['bounds'],[1,1])
    def test_lockin_no_crossing(self):self.assertEqual(self.check(undiscounted_lockin(2,[1,2]))['bounds'],[0,0])
    def test_quantile(self):self.assertEqual(self.check(anytime_quantile(M,3,'1/4'))['bounds'],[Q(1,2)]*2)
    def test_quantile_degenerate(self):self.assertEqual(self.check(anytime_quantile([coin(1)],2))['bounds'],[0,0])
    def test_quantile_negative(self):self.assertEqual(self.check(anytime_quantile([forced_model()],2,'1/10'))['bounds'],[Q(-1,10)]*2)
    def test_budget(self):self.assertEqual(self.check(anytime_regret([costly_probe(0),costly_probe(1)],3,['1/4']*3,action_costs=[0,0,1],budget=1))['bounds'],[0,0])
    def test_nonstationary(self):
        r=self.check(nonstationary_anytime_regret(mode_catalog(),3,max_switches=1,boundary=[0,1,1]));self.assertEqual(r['paths'],6);self.assertEqual(r['bounds'],[Q(1,2)]*2)
    def test_nonstationary_quantile(self):self.assertEqual(self.check(nonstationary_anytime_regret(mode_catalog(),3,max_switches=1,alpha='1/4'))['bounds'],[1,1])
    def test_path_tamper(self):
        j=nonstationary_anytime_regret(mode_catalog(),2,max_switches=0,boundary=[0,0]);j['paths'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_brute(self):
        from scipy.optimize import linprog
        from numpy import array,c_
        for ms in (M,[hidden(),hidden(True)]):
            for b in ([0,0],[Q(1,4),Q(1,2)],[1,0]):
                g=CrossingGame(prepare(ms,2),b);ps=plans(2,2,2);R=[[brute(m,p,b,[v[i] for v in g.prefix]) for p in ps] for i,m in enumerate(ms)]
                for j,p in enumerate(ps):self.assertEqual(g.values(p),[v[j] for v in R])
                V=array(R,dtype=float);lp=linprog([0]*len(ps)+[1],A_ub=c_[V,[-1]*len(ms)],b_ub=[0]*len(ms),A_eq=[[1]*len(ps)+[0]],b_eq=[1],bounds=[(0,None)]*(len(ps)+1));self.assertTrue(lp.success)
                D,U=self.check(anytime_regret(ms,2,b))['bounds'];self.assertLessEqual(float(D),lp.fun+1e-9);self.assertGreaterEqual(float(U),lp.fun-1e-9)
    def test_prior_tamper(self):
        j=anytime_regret(M,2,[0,0]);j['subproblems']['0,1']['adaptive']['prior']=[1,1];self.assertRaises(ValueError,verify_job,j)
    def test_summary_tamper(self):
        j=anytime_regret(M,2,[0,0]);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_boundary_tamper(self):
        j=anytime_regret(M,2,[0,0]);j['boundary']=[1,2];self.assertRaises(ValueError,verify_job,j)
    def test_policy_tamper(self):
        j=anytime_regret(M,2,[0,0]);j['subproblems']['0,1']['adaptive']['policies'][0][0]=99;self.assertRaises(ValueError,verify_job,j)
    def test_quantile_no_upper(self):
        j=anytime_quantile(M,2);j['checks']=[];self.assertRaises(ValueError,verify_job,j)
    def test_bad_horizon(self):self.assertRaises(ValueError,anytime_regret,M,0,[])
    def test_bad_boundary(self):self.assertRaises(ValueError,anytime_regret,M,2,[0])
    def test_bad_alpha(self):self.assertRaises(ValueError,anytime_quantile,M,2,1)
    def test_sqrt(self):
        for x in (Q(0),Q(2),Q(1,3),Q(123456789,100)):
            r=sqrt_up(x);self.assertGreaterEqual(r*r,x);self.assertTrue(r==0 or (r-Q(1,10**6))**2<x)
    def test_log(self):
        for x in (Q(1),Q(3,2),Q(16),Q(33,2),Q(100000)):
            k=ceil_log2(x);self.assertGreaterEqual(2**k,x);self.assertTrue(k==0 or 2**(k-1)<x)
    def test_epoch(self):
        for j in range(10):
            r=epoch_radius(j,Q(3,7),Q(1,20));self.assertGreaterEqual(r*r,Q(2**j)*Q(3,7)**2*ceil_log2(Q(20*(j+1)*(j+2))))
    def test_iid_controller(self):
        r=self.check(undiscounted_controller([iid()],ctl(),[100,10000,10**6]));self.assertTrue(r['sublinear_certified']);self.assertEqual(r['models'][0]['gap'],0);self.assertLess(r['average_upper_bounds'][-1],Q(1,100))
    def test_periodic_controller(self):
        r=self.check(undiscounted_controller([periodic()],ctl(),[10,100]));self.assertTrue(r['sublinear_certified']);self.assertEqual(r['models'][0]['increment_width'],0)
    def test_persistent_controller(self):self.assertFalse(self.check(undiscounted_controller([forced_model()],ctl(),[100]))['sublinear_certified'])
    def test_switching(self):
        m=[iid('1/4'),iid('3/4')];r=self.check(undiscounted_controller(m,ctl(),[1000]));s=self.check(undiscounted_controller(m,ctl(),[1000],switching=True));self.assertTrue(r['sublinear_certified']);self.assertFalse(s['sublinear_certified']);self.assertEqual(s['models'][0]['gap'],Q(1,2))
    def test_controller_memory(self):
        m=hidden();c=dict(actions=[0,1],next=[[0,1],[0,1]],initial=0);P,r,_=controller_data([m],c);self.assertEqual(len(P[0]),4);self.assertTrue(all(sum(p)==1 for p in P[0]));self.check(undiscounted_controller([m],c,[100]))
    def test_controller_bad(self):self.assertRaises(ValueError,undiscounted_controller,[iid()],dict(actions=[0],next=[[1]],initial=0),[100])
    def test_controller_tamper(self):
        j=undiscounted_controller([iid()],ctl(),[100]);j['potentials'][0]['controller_bias']=[0];self.assertRaises(ValueError,verify_job,j)
    def test_controller_loose(self):
        r=self.check(undiscounted_controller([iid()],ctl(),[100],potentials=[dict(controller_bias=[0,0],oracle_bias=[0,0])]));self.assertEqual(r['models'][0]['gap'],1)
    def test_bandit_rate(self):
        r=self.check(undiscounted_bandit([100,10**6,10**12]));self.assertLess(r['upper_bounds'][-1]/10**12,Q(1,1000));self.assertEqual(r['rows'][0]['lower'],Q(5,4));self.assertEqual(r['rows'][0]['lower_failure'],Q(3,8))
    def test_realized_rate(self):
        r=self.check(undiscounted_bandit([10000],realized=True));s=self.check(undiscounted_bandit([10000]));self.assertGreaterEqual(r['upper_bounds'][0],s['upper_bounds'][0]);self.assertEqual(r['rows'][0]['lower'],25);self.assertEqual(r['rows'][0]['lower_failure'],Q(3,32))
    def test_bandit_alpha(self):self.assertIsNone(self.check(undiscounted_bandit([100],alpha='1/2'))['rows'][0]['lower'])
    def test_large_limit(self):self.assertRaises(ValueError,undiscounted_bandit,[10**12+1])
    def test_bandit_tamper(self):
        j=undiscounted_bandit([1000]);j['alpha']='1/100';self.assertRaises(ValueError,verify_job,j)

    def test_fixed_horizon_upper(self):
        for realized in (True,False):
            r=self.check(undiscounted_bandit([10**8,10**12],realized=realized));self.assertTrue(all(x['fixed_upper']<=x['upper'] for x in r['rows']))
    def test_realized_lower_alpha(self):self.assertIsNone(self.check(undiscounted_bandit([100],alpha='1/10',realized=True))['rows'][0]['lower'])
