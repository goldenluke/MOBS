import unittest,copy,json,random
from fractions import Fraction as Q
from mobs.causal_factor_benchmark import *
from mobs.causal_factor_contract import Model,Problem,split,cover
from mobs.verify import verify_job
from mobs.protocol import canonical

class FactorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.J=jobs();cls.R={k.split('/',1)[1]:verify_job(v) for k,v in cls.J.items()}
    def extrema(self,k,l,h):
        self.assertEqual(self.R[k]['minimum'],[Q(l)]*2);self.assertEqual(self.R[k]['maximum'],[Q(h)]*2)
    def test_fixed(self):self.extrema('independent-fixed','1/4','1/4')
    def test_free(self):self.extrema('independent-free',0,1)
    def test_hard(self):
        r=self.R['independent-hard'];self.assertEqual(r['minimum'][1],Q(1,4));self.assertEqual(r['maximum'][0],Q(1,4));self.assertLessEqual(r['minimum'][0],Q(1,4));self.assertGreaterEqual(r['maximum'][1],Q(1,4))
    def test_audit_coarse(self):self.assertEqual(self.R['audit-coarse']['status'],'undetermined')
    def test_audit_refined(self):self.assertEqual(self.R['audit-refined']['bounds'],[Q(1,8),Q(9,64)])
    def test_analytic_audit(self):
        r=self.R['audit-refined'];l,h=r['bounds'];self.assertGreaterEqual((Q(1,2)-l)**2,l);self.assertLessEqual((Q(1,2)-h)**2,h)
    def test_profile(self):self.assertEqual(self.R['profile']['levels'],[[0,0],[0,0],[Q(1,8),Q(9,64)]])
    def test_relaxed(self):self.assertEqual(self.R['joint-relaxation']['bounds'],[0,0])
    def test_fixed_incompatible(self):self.assertEqual(self.R['fixed-incompatibility']['bounds'],[Q(1,4)]*2)
    def test_fixed_relaxed(self):self.assertEqual(self.R['fixed-joint-relaxation']['bounds'],[0,0])
    def test_infeasible(self):self.assertEqual(self.R['infeasible-hard']['status'],'infeasible')
    def test_conditional(self):self.extrema('conditional','1/2','1/2')
    def test_evidence(self):self.assertEqual(self.R['zero-evidence']['status'],'infeasible')
    def test_collider_unconditional(self):self.assertEqual(self.R['collider-unconditional']['bounds'],[0,0])
    def test_collider_conditional(self):self.assertEqual(self.R['collider-conditioned']['bounds'],[Q(1,16)]*2)
    def test_dsep(self):self.assertTrue(self.R['separation']['d_separated'])
    def test_collider_path(self):self.assertFalse(self.R['collider-open']['d_separated'])
    def test_shared_path(self):self.assertFalse(self.R['shared-latent']['d_separated'])
    def test_cut(self):self.assertTrue(self.R['intervention-cut']['d_separated'])
    def test_cross_world(self):self.assertFalse(self.R['cross-world-shared']['d_separated'])
    def test_ate(self):self.extrema('ate','1/2','1/2');self.assertTrue(self.R['ate']['factor_exact'])
    def test_benefit(self):self.extrema('benefit','1/2','3/4')
    def test_harm(self):self.extrema('harm',0,'1/4')
    def test_convexified(self):self.extrema('convexified',0,'1/2');self.assertFalse(self.R['convexified']['factor_exact'])
    def test_cvar(self):self.extrema('cvar','2/3','2/3')
    def test_conditional_cross(self):self.extrema('conditional-cross-world',0,1)
    def test_game(self):self.assertEqual(self.R['game']['bounds'],[Q(1,2)]*2)
    def test_game_constrained(self):self.assertEqual(self.R['game-constrained']['bounds'],[Q(5,8),Q(21,32)])
    def test_evaluate(self):self.assertEqual(self.R['evaluate']['value'],Q(1,4))
    def test_conditional_null_stratum(self):
        g=independent(True);ci=[dict(independence=dict(left={'obs':{'X':1}},right={'obs':{'Y':1}},given={'obs':{'X':0}}),target=0)];self.assertEqual(verify_job(causal_factor_audit(g,W,ci))['bounds'],[0,0])
    def test_signed_score(self):
        g=independent(True);s=dict(constant=-2,terms=[dict(weight=1,event={'obs':{'X':1}})]);r=verify_job(causal_factor_bounds(g,W,mean(s)));self.assertEqual(r['minimum'],[Q(-3,2)]*2)
    def test_no_witness(self):
        r=verify_job(causal_factor_bounds(independent(),W,mean(ev(X=1)),[target(ev(X=1),'1/3')],depth=0));self.assertEqual(r['status'],'undetermined');self.assertIsNone(r['minimum'][1])
    def test_supplied_witness(self):
        r=verify_job(causal_factor_bounds(independent(),W,mean(ev(X=1)),[target(ev(X=1),'1/3')],depth=0,witnesses=[[['2/3','1/3'],[1,0]]]));self.assertEqual(r['minimum'][1],Q(1,3));self.assertEqual(r['maximum'][0],Q(1,3))
    def test_nonbinary(self):
        g=dict(sources=[source('u',None,3)],nodes=[node('X',['u'],[0,1,2],3)]);r=verify_job(causal_factor_bounds(g,W,mean(ev(X=2))));self.assertEqual(r['maximum'],[1,1])
    def test_response_table(self):
        s,n=response_node('Y',2,['X'],[2],'U');self.assertEqual(n['table'],[0,0,1,1,0,1,0,1]);self.assertEqual(s['size'],4)
    def test_reject_response_cap(self):
        with self.assertRaises(ValueError):response_node('Y',2,['X'],[4],'U')
    def test_bad_dag(self):
        g=independent();g['nodes'][0]['parents']=['Y'];self.assertRaises(ValueError,Model,g,W)
    def test_duplicate_node(self):
        g=independent();g['nodes'][0]['name']='u';self.assertRaises(ValueError,Model,g,W)
    def test_bad_table(self):
        g=independent();g['nodes'][0]['table']=[0];self.assertRaises(ValueError,Model,g,W)
    def test_bad_intervention(self):self.assertRaises(ValueError,Model,independent(),{'do':{'u':1}})
    def test_bad_event(self):self.assertRaises(ValueError,Model(independent(),W).event,{'obs':{'X':2}})
    def test_bad_fixed_law(self):
        g=independent();g['sources'][0]['law']=[1,1];self.assertRaises(ValueError,Model,g,W)
    def test_bad_point(self):self.assertRaises(ValueError,causal_factor_evaluate,independent(True),W,mean(ev(X=1)),[[1,0],[1,0]])
    def test_tampered_split(self):
        j=copy.deepcopy(self.J['causal-factor/audit-refined']);j['splits']=['1'];self.assertRaises(ValueError,verify_job,j)
    def test_tampered_witness(self):
        j=copy.deepcopy(self.J['causal-factor/independent-hard']);j['points']=[[[1,0],[1,0]]];self.assertRaises(ValueError,verify_job,j)
    def test_tampered_summary(self):
        j=copy.deepcopy(self.J['causal-factor/audit-refined']);j['summary']['bounds']=[0,0];self.assertRaises(ValueError,verify_job,j)
    def test_tampered_profile(self):
        j=copy.deepcopy(self.J['causal-factor/profile']);j['checks'].pop();self.assertRaises(ValueError,verify_job,j)
    def test_tampered_game(self):
        j=copy.deepcopy(self.J['causal-factor/game']);j['weights']=[1,1];self.assertRaises(ValueError,verify_job,j)
    def test_tampered_separation(self):
        j=copy.deepcopy(self.J['causal-factor/separation']);j['summary']['d_separated']=False;self.assertRaises(ValueError,verify_job,j)
    def test_tampered_lp(self):
        j=copy.deepcopy(self.J['causal-factor/benefit']);j['minimum']['x']=[0]*len(j['minimum']['x']);self.assertRaises(ValueError,verify_job,j)
    def test_reject_ci_relaxation(self):
        g=collider();cs=independence_constraints(g,W,[['obs','X']],[['obs','Y']]);self.assertRaises(ValueError,causal_factor_relaxation,g,W,cs)
    def test_roundtrip(self):
        for k,j in self.J.items():
            with self.subTest(k=k):self.assertEqual(canonical(verify_job(json.loads(canonical(j)))),canonical(j['summary']))
    def test_random_product(self):
        rng=random.Random(42);g=independent();M=Model(g,W)
        for _ in range(40):
            p,q=Q(rng.randrange(11),10),Q(rng.randrange(11),10);r=verify_job(causal_factor_evaluate(g,W,mean(ev(X=1,Y=1)),[[1-p,p],[1-q,q]]));self.assertEqual(r['value'],p*q)
    def test_cell_bound_random(self):
        rng=random.Random(45);raw=dict(graph=independent(),worlds=W,constraints=[],objective=mean(ev(X=1,Y=1)));P=Problem(raw,'bounds');L,R=split(P.model.root)
        for cell in (L,R):
            lo,hi=P.cell(cell)
            for _ in range(20):
                p=[]
                for a,b in cell:
                    t=Q(rng.randrange(11),10);p.append(tuple(t*x+(1-t)*y for x,y in zip(a,b)))
                v=P.values(tuple(p))[1];self.assertLessEqual(lo,v);self.assertLessEqual(v,hi)
if __name__=='__main__':unittest.main()
