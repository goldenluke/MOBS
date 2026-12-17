import unittest, tempfile
from copy import deepcopy
from pathlib import Path
from unittest.mock import patch
from mobs import cad_state as S, cad_checkpoint as J, cad_transfer as T
from mobs.cad_core import CAD
from mobs.verify import verify_job

def atom(terms,relation='eq'):
    return dict(op='atom',relation=relation,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)])
fibre=atom([((0,2),1),((1,0),-1)])
xy=atom([((1,1),1)])

def model(route,f=quad,d=1,**kw):return J.checkpoint_model(d,f,route=route,**kw)
def boundary(m,phase):
    s=S.state_start(m,0)
    while s['state']['phase']!=phase:
        assert s['state']['phase']!='finished';s=S.state_resume(s,1)
    return s

class CADTransferTests(unittest.TestCase):
    def test_all_route_pairs(self):
        routes=('integral','partial','equational','local')
        for a in routes:
            bank=T.build_bank(model(a))
            for b in routes:
                if a==b:continue
                with self.subTest(a=a,b=b):
                    job=T.transfer_from_bank(bank,model(b));self.assertEqual(job['target'],J.run(model(b),[],None));self.assertTrue(verify_job(job)['exact']);self.assertGreater(job['summary']['transfer_hits'],0)
    def test_partial_source(self):
        bank=T.build_bank(model('integral'),2);self.assertEqual(bank['source']['status'],'paused');self.assertTrue(T.verify_bank(bank)['verified']);self.assertTrue(verify_job(T.transfer_from_bank(bank,model('partial')))['exact'])
    def test_empty_bank(self):
        b=T.build_bank(model('integral'),0);self.assertEqual(verify_job(T.transfer_from_bank(b,model('partial')))['transfer_hits'],0)
    def test_disk(self):
        b=T.build_bank(model('integral'))
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'bank.json';T.save_bank(p,b);self.assertEqual(T.load_bank(p),b)
    def test_bank_tamper(self):
        b=T.build_bank(model('integral'));k=next(iter(b['entries']));b['entries'][k]['work']+=1
        with self.assertRaises(ValueError):T.verify_bank(T._seal({k:v for k,v in b.items() if k!='sha256'}))
    def test_stats_tamper(self):
        j=T.transfer_from_bank(T.build_bank(model('integral')),model('partial'));j['stats']['factor']['hits']+=1
        with self.assertRaises(ValueError):verify_job(j)
    def test_target_tamper(self):
        j=T.transfer_from_bank(T.build_bank(model('integral')),model('partial'));j['target']['result']['summary']['truth']=False
        with self.assertRaises(ValueError):verify_job(j)
    def test_formula_mismatch(self):
        with self.assertRaises(ValueError):T.transfer_from_bank(T.build_bank(model('integral')),model('partial',dict(quad,relation='gt')))
    def test_limits_mismatch(self):
        with self.assertRaises(ValueError):T.transfer_from_bank(T.build_bank(model('integral')),model('partial',limits={'max_work':5}))
    def test_same_route(self):
        with self.assertRaises(ValueError):T.transfer_from_bank(T.build_bank(model('integral')),model('integral'))
    def test_work_cap(self):
        for cap in (1,3,5,10):
            a=model('integral',limits={'max_work':cap});b=model('partial',limits={'max_work':cap});j=T.transfer_from_bank(T.build_bank(a),b);self.assertEqual(j['target'],J.run(b,[],None));verify_job(j)
    def test_ec_nullification(self):
        a=model('equational',xy,2,free_variables=[0]);b=model('integral',xy,2,free_variables=[0]);j=T.transfer_from_bank(T.build_bank(a),b);self.assertTrue(verify_job(j)['exact'])
    def test_direct_all_boundaries(self):
        for a,b in [('integral','partial'),('partial','integral')]:
            ma=model(a,fibre,2,free_variables=[0]);mb=model(b,fibre,2,free_variables=[0]);s=S.state_start(ma,0)
            while s['state']['phase']!='lifting':
                migrated=T.migrate_state(s,mb);self.assertEqual(migrated,S.state_start(mb,s['state']['steps']));s=S.state_resume(s,1)
            job=T.explicit_transfer_job(s,mb);self.assertEqual(job['target'],S.state_start(mb,S.MAX_STEPS));self.assertTrue(verify_job(job)['exact'])
    def test_direct_no_projection_replay(self):
        a=model('integral',fibre,2,free_variables=[0]);b=model('partial',fibre,2,free_variables=[0]);s=boundary(a,'lifting');m=T.migrate_state(s,b)
        with patch.object(CAD,'closure',side_effect=AssertionError('projection replay')),patch.object(CAD,'psc',side_effect=AssertionError('PSC replay')),patch.object(CAD,'add',side_effect=AssertionError('atom replay')):done=S.state_resume(m,S.MAX_STEPS)
        self.assertTrue(S.verify_state(done)['verified'])
    def test_direct_atom_ec(self):
        a=model('integral');b=model('equational');s=S.state_start(a,1);self.assertTrue(verify_job(T.explicit_transfer_job(s,b))['exact'])
    def test_direct_no_guard_ec(self):
        f=dict(quad,relation='gt');a=model('equational',f);b=model('integral',f);s=boundary(a,'lifting');self.assertTrue(verify_job(T.explicit_transfer_job(s,b))['exact'])
    def test_reduced_projection_rejected(self):
        a=model('equational');b=model('integral');s=boundary(a,'lifting')
        with self.assertRaises(ValueError):T.migrate_state(s,b)
    def test_started_lift_rejected(self):
        a=model('integral');b=model('partial');s=S.state_resume(boundary(a,'lifting'),1)
        with self.assertRaises(ValueError):T.migrate_state(s,b)
    def test_direct_tamper(self):
        a=model('integral');b=model('partial');s=boundary(a,'lifting');s['state']['work']+=1;s=S._seal({k:v for k,v in s.items() if k!='sha256'})
        with self.assertRaises(ValueError):T.migrate_state(s,b)
    def test_order_mismatch(self):
        f=atom([((2,0),1),((0,1),1)]);a=model('integral',f,2);b=model('partial',f,2,route_options={'ordering':'sparse_first'})
        with self.assertRaises(ValueError):T.migrate_state(S.state_start(a,1),b)
    def test_instrumented(self):
        a=model('partial',acquisition={'max_queries':2});b=model('equational',acquisition={'max_queries':3});j=T.transfer_from_bank(T.build_bank(a),b);self.assertTrue(verify_job(j)['exact'])
    def test_free_variables(self):
        a=model('integral',fibre,2,free_variables=[0]);b=model('local',fibre,2,free_variables=[0]);self.assertTrue(verify_job(T.transfer_from_bank(T.build_bank(a),b))['exact'])
    def test_primitive_no_root_recompute(self):
        a=model('integral');b=model('partial');bank=T.build_bank(a)
        with patch.object(CAD,'roots',side_effect=AssertionError('cached root recomputed')):
            job=T.transfer_from_bank(bank,b)
        self.assertGreater(job['stats']['roots']['hits'],0);self.assertTrue(verify_job(job)['exact'])
    def test_local_subproblems(self):
        f={'op':'and','args':[atom([((2,0),1),((0,0),-2)]),atom([((0,2),1),((0,0),-3)])]}
        a=model('local',f,2);b=model('integral',f,2);j=T.transfer_from_bank(T.build_bank(a),b);self.assertTrue(verify_job(j)['exact'])
    def test_bank_resealed_value(self):
        b=T.build_bank(model('integral'));k=next(k for k,v in b['entries'].items() if v['op']=='sign');b['entries'][k]['value']=0 if b['entries'][k]['value'] else 1
        with self.assertRaises(ValueError):T.verify_bank(T._seal({k:v for k,v in b.items() if k!='sha256'}))
