import copy,json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from mobs.cad_checkpoint import *
from mobs.cad_contract import run as full
from mobs.partial_cad_contract import run as part
from mobs.equational_cad_contract import run as eq
from mobs.local_cad_contract import run as loc
from mobs.verify import verify_job


def atom(d,terms,rel='eq'):
    return dict(op='atom',relation=rel,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])

def quadratic(c=-2,rel='eq'):
    return atom(1,[((2,),1),((0,),c)],rel)

def fibre():return atom(2,[((0,2),1),((1,0),-1)])

def complete(model,slice=3):
    cp=checkpoint_start(model,slice);n=0
    while cp['status']=='paused':
        n+=1
        if n>10000:raise AssertionError('no progress')
        cp=checkpoint_resume(cp,slice)
    return cp

class CheckpointTests(unittest.TestCase):
    def test_four_routes(self):
        for route,baseline in [('integral',full),('partial',part),('equational',eq),('local',loc)]:
            with self.subTest(route=route):
                m=checkpoint_model(1,quadratic(),route=route);cp=complete(m,2);r,c,_=baseline(m['raw'])
                self.assertEqual(cp['result']['summary']['truth'],r['truth']);self.assertEqual(cp['result']['summary']['formula'],r['formula']);self.assertTrue(verify_checkpoint(cp)['verified']);self.assertEqual(verify_job(checkpoint_job(cp))['exact'],1)
    def test_projection_and_free_variables(self):
        for route,baseline in [('integral',full),('partial',part),('equational',eq),('local',loc)]:
            with self.subTest(route=route):
                m=checkpoint_model(2,fibre(),free_variables=[0],route=route);cp=complete(m,7);r,c,_=baseline(m['raw']);self.assertEqual(canonical(cp['result']['summary']['formula']),canonical(r['formula']));verify_checkpoint(cp)
                if route!='local':self.assertTrue(any(r['op']=='psc' for r in cp['records']))
    def test_identical_cold_journal(self):
        m=checkpoint_model(2,fibre(),free_variables=[0]);self.assertEqual(complete(m,1),checkpoint_start(m,10000))
    def test_disk_roundtrip(self):
        m=checkpoint_model(1,quadratic());cp=checkpoint_start(m,1)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'check.json';save_checkpoint(p,cp);self.assertEqual(cp,load_checkpoint(p));cp2=checkpoint_resume(load_checkpoint(p),2,verify_prefix=True);save_checkpoint(p,cp2);self.assertEqual(load_checkpoint(p),cp2)
    def test_zero_slice(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),0);self.assertEqual(cp['status'],'paused');self.assertEqual(len(cp['records']),0);verify_checkpoint(cp)
    def test_constant(self):
        cp=checkpoint_start(checkpoint_model(1,{'op':'true'}),0);self.assertEqual(cp['status'],'finished');self.assertTrue(verify_job(checkpoint_job(cp))['truth'])
    def test_factors_not_recomputed(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);self.assertEqual(cp['records'][0]['op'],'factor')
        with patch.object(CAD,'factors',side_effect=RuntimeError('factor rerun')):
            # Next operation may itself be a factor; no new operations by running the exact prefix.
            replay=run(cp['model'],cp['records'],0);self.assertEqual(replay,cp)
    def test_prefix_grows(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);cp2=checkpoint_resume(cp,2);self.assertEqual(cp2['records'][:1],cp['records']);self.assertEqual(len(cp2['records']),3)
    def test_digest_tamper(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);cp['records'][0]['work']+=1
        with self.assertRaises(ValueError):checkpoint_resume(cp,1)
    def test_resealed_tamper(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);cp['records'][0]['work']+=1;cp=seal(cp['model'],cp['records'],cp['status'],cp['result'])
        with self.assertRaises(ValueError):verify_checkpoint(cp)
    def test_resealed_result_tamper(self):
        cp=complete(checkpoint_model(1,quadratic()));cp['result']['summary']['truth']=False;cp=seal(cp['model'],cp['records'],cp['status'],cp['result'])
        with self.assertRaises(ValueError):checkpoint_job(cp)
    def test_model_change(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);cp['model']['raw']['formula']=quadratic(-3);cp=seal(cp['model'],cp['records'],cp['status'],cp['result'])
        with self.assertRaises(ValueError):checkpoint_resume(cp,1)
    def test_no_finished_resume(self):
        cp=complete(checkpoint_model(1,quadratic()));self.assertRaises(ValueError,checkpoint_resume,cp,1)
    def test_no_paused_job(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);self.assertRaises(ValueError,checkpoint_job,cp)
    def test_work_cap_preserved(self):
        m=checkpoint_model(2,fibre(),limits={'max_work':3});cp=complete(m,1);self.assertEqual(cp['result']['summary']['status'],'unknown');self.assertEqual(cp['result']['summary']['reason'],'work cap');self.assertEqual(verify_job(checkpoint_job(cp))['exact'],0)
    def test_false(self):
        cp=complete(checkpoint_model(1,quadratic(2)));self.assertFalse(verify_job(checkpoint_job(cp))['truth'])
    def test_equational_fallback(self):
        m=checkpoint_model(1,quadratic(-2,'gt'),route='equational');cp=complete(m);self.assertEqual(cp['result']['summary']['equational']['mode'],'fallback');verify_checkpoint(cp)
    def test_local_components(self):
        f=dict(op='and',args=[atom(2,[((2,0),1),((0,0),-2)]),atom(2,[((0,2),1),((0,0),-3)])]);m=checkpoint_model(2,f,route='local');cp=complete(m,2);self.assertTrue(verify_job(checkpoint_job(cp))['truth']);self.assertGreater(len(set(r['machine'] for r in cp['records'])),1)
    def test_engine_binding(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);cp['engine']='other';cp['sha256']=digest({k:v for k,v in cp.items() if k!='sha256'});self.assertRaises(ValueError,verify_checkpoint,cp)
    def test_bad_slice(self):
        m=checkpoint_model(1,quadratic());self.assertRaises(ValueError,checkpoint_start,m,-1);cp=checkpoint_start(m,1);self.assertRaises(ValueError,checkpoint_resume,cp,0)
    def test_tampered_key(self):
        cp=checkpoint_start(checkpoint_model(1,quadratic()),1);cp['records'][0]['key']='0'*64;cp=seal(cp['model'],cp['records'],cp['status'],cp['result']);self.assertRaises(ValueError,checkpoint_resume,cp,1)
    def test_job_summary_tamper(self):
        job=checkpoint_job(complete(checkpoint_model(1,quadratic())));job['summary']['exact']=0;self.assertRaises(ValueError,verify_job,job)
    def test_instrumented_routes(self):
        for route in ('partial','equational','local'):
            with self.subTest(route=route):
                m=checkpoint_model(2,fibre(),free_variables=[0],route=route,acquisition={'max_queries':4});cp=complete(m,2);self.assertEqual(cp,checkpoint_start(m,10000));self.assertIn('acquisition',verify_job(checkpoint_job(cp)));self.assertLessEqual(cp['result']['summary']['acquisition']['queries'],4)
    def test_instrumented_fallback(self):
        m=checkpoint_model(1,quadratic(-2,'gt'),route='equational',acquisition={'max_queries':2});cp=complete(m,1);self.assertEqual(cp['result']['summary']['equational']['mode'],'fallback');verify_checkpoint(cp)
    def test_checkpoint_never_uses_eval(self):
        cp=complete(checkpoint_model(1,quadratic()));rec=next(r for r in cp['records'] if r['op']=='roots' and r['value']);rec['value'][0]={'rational':'__import__("os")'};cp=seal(cp['model'],cp['records'],cp['status'],cp['result']);self.assertRaises(ValueError,verify_checkpoint,cp)
