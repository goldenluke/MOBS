import unittest,tempfile,copy,subprocess,sys,os
from pathlib import Path
from unittest.mock import patch
from mobs.cad_state import state_model,state_start,state_resume,verify_state,state_job,save_state,load_state,_seal,MAX_STEPS
from mobs.cad_core import CAD
from mobs.protocol import canonical
from mobs.verify import verify_job
from mobs import cad_contract,partial_cad_contract,equational_cad_contract

def atom(terms,r='eq'):return dict(op='atom',relation=r,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)])
fibre=atom([((0,2),1),((1,0),-1)])
xy=atom([((1,1),1)])

def segmented(m,steps=3):
    cp=state_start(m,0)
    while cp['state']['phase']!='finished':
        old=cp['state']['steps'];cp=state_resume(cp,steps);assert cp['state']['steps']>old
    return cp

def reseal(cp):return _seal({k:v for k,v in cp.items() if k!='sha256'})

class ExplicitCADStateTests(unittest.TestCase):
    def compare(self,route,f,d=1,**kw):
        m=state_model(d,f,route=route,**kw);a=segmented(m);b=state_start(m,MAX_STEPS);self.assertEqual(a,b);verify_state(a)
        runner={'integral':cad_contract.run,'partial':partial_cad_contract.run,'equational':equational_cad_contract.run}[route];r=runner(m['raw'],**m['options'])[0];out=a['state']['result'];self.assertEqual(r['truth'],out['truth']);self.assertEqual(canonical(r['formula']),canonical(out['formula']));return a
    def test_integral(self):self.compare('integral',quad)
    def test_partial(self):self.compare('partial',quad)
    def test_equational(self):self.compare('equational',quad)
    def test_free(self):
        for r in ('integral','partial','equational'):self.compare(r,fibre,2,free_variables=[0])
    def test_nullification(self):self.assertEqual(self.compare('equational',xy,2,free_variables=[0])['state']['equational']['mode'],'fallback')
    def test_no_fallback(self):
        cp=segmented(state_model(2,xy,route='equational',free_variables=[0],route_options={'fallback':False}));self.assertEqual(cp['state']['result']['exact'],0);verify_state(cp)
    def test_no_guard(self):self.compare('equational',dict(quad,relation='gt'))
    def test_false(self):self.compare('partial',atom([((2,),1),((0,),2)]))
    def test_constant(self):self.compare('partial',{'op':'true'})
    def test_alternation(self):
        f=atom([((0,1),1),((1,0),-1)]);qs=[{'kind':'forall','variables':[0]},{'kind':'exists','variables':[1]}];self.compare('integral',f,2,quantifiers=qs);self.compare('partial',f,2,quantifiers=qs)
    def test_ordering(self):self.compare('partial',fibre,2,route_options={'strategy':'sections_first','ordering':'sparse_first','pruning':False})
    def test_no_projection_replay(self):
        cp=state_start(state_model(2,fibre,route='integral',free_variables=[0]),0)
        while cp['state']['phase']!='lifting':cp=state_resume(cp,1)
        with patch.object(CAD,'closure',side_effect=AssertionError('projection replay')),patch.object(CAD,'psc',side_effect=AssertionError('PSC replay')),patch.object(CAD,'add',side_effect=AssertionError('atom replay')):done=state_resume(cp,MAX_STEPS)
        self.assertEqual(done['state']['phase'],'finished');verify_state(done)
    def test_no_completed_lifting_replay(self):
        cp=state_start(state_model(1,quad,route='integral'),0)
        while not cp['state']['frames'] or cp['state']['frames'][0]['cursor']<1:cp=state_resume(cp,1)
        old=copy.deepcopy(cp['state']['cells'][0]);self.assertEqual(cp['state']['frames'][0]['cursor'],1)
        with patch.object(CAD,'roots',side_effect=AssertionError('root stack replay')):done=state_resume(cp,MAX_STEPS)
        self.assertEqual(done['state']['cells'][0]['sample'],old['sample']);verify_state(done)
    def test_limits(self):
        for lim in ({'max_cells':1},{'max_work':1},{'max_projection':1}):
            cp=segmented(state_model(2,fibre,route='integral',free_variables=[0],limits=lim));self.assertEqual(cp['state']['result']['exact'],0);verify_state(cp)
    def test_disk(self):
        m=state_model(2,fibre);cp=state_start(m,4)
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'state.json';save_state(p,cp);self.assertEqual(load_state(p),cp);save_state(p,state_resume(load_state(p),2,True));verify_state(load_state(p))
    def test_digest(self):
        cp=state_start(state_model(1,quad),1);cp['state']['work']+=1;self.assertRaises(ValueError,state_resume,cp,1)
    def test_resealed(self):
        cp=state_start(state_model(1,quad),1);cp['state']['work']+=1;self.assertRaises(ValueError,verify_state,reseal(cp))
    def test_resealed_frontier(self):
        cp=segmented(state_model(1,quad));cp['state']['cells'][0]['truth']=not cp['state']['cells'][0]['truth'];self.assertRaises(ValueError,state_job,reseal(cp))
    def test_resealed_answer(self):
        cp=segmented(state_model(1,quad));cp['state']['result']['truth']=False;self.assertRaises(ValueError,state_job,reseal(cp))
    def test_central(self):self.assertEqual(verify_job(state_job(segmented(state_model(1,quad))))['exact'],1)
    def test_bad_routes(self):
        for kw in ({'route':'local'},{'acquisition':{'max_queries':1}}):self.assertRaises(ValueError,state_model,1,quad,**kw)
    def test_terminal(self):
        cp=segmented(state_model(1,quad));self.assertRaises(ValueError,state_resume,cp);self.assertRaises(ValueError,state_job,state_start(state_model(1,quad),0))
    def test_cross_process(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'s.json';save_state(p,state_start(state_model(1,quad),2));subprocess.run([sys.executable,'-m','mobs.cad_state','resume',str(p),'--steps','100'],check=True,capture_output=True);self.assertEqual(load_state(p),segmented(state_model(1,quad)))
