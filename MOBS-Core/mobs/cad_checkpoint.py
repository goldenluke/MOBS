"""Persistent, bounded CAD operation journal. Cache is not a proof.
A fresh replay checks every operation and final algebraic proof. No pickle/eval.
"""
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import os, tempfile
from .protocol import canonical, json_read, json_loads, need, MAX_BYTES
from .cad_core import CAD, CADLimit, encode
from .cad_contract import raw_eliminate, layout, options
from .exact_real_contract import poly
from . import cad_contract as integral, partial_cad_contract as partial, equational_cad_contract as ec, local_cad_contract as local
from .internal_cad_acquisition import Controller, InstrumentedCAD, settings as acquisition_settings
from .internal_cad_routes import RouteController

SCHEMA='mobs-cad-checkpoint-1'; KIND='cad_checkpoint_eliminate'; MAX_RECORDS=100000
class Pause(Exception): pass

def digest(x): return sha256(canonical(x).encode()).hexdigest()
def normalized(x): return json_loads(canonical(x))
def engine_id():
    import sympy
    return 'journal-v1/sympy-'+sympy.__version__

def checkpoint_model(dimension,formula,quantifiers=None,free_variables=None,limits=None,route='partial',route_options=None,acquisition=None):
    need(route in ('integral','partial','equational','local'),'checkpoint route')
    opts={} if route_options is None else dict(route_options)
    if route=='integral':need(not opts,'integral options')
    elif route=='partial':opts=partial.settings(**(dict(strategy='zero_first',pruning=True,ordering='input')|opts))
    elif route=='equational':opts=ec.ec_options(**opts)
    else:opts=local.settings(**opts)
    if acquisition is not None:
        need(route!='integral','integral acquisition unsupported');need(isinstance(acquisition,dict) and set(acquisition)<=({'max_queries','projection','lifting','local'} if route=='local' else {'max_queries','projection','lifting'}),'checkpoint acquisition options')
        ac=dict(acquisition);local_switch=ac.pop('local',True);need(type(local_switch)is bool,'local switch');ac=acquisition_settings(**ac)
        if route=='local':ac['local']=local_switch
        if route in ('partial','equational'):need(opts['strategy']=='zero_first','instrumented checkpoint requires zero_first')
    else:ac=None
    return normalized(dict(raw=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),route=route,options=opts,acquisition=ac))

def validate_model(model):
    need(isinstance(model,dict) and set(model)=={'raw','route','options','acquisition'},'checkpoint model')
    r=model['raw'];need(set(r)=={'dimension','formula','quantifiers','free_variables','limits'},'checkpoint raw')
    need(canonical(model)==canonical(checkpoint_model(**r,route=model['route'],route_options=model['options'],acquisition=model['acquisition'])),'noncanonical checkpoint model')

class Journal:
    def __init__(self,old,cap,shared=None):
        self.old=old;self.cap=cap;self.records=[];self.machines=0;self.depth=0;self.shared=shared
    def attach(self,cad):
        mid=self.machines;self.machines+=1
        def expr(p):
            # Polynomial exponents are in CAD order, not original coordinates.
            return cad.s.Add(*(cad.s.Rational(c.numerator,c.denominator)*cad.s.prod(x**j for x,j in zip(cad.x,e)) for e,c in poly(p,cad.n).items()))
        def scalar(v):
            need(isinstance(v,dict),'sample encoding')
            if set(v)=={'rational'}:
                q=Q(v['rational']);return cad.s.Rational(q.numerator,q.denominator)
            need(set(v)=={'polynomial','root'},'algebraic encoding');cs=v['polynomial'];i=v['root'];need(isinstance(cs,list) and 2<=len(cs)<=129 and all(type(c)is int and c.bit_length()<=16384 for c in cs) and cs[-1]!=0 and type(i)is int and 1<=i<len(cs),'algebraic bounds')
            z=cad.s.Symbol('_cad_root');return cad.s.CRootOf._new(cad.s.PurePoly(sum(c*z**j for j,c in enumerate(cs)),z),i-1)
        def pkey(e):return cad.sparse(e,cad.n)
        def event(op,args,work,pack,unpack):
            if self.depth:return work()
            key=digest([mid,op,args]);idx=len(self.records)
            if idx<len(self.old):
                rec=self.old[idx];need(rec['key']==key and rec['op']==op and rec['machine']==mid,'checkpoint operation mismatch')
                cad.tick(rec['work']);result=unpack(rec['value']);self.records.append(rec);return result
            if self.cap is not None and idx-len(self.old)>=self.cap:raise Pause()
            need(idx<MAX_RECORDS,'checkpoint record cap')
            before=cad.work
            shared_key=None;cached=None
            if self.shared is not None and op in ('factor','sign','roots'):
                shared_key=digest([engine_id(),cad.n,list(cad.order),cad.limits,op,args])
                cached=self.shared.lookup(shared_key,op,cad.limits['max_work']-before)
            if cached is not None:
                cad.tick(cached['work']);value=cached['value'];result=unpack(value)
            else:
                self.depth+=1
                try:result=work();value=pack(result)
                finally:self.depth-=1
            rec=normalized(dict(machine=mid,op=op,key=key,work=cad.work-before,value=value));self.records.append(rec)
            if shared_key is not None:self.shared.observe(shared_key,rec,cached is not None)
            return result
        # All nested calls are executed without the outer journal/cache. This gives
        # the same logical counters on cold and resumed runs, including root signs.
        cad._factors=lambda e:event('factor',[pkey(e)],lambda:CAD.factors(cad,e),lambda v:[pkey(p) for p in v],lambda v:tuple(expr(p) for p in v))
        cad._sign=lambda e,b:event('sign',[pkey(e),[encode(x) for x in b]],lambda:CAD.sign(cad,e,b),lambda v:v,lambda v:checked_sign(v))
        cad._roots=lambda e,b:event('roots',[pkey(e),[encode(x) for x in b]],lambda:CAD.roots(cad,e,b),lambda v:None if v is None else [encode(x) for x in v],lambda v:None if v is None else tuple(scalar(x) for x in v))
        original_psc=cad.psc
        def psc(p,q,k):
            def work():
                before=[set(row) for row in cad.levels];original_psc(p,q,k)
                return [[pkey(e) for e in sorted(row-prev,key=cad.s.default_sort_key)] for row,prev in zip(cad.levels,before)]
            def unpack(v):
                need(isinstance(v,list) and len(v)==cad.n,'checkpoint projection delta')
                for level,row in enumerate(v):
                    for item in row:
                        e=expr(item);need(e.free_symbols and max(i for i,x in enumerate(cad.x) if x in e.free_symbols)==level,'checkpoint polynomial level');cad.levels[level].add(e)
                        if sum(map(len,cad.levels))>cad.limits['max_projection']:raise CADLimit('projection count cap')
                return v
            event('psc',[pkey(p),pkey(q),k],work,lambda v:v,unpack)
        cad.psc=psc
        return cad
    def factory(self,cls,*args):return self.attach(cls(*args))

def checked_sign(v):
    need(type(v)is int and v in (-1,0,1),'checkpoint sign');return v

def run(model,old,cap,shared=None):
    validate_model(model);J=Journal(old,cap,shared);raw=model['raw'];opts=model['options'];route=model['route']
    cfg=model['acquisition'];controller=None
    def backend(r,which):
        if which=='equational':return ec.run(r,_checkpoint_factory=J.factory,**(opts if route=='equational' else {}))
        return partial.run(r,_factory=lambda *a:J.factory(CAD,*a),**(opts if route=='partial' else {}))
    class LocalController:
        def local_order(self,fs,phase):return fs
        def backend_run(self,r,which):return backend(r,which)
    class CheckpointRouteController(RouteController):
        def backend_run(self,r,which):
            self.attempt+=1;self.previous.clear()
            if which=='equational':return ec.run(r,_controller=self,_checkpoint_factory=J.factory)
            return partial.run(r,_factory=lambda d,o,l:J.factory(InstrumentedCAD,d,o,l,self),_controller=self)
    try:
        if route=='integral':r,c,_=integral.run(raw,_factory=lambda *a:J.factory(CAD,*a))
        elif cfg is None:
            if route=='local':r,c,_=local.run(raw,_controller=LocalController(),**opts)
            else:r,c,_=backend(raw,route)
        elif route=='partial':
            controller=Controller(cfg);r,c,_=partial.run(raw,_factory=lambda d,o,l:J.factory(InstrumentedCAD,d,o,l,controller),_controller=controller,**opts)
        else:
            controller=CheckpointRouteController(cfg|({'local':False} if route=='equational' else {}))
            if route=='local':r,c,_=local.run(raw,_controller=controller,**opts)
            else:
                controller.attempt=1;r,c,_=ec.run(raw,_controller=controller,_checkpoint_factory=J.factory,**opts)
        if controller is not None:
            stats=dict(queries=len(controller.trace),fallback=controller.fallback)
            if hasattr(controller,'local_queries'):stats['local_queries']=controller.local_queries
            r=dict(r,acquisition=stats);c=dict(cad=c,trace=controller.trace)
        status='finished';result=dict(summary=r,certificate=c)
    except Pause:status='paused';result=None
    need(len(J.records)>=len(old),'unused checkpoint suffix')
    return seal(model,J.records,status,result)

def seal(model,records,status,result):
    body=normalized(dict(schema=SCHEMA,engine=engine_id(),model=model,records=records,status=status,result=result))
    need(len(canonical(body).encode())<=MAX_BYTES-1024,'checkpoint byte cap')
    return body|{'sha256':digest(body)}

def validate_checkpoint(cp):
    need(isinstance(cp,dict) and set(cp)=={'schema','engine','model','records','status','result','sha256'},'checkpoint fields')
    need(cp['schema']==SCHEMA and cp['engine']==engine_id(),'checkpoint engine mismatch')
    need(cp['sha256']==digest({k:v for k,v in cp.items() if k!='sha256'}),'checkpoint digest mismatch')
    need(cp['status'] in ('paused','finished') and (cp['result'] is None)==(cp['status']=='paused'),'checkpoint status')
    need(isinstance(cp['records'],list) and len(cp['records'])<=MAX_RECORDS,'checkpoint record cap')
    for r in cp['records']:
        need(isinstance(r,dict) and set(r)=={'machine','op','key','work','value'} and type(r['machine']) is int and r['machine']>=0 and r['op'] in ('factor','sign','roots','psc') and isinstance(r['key'],str) and len(r['key'])==64 and type(r['work']) is int and 0<=r['work']<=10000000,'checkpoint record')
    validate_model(cp['model'])

def checkpoint_start(model,max_new_ops=64):
    need(type(max_new_ops)is int and 0<=max_new_ops<=MAX_RECORDS,'slice operation cap');return run(model,[],max_new_ops)

def checkpoint_resume(cp,max_new_ops=64,verify_prefix=False):
    validate_checkpoint(cp);need(cp['status']=='paused','checkpoint already finished');need(type(max_new_ops)is int and 1<=max_new_ops<=MAX_RECORDS,'slice operation cap');need(type(verify_prefix)is bool,'verify prefix flag')
    if verify_prefix:verify_checkpoint(cp)
    return run(cp['model'],cp['records'],max_new_ops)

def verify_checkpoint(cp):
    """Cold replay; no journal results are trusted, even with a valid SHA-256."""
    validate_checkpoint(cp);fresh=run(cp['model'],[],len(cp['records']) if cp['status']=='paused' else None)
    need(canonical(fresh)==canonical(cp),'checkpoint cold replay mismatch')
    return dict(status=cp['status'],operations=len(cp['records']),verified=True)

def checkpoint_job(cp):
    need(cp['status']=='finished','checkpoint not finished');verify_checkpoint(cp)
    return dict(kind=KIND,checkpoint=deepcopy(cp),summary=deepcopy(cp['result']['summary']))

def verify_checkpoint_job(job):
    need(set(job)=={'kind','checkpoint','summary'} and job['kind']==KIND,'checkpoint job fields');cp=job['checkpoint'];need(cp['status']=='finished','checkpoint not finished');verify_checkpoint(cp);need(canonical(job['summary'])==canonical(cp['result']['summary']),'checkpoint job summary mismatch');return job['summary']

def save_checkpoint(path,cp):
    validate_checkpoint(cp);path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',dir=path.parent)
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as f:f.write(canonical(cp)+'\n');f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
        if hasattr(os,'O_DIRECTORY'):
            dfd=os.open(path.parent,os.O_DIRECTORY)
            try:os.fsync(dfd)
            finally:os.close(dfd)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

def load_checkpoint(path):
    cp=json_read(Path(path));validate_checkpoint(cp);return cp

def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    a=sub.add_parser('start');a.add_argument('source',type=Path);a.add_argument('checkpoint',type=Path);a.add_argument('--ops',type=int,default=64)
    a=sub.add_parser('resume');a.add_argument('checkpoint',type=Path);a.add_argument('--ops',type=int,default=64);a.add_argument('--verify-prefix',action='store_true')
    a=sub.add_parser('verify');a.add_argument('checkpoint',type=Path)
    a=sub.add_parser('certify');a.add_argument('checkpoint',type=Path);a.add_argument('out',type=Path)
    a=p.parse_args()
    if a.command=='start':
        need(not a.checkpoint.exists(),'checkpoint already exists');cp=checkpoint_start(checkpoint_model(**json_read(a.source)),a.ops);save_checkpoint(a.checkpoint,cp)
    elif a.command=='resume':
        cp=checkpoint_resume(load_checkpoint(a.checkpoint),a.ops,a.verify_prefix);save_checkpoint(a.checkpoint,cp)
    elif a.command=='verify':print(canonical(verify_checkpoint(load_checkpoint(a.checkpoint))));return
    else:
        from .cli import publish
        publish(a.out,{'checkpoint':checkpoint_job(load_checkpoint(a.checkpoint))},{'source':a.checkpoint.name});return
    print(canonical(dict(status=cp['status'],operations=len(cp['records']),verified=False)))

if __name__=='__main__':main()
