"""Bounded internal scheduling for EC and branch-local CAD.
No new projection operator or pruning rule. Replay includes discarded attempts.
"""
from .protocol import need, canonical
from .cad_contract import raw_eliminate
from .internal_cad_acquisition import Controller, InstrumentedCAD, settings
from . import equational_cad_contract as ec, local_cad_contract as local, partial_cad_contract as partial

KIND='internal_cad_routes'

class RouteController(Controller):
    def __init__(self,config):
        super().__init__(config)
        self.local_queries=0
        self.attempt=0
        self.fallback['local']=0
    def acquire(self,cad,phase,level,observe,choose):
        action=super().acquire(cad,phase,level,observe,choose)
        if action is not None:self.trace[-1]['attempt']=self.attempt
        return action
    def ec_projection(self,cad,k,ps,ec_factors):
        def observe():
            degrees=[int(cad.s.Poly(p,cad.x[k]).degree()) for p in ps]
            return dict(polynomials=len(ps),ec_factors=len(ec_factors),degree_min=min(degrees,default=0),degree_max=max(degrees,default=0),reduced=True)
        action=self.acquire(cad,'projection',k,observe,lambda f:'ec_degree_first')
        if action is None:return ps
        return sorted(ps,key=lambda p:(p not in ec_factors,int(cad.s.Poly(p,cad.x[k]).degree()),cad.s.default_sort_key(p)))
    def local_order(self,fs,phase):
        if len(fs)<2:return fs
        if not self.config['local'] or len(self.trace)>=self.config['max_queries']:
            self.fallback['local']+=1;return fs
        features=[dict(nodes=local.size(f),variables=len(local.support(f))) for f in fs]
        order=sorted(range(len(fs)),key=lambda i:(features[i]['variables'],features[i]['nodes'],i))
        self.local_queries+=1
        self.trace.append(dict(phase='local',operation=phase,features=features,action='sparse_first',permutation=order,attempt=self.attempt))
        return [fs[i] for i in order]
    def backend_run(self,raw,backend):
        self.attempt+=1;self.previous.clear()
        if backend=='equational':return ec.run(raw,_controller=self)
        return partial.run(raw,_factory=lambda d,o,l:InstrumentedCAD(d,o,l,self),_controller=self)

def compute(model):
    need(set(model)=={'raw','route','config','options'},'internal routes model')
    cfg=model['config'];need(set(cfg)=={'max_queries','projection','lifting','local'},'route config')
    settings(cfg['max_queries'],cfg['projection'],cfg['lifting']);need(type(cfg['local']) is bool,'local switch')
    route=model['route'];need(route in ('equational','local'),'route')
    c=RouteController(cfg);raw=model['raw'];opts=model['options']
    if route=='equational':
        ec.ec_options(**opts);need(opts['strategy']=='zero_first','instrumentation requires zero_first baseline');c.attempt=1
        r,proof,_=ec.run(raw,_controller=c,**opts)
    else:
        local.settings(**opts);r,proof,_=local.run(raw,_controller=c,**opts)
    summary=dict(r,acquisition=dict(queries=len(c.trace),local_queries=c.local_queries,fallback=c.fallback))
    return summary,dict(cad=proof,trace=c.trace)

def internal_cad_routes(dimension,formula,quantifiers=None,free_variables=None,limits=None,route='equational',max_queries=64,projection=True,lifting=True,local_queries=True,options=None):
    cfg=dict(max_queries=max_queries,projection=projection,lifting=lifting,local=local_queries)
    need(route in ('equational','local'),'route')
    opts=(ec.ec_options() if route=='equational' else local.settings())|({} if options is None else options)
    # The scheduler's zero-budget default is the historical zero-first strategy.
    if route=='equational':need(opts['strategy']=='zero_first','instrumentation requires zero_first baseline')
    model=dict(raw=raw_eliminate(dimension,formula,quantifiers,free_variables,limits),route=route,config=cfg,options=opts)
    r,c=compute(model);return dict(kind=KIND,model=model,summary=r,certificate=c)

def verify_internal_cad_routes(job):
    need(job['kind']==KIND,'internal routes kind')
    r,c=compute(job['model']);need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'internal routes replay mismatch')
    return r
