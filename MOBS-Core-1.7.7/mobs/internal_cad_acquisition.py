"""Bounded acquisition inside conservative projection and partial lifting.
Only schedules complete projection obligations and existing, sound lifting
pruning. No learned observation can certify truth or remove obligations.
"""
from itertools import combinations
from .cad_core import CAD
from .cad_contract import raw_eliminate
from .partial_cad_contract import run
from .protocol import need, canonical

KIND='internal_cad_acquisition'

def settings(max_queries=64, projection=True, lifting=True):
    need(type(max_queries) is int and 0<=max_queries<=10000,'query cap')
    need(type(projection) is bool and type(lifting) is bool,'feature switches')
    return dict(max_queries=max_queries,projection=projection,lifting=lifting)

class Controller:
    def __init__(self,config):
        self.config=config;self.trace=[];self.fallback={'projection':0,'lifting':0};self.previous={}
    def acquire(self,cad,phase,level,observe,choose):
        if not self.config[phase] or len(self.trace)>=self.config['max_queries']:
            self.fallback[phase]+=1;return None
        # One deterministic work unit per acquisition, not a wall-clock bound.
        cad.tick();features=observe();action=choose(features)
        self.trace.append(dict(phase=phase,level=level,features=features,action=action,work=cad.work))
        return action
    def projection(self,cad,k,polys):
        def observe():
            degrees=[int(cad.s.Poly(p,cad.x[k]).degree()) for p in polys]
            return dict(polynomials=len(polys),degree_min=min(degrees,default=0),degree_max=max(degrees,default=0),lower_polynomials=sum(map(len,cad.levels[:k])))
        return self.acquire(cad,'projection',k,observe,lambda f:'degree_first' if f['degree_max']>f['degree_min'] else 'canonical')
    def lifting(self,cad,k,roots,quantifier,parent,polys):
        def observe():
            return dict(roots=len(roots),zero_section=any(r==0 for r in roots),quantifier=quantifier,parent=parent,polynomials=len(polys),nullifications=cad.nullifications,degree_drops=cad.degree_drops,previous_decisive=self.previous.get(k))
        def choose(f):
            if f['zero_section']:return 'zero_first'
            if f['previous_decisive'] is not None:return 'sections_first' if f['previous_decisive']['section'] else 'sectors_first'
            return 'sections_first' if f['degree_drops'] or f['quantifier']=='exists' else 'sectors_first'
        return self.acquire(cad,'lifting',k,observe,choose) or 'zero_first'
    def decisive(self,k,index,truth):
        self.previous[k]=dict(section=bool(index%2),truth=truth)

class InstrumentedCAD(CAD):
    def __init__(self,dimension,order,limits,controller):
        super().__init__(dimension,order,limits);self.controller=controller
    def project(self,top=None):
        # Same closure, truncations and pair obligations as full CAD; only
        # their evaluation order can change. Canonical output order retained.
        for k in range(self.n-1 if top is None else top,-1,-1):
            self.closure(k)
            if k==0:continue
            polys=self.ordered(k);action=self.controller.projection(self,k,polys)
            if action=='degree_first':
                polys=sorted(polys,key=lambda p:(int(self.s.Poly(p,self.x[k]).degree()),self.s.default_sort_key(p)))
            tr=[self.truncations(p,k) for p in polys];seen=set()
            def pair(p,q):
                key=tuple(sorted((p,q),key=self.s.default_sort_key))
                if key not in seen:
                    seen.add(key);self.psc(p,q,k)
            for ts in tr:
                for p in ts:pair(p,self.s.diff(p,self.x[k]))
            for a,b in combinations(tr,2):
                for p in a:
                    for q in b:pair(p,q)
        return [self.ordered(i) for i in range(self.n)]

def compute(raw,config):
    need(set(config)=={'max_queries','projection','lifting'},'internal acquisition config')
    config=settings(**config);controller=Controller(config)
    summary,certificate,_=run(raw,_factory=lambda d,o,l:InstrumentedCAD(d,o,l,controller),_controller=controller)
    # Unknown outcomes remain unknown, but the acquisition trace is replayable.
    return dict(summary,acquisition=dict(queries=len(controller.trace),fallback=controller.fallback)),dict(cad=certificate,trace=controller.trace)

def internal_cad_eliminate(dimension,formula,quantifiers=None,free_variables=None,limits=None,max_queries=64,projection=True,lifting=True):
    raw=raw_eliminate(dimension,formula,quantifiers,free_variables,limits);config=settings(max_queries,projection,lifting)
    summary,certificate=compute(raw,config)
    return dict(kind=KIND,model=dict(raw=raw,config=config),summary=summary,certificate=certificate)

def verify_internal_cad(job):
    need(job['kind']==KIND,'internal CAD kind');model=job['model']
    need(set(model)=={'raw','config'},'internal CAD model')
    summary,certificate=compute(model['raw'],model['config'])
    need(canonical(summary)==canonical(job['summary']) and canonical(certificate)==canonical(job['certificate']),'internal acquisition replay mismatch')
    return summary
