"""Demand-driven branch/guard-local CAD. No external decision solver.
Each local obligation is a complete EC/partial CAD problem; Boolean and
quantifier identities justify combination. Not a sample-point Hong/McCallum
projection operator; no assumption of global delineability across obligations.
"""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import canonical, need
from .exact_real_contract import poly, ser, atom, conj, disj, compile_formula
from .cad_contract import raw_eliminate, layout, options, optimize_model
from .partial_cad_contract import run as partial, endpoint
from .equational_cad_contract import run as equational
from .adaptive_contract import rat

KINDS={'local_cad_eliminate','local_cad_optimize','local_cad_quantified_optimum','local_cad_profile','local_cad_fiber'}
NEG={'eq':'ne','ne':'eq','gt':'le','le':'gt','ge':'lt','lt':'ge'}
T={'op':'true'}; F={'op':'false'}
class LocalLimit(Exception): pass


def settings(backend='equational',max_subproblems=128,max_clauses=256,max_regions=32,max_nodes=4096,fallback=True):
    need(backend in ('partial','equational'),'local CAD backend')
    for v,cap in ((max_subproblems,1024),(max_clauses,4096),(max_regions,256),(max_nodes,4096)):
        need(type(v) is int and 1<=v<=cap,'local CAD limit')
    need(type(fallback) is bool,'local fallback')
    return dict(backend=backend,max_subproblems=max_subproblems,max_clauses=max_clauses,max_regions=max_regions,max_nodes=max_nodes,fallback=fallback)


def relation(v,r):
    return {'eq':v==0,'ne':v!=0,'gt':v>0,'ge':v>=0,'lt':v<0,'le':v<=0}[r]


def literal_neg(f): return dict(f,relation=NEG[f['relation']])


def combine(op,fs):
    """Boolean identities only; flatten, deduplicate, remove complements."""
    identity='true' if op=='and' else 'false'; absorbing='false' if op=='and' else 'true'
    out=[];seen=set()
    for f in fs:
        for a in (f['args'] if f['op']==op else [f]):
            if a['op']==absorbing:return {'op':absorbing}
            if a['op']==identity:continue
            key=canonical(a)
            if key in seen:continue
            if a['op']=='atom' and canonical(literal_neg(a)) in seen:return {'op':absorbing}
            seen.add(key);out.append(a)
    return {'op':identity} if not out else out[0] if len(out)==1 else dict(op=op,args=out)


def nnf(f,d,neg=False):
    op=f['op']
    if op in ('true','false'):return T if (op=='true')!=neg else F
    if op=='atom':
        p=poly(f['poly'],d);r=NEG[f['relation']] if neg else f['relation']
        if not any(any(e) for e in p):return T if relation(p.get((0,)*d,0),r) else F
        # Canonicalize positive scaling, and normalize negative leading sign.
        lead=p[max(p)];r=({'gt':'lt','lt':'gt','ge':'le','le':'ge','eq':'eq','ne':'ne'}[r] if lead<0 else r)
        scaled={e:c/lead for e,c in p.items()}
        if any(max(c.numerator.bit_length(),c.denominator.bit_length())>4096 for c in scaled.values()):
            return atom(p,NEG[f['relation']] if neg else f['relation'])
        return atom(scaled,r)
    if op=='not':return nnf(f['arg'],d,not neg)
    if op=='implies':return nnf(disj({'op':'not','arg':f['args'][0]},f['args'][1]),d,neg)
    return combine(('or' if op=='and' else 'and') if neg else op,[nnf(a,d,neg) for a in f['args']])


def support(f):
    if f['op']=='atom':return {i for t in f['poly'] for i,e in enumerate(t['powers']) if e}
    if f['op']=='not':return support(f['arg'])
    return set().union(*(support(a) for a in f.get('args',[])))


def remap(f,d,indices,fixed=None):
    """Project coordinates absent from support, or specialize exact rationals."""
    fixed=fixed or {};op=f['op']
    if op=='atom':
        p={}
        for e,c in poly(f['poly'],d).items():
            need(all(not v or i in indices or i in fixed for i,v in enumerate(e)),'lost active coordinate')
            for i,v in fixed.items():c*=v**e[i]
            k=tuple(e[i] for i in indices);p[k]=p.get(k,Q(0))+c
        return atom(p,f['relation'])
    if op=='not':return dict(op=op,arg=remap(f['arg'],d,indices,fixed))
    if 'args' in f:return dict(op=op,args=[remap(a,d,indices,fixed) for a in f['args']])
    return f


def expand(f,indices,d):
    op=f['op']
    if op=='atom':
        p={}
        for e,c in poly(f['poly'],len(indices)).items():
            k=[0]*d
            for j,i in enumerate(indices):k[i]=e[j]
            p[tuple(k)]=c
        return atom(p,f['relation'])
    if op=='not':return dict(op=op,arg=expand(f['arg'],indices,d))
    if 'args' in f:return dict(op=op,args=[expand(a,indices,d) for a in f['args']])
    return f


def size(f):return 1+sum(size(a) for a in f.get('args',[]))+(size(f['arg']) if f['op']=='not' else 0)

def depth(f):return 1+max([depth(a) for a in f.get('args',[])]+([depth(f['arg'])] if f['op']=='not' else [0]))


def clauses(f):
    """Lazy DNF enumeration; contradictions discarded by exact literal rules."""
    op=f['op']
    if op=='false':return
    if op=='or':
        for a in f['args']:yield from clauses(a)
    elif op=='and':
        args=f['args']
        if not args:yield T;return
        stack=[(0,T,iter(clauses(args[0])))]
        while stack:
            i,acc,it=stack[-1]
            try:a=next(it)
            except StopIteration:stack.pop();continue
            b=combine('and',[acc,a])
            # Count even contradictory branches, without recursing through
            # every combination of their unneeded suffix.
            if b==F or i+1==len(args):yield b
            else:stack.append((i+1,b,iter(clauses(args[i+1]))))
    else:yield f


def components(f,bound):
    """Components of a connective by shared *bound* coordinates."""
    if f['op'] not in ('and','or'):return [f]
    groups=[]
    for a in f['args']:
        s=support(a)&bound;matches=[i for i,(b,_) in enumerate(groups) if s&b];fs=[a]
        for i in reversed(matches):
            b,old=groups.pop(i);s|=b;fs=old+fs
        groups.append((s,fs))
    return [combine(f['op'],fs) for _,fs in groups]


def guard_candidates(f,bound):
    out={}
    def scan(a):
        if a['op']=='atom' and not support(a)&bound:
            if support(a):
                k=canonical(a);n=literal_neg(a);nk=canonical(n)
                key=min(k,nk);out[key]=a if k==key else n
        else:
            for b in a.get('args',[]):scan(b)
    scan(f)
    return list(out.values())


def assume(f,g,value):
    if f['op']=='atom':
        if canonical(f)==canonical(g):return T if value else F
        if canonical(f)==canonical(literal_neg(g)):return F if value else T
        return f
    if f['op'] in ('and','or'):return combine(f['op'],[assume(a,g,value) for a in f['args']])
    return f


class Local:
    def __init__(self,raw,opts,controller=None):
        self.controller=controller;self.raw=raw;self.d=raw['dimension'];self.opts=opts;self.limits=options(raw['limits']);self.cache={};self.events=[]
        self.stats=dict(local_projections=0,cache_hits=0,clauses=0,regions=0,independent_splits=0,distribution_splits=0,vacuous_variables=0,decisive_clauses=0,boolean_short_circuits=0,unresolved_local=0,cells=0,projection_polynomials=0,work=0,max_local_dimension=0)
    def check(self,f):
        if size(f)>self.opts['max_nodes'] or depth(f)>64:raise LocalLimit('local formula size/depth cap')
        return f
    def record(self,kind,**kw):
        if len(self.events)>=20000:raise LocalLimit('local proof event cap')
        self.events.append(dict(rule=kind,**kw))
    def call(self,f,qs):
        """Complete projection on one active subproblem, compacted coordinates."""
        bound={i for i,_ in qs};active=support(f);free=sorted(active-bound)
        live=[(i,q) for i,q in qs if i in active]
        if not live:return f
        ids=free+[i for i,_ in live];m=len(ids);qs2=[]
        for j,(_,q) in enumerate(live,len(free)):
            if qs2 and qs2[-1]['kind']==q:qs2[-1]['variables'].append(j)
            else:qs2.append(dict(kind=q,variables=[j]))
        sub=raw_eliminate(m,remap(f,self.d,ids),qs2,list(range(len(free))),self.limits)
        key=canonical(sub)
        if key in self.cache:
            r,c,idx=self.cache[key];self.stats['cache_hits']+=1;self.record('reuse',target=idx,coordinates=ids)
        else:
            if self.stats['local_projections']>=self.opts['max_subproblems']:raise LocalLimit('local projection cap')
            self.stats['local_projections']+=1;self.stats['max_local_dimension']=max(self.stats['max_local_dimension'],m)
            run=equational if self.opts['backend']=='equational' else partial
            r,c,_=(run(sub) if self.controller is None else self.controller.backend_run(sub,self.opts['backend']));idx=len(self.events)
            self.record('projection',coordinates=ids,problem=sub,summary=r,certificate=c)
            self.cache[key]=(r,c,idx)
            self.stats['cells']+=sum(r.get('cells_per_level',[]));self.stats['projection_polynomials']+=r.get('projection_polynomials',0);self.stats['work']+=r.get('work',0)
            if r['status']=='unknown':self.stats['unresolved_local']+=1
        if r['status']=='unknown':return None
        return self.check(nnf(expand(r['formula'],free,self.d),self.d))
    def merge(self,op,iterable):
        values=[];unknown=False
        for f in iterable:
            if f is None:unknown=True;continue
            if f==(T if op=='or' else F):
                self.stats['boolean_short_circuits']+=1;self.record('boolean-short-circuit',connective=op);return f
            values.append(f)
        return None if unknown else self.check(combine(op,values))
    def solve(self,f,qs):
        self.check(f);active=support(f);old=qs;qs=[(i,q) for i,q in qs if i in active]
        if len(qs)!=len(old):self.stats['vacuous_variables']+=len(old)-len(qs);self.record('vacuous',removed=[i for i,q in old if i not in active])
        if not qs:return f
        bound={i for i,_ in qs};op=f['op']
        # Independent bound-variable components commute with either kind of
        # quantifier, even across alternating blocks. Free variables can be shared.
        cs=components(f,bound)
        if len(cs)>1:
            self.stats['independent_splits']+=1;self.record('components',connective=op,count=len(cs))
            return self.merge(op,(self.solve(a,qs) for a in self.schedule(cs,'components')))
        # Quantifier distributes over disjunction (exists) or conjunction (forall).
        if all(q==qs[0][1] for _,q in qs) and op==('or' if qs[0][1]=='exists' else 'and'):
            self.stats['distribution_splits']+=1;self.record('distribution',connective=op,count=len(f['args']))
            return self.merge(op,(self.solve(a,qs) for a in self.schedule(f['args'],'distribution')))
        # Innermost homogeneous block. Eliminate it locally before outer blocks.
        j=len(qs)-1
        while j and qs[j-1][1]==qs[-1][1]:j-=1
        inner=qs[j:];outer=qs[:j]
        g=self.block(f,inner)
        return None if g is None else self.solve(g,outer)
    def schedule(self,fs,phase):
        return fs if self.controller is None else self.controller.local_order(fs,phase)
    def block(self,f,qs):
        live={i for i,q in qs};q=qs[-1][1]
        # Partition the retained coordinates by an exact sign predicate.
        # On each region, simplify the matrix BEFORE any projection.
        gs=guard_candidates(f,live)
        if gs and self.stats['regions']<self.opts['max_regions']:
            g=(min(gs,key=canonical) if self.controller is None else self.controller.local_order(sorted(gs,key=canonical),'guard')[0]);self.stats['regions']+=1;self.record('guard',predicate=g)
            pieces=[]
            for v in (True,False):
                a=assume(f,g,v);r=self.solve(a,qs)
                if r is None:return None
                pieces.append(combine('and',[g if v else literal_neg(g),r]))
            return self.check(combine('or',pieces))
        # Dual universal to an existential DNF. Each clause has its own CAD;
        # different clauses are never multiplied into a global projection set.
        mat=f if q=='exists' else nnf(f,self.d,True)
        exists=[(i,'exists') for i,_ in qs];pieces=[];unknown=False
        for a in clauses(mat):
            self.stats['clauses']+=1
            if self.stats['clauses']>self.opts['max_clauses']:raise LocalLimit('local clause cap')
            if a==F:continue
            self.record('clause',formula=a)
            cs=components(a,{i for i,_ in exists})
            if len(cs)>1:
                self.stats['independent_splits']+=1;self.record('clause-components',count=len(cs))
                r=self.merge('and',(self.call(b,exists) for b in self.schedule(cs,'clause_components')))
            else:r=self.call(a,exists)
            if r==T:
                self.record('decisive-clause');self.stats['decisive_clauses']+=1
                return T if q=='exists' else F
            if r is None:unknown=True
            else:pieces.append(r)
            self.check(combine('or',pieces))
        if unknown:return None
        r=combine('or',pieces)
        return self.check(r if q=='exists' else nnf(r,self.d,True))


def run(raw,_controller=None,**opts):
    opts=settings(**opts);order,qs=layout(raw);d=raw['dimension'];free=raw['free_variables'];L=Local(raw,opts,_controller);fallback_reason=None
    try:
        f=L.solve(nnf(raw['formula'],d),list(zip(order[len(free):],qs)))
        if f is None:fallback_reason='unresolved local projection'
        else:
            need(support(f)<=set(free),'local result still contains bound variable');qf=remap(f,d,free)
            compile_formula(qf,[f'x{i}' for i in free]);truth=(qf==T) if not free else None
            need(free or qf in (T,F),'closed local result not Boolean')
            return dict(status='eliminated',formula=qf,truth=truth,free_variables=free,statistics=L.stats,mode='local',certificates=1,exact=1),dict(events=L.events),None
    except LocalLimit as e:fallback_reason=str(e)
    # Exact fallback is separate; no inference from an unfinished local tree.
    if opts['fallback']:
        r,c,C=partial(raw) if _controller is None else _controller.backend_run(raw,'partial')
        return r|dict(mode='fallback',local_statistics=L.stats,fallback_reason=fallback_reason),dict(events=L.events,fallback=c),C
    return dict(status='unknown',reason=fallback_reason,formula=None,truth=None,free_variables=free,statistics=L.stats,mode='local',certificates=1,exact=0),dict(events=L.events),None


def optimum(raw,sense,opts):
    r,c,_=run(raw,**opts)
    if r['status']=='unknown':return dict(status='unknown',sense=sense,value=None,attainment='undetermined',elimination=r,certificates=1,exact=0),dict(local=c)
    # Only a one-dimensional final decomposition is needed, no cross-branch
    # resultants in the eliminated coordinates.
    final=raw_eliminate(1,r['formula'],free_variables=[0],limits=raw['limits'])
    out,proof=endpoint(final,sense)
    return out|dict(local_elimination=r),dict(local=c,endpoint=proof)


def fiber(raw,fixed,opts):
    order,qs=layout(raw);d=raw['dimension'];free=raw['free_variables'];need(isinstance(fixed,list) and bool(fixed),'fiber fixed coordinates')
    values={}
    for entry in fixed:
        need(isinstance(entry,dict) and set(entry)=={'variable','value'},'fiber entry');i=entry['variable'];need(type(i)is int and i in free and i not in values,'fiber coordinate must be free and unique');values[i]=rat(entry['value'])
    ids=[i for i in range(d) if i not in values];remaining=[i for i in free if i not in values]
    f=remap(raw['formula'],d,ids,values)
    if not ids:
        f=nnf(f,0);need(f in (T,F),'constant fiber');return dict(status='eliminated',truth=f==T,formula=f,free_variables=[],fixed=fixed,certificates=1,exact=1),dict(constant=f)
    sub=raw_eliminate(len(ids),f,[dict(kind=q['kind'],variables=[ids.index(i) for i in q['variables']]) for q in raw['quantifiers']],[ids.index(i) for i in remaining],raw['limits'])
    r,c,_=run(sub,**opts);return r|dict(free_variables=remaining,fixed=fixed),dict(specialized=sub,proof=c)


def compute(k,m):
    need(k in KINDS,'local CAD kind');opts=settings(**m['options'])
    if k=='local_cad_eliminate':r,c,_=run(m['elimination'],**opts);return r,c
    if k=='local_cad_fiber':return fiber(m['elimination'],m['fixed'],opts)
    if k=='local_cad_optimize':return optimum(optimize_model(**m['optimization']),m['optimization']['sense'],opts)
    if k=='local_cad_quantified_optimum':return optimum(m['elimination'],m['sense'],opts)
    cs=m['constraints'];need(1<=len(cs)<=7,'local profile size');checks=[];levels=[]
    for n in range(1,len(cs)+1):
        rows=[]
        for j in combinations(range(len(cs)),n):
            r,c,_=run(raw_eliminate(m['dimension'],conj(m['domain'],*(cs[i] for i in j)),limits=m['limits']),**opts);checks.append(dict(subset=list(j),summary=r,certificate=c));rows.append(r['truth'])
        levels.append('incompatible' if False in rows else 'compatible' if all(v is True for v in rows) else 'unknown')
    return dict(levels=levels,critical_order=next((i+1 for i,v in enumerate(levels) if v=='incompatible' and all(w=='compatible' for w in levels[:i])),None),certificates=len(checks),exact=sum(j['summary']['exact'] for j in checks)),checks


def verify(job):
    r,c=compute(job['kind'],job['model']);need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'local CAD replay mismatch');return r
