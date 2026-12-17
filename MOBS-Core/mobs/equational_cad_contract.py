"""Conservative EC projection at the innermost quantified coordinate.

Retain all coefficients and truncation PSCs involving the EC, not only generic
resultants. Lower levels use the historical full sign-invariant projection.
Nullification of the designated EC triggers a full partial-CAD restart.
"""
from itertools import combinations
from .cad_core import CAD, CADLimit
from .cad_contract import raw_eliminate, optimize_model, options
from .partial_cad_contract import run as full_run, endpoint, reorder, settings
from .exact_real_contract import poly, ser, times, conj
from .protocol import canonical, need

KINDS={'equational_cad_eliminate','equational_cad_optimize','equational_cad_quantified_optimum','equational_cad_profile'}

class ECNullification(Exception):
    pass


def guards(f,d,want=True):
    """Syntactically prove: truth(f)==want implies a candidate vanishes.

    At conjunctive nodes any required child's equation is sufficient. At
    disjunctive nodes the product of one guard per alternative is sufficient.
    No equation is inferred from a sample or a numerical solver.
    """
    op=f['op']
    if op=='atom':
        if (f['relation']=='eq' and want) or (f['relation']=='ne' and not want):
            p=poly(f['poly'],d)
            return [p] if p and any(any(e) for e in p) else []
        return []
    if op=='not':return guards(f['arg'],d,not want)
    if op in ('true','false'):return []
    if op=='implies':
        a,b=f['args'];return guards({'op':'or','args':[{'op':'not','arg':a},b]},d,want)
    children=[guards(a,d,want) for a in f['args']]
    if (op=='and')==want:
        return [p for row in children for p in row][:128]
    if not children or any(not row for row in children):return []
    # One deterministic low-degree choice per alternative; caps are conservative.
    p={(0,)*d:1}
    for row in children:
        q=min(row,key=lambda r:(max(map(sum,r)),len(r),canonical(ser(r))))
        if len(p)*len(q)>4096 or max(map(sum,p))+max(map(sum,q))>128:return []
        p=times(p,q)
    return [p]


class EquationalCAD(CAD):
    def __init__(self,dimension,order,limits,guard):
        super().__init__(dimension,order,limits)
        self.guard=self.expr(guard)
        self.ec_stats=dict(top_polynomials=0,ec_factors=0,psc_pairs=0,omitted_pairs=0,section_stacks=0,omitted_sectors=0,empty_section_stacks=0)

    def project(self):
        k=self.n-1;s=self.s;x=self.x[k]
        self.add(self.guard)
        ec={p for p in self._factors(self.guard) if x in p.free_symbols}
        need(bool(ec),'EC must depend on innermost coordinate')
        ps=self.ordered(k)
        controller=getattr(self,'controller',None)
        if controller is not None:
            ps=controller.ec_projection(self,k,ps,ec)
        tr={p:self.truncations(p,k) for p in ps};seen=set()
        def pair(p,q):
            key=tuple(sorted((p,q),key=s.default_sort_key))
            if key not in seen:
                seen.add(key);self.psc(p,q,k)
        # All coefficients are projected (including those of non-EC factors).
        # Only EC self-PSCs and EC-related cross-PSCs are needed.
        for p in ps:
            if p in ec:
                for a in tr[p]:pair(a,s.diff(a,x))
        omitted=0
        for p,q in combinations(ps,2):
            if p in ec or q in ec:
                for a in tr[p]:
                    for b in tr[q]:pair(a,b)
            else:omitted+=len(tr[p])*len(tr[q])
        omitted+=sum(len(tr[p]) for p in ps if p not in ec)
        self.ec_stats.update(top_polynomials=len(ps),ec_factors=len(ec),psc_pairs=len(seen),omitted_pairs=omitted)
        # Full derivative closure and full PSC projection at every lower level.
        if controller is not None:
            from .internal_cad_acquisition import InstrumentedCAD
            return InstrumentedCAD.project(self,top=k-1)
        return super().project(top=k-1)

    def equational_roots(self,base):
        # The original EC, not a cancelled primitive part, governs the fibre.
        r=set()
        for f in self._factors(self.guard):
            if self.x[-1] not in f.free_symbols:
                if self._sign(f,base)==0:raise ECNullification('designated equation nullified by content')
                continue
            roots=self._roots(f,base)
            if roots is None:raise ECNullification('designated equation nullified')
            r.update(roots)
            self.degree_drops+=int(self.specialized(f,base).degree()<self.s.Poly(f,self.x[-1]).degree())
        self.ec_stats['section_stacks']+=1;self.ec_stats['omitted_sectors']+=len(r)+1
        self.ec_stats['empty_section_stacks']+=int(not r)
        return r


def ec_options(strategy='zero_first',pruning=True,ordering='input',fallback=True):
    need(type(fallback) is bool,'EC fallback boolean')
    return settings(strategy,pruning,ordering)|{'fallback':fallback}


def run(raw,strategy='zero_first',pruning=True,ordering='input',fallback=True,_controller=None,_checkpoint_factory=None):
    ec_options(strategy,pruning,ordering,fallback)
    opts=dict(strategy=strategy,pruning=pruning,ordering=ordering)
    order,qs=reorder(raw,ordering);d=raw['dimension'];chosen=None
    if qs:
        candidates=[p for p in guards(raw['formula'],d,qs[-1]=='exists') if any(e[order[-1]] for e in p)]
        if candidates:chosen=min(candidates,key=lambda p:(max(e[order[-1]] for e in p),max(map(sum,p)),len(p),canonical(ser(p))))
    reason='no syntactic EC at innermost quantified coordinate'
    details=dict(guard=None,quantifier=qs[-1] if qs else None,mode='fallback',fallback_reason=None)
    if chosen is not None:
        details['guard']=ser(chosen)
        holder=[]
        def factory(*a):
            C=EquationalCAD(*a,chosen) if _checkpoint_factory is None else _checkpoint_factory(EquationalCAD,*a,chosen);holder.append(C)
            if _controller is not None:C.controller=_controller
            return C
        try:
            r,c,C=full_run(raw,**opts,_factory=factory,_controller=_controller)
            details.update(mode='reduced',statistics=holder[0].ec_stats)
            return r|{'equational':details},c,C
        except ECNullification as e:
            reason=str(e);details['discarded_attempt']=holder[0].ec_stats
    details['fallback_reason']=reason
    if not fallback:
        return dict(status='unknown',reason=reason,truth=None,formula=None,free_variables=raw['free_variables'],certificates=1,exact=0,equational=details|{'mode':'unresolved'}),None,None
    if _controller is None:
        r,c,C=full_run(raw,**opts) if _checkpoint_factory is None else full_run(raw,**opts,_factory=lambda *a:_checkpoint_factory(CAD,*a))
    else:
        from .internal_cad_acquisition import InstrumentedCAD
        _controller.previous.clear()
        _controller.attempt+=1
        r,c,C=full_run(raw,**opts,_factory=lambda d,o,l:(InstrumentedCAD(d,o,l,_controller) if _checkpoint_factory is None else _checkpoint_factory(InstrumentedCAD,d,o,l,_controller)),_controller=_controller)
    return r|{'equational':details},c,C


def compute(k,m):
    opts=m['options'];ec_options(**opts)
    if k=='equational_cad_eliminate':r,c,_=run(m['elimination'],**opts);return r,c
    if k=='equational_cad_optimize':return endpoint(optimize_model(**m['optimization']),m['optimization']['sense'],_runner=run,**opts)
    if k=='equational_cad_quantified_optimum':return endpoint(m['elimination'],m['sense'],_runner=run,**opts)
    need(k=='equational_cad_profile','EC CAD kind');cs=m['constraints'];need(1<=len(cs)<=7,'profile size')
    checks=[];levels=[]
    for n in range(1,len(cs)+1):
        rows=[]
        for j in combinations(range(len(cs)),n):
            r,c,_=run(raw_eliminate(m['dimension'],conj(m['domain'],*(cs[i] for i in j)),limits=m['limits']),**opts)
            checks.append(dict(subset=list(j),summary=r,certificate=c));rows.append(r['truth'])
        levels.append('incompatible' if False in rows else 'compatible' if all(v is True for v in rows) else 'unknown')
    return dict(levels=levels,critical_order=next((i+1 for i,v in enumerate(levels) if v=='incompatible' and all(w=='compatible' for w in levels[:i])),None),certificates=len(checks),exact=sum(j['summary']['exact'] for j in checks)),checks


def verify(job):
    r,c=compute(job['kind'],job['model'])
    need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'EC CAD replay mismatch');return r
