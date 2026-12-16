"""Exact endpoint certificates. Discovery is intentionally outside the trust boundary."""
from fractions import Fraction as Q
from .protocol import need,canonical
from .adaptive_contract import rat
from .exact_real_contract import dimension,compile_formula,poly,pterm,wrap
from .automatic_algebraic_backend import run
from .exact_real_backend import numeral,value_term,isolate,compare_values,subtract_values
from itertools import combinations

KINDS={'automatic_algebraic_optimum','automatic_quantified_optimum','automatic_dynamic_causal','automatic_dynamic_game','automatic_dynamic_profile','automatic_algebraic_range'}

class RangeProblem:
    """A scalar semialgebraic value set R(z), with an optional quantified domain."""
    def __init__(self,raw):
        self.raw=raw;self.names=dimension(raw['dimension']);self.t=raw['timeout_ms'];need(type(self.t)is int and 10<=self.t<=60000,'timeout milliseconds')
        self.sense=raw['sense'];need(self.sense in ('min','max'),'sense');self.better='<' if self.sense=='min' else '>';self.z='z';self.aux=[];self.quantified=False
        if raw['kind']=='polynomial':
            self.aux=self.names;f=compile_formula(raw['formula'],self.names);v=pterm(poly(raw['objective'],len(self.names)),self.names);self.body=f'(and {f} (= z {v}))';self.closed=wrap('exists',self.aux,self.body)
        else:
            need(raw['kind']=='quantified' and raw['objective'] is None,'range kind');names=['z']+self.names[1:];f=compile_formula(raw['formula'],names);qs=raw['quantifiers'];need(isinstance(qs,list) and len(qs)<=32,'quantifier blocks');seen=[]
            for q in qs:
                need(isinstance(q,dict) and set(q)=={'kind','variables'} and q['kind'] in ('exists','forall') and isinstance(q['variables'],list) and q['variables'],'quantifier block');need(all(type(i)is int and 1<=i<len(names) for i in q['variables']),'quantified index');seen+=q['variables']
            need(sorted(seen)==list(range(1,len(names))),'quantifiers must bind all except coordinate 0 exactly once');self.closed=f
            for q in reversed(qs):self.closed=wrap(q['kind'],[names[i] for i in q['variables']],self.closed)
            if all(q['kind']=='exists' for q in qs):self.aux=names[1:];self.body=f
            else:self.quantified=True;self.body=self.closed
    def query(self,relation=None,value=None,witness=False):
        f=self.body if relation is None else f'(and {self.body} ({relation} z {value_term(value)}))'
        s,v=run(f,['z']+self.aux,quantified=self.quantified,timeout_ms=self.t,witness=witness)
        return s,None if v is None else v[0]
    def bound(self,v):return self.query(self.better,v)[0]
    def equal(self,v):return self.query('=',v)[0]
    def tight(self,v):
        b=value_term(v);target=f'(+ {b} e)' if self.sense=='min' else f'(- {b} e)';f=wrap('forall',['e'],f'(=> (> e 0) '+wrap('exists',['z'],f'(and {self.closed} ({self.better} z {target}))')+')');return run(f,quantified=True,timeout_ms=self.t)[0]
    def unbounded(self):
        f=wrap('forall',['b'],wrap('exists',['z'],f'(and {self.closed} ({self.better} z b))'));return run(f,quantified=True,timeout_ms=self.t)[0]
    def endpoint_model(self):
        # Model extraction from the first-order characterization of the unique endpoint.
        bound='(not '+wrap('exists',['z'],f'(and {self.closed} ({self.better} z b))')+')';attained=wrap('exists',['z'],f'(and {self.closed} (= z b))');s,v=run(f'(and {bound} {attained})',['b'],quantified=True,timeout_ms=self.t,witness=True)
        if s=='sat':return v[0]
        target='(+ b e)' if self.sense=='min' else '(- b e)';tight=wrap('forall',['e'],f'(=> (> e 0) '+wrap('exists',['z'],f'(and {self.closed} ({self.better} z {target}))')+')');s,v=run(f'(and {bound} {tight})',['b'],quantified=True,timeout_ms=self.t,witness=True)
        return v[0] if s=='sat' else None


def relax(f,neg=False):
    """Superset of the closure, used only to propose a path anchor."""
    op=f['op']
    if op=='not':return relax(f['arg'],not neg)
    if op=='implies':return relax(dict(op='or',args=[dict(op='not',arg=f['args'][0]),f['args'][1]]),neg)
    if op in ('and','or'):return dict(op=({'and':'or','or':'and'}[op] if neg else op),args=[relax(x,neg) for x in f['args']])
    if op in ('true','false'):return dict(op=({'true':'false','false':'true'}[op] if neg else op))
    r=f['relation'];r={'eq':'ne','ne':'eq','gt':'le','ge':'lt','lt':'ge','le':'gt'}[r] if neg else r
    if r=='ne':return dict(op='true')
    return dict(f,relation={'gt':'ge','lt':'le'}.get(r,r))

def path_check(P,v,path):
    """Quantifier-free verification of a constructive approach to an endpoint.
    The entire path lies in the original domain and approaches the value.
    No closure approximation is accepted as proof by itself.
    """
    need(P.raw['kind']=='polynomial','paths for polynomial domains');need(isinstance(path,dict),'path');kind=path['kind'];n=P.names;d=len(n);r=rat(path['radius']);need(0<r<=1,'path radius');t='t';b=value_term(v);F=compile_formula(P.raw['formula'],n);V=pterm(poly(P.raw['objective'],d),n);ps=path['powers'];need(isinstance(ps,list) and len(ps)==d and all(type(k)is int for k in ps),'path powers');target=path['target'];need(isinstance(target,list) and len(target)==d,'path target');vals=[value_term(x) for x in target];conds=[]
    def power(k):return '1' if k==0 else t if k==1 else '(* '+' '.join([t]*k)+')'
    if kind=='interpolation':
        need(set(path)=={'kind','anchor','target','powers','radius'} and all(1<=k<=8 for k in ps),'interpolation path fields');anchor=path['anchor'];need(isinstance(anchor,list) and len(anchor)==d,'path anchor');a=[value_term(x) for x in anchor]
        if run(f'(distinct {pterm(poly(P.raw["objective"],d),a)} {b})',timeout_ms=P.t)[0]!='unsat':return False
        for x,A,B,k in zip(n,a,vals,ps):conds.append(f'(= {x} (+ {A} (* {power(k)} (- {B} {A}))))')
        bad='(not '+F+')'
    else:
        need(kind=='monomial' and set(path)=={'kind','target','powers','radius','slope'} and all(-8<=k<=8 for k in ps),'monomial path fields');K=rat(path['slope']);need(K>0,'path slope')
        for x,A,k in zip(n,vals,ps):conds.append(f'(= {x} (* {A} {power(k)}))' if k>=0 else f'(= (* {x} {power(-k)}) {A})')
        e=f'(* {numeral(K)} t)';bad=f'(or (not {F}) (> (- {V} {b}) {e}) (> (- {b} {V}) {e}))'
    query='(and (> t 0) (<= t '+numeral(r)+') '+' '.join(conds)+' '+bad+')'
    return run(query,[t]+n,timeout_ms=P.t)[0]=='unsat'

def point(P,value=None,relaxed=False):
    need(P.raw['kind']=='polynomial','polynomial domain point');F=compile_formula(relax(P.raw['formula']) if relaxed else P.raw['formula'],P.names)
    if value is not None:F=f'(and {F} (= {pterm(poly(P.raw["objective"],len(P.names)),P.names)} {value_term(value)}))'
    s,w=run(F,P.names,timeout_ms=P.t,witness=True);return w if s=='sat' else None

def validate_options(raw):
    need(set(raw)=={'kind','dimension','formula','objective','quantifiers','sense','timeout_ms','isolation_bits'},'automatic model fields');need(type(raw['isolation_bits'])is int and 1<=raw['isolation_bits']<=256,'isolation bits');need(raw['kind'] in ('polynomial','quantified'),'range kind');need(raw['quantifiers'] is None if raw['kind']=='polynomial' else raw['objective'] is None,'range fields')
    return RangeProblem(raw)

def result(raw,certificate):
    P=validate_options(raw);c=certificate;need(isinstance(c,dict) and 'status' in c,'certificate');status=c['status'];need(status in ('optimal','interval','unknown','infeasible','unbounded'),'status');out=dict(status=status,sense=P.sense,value=None,attainment='undetermined',isolation=None,bounds=None,certificates=1,exact=int(status in ('optimal','infeasible','unbounded')))
    if status=='unknown':need(set(c)=={'status'},'unknown certificate');return out
    if status=='infeasible':need(set(c)=={'status'} and P.query()[0]=='unsat','infeasibility not certified');return out
    if status=='unbounded':need(set(c)=={'status'} and P.unbounded()=='sat','unboundedness not certified');return out
    if status=='interval':
        need(set(c)=={'status','bounds'} and isinstance(c['bounds'],list) and len(c['bounds'])==2,'interval certificate');l,u=map(rat,c['bounds']);need(l<=u,'interval order');lo={'rational':l};hi={'rational':u}
        if P.sense=='min':need(P.bound(lo)=='unsat' and P.query('<=',hi)[0]=='sat','minimum interval not certified')
        else:need(P.bound(hi)=='unsat' and P.query('>=',lo)[0]=='sat','maximum interval not certified')
        return dict(out,bounds=[l,u])
    need(set(c) in ({'status','value','attainment'},{'status','value','attainment','path'}),'optimal certificate fields');v=c['value'];a=c['attainment'];need(a in ('attained','not_attained','undetermined'),'attainment');iv=isolate(v,raw['isolation_bits']);need(P.bound(v)=='unsat','strict improvement not excluded');s=P.equal(v)
    if a=='attained':need(s=='sat' and 'path' not in c,'attainment not certified')
    else:
        if a=='not_attained':need(s=='unsat','nonattainment not certified')
        need(path_check(P,v,c['path']) if 'path' in c else P.tight(v)=='sat','endpoint tightness not certified')
    return dict(out,value=v,attainment=a,isolation=iv,bounds=iv)


def scalar_model(dimension,domain,objective,sense='min',timeout_ms=2000,isolation_bits=48):
    return dict(kind='polynomial',dimension=dimension,formula=domain,objective=objective,quantifiers=None,sense=sense,timeout_ms=timeout_ms,isolation_bits=isolation_bits)

def quantified_model(dimension,formula,quantifiers,sense='min',timeout_ms=2000,isolation_bits=48):
    return dict(kind='quantified',dimension=dimension,formula=formula,objective=None,quantifiers=quantifiers,sense=sense,timeout_ms=timeout_ms,isolation_bits=isolation_bits)

def dynamic_model(raw):
    from .exact_dynamic_contract import compile_problem
    kind=raw['analysis'];need(kind in ('audit','bounds'),'dynamic optimization analysis');d,f,obj,_=compile_problem(raw,kind)
    return scalar_model(d,f,obj,'min' if kind=='audit' else raw['sense'],raw['timeout_ms'],raw['isolation_bits'])

def game_model(raw):
    from .exact_dynamic_contract import compile_problem
    from .exact_real_contract import var,plus,times,const,atom,conj
    d,mechanism,scores,P=compile_problem(raw,'game');base=P.M.D;n=d+1
    def lift(p):return {(0,)+k:v for k,v in p.items()}
    def lift_formula(f):
        op=f['op']
        if op=='atom':return atom(lift(poly(f['poly'],d)),f['relation'])
        if op=='not':return dict(op=op,arg=lift_formula(f['arg']))
        if op in ('and','or','implies'):return dict(op=op,args=[lift_formula(x) for x in f['args']])
        return f
    weights=[var(n,i+1) for i in range(base,d)];total={};loss={}
    for w,s in zip(weights,scores):total=plus(total,w);loss=plus(loss,times(w,lift(s)))
    learner=conj(*(atom(w,'ge') for w in weights),atom(plus(total,const(n,-1))))
    f=conj(learner,dict(op='implies',args=[lift_formula(mechanism),atom(plus(var(n,0),loss,-1),'ge')]))
    qs=[dict(kind='exists',variables=list(range(base+1,n)))];
    if base:qs.append(dict(kind='forall',variables=list(range(1,base+1))))
    return quantified_model(n,f,qs,'min',raw['timeout_ms'],raw['isolation_bits']),d,mechanism

def verify(job):
    kind=job['kind'];need(kind in KINDS,'automatic algebraic kind')
    if kind in ('automatic_algebraic_optimum','automatic_quantified_optimum'):
        need(job['model']['kind']==('polynomial' if kind=='automatic_algebraic_optimum' else 'quantified'),'inner range kind');r=result(job['model'],job['certificate'])
    elif kind=='automatic_dynamic_causal':
        inner=job['inner'];need(inner['kind']=='automatic_algebraic_optimum' and canonical(inner['model'])==canonical(dynamic_model(job['model'])),'dynamic compilation mismatch');r=verify(inner)
    elif kind=='automatic_dynamic_game':
        m,d,f=game_model(job['model']);inner=job['inner'];need(inner['kind']=='automatic_quantified_optimum' and canonical(inner['model'])==canonical(m),'game compilation mismatch');need(run(compile_formula(f,dimension(d)),dimension(d),timeout_ms=m['timeout_ms'])[0]=='sat','nonempty mechanism class not certified');r=verify(inner);r=dict(r,certificates=r['certificates']+1,exact=r['exact']+1)
    elif kind=='automatic_dynamic_profile':
        raw=job['model'];cs=raw['constraints'];n=len(cs);need(1<=n<=5,'profile size');checks=job['checks'];i=0;levels=[];count=exact=0;critical=None;t=raw['timeout_ms'];zero={'rational':0}
        for k in range(1,n+1):
            vals=[]
            for J in combinations(range(n),k):
                need(i<len(checks),'profile coverage');c=checks[i];i+=1;need(c['kind']=='automatic_dynamic_causal' and canonical(c['model'])==canonical(raw|{'constraints':[cs[j] for j in J]}),'profile model mismatch');s=verify(c);count+=s['certificates'];exact+=s['exact'];vals.append(s['value'] if s['status']=='optimal' else None)
            if any(v is None for v in vals):levels.append(None)
            else:
                m=vals[0]
                for v in vals[1:]:
                    if compare_values(v,m,t)>0:m=v
                levels.append(m)
        need(i==len(checks),'profile extra checks');
        for k,v in enumerate(levels):
            if v is None:break
            if compare_values(v,zero,t)>0:critical=k+1;break
        excess=subtract_values(levels[-1],levels[min(1,n-1)],t) if levels[-1] is not None and levels[min(1,n-1)] is not None else None
        r=dict(levels=levels,critical_order=critical,collective_excess=excess,certificates=count+1,exact=exact+int(all(v is not None for v in levels)))
    else:
        raw=job['model'];checks=job['checks'];need(len(checks)==2,'range coverage');rs=[]
        for s,c in zip(('min','max'),checks):
            need(c['kind'] in ('automatic_algebraic_optimum','automatic_quantified_optimum') and canonical(c['model'])==canonical(raw|{'sense':s}),'range binding');rs.append(verify(c))
        r=dict(minimum=rs[0],maximum=rs[1],certificates=sum(v['certificates'] for v in rs),exact=sum(v['exact'] for v in rs))
    need(canonical(r)==canonical(job['summary']),'automatic algebraic summary mismatch');return r
