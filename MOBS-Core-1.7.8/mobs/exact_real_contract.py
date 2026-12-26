"""Exact real decision contracts; native Z3 replay plus rational Sturm root checks."""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need,canonical
from .adaptive_contract import rat
from .exact_real_backend import run,numeral,value_term,version
KINDS={'exact_real_decision','exact_real_optimize','exact_real_profile','exact_dynamic_causal','exact_dynamic_game','exact_real_interval','exact_real_isolate','exact_dynamic_profile'}
OPS={'eq':'=','ne':'distinct','ge':'>=','gt':'>','le':'<=','lt':'<'}

def poly(raw,d):
    need(isinstance(raw,list) and len(raw)<=4096,'sparse polynomial cap');p={}
    for t in raw:
        need(isinstance(t,dict) and set(t)=={'powers','coefficient'},'polynomial fields');k=t['powers'];need(isinstance(k,list) and len(k)==d and all(type(i)is int and 0<=i<=128 for i in k) and sum(k)<=128,'polynomial degree cap');c=rat(t['coefficient']);need(c.numerator.bit_length()<=4096 and c.denominator.bit_length()<=4096,'coefficient bit cap');k=tuple(k);p[k]=p.get(k,Q(0))+c
    return {k:v for k,v in p.items() if v}
def ser(p):return [dict(powers=list(k),coefficient=v) for k,v in sorted(p.items()) if v]
def const(d,v):return {(0,)*d:Q(v)} if v else {}
def var(d,i):return {tuple(int(k==i) for k in range(d)):Q(1)}
def plus(a,b,w=1):
    p=dict(a)
    for k,v in b.items():p[k]=p.get(k,Q(0))+w*v
    return {k:v for k,v in p.items() if v}
def scale(p,c):return {k:c*v for k,v in p.items() if c*v}
def times(a,b):
    r={}
    for k,c in a.items():
        for j,v in b.items():
            e=tuple(x+y for x,y in zip(k,j));r[e]=r.get(e,Q(0))+c*v
    need(len(r)<=4096,'compiled polynomial cap');return {k:v for k,v in r.items() if v}
def atom(p,relation='eq'):return dict(op='atom',poly=ser(p),relation=relation)
def conj(*args):return dict(op='and',args=list(args))
def disj(*args):return dict(op='or',args=list(args))
def pterm(p,names):
    terms=[]
    for k,c in sorted(p.items()):
        f=([numeral(c)] if c!=1 or not any(k) else [])+[n for n,e in zip(names,k) for _ in range(e)];terms.append(f[0] if len(f)==1 else '(* '+' '.join(f)+')')
    return '0' if not terms else terms[0] if len(terms)==1 else '(+ '+' '.join(terms)+')'
def compile_formula(f,names,depth=0,counter=None):
    if counter is None:counter=[0]
    counter[0]+=1;need(counter[0]<=4096 and depth<=64,'formula size/depth cap');need(isinstance(f,dict) and 'op' in f,'formula node');o=f['op']
    if o=='atom':
        need(set(f)=={'op','poly','relation'} and f['relation'] in OPS,'atom fields');return f'({OPS[f["relation"]]} {pterm(poly(f["poly"],len(names)),names)} 0)'
    if o in ('true','false'):need(set(f)=={'op'},'Boolean fields');return o
    if o=='not':need(set(f)=={'op','arg'},'negation fields');return '(not '+compile_formula(f['arg'],names,depth+1,counter)+')'
    need(o in ('and','or','implies') and set(f)=={'op','args'} and isinstance(f['args'],list),'Boolean connective');a=f['args'];need(o!='implies' or len(a)==2,'implication arity');s=[compile_formula(x,names,depth+1,counter) for x in a]
    if not s:return 'true' if o=='and' else 'false'
    return '('+('=>' if o=='implies' else o)+' '+' '.join(s)+')'
def dimension(d):need(type(d)is int and 1<=d<=128,'dimension 1..128');return [f'x{i}' for i in range(d)]
def wrap(q,names,body):return f'({q} ('+' '.join(f'({x} Real)' for x in names)+') '+body+')' if names else body
def prefix(qs,names,body):
    need(isinstance(qs,list) and 1<=len(qs)<=32,'quantifier blocks');seen=[]
    for q in qs:
        need(isinstance(q,dict) and set(q)=={'kind','variables'} and q['kind'] in ('exists','forall') and isinstance(q['variables'],list) and q['variables'],'quantifier block');need(all(type(i)is int and 0<=i<len(names) for i in q['variables']),'quantified variable');seen.extend(q['variables'])
    need(sorted(seen)==list(range(len(names))),'quantifiers must bind all variables exactly once')
    for q in reversed(qs):body=wrap(q['kind'],[names[i] for i in q['variables']],body)
    return body

def decision_summary(raw,witness=None,propose=False):
    n=dimension(raw['dimension']);f=compile_formula(raw['formula'],n);q=raw['quantifiers'];t=raw['timeout_ms'];mode='exists' if q is None else q[0]['kind'] if isinstance(q,list) and len(q)==1 else 'alternating'
    if q is not None:closed=prefix(q,n,f)
    if mode in ('exists','forall'):
        s,v=run(f if mode=='exists' else '(not '+f+')',n,timeout_ms=t,witness=propose)
        status=('true' if s=='sat' else 'false' if s=='unsat' else 'unknown') if mode=='exists' else ('false' if s=='sat' else 'true' if s=='unsat' else 'unknown')
        if propose:witness=v
        if witness is not None:
            need(s=='sat' and isinstance(witness,list) and len(witness)==len(n),'witness status/dimension');fixed='(and '+' '.join(f'(= {x} {value_term(a)})' for x,a in zip(n,witness))+' '+(f if mode=='exists' else '(not '+f+')')+')';need(run(fixed,n,timeout_ms=t)[0]=='sat','algebraic witness invalid')
    else:
        need(witness is None,'alternating witness unsupported');s,_=run(closed,quantified=True,timeout_ms=t);status={'sat':'true','unsat':'false','unknown':'unknown'}[s]
    r=dict(status=status,truth=None if status=='unknown' else status=='true',mode=mode,witness=witness,backend='Z3',certificates=1,exact=int(status!='unknown'))
    return r

def optimum_summary(raw,candidate=None,propose=False):
    supplied=candidate is not None;n=dimension(raw['dimension']);f=compile_formula(raw['domain'],n);v=pterm(poly(raw['objective'],len(n)),n);t=raw['timeout_ms'];sense=raw['sense'];need(sense in ('min','max'),'optimization sense');better='<' if sense=='min' else '>';op='<=' if sense=='min' else '>=';bad='>' if sense=='min' else '<';eps='e';bound='b';feas,_=run(f,n,timeout_ms=t)
    out=dict(status='unknown',sense=sense,value=None,attainment='undetermined',certificates=1,exact=0)
    if feas=='unsat':need(candidate is None,'empty domain candidate');return dict(out,status='infeasible',exact=1)
    if feas=='unknown':need(candidate is None,'unresolved feasibility');return out
    # Bound and tightness expressed independently, valid even for open sets.
    def upper(b):return wrap('forall',n,f'(=> {f} ({op} {b} {v}))')
    # For minimum b<=v; maximum b>=v. Strictly closer than epsilon.
    def tight(b):
        target=f'(+ {b} {eps})' if sense=='min' else f'(- {b} {eps})'
        return wrap('forall',[eps],f'(=> (> {eps} 0) '+wrap('exists',n,f'(and {f} ({better} {v} {target}))')+')')
    if propose and candidate is None:
        s,vs=run(f'(and {f} (= {bound} {v}))',n+[bound],timeout_ms=t,witness=True)
        if s=='sat':
            c=vs[-1];b=value_term(c)
            if run(f'(and {f} ({better} {v} {b}))',n,timeout_ms=t)[0]=='unsat':candidate=c
    if propose and candidate is None:
        # First try attained extrema, avoiding an extra alternation in compact controls.
        attained=wrap('exists',n,f'(and {f} (= {v} {bound}))')
        s,vs=run(f'(and {upper(bound)} {attained})',[bound],quantified=True,timeout_ms=t,witness=True)
        if s=='sat':candidate=vs[0]
        else:
            s,vs=run(f'(and {upper(bound)} {tight(bound)})',[bound],quantified=True,timeout_ms=t,witness=True)
            if s=='sat':candidate=vs[0]
    if candidate is not None:
        b=value_term(candidate);viol=f'(and {f} ({better} {v} {b}))';s,_=run(viol,n,timeout_ms=t);
        if s!='unsat':
            if propose and not supplied:return out
            need(False,'candidate is not a certified bound')
        a,_=run(f'(and {f} (= {v} {b}))',n,timeout_ms=t)
        if a=='sat':return dict(out,status='optimal',value=candidate,attainment='attained',exact=1)
        tight_status,_=run(tight(b),quantified=True,timeout_ms=t)
        
        if tight_status!='sat':
            if propose and not supplied:return out
            need(False,'candidate tightness not certified')
        return dict(out,status='optimal',value=candidate,attainment='not_attained' if a=='unsat' else 'undetermined',exact=1)
    s,_=run(wrap('exists',[bound],upper(bound)),quantified=True,timeout_ms=t)
    if s=='unsat':return dict(out,status='unbounded',exact=1)
    return out

def profile_summary(job):
    raw=job['model'];cs=raw['constraints'];need(1<=len(cs)<=8,'profile size');levels=[];checks=job['checks'];k=0;count=exact=0
    for size in range(1,len(cs)+1):
        states=[]
        for J in combinations(range(len(cs)),size):
            need(k<len(checks),'profile coverage');c=checks[k];k+=1;expected=dict(dimension=raw['dimension'],formula=conj(raw['domain'],*(cs[i] for i in J)),quantifiers=None,timeout_ms=raw['timeout_ms']);need(c['kind']=='exact_real_decision' and canonical(c['model'])==canonical(expected),'profile subproblem mismatch');r=verify(c);states.append(r['status']);count+=1;exact+=r['exact']
        levels.append('incompatible' if 'false' in states else 'compatible' if all(s=='true' for s in states) else 'unknown')
    need(k==len(checks),'extra profile checks');return dict(levels=levels,critical_order=next((i+1 for i,x in enumerate(levels) if x=='incompatible' and all(y=='compatible' for y in levels[:i])),None),certificates=count,exact=exact)

def verify(j):
    k=j['kind'];need(k in KINDS,'exact algebraic kind')
    if k=='exact_real_decision':r=decision_summary(j['model'],j['witness'])
    elif k=='exact_real_optimize':r=optimum_summary(j['model'],j['candidate'])
    elif k=='exact_real_profile':r=profile_summary(j)
    elif k=='exact_real_interval':r=interval_summary(j['model'])
    elif k=='exact_real_isolate':r=isolate_summary(j['model'])
    elif k=='exact_dynamic_profile':
        from .exact_dynamic_contract import profile_summary as dyn_profile
        r=dyn_profile(j)
    else:
        from .exact_dynamic_contract import summary
        r=summary(j)
    if k in ('exact_real_decision','exact_real_optimize') and j['summary'].get('status')=='unknown':
        expected=dict(r,status='unknown',exact=0)
        if k=='exact_real_decision':expected.update(truth=None,witness=None);need(j['witness'] is None,'unknown witness')
        else:expected.update(value=None,attainment='undetermined');need(j['candidate'] is None,'unknown candidate')
        r=expected
    need(canonical(r)==canonical(j['summary']),'exact real summary mismatch');return r


def interval_summary(raw):
    n=dimension(raw['dimension']);f=compile_formula(raw['domain'],n);v=pterm(poly(raw['objective'],len(n)),n);t=raw['timeout_ms'];sense=raw['sense'];need(sense in ('min','max'),'optimization sense');a,b=map(rat,raw['range']);steps=raw['steps'];need(a<=b and type(steps)is int and 0<=steps<=128,'range / bisection steps')
    def check(op,q):return run(f'(and {f} ({op} {v} {numeral(q)}))',n,timeout_ms=t)[0]
    need(check('<',a)=='unsat' and check('>',b)=='unsat' and run(f,n,timeout_ms=t)[0]=='sat','range not certified or empty domain')
    initial=[a,b];unknown=0
    for _ in range(steps):
        if a==b:break
        m=(a+b)/2;s=check('<=' if sense=='min' else '>=',m)
        if s=='unknown':unknown+=1;break
        if (sense=='min' and s=='sat') or (sense=='max' and s=='unsat'):b=m
        else:a=m
    # Exact closed bound test at both endpoints; attainment independently checked.
    c=a if sense=='max' else b
    if check('>' if sense=='max' else '<',c)=='unsat' and check('=',c)=='sat':a=b=c
    return dict(status='optimal' if a==b else 'interval',bounds=[a,b],range=initial,unknown_queries=unknown,certificates=1,exact=int(a==b))


def isolate_summary(raw):
    from .exact_real_backend import isolate,sturm_count
    v=raw['value'];b=isolate(v,raw['bits']);return dict(value=v,interval=b,real_roots=1 if 'rational' in v else sturm_count(list(map(rat,v['polynomial']))),certificates=1,exact=1)
