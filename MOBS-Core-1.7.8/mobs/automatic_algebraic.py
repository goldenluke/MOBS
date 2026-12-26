"""Automatic endpoint discovery for rational semialgebraic value sets.
No candidate polynomial or objective range is requested from the caller.
Discovery is resource bounded; exactness comes only from endpoint verification.
"""
import subprocess,sys,json
from fractions import Fraction as Q
from math import gcd, lcm
from itertools import product,combinations
from .protocol import need,canonical
from .exact_real_backend import sturm_count,isolate,rem,divide,trim
from .automatic_algebraic_contract import (validate_options,result,scalar_model,quantified_model,dynamic_model,game_model,verify,point,path_check)

class Limit(Exception):pass

class Search:
    def __init__(self,P,query_cap):self.P=P;self.cap=query_cap;self.queries=0;self.seen=set();self.bracket=None;self.trace=[];self.unknown=0;self.deferred=[]
    def call(self,fn,*args,**kw):
        if self.queries>=self.cap:raise Limit
        self.queries+=1
        v=fn(*args,**kw)
        if v=='unknown' or isinstance(v,tuple) and v[0]=='unknown':self.unknown+=1
        return v
    def check(self,rel,v):return self.call(self.P.query,rel,v)[0]
    def candidate(self,v,origin,closure=True):
        if v is None:return None
        key=(canonical(v),closure)
        if key in self.seen or (canonical(v),True) in self.seen:return None
        self.seen.add(key)
        try:l,u=isolate(v,32)
        except (ValueError,OverflowError):return None
        if self.bracket is not None and (u<self.bracket[0] or l>self.bracket[1]):return None
        s=self.call(self.P.bound,v)
        if s!='unsat':return None
        a=self.call(self.P.equal,v)
        if a=='sat':self.trace.append(origin);return dict(status='optimal',value=v,attainment='attained')
        if not closure:
            self.deferred.append((v,origin));return None
        if self.P.raw['kind']=='polynomial':
            path=self.path(v)
            if path is not None:
                self.trace.append(origin+' + constructive path');return dict(status='optimal',value=v,attainment='not_attained' if a=='unsat' else 'undetermined',path=path)
        if self.call(self.P.tight,v)=='sat':self.trace.append(origin);return dict(status='optimal',value=v,attainment='not_attained' if a=='unsat' else 'undetermined')
        return None
    def path(self,v):
        d=len(self.P.names)
        if d>6:return None
        target=self.call(point,self.P)
        if target is None:return None
        anchor=self.call(point,self.P,v,True)
        if anchor is not None:
            powers=[(1,)*d]+[p for p in product((1,2,3,4),repeat=d) if p!=(1,)*d][:15]
            for ps in powers:
                for rad in (Q(1),Q(1,2),Q(1,16)) if ps==(1,)*d else (Q(1,16),):
                    path=dict(kind='interpolation',anchor=anchor,target=target,powers=list(ps),radius=rad)
                    if self.call(path_check,self.P,v,path):return path
        # For nonattainment at infinity, monomial paths can witness some
        # singular algebraic curves. No success assumption is made.
        if d<=3:
            for ps in product((0,1,-1,2,-2),repeat=d):
                if min(ps)>=0 or max(ps)<=0:continue
                path=dict(kind='monomial',target=target,powers=list(ps),radius=Q(1),slope=Q(1024))
                if self.call(path_check,self.P,v,path):return path
        return None
    def interval(self):return dict(status='interval',bounds=self.bracket) if self.bracket is not None else dict(status='unknown')

def rational(x):return dict(rational=Q(x))

def normalized(p):
    p=trim(list(map(Q,p)))
    if len(p)<2:return None
    a,b=p,[i*p[i] for i in range(1,len(p))]
    while b:a,b=b,rem(a,b)
    p,r=divide(p,a);need(not r,'squarefree polynomial');den=lcm(*(c.denominator for c in p));p=[int(c*den) for c in p];g=gcd(*p);p=[c//g for c in p]
    if p[-1]<0:p=[-c for c in p]
    return p

def roots(p):
    p=normalized(p)
    if p is None:return
    if len(p)==2:yield rational(Q(-p[0],p[1]));return
    if len(p)>129 or any(abs(c).bit_length()>4096 for c in p):return
    for i in range(1,sturm_count(list(map(Q,p)))+1):yield dict(polynomial=p,root=i)

def enumerate_polynomials(max_degree,max_height,cap):
    """Finite prefix of a fair complexity-shell enumeration of all integer polynomials.
    Cap counts coefficient vectors examined (including filtered vectors).
    """
    work=0
    for s in range(1,max(max_degree,max_height)+1):
        h=min(s,max_height)
        for d in range(1,min(s,max_degree)+1):
            for lc in range(1,h+1):
                for co in product(range(-h,h+1),repeat=d):
                    if work>=cap:return
                    work+=1;p=(*co,lc)
                    if max(d,max(map(abs,p)))!=s or gcd(*p)!=1:continue
                    yield p

def projection(raw,cap,seconds):
    if not cap:return dict(polynomials=[],operations=0,limited=True,reason='disabled')
    # Separate process prevents symbolic resultants from exhausting the parent's
    # time budget; every proposed root is still checked in the real solver.
    try:
        p=subprocess.run([sys.executable,'-m','mobs.algebraic_projection'],input=canonical(raw|{'projection_cap':cap}),text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=seconds,check=True)
        out=json.loads(p.stdout);need(isinstance(out['polynomials'],list),'projection response');return out
    except (subprocess.TimeoutExpired,subprocess.SubprocessError,ValueError,KeyError,OSError):return dict(polynomials=[],operations=0,limited=True,reason='projection unavailable or resource limit')

def discover(raw,query_cap=96,bisection_steps=12,bracket_steps=16,projection_cap=192,projection_seconds=12,enum_degree=5,enum_height=5,enum_cap=2048,use_endpoint_model=True):
    for x,l,u,label in [(query_cap,1,2048,'query cap'),(bisection_steps,0,128,'bisection steps'),(bracket_steps,0,128,'bracket steps'),(projection_cap,0,512,'projection cap'),(projection_seconds,1,120,'projection seconds'),(enum_degree,1,128,'enumeration degree'),(enum_height,1,256,'enumeration height'),(enum_cap,0,100000,'enumeration cap')]:need(type(x)is int and l<=x<=u,label)
    need(type(use_endpoint_model)is bool,'endpoint model flag');P=validate_options(raw);S=Search(P,query_cap);info=dict(projection_polynomials=0,projection_limited=True,enumerated_polynomials=0)
    def solve():
        status,v=S.call(P.query,witness=True)
        if status=='unsat':return dict(status='infeasible')
        if status!='sat' or v is None:return dict(status='unknown')
        c=S.candidate(v,'feasible model',False)
        if c:return c
        a,b=isolate(v,24);step=Q(1)
        for _ in range(bracket_steps):
            if P.sense=='min':
                l=a-step;s=S.check('<',rational(l))
                if s=='unsat':S.bracket=[l,b];break
            else:
                u=b+step;s=S.check('>',rational(u))
                if s=='unsat':S.bracket=[a,u];break
            step*=2
        if S.bracket is None:
            if S.call(P.unbounded)=='sat':return dict(status='unbounded')
        else:
            for _ in range(bisection_steps):
                l,u=S.bracket;m=(l+u)/2;s=S.check(P.better,rational(m))
                if s=='unknown' or l==u:break
                if P.sense=='min':S.bracket=[l,m] if s=='sat' else [m,u]
                else:S.bracket=[m,u] if s=='sat' else [l,m]
            # Very small rational candidates often occur at the boundary.
            l,u=S.bracket;m=(l+u)/2
            candidates=[l,u]+[m.limit_denominator(d) for d in (1,4,16,64,256,4096)]
            for x in candidates:
                if l<=x<=u:
                    c=S.candidate(rational(x),'rational reconstruction',False)
                    if c:return c
        # Exact symbolic projection, not a completeness assumption.
        pr=projection(raw,projection_cap,projection_seconds);info['projection_polynomials']=len(pr['polynomials']);info['projection_limited']=pr['limited'];vs=[]
        for p in pr['polynomials']:
            for v in roots(p):
                try:l,u=isolate(v,32)
                except ValueError:continue
                if S.bracket is None or u>=S.bracket[0] and l<=S.bracket[1]:vs.append((v,(l+u)/2))
        center=sum(S.bracket)/2 if S.bracket else Q(0)
        for v,_ in sorted(vs,key=lambda a:(abs(a[1]-center),canonical(a[0]))):
            c=S.candidate(v,'resultant projection')
            if c:return c
        if use_endpoint_model:

            try:v=S.call(P.endpoint_model)
            except ValueError:v=None
            c=S.candidate(v,'quantified endpoint model')
            if c:return c
        # The theoretical unbounded version enumerates all degrees/heights.
        # A finite run explicitly reports failure to identify an endpoint.
        for p in enumerate_polynomials(enum_degree,enum_height,enum_cap):
            info['enumerated_polynomials']+=1
            for v in roots(p):
                c=S.candidate(v,'integer polynomial enumeration',False)
                if c:return c
        if projection_cap or enum_cap or use_endpoint_model:
            for v,origin in sorted(S.deferred,key=lambda v:len(canonical(v[0]))):
                c=S.candidate(v,origin)
                if c:return c
        return S.interval()
    try:c=solve()
    except Limit:c=S.interval()
    # A single verified interval must be nonempty and include the infimum/supremum.
    # Bisection uses strict improvement, so its feasible-side endpoint has a
    # witness below/above it; the initial bracket is obtained from a feasible model.
    r=result(raw,c)
    kind='automatic_algebraic_optimum' if raw['kind']=='polynomial' else 'automatic_quantified_optimum'
    info.update(logical_queries=S.queries,unknown_queries=S.unknown,method=S.trace[-1] if S.trace else None)
    return dict(kind=kind,model=raw,certificate=c,discovery=info,summary=r)

def automatic_algebraic_optimum(dimension,domain,objective,sense='min',timeout_ms=2000,isolation_bits=48,**options):return discover(scalar_model(dimension,domain,objective,sense,timeout_ms,isolation_bits),**options)
def automatic_quantified_optimum(dimension,formula,quantifiers,sense='min',timeout_ms=2000,isolation_bits=48,**options):return discover(quantified_model(dimension,formula,quantifiers,sense,timeout_ms,isolation_bits),**options)
def automatic_algebraic_range(dimension,domain,objective,timeout_ms=2000,isolation_bits=48,**options):
    raw=scalar_model(dimension,domain,objective,'min',timeout_ms,isolation_bits);checks=[discover(raw|{'sense':s},**options) for s in ('min','max')];r=[c['summary'] for c in checks];j=dict(kind='automatic_algebraic_range',model=raw,checks=checks,summary=dict(minimum=r[0],maximum=r[1],certificates=sum(v['certificates'] for v in r),exact=sum(v['exact'] for v in r)));verify(j);return j

def automatic_dynamic_causal(graph,worlds,horizon,analysis='audit',constraints=None,objective=None,sense='min',timeout_ms=2000,isolation_bits=48,**options):
    raw=dict(graph=graph,worlds=worlds,horizon=horizon,analysis=analysis,constraints=[] if constraints is None else constraints,objective=objective,sense=sense,timeout_ms=timeout_ms,isolation_bits=isolation_bits);inner=discover(dynamic_model(raw),**options);j=dict(kind='automatic_dynamic_causal',model=raw,inner=inner,summary=inner['summary']);verify(j);return j

def automatic_dynamic_game(graph,worlds,horizon,scores,constraints=None,timeout_ms=2000,isolation_bits=48,**options):
    from .exact_real_contract import compile_formula,dimension
    from .exact_real_backend import run
    raw=dict(graph=graph,worlds=worlds,horizon=horizon,analysis='game',scores=scores,constraints=[] if constraints is None else constraints,timeout_ms=timeout_ms,isolation_bits=isolation_bits);m,d,f=game_model(raw);need(run(compile_formula(f,dimension(d)),dimension(d),timeout_ms=timeout_ms)[0]=='sat','nonempty mechanism class not certified');inner=discover(m,**options);r=inner['summary'];j=dict(kind='automatic_dynamic_game',model=raw,inner=inner,summary=dict(r,certificates=r['certificates']+1,exact=r['exact']+1));verify(j);return j

def automatic_dynamic_profile(graph,worlds,horizon,constraints,timeout_ms=2000,isolation_bits=48,**options):
    from .exact_real_backend import compare_values,subtract_values
    n=len(constraints);need(1<=n<=5,'profile size');raw=dict(graph=graph,worlds=worlds,horizon=horizon,analysis='audit',constraints=constraints,objective=None,sense='min',timeout_ms=timeout_ms,isolation_bits=isolation_bits);checks=[];levels=[];count=exact=0
    for k in range(1,n+1):
        vals=[]
        for J in combinations(range(n),k):
            c=automatic_dynamic_causal(graph,worlds,horizon,constraints=[constraints[i] for i in J],timeout_ms=timeout_ms,isolation_bits=isolation_bits,**options);checks.append(c);r=c['summary'];count+=r['certificates'];exact+=r['exact'];vals.append(r['value'] if r['status']=='optimal' else None)
        if any(v is None for v in vals):levels.append(None)
        else:
            m=vals[0]
            for v in vals[1:]:
                if compare_values(v,m,timeout_ms)>0:m=v
            levels.append(m)
    critical=None
    for i,v in enumerate(levels):
        if v is None:break
        if compare_values(v,{'rational':0},timeout_ms)>0:critical=i+1;break
    excess=subtract_values(levels[-1],levels[min(1,n-1)],timeout_ms) if levels[-1] is not None and levels[min(1,n-1)] is not None else None
    j=dict(kind='automatic_dynamic_profile',model=raw,checks=checks,summary=dict(levels=levels,critical_order=critical,collective_excess=excess,certificates=count+1,exact=exact+int(all(v is not None for v in levels))));verify(j);return j
