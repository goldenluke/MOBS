"""Restricted SMT-LIB bridge to the native Z3 real algebraic engine.
No arbitrary user-provided SMT-LIB is evaluated; the contract builds all input.
Trusted external decision engine, not an independently checked proof calculus.
"""
import ctypes as C
from ctypes.util import find_library
from functools import lru_cache
import re
from fractions import Fraction as Q
from .protocol import need
from .adaptive_contract import rat

@lru_cache(None)
def backend():
    lib=find_library('z3')
    if lib is None:
        from importlib.util import find_spec
        from pathlib import Path
        spec=find_spec('z3')
        if spec and spec.origin:
            libs=list((Path(spec.origin).parent/'lib').glob('libz3.so*'))+list((Path(spec.origin).parent/'lib').glob('libz3.dylib'))+list((Path(spec.origin).parent/'lib').glob('libz3.dll'))
            if libs:lib=str(libs[0])
    if lib is None:raise RuntimeError('libz3 is required for exact real algebraic jobs (install libz3 or z3-solver with a system-visible library)')
    z=C.CDLL(lib);p=C.c_void_p;s=C.c_char_p
    for name,restype,args in [('mk_config',p,[]),('mk_context',p,[p]),('del_config',None,[p]),('del_context',None,[p]),('eval_smtlib2_string',s,[p,s]),('get_full_version',s,[])]:
        f=getattr(z,'Z3_'+name);f.restype=restype;f.argtypes=args
    return z

def version():return backend().Z3_get_full_version().decode()
def numeral(v):
    v=Q(v);n,d=v.numerator,v.denominator;w=str(abs(n)) if d==1 else f'(/ {abs(n)} {d})';return w if n>=0 else f'(- {w})'

def sexpr(s):
    tokens=re.findall(r'\(|\)|[^\s()]+',s);need(len(tokens)<=100000,'model token cap');stack=[];out=[]
    for t in tokens:
        if t=='(':stack.append([])
        elif t==')':
            need(bool(stack),'model syntax');x=stack.pop();(stack[-1] if stack else out).append(x)
        else:(stack[-1] if stack else out).append(t)
    need(not stack,'model syntax');return out

def rat_expr(v):
    if isinstance(v,str):
        need(bool(re.fullmatch(r'[0-9]+(?:\.[0-9]+)?',v)),'exact numeric atom');return Q(v)
    need(isinstance(v,list) and len(v) in (2,3),'numeric expression')
    if v[0]=='-' and len(v)==2:return -rat_expr(v[1])
    need(v[0]=='/' and len(v)==3,'numeric division');return rat_expr(v[1])/rat_expr(v[2])

def add(a,b):
    r=dict(a)
    for i,c in b.items():r[i]=r.get(i,Q(0))+c
    return {i:c for i,c in r.items() if c}
def mul(a,b):
    r={}
    for i,c in a.items():
        for j,d in b.items():r[i+j]=r.get(i+j,Q(0))+c*d
    return {i:c for i,c in r.items() if c}
def root_poly(x):
    if x=='x':return {1:Q(1)}
    if isinstance(x,str):return {0:rat_expr(x)}
    op=x[0]
    if op=='^':
        n=int(x[2]);need(0<=n<=128,'root degree cap');a=root_poly(x[1]);r={0:Q(1)}
        for _ in range(n):r=mul(r,a)
        return r
    if op=='+':
        r={}
        for a in x[1:]:r=add(r,root_poly(a))
        return r
    if op=='*':
        r={0:Q(1)}
        for a in x[1:]:r=mul(r,root_poly(a))
        return r
    if op=='-':
        if len(x)==2:return {i:-c for i,c in root_poly(x[1]).items()}
        r=root_poly(x[1]);
        for a in x[2:]:r=add(r,{i:-c for i,c in root_poly(a).items()})
        return r
    return {0:rat_expr(x)}

def value(v):
    if isinstance(v,list) and v and v[0]=='root-obj':
        need(len(v)==3,'root object');p=root_poly(v[1]);n=max(p);return dict(polynomial=[p.get(i,Q(0)) for i in range(n+1)],root=int(v[2]))
    return dict(rational=rat_expr(v))

def trim(p):
    p=list(p)
    while p and not p[-1]:p.pop()
    return p

def rem(a,b):
    a=trim(a);b=trim(b);need(bool(b),'zero divisor')
    while len(a)>=len(b):
        k=len(a)-len(b);c=a[-1]/b[-1]
        for j,v in enumerate(b):a[k+j]-=c*v
        a=trim(a)
    return a

def variations(signs):
    s=[x for x in signs if x];return sum(a*b<0 for a,b in zip(s,s[1:]))
def sturm_count(p):
    """Number of distinct real roots, including repeated-root inputs."""
    p=trim(p);need(len(p)>=2,'root polynomial degree');q=[i*p[i] for i in range(1,len(p))];S=[p,q]
    while True:
        r=[-v for v in rem(S[-2],S[-1])]
        if not r:break
        S.append(r)
    return variations([a[-1]*(-1)**(len(a)-1) for a in S])-variations([a[-1] for a in S])

def value_term(v):
    need(isinstance(v,dict),'algebraic value')
    if set(v)=={'rational'}:return numeral(rat(v['rational']))
    need(set(v)=={'polynomial','root'} and isinstance(v['polynomial'],list) and 2<=len(v['polynomial'])<=129,'root encoding')
    p=list(map(rat,v['polynomial']));need(p[-1]!=0 and all(c.numerator.bit_length()<=4096 and c.denominator.bit_length()<=4096 for c in p),'root coefficients');i=v['root'];need(type(i)is int and 1<=i<=sturm_count(p),'real root index')
    # Z3 root-obj uses ordered distinct real roots. Clear denominators explicitly.
    from math import lcm
    d=lcm(*(c.denominator for c in p));terms=[]
    for k,c in enumerate(p):
        if c:terms.append(numeral(c*d) if k==0 else f'(* {numeral(c*d)} '+('x' if k==1 else f'(^ x {k})')+')')
    poly=terms[0] if len(terms)==1 else '(+ '+' '.join(terms)+')';return f'(root-obj {poly} {i})'

def run(formula,names=(),quantified=False,timeout_ms=2000,witness=False):
    if quantified:
        # 1.6.48: avoid the experimental nonlinear qe tactic (can give an
        # incorrect answer for strict irrational endpoint formulas).
        from .automatic_algebraic_backend import run as conservative_run
        return conservative_run(formula,names,True,timeout_ms,witness)
    need(type(timeout_ms)is int and 10<=timeout_ms<=60000,'timeout milliseconds 10..60000');z=backend();cfg=z.Z3_mk_config();ctx=z.Z3_mk_context(cfg);z.Z3_del_config(cfg)
    # Prevent malformed backend syntax from terminating the process.
    CB=C.CFUNCTYPE(None,C.c_void_p,C.c_uint);errors=[];cb=CB(lambda c,e:errors.append(e));z.Z3_set_error_handler.argtypes=[C.c_void_p,CB];z.Z3_set_error_handler.restype=None;z.Z3_set_error_handler(ctx,cb)
    try:
        pre=f'(set-option :timeout {timeout_ms}) (set-option :produce-models true) (set-option :pp.decimal false) '
        if not quantified:pre+='(set-logic QF_NRA) '
        pre+=' '.join(f'(declare-const {n} Real)' for n in names)+' (assert '+formula+') '
        cmd='(check-sat-using qfnra-nlsat)'
        out=z.Z3_eval_smtlib2_string(ctx,(pre+cmd).encode()).decode().strip()
        need(not errors and out in ('sat','unsat','unknown'),'real backend error: '+out[:300]);v=None
        if out=='sat' and witness and names:
            s=z.Z3_eval_smtlib2_string(ctx,('(get-value ('+' '.join(names)+'))').encode()).decode();need(not errors,'model extraction error');items=sexpr(s);need(len(items)==1 and isinstance(items[0],list),'model shape');d=dict(items[0]);need(set(d)==set(names),'model names');v=[value(d[n]) for n in names]
        return out,v
    finally:z.Z3_del_context(ctx)

def evaluate_univariate(p,x):
    y=Q(0)
    for c in reversed(p):y=y*x+c
    return y

def divide(a,b):
    a=trim(a);b=trim(b);need(bool(b),'zero divisor');q=[Q(0)]*max(0,len(a)-len(b)+1)
    while len(a)>=len(b):
        k=len(a)-len(b);c=a[-1]/b[-1];q[k]=c
        for j,v in enumerate(b):a[k+j]-=c*v
        a=trim(a)
    return trim(q),a

def isolate(v,bits=32):
    """Independent rational Sturm isolation of a root-object (distinct real roots)."""
    from .adaptive_contract import rat
    need(type(bits)is int and 1<=bits<=256,'isolation bits');value_term(v)
    if 'rational' in v:
        x=rat(v['rational']);return [x,x]
    p=list(map(rat,v['polynomial']));a=p;b=[i*p[i] for i in range(1,len(p))]
    while b:a,b=b,rem(a,b)
    p,r=divide(p,a);need(not r,'squarefree division');
    if len(p)==2:return [-p[0]/p[1]]*2
    S=[p,[i*p[i] for i in range(1,len(p))]]
    while True:
        r=[-c for c in rem(S[-2],S[-1])]
        if not r:break
        S.append(r)
    V=variations([a[-1]*(-1)**(len(a)-1) for a in S]);target=v['root'];B=1+max(abs(c/p[-1]) for c in p[:-1]);l,u=-B,B
    def count(t):return V-variations([evaluate_univariate(a,t) for a in S])
    # Roots are strictly inside Cauchy's bound after adding one extra unit.
    l-=1;u+=1
    for _ in range(8192):
        if u-l<=Q(1,2**bits) and count(u)-count(l)==1 and evaluate_univariate(p,l)!=0 and evaluate_univariate(p,u)!=0:return [l,u]
        m=(l+u)/2;c=count(m)
        if evaluate_univariate(p,m)==0 and c==target:return [m,m]
        if c>=target:u=m
        else:l=m
    raise ValueError('root isolation step cap')

def compare_values(a,b,timeout_ms=2000):
    """Exact comparison using algebraic constants, no decimal rounding."""
    if 'rational' in a and 'rational' in b:
        x,y=rat(a['rational']),rat(b['rational']);return (x>y)-(x<y)
    x,y=value_term(a),value_term(b)
    for op,v in [('=',0),('<',-1),('>',1)]:
        s,_=run(f'({op} {x} {y})',timeout_ms=timeout_ms)
        if s=='sat':return v
    raise ValueError('algebraic comparison not decided')

def subtract_values(a,b,timeout_ms=2000):
    if 'rational' in a and 'rational' in b:return dict(rational=rat(a['rational'])-rat(b['rational']))
    x,y=value_term(a),value_term(b);s,v=run(f'(= v (- {x} {y}))',['v'],timeout_ms=timeout_ms,witness=True);need(s=='sat','algebraic difference not decided');need(run(f'(distinct {value_term(v[0])} (- {x} {y}))',timeout_ms=timeout_ms)[0]=='unsat','algebraic difference verification');return v[0]
