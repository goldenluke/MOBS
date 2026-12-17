"""Full sign-invariant projection/lifting CAD over Q, with exact algebraic samples.
SymPy supplies polynomial arithmetic, number-field arithmetic and rational-polynomial
real roots. No external quantifier eliminator or SMT solver is used by this module.
All resource aborts are explicit; no partial decomposition is reported as exact.
"""
from fractions import Fraction as Q
from functools import lru_cache,cmp_to_key
from itertools import combinations
from contextvars import ContextVar
from .protocol import need
from .exact_real_backend import isolate,sturm_count

class CADLimit(Exception):pass

# Opt-in session-wide meter; ordinary engines keep their historical semantics.
GLOBAL_WORK_METER = ContextVar("cad_global_work_meter", default=None)

def rational(x):return Q(int(x.p),int(x.q))

def encode(x):
    if x.is_Rational:return {'rational':rational(x)}
    return {'polynomial':[int(c) for c in reversed(x.poly.all_coeffs())],'root':int(x.index)+1}

class CAD:
    def __init__(self,dimension,order,limits):
        import sympy as sp
        self.s=sp;self.n=dimension;self.x=sp.symbols('c0:'+str(dimension));self.order=order;self.limits=limits;self.levels=[set() for _ in range(dimension)];self.work=0;self.cells=[];self.stack_count=[0]*dimension;self.nullifications=0;self.degree_drops=0;self._field=lru_cache(maxsize=256)(self.field);self._interval=lru_cache(maxsize=4096)(self.interval);self._sign=lru_cache(maxsize=8192)(self.sign);self._roots=lru_cache(maxsize=1024)(self.roots);self._factors=lru_cache(maxsize=4096)(self.factors)
    def tick(self,n=1):
        meter = GLOBAL_WORK_METER.get()
        if meter is not None: meter.charge(n)
        self.work+=n
        if self.work>self.limits['max_work']:raise CADLimit('work cap')
    def check_poly(self,p):
        if p.total_degree()>self.limits['max_degree'] or len(p.terms())>self.limits['max_terms']:raise CADLimit('projection polynomial cap')
        if any(abs(int(c.p)).bit_length()>4096 or int(c.q).bit_length()>4096 for c in p.coeffs()):raise CADLimit('coefficient cap')
    def factors(self,e):
        p=self.s.Poly(e,*self.x,domain=self.s.QQ);self.check_poly(p)
        if p.is_zero or p.total_degree()==0:return ()
        self.tick();return tuple(q.monic().as_expr() for q,_ in p.factor_list()[1])
    def add(self,e):
        for p in self._factors(self.s.expand(e)):
            k=max(i for i,x in enumerate(self.x) if x in p.free_symbols)
            if p not in self.levels[k]:
                self.levels[k].add(p)
                if sum(map(len,self.levels))>self.limits['max_projection']:raise CADLimit('projection count cap')
    def ordered(self,k):return sorted(self.levels[k],key=self.s.default_sort_key)
    def expr(self,p):
        return self.s.Add(*(self.s.Rational(c.numerator,c.denominator)*self.s.prod(self.x[j]**powers[i] for j,i in enumerate(self.order)) for powers,c in p.items()))
    def sparse(self,e,k):
        p=self.s.Poly(e,*self.x[:k],domain=self.s.QQ)
        return [{'powers':list(a),'coefficient':rational(c)} for a,c in sorted(p.terms()) if c]
    def closure(self,k):
        x=self.x[k];done=set()
        while True:
            new=[p for p in self.ordered(k) if p not in done]
            if not new:return
            for p in new:
                done.add(p);q=p
                while True:
                    q=self.s.diff(q,x)
                    if not q.free_symbols:break
                    self.add(q)
    def truncations(self,p,k):
        x=self.x[k];cs=list(reversed(self.s.Poly(p,x).all_coeffs()));out=[]
        for c in cs:self.add(c)
        for i in range(1,len(cs)):
            if cs[i]!=0:out.append(sum(cs[j]*x**j for j in range(i+1)))
        return out
    def psc(self,p,q,k):
        """Principal subresultants by exact Sylvester subdeterminants.
        Degrees refer to the chosen truncations, not their specializations.
        On a base cell selecting those degrees, every determinant specializes.
        """
        x=self.x[k];s=self.s;P=s.Poly(p,x);R=s.Poly(q,x);m=P.degree();n=R.degree()
        if min(m,n)<1:return
        if m<n:P,R,m,n=R,P,n,m
        for j in range(n):
            size=m+n-2*j;self.tick(size*size)
            if size>self.limits['max_matrix']:raise CADLimit('subresultant matrix cap')
            if j==0:
                e=s.resultant(P.as_expr(),R.as_expr(),x)
            else:
                # Rows: x^(n-j-1)..1 times P, then x^(m-j-1)..1 times R.
                # Columns: highest m+n-2j degrees, from m+n-j-1 to j.
                rows=[[F.nth(d-h) if 0<=d-h<=F.degree() else 0 for d in range(m+n-j-1,j-1,-1)] for F,count in ((P,n-j),(R,m-j)) for h in range(count-1,-1,-1)]
                e=s.Matrix(rows).det(method='domain-ge')
            self.add(e)
            if e!=0 and not e.free_symbols:break # gcd degree cannot exceed this index
    def project(self,top=None):
        for k in range(self.n-1 if top is None else top,-1,-1):
            self.closure(k)
            if k==0:continue
            polys=self.ordered(k);tr=[self.truncations(p,k) for p in polys];seen=set()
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
    def field(self,coords):
        a=tuple(x for x in coords if not x.is_Rational)
        return self.s.QQ.algebraic_field(*a) if a else self.s.QQ
    def interval(self,x,bits):
        if x.is_Rational:return (rational(x),)*2
        if x.poly.degree()>128:raise CADLimit('algebraic sample degree cap')
        try:return tuple(isolate(encode(x),bits))
        except ValueError as e:raise CADLimit('algebraic isolation cap') from e
    @staticmethod
    def imul(a,b):
        v=[x*y for x in a for y in b];return min(v),max(v)
    def eval_interval(self,poly,coords,bits):
        intervals=[self._interval(c,bits) for c in coords];lo=hi=Q(0)
        for ex,c in poly.terms():
            a=(rational(c),)*2
            for i,j in enumerate(ex):
                if j:
                    l,u=intervals[i];v=(l**j,u**j) if j%2 else (Q(0) if l<=0<=u else min(l**j,u**j),max(l**j,u**j));a=self.imul(a,v)
            lo+=a[0];hi+=a[1]
        return lo,hi
    def sign(self,e,coords):
        self.tick();s=self.s
        if not e.free_symbols:return int(bool(e>0))-int(bool(e<0))
        p=s.Poly(e,*self.x[:len(coords)],domain=s.QQ);l,u=self.eval_interval(p,coords,8)
        if l>0:return 1
        if u<0:return -1
        if l==u==0:return 0
        # Check exact zero in the compositum of sample coordinates. For nonzero
        # values use rational isolating intervals, not floating-point signs.
        K=self._field(coords);v=self.eval_field(p,coords,K)
        if v==K.zero:return 0
        for bits in (16,32,64,128,256):
            l,u=self.eval_interval(p,coords,bits)
            if l>0:return 1
            if u<0:return -1
        raise CADLimit('sign refinement cap')
    def compare(self,a,b):
        if a==b:return 0
        for bits in (8,16,32,64,128,256):
            l,u=self._interval(a,bits);v,w=self._interval(b,bits)
            if u<v:return -1
            if w<l:return 1
        # Canonical CRootOf irreducible polynomial + real index uniquely identifies a root.
        raise CADLimit('root separation cap')
    def between(self,a,b):
        s=self.s
        for bits in (8,16,32,64,128,256):
            if a is None and b is None:return s.S.Zero
            if a is None:
                l,_=self._interval(b,bits);q=l-1
            elif b is None:
                _,u=self._interval(a,bits);q=u+1
            else:
                _,u=self._interval(a,bits);l,_=self._interval(b,bits)
                if u>=l:continue
                # Deterministic rational sector sample, preferably a small integer.
                q=Q(0) if u<0<l else (u+l)/2
            return s.Rational(q.numerator,q.denominator)
        raise CADLimit('sector sample cap')
    def eval_field(self,p,coords,K):
        # Evaluation via exact field operations on the coordinates, not numerical
        # simplification of an arbitrary algebraic expression.
        values=[K.from_sympy(v) for v in coords];a=K.zero
        for ex,c in p.terms():
            v=K.convert(c)
            for z,j in zip(values,ex):
                if j:v*=z**j
            a+=v
        return a
    def specialized(self,e,base):
        s=self.s;x=self.x[len(base)];K=self._field(base);p=s.Poly(e,*self.x[:len(base)+1],domain=s.QQ);values=[K.from_sympy(v) for v in base];cs={}
        for ex,c in p.terms():
            a=K.convert(c)
            for v,j in zip(values,ex[:-1]):
                if j:a*=v**j
            k=(ex[-1],);cs[k]=cs.get(k,K.zero)+a
        return s.Poly.from_dict(cs,x,domain=K)
    def roots(self,e,base):
        self.tick();s=self.s;x=self.x[len(base)];K=self._field(base);
        p=self.specialized(e,base)
        if p.is_zero:return None
        if p.degree()==0:return ()
        if K==s.QQ:root_poly=p
        else:
            # Norm to Q[x] via the primitive element's minimal polynomial.
            t=s.Dummy('theta');mp=K.ext.minpoly;v=mp.as_expr().subs(mp.gen,t)
            coeff=[]
            for c in p.rep.to_list():
                z=c.to_list();coeff.append(sum(s.Rational(int(a.numerator),int(a.denominator))*t**(len(z)-i-1) for i,a in enumerate(z)))
            if p.degree()*mp.degree()>128:raise CADLimit('algebraic norm degree cap')
            norm=s.resultant(v,sum(c*x**(len(coeff)-i-1) for i,c in enumerate(coeff)),t)
            root_poly=s.Poly(norm,x,domain=s.QQ)
        if root_poly.is_zero or root_poly.degree()>128:raise CADLimit('norm degree cap')
        candidates=set()
        # Canonical irreducible integer polynomials avoid scaled RootOf expressions.
        for f,_ in root_poly.factor_list()[1]:
            _,f=f.clear_denoms(convert=True);_,f=f.primitive()
            if f.LC()<0:f=-f
            if f.degree()==1:candidates.add(-f.nth(0)/f.nth(1));continue
            count=sturm_count([Q(int(c)) for c in reversed(f.all_coeffs())])
            for i in range(count):candidates.add(s.CRootOf._new(s.PurePoly(f.as_expr().subs(f.gen,s.Symbol("_cad_root")),s.Symbol("_cad_root")),i))
        self.tick(len(candidates))
        # Norm includes roots of conjugates. Retain exactly roots in the chosen embedding.
        return tuple(sorted((r for r in candidates if K==s.QQ or self._sign(e,base+(r,))==0),key=cmp_to_key(self.compare)))
    def lift(self,levels,leaf,qs,free_count):
        n=self.n;self.free_cells=[]
        def walk(base,signs,parent):
            k=len(base)
            if k==n:return leaf(base)
            roots=set();polys=levels[k]
            for p in polys:
                r=self._roots(p,base)
                if r is None:self.nullifications+=1
                else:
                    roots.update(r)
                    # Count strict degree drops including specialization to a constant.
                    spec=self.specialized(p,base)
                    self.degree_drops+=int(spec.degree()<self.s.Poly(p,self.x[k]).degree())
            roots=sorted(roots,key=cmp_to_key(self.compare));samples=[]
            for i,r in enumerate(roots):samples.extend([self.between(roots[i-1] if i else None,r),r])
            samples.append(self.between(roots[-1] if roots else None,None));seen=set();truths=[]
            for i,c in enumerate(samples):
                self.tick();self.stack_count[k]+=1
                if len(self.cells)>=self.limits['max_cells']:raise CADLimit('cell cap')
                coords=base+(c,);sg=tuple(self._sign(p,coords) for p in polys)
                need(sg not in seen,'derivative sign vectors must distinguish cells');seen.add(sg);idx=len(self.cells);cell={'parent':parent,'level':k+1,'section':bool(i%2),'sample':encode(c),'signs':list(sg),'truth':None};self.cells.append(cell)
                ans=walk(coords,signs+sg,idx);cell['truth']=ans;truths.append(ans)
                if k+1==free_count:self.free_cells.append((signs+sg,ans,coords))
            if k>=free_count:return any(truths) if qs[k-free_count]=='exists' else all(truths)
            return None
        return walk((),(),-1)
