"""Exact asymptotic synthesis for finite polynomial Markov kernels.
Support decomposition + symbolic rational stationary/absorption systems + own CAD.
The verifier rebuilds all strata and all value relations; no Z3 calls.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
from math import prod
from .protocol import need, canonical
from .adaptive_contract import rat
from .exact_real_contract import poly, ser, const, var, plus, scale, times, atom, conj, disj, compile_formula
from .cad_contract import options, raw_eliminate, run, affine_reduce
from .cad_core import CAD, CADLimit, encode
from .exact_real_backend import isolate
from .asymptotic_contract import recurrent
from .verify_infinite import linear_solve

KINDS={'polynomial_average','polynomial_average_fixed','polynomial_dynamic_average'}
CRITERIA={'average_stage','limit','limit_cvar','limit_tail','limit_excess'}
OBJECTIVES={'stage','difference','spread','max_regret'}
DEFAULTS={'max_strata':64,'max_pieces':256}

def settings(limits=None, max_strata=64,max_pieces=256):
    need(type(max_strata)is int and 1<=max_strata<=256,'strata cap 1..256')
    need(type(max_pieces)is int and 1<=max_pieces<=1024,'piece cap 1..1024')
    return dict(limits=options(limits or {}),max_strata=max_strata,max_pieces=max_pieces)

def entry(v,d):
    return poly(v,d) if isinstance(v,list) else const(d,rat(v))

def validate(raw):
    d=raw['dimension'];need(type(d)is int and 1<=d<=6,'polynomial parameter dimension 1..6')
    compile_formula(raw['domain'],[f'x{i}' for i in range(d)])
    P=raw['transitions'];mu=raw['initial'];R=raw['rewards'];need(isinstance(P,list) and 1<=len(P)<=12,'state count 1..12');n=len(P)
    need(all(isinstance(r,list) and len(r)==n for r in P) and isinstance(mu,list) and len(mu)==n and isinstance(R,list) and len(R)==n,'kernel dimensions')
    need(isinstance(R[0],list) and 1<=len(R[0])<=6 and all(isinstance(r,list) and len(r)==len(R[0]) for r in R),'reward dimensions')
    obj=raw['objective'];c=raw['criterion'];k=len(R[0]);need(obj in OBJECTIVES and c in CRITERIA,'objective/criterion')
    need((obj=='stage' and k==1) or (obj=='difference' and k==2) or (obj in ('spread','max_regret') and k>=2),'objective dimension')
    a=rat(raw['alpha']);need(0<a<=1,'CVaR tail mass');rat(raw['threshold']);settings(raw['limits'],raw['max_strata'],raw['max_pieces'])
    return [[entry(v,d) for v in r] for r in P],[entry(v,d) for v in mu],[[entry(v,d) for v in r] for r in R]

def formula_size(t):return 1+sum(formula_size(a) for a in t.get('args',[]))+(formula_size(t['arg']) if t['op']=='not' else 0)

def sum_poly(xs):
    p={}
    for x in xs:p=plus(p,x)
    return p

def valid_formula(P,mu,d):
    # Check all stochastic constraints on the ORIGINAL parameter domain, never silently restrict it.
    f=[atom(p,'ge') for r in P for p in r]+[atom(p,'ge') for p in mu]
    f += [atom(plus(sum_poly(r),const(d,-1))) for r in P+[mu]]
    return conj(*f)

def support_partition(raw,P,mu):
    d=raw['dimension'];C=CAD(d,list(range(d)),raw['limits']);edges=[(i,j) for i,r in enumerate(P) for j,p in enumerate(r) if i!=j and p]
    def compile(f):
        op=f['op']
        if op=='atom':
            e=C.expr(poly(f['poly'],d));C.add(e);return (op,e,f['relation'])
        if op in ('true','false'):return (op,)
        if op=='not':return (op,compile(f['arg']))
        return (op,tuple(compile(a) for a in f['args']))
    def truth(f,x):
        op=f[0]
        if op=='atom':
            z=C._sign(f[1],x);return {'eq':z==0,'ne':z!=0,'lt':z<0,'le':z<=0,'gt':z>0,'ge':z>=0}[f[2]]
        if op in ('true','false'):return op=='true'
        if op=='not':return not truth(f[1],x)
        if op=='and':return all(truth(a,x) for a in f[1])
        if op=='or':return any(truth(a,x) for a in f[1])
        return not truth(f[1][0],x) or truth(f[1][1],x)
    domain=compile(raw['domain']);valid=compile(valid_formula(P,mu,d));es=[C.expr(P[i][j]) for i,j in edges]
    for e in es:C.add(e)
    levels=C.project();C.lift(levels,lambda x:truth(domain,x),[],d)
    cert=dict(projection=[[C.sparse(p,k+1) for p in row] for k,row in enumerate(levels)],cells=C.cells)
    groups={};bad=None
    for _,ok,x in C.free_cells:
        if not ok:continue
        if not truth(valid,x):bad=[encode(v) for v in x];break
        mask=tuple(C._sign(e,x)>0 for e in es)
        if mask not in groups:groups[mask]=[encode(v) for v in x]
        if len(groups)>raw['max_strata']:raise CADLimit('support stratum cap')
    return edges,groups,bad,cert

class Algebra:
    """Rational expressions on a fixed support. All denominators are nonzero there."""
    def __init__(self,d,cap):
        import sympy as s
        self.s=s;self.x=s.symbols('p0:'+str(d));self.d=d;self.cap=cap;self.work=0
    def expr(self,p):return self.s.Add(*(self.s.Rational(c.numerator,c.denominator)*self.s.prod(x**j for x,j in zip(self.x,e)) for e,c in p.items()))
    def rat(self,x):
        q=rat(x);return self.s.Rational(q.numerator,q.denominator)
    def sparse(self,p,extra=False):
        xs=self.x+(self.s.Symbol('value'),) if extra else self.x
        t=self.s.Poly(p,*xs,domain=self.s.QQ)
        if t.total_degree()>128 or len(t.terms())>4096:raise CADLimit('compiled rational polynomial cap')
        out={e:Q(int(c.p),int(c.q)) for e,c in t.terms() if c}
        if any(max(c.numerator.bit_length(),c.denominator.bit_length())>4096 for c in out.values()):raise CADLimit('compiled coefficient cap')
        return out
    def cancel(self,v):
        self.work+=1
        if self.work>100000:raise CADLimit('rational expression work cap')
        q=self.s.cancel(v);n,d=q.as_numer_denom();self.sparse(n);self.sparse(d);return q
    def relation(self,v,rel):
        n,d=self.cancel(v).as_numer_denom()
        # sign(n/d)=sign(n*d), valid because d!=0 on the stratum.
        p=self.s.expand(n if rel in ('eq','ne') else n*d)
        if not p.free_symbols:
            z=int(bool(p>0))-int(bool(p<0));return {'op':'true' if {'eq':z==0,'ne':z!=0,'ge':z>=0,'gt':z>0,'le':z<=0,'lt':z<0}[rel] else 'false'}
        return atom(self.sparse(p),rel)
    def branches(self,groups):
        count=prod(map(len,groups))
        if count>self.cap:raise CADLimit('piecewise expression cap')
        for comb in product(*groups):
            cond=[f for c,_ in comb for f in c]
            if not any(f['op']=='false' for f in cond):yield [f for f in cond if f['op']!='true'],[v for _,v in comb]
    def extrema(self,values,maximum=True):
        vals=list(dict.fromkeys(self.cancel(v) for v in values));out=[]
        for v in vals:
            fs=[self.relation(v-w,'ge' if maximum else 'le') for w in vals if w!=v]
            if not any(f['op']=='false' for f in fs):out.append(([f for f in fs if f['op']!='true'],v))
        return out
    def payoff(self,v,obj):
        if obj=='stage':return [([],v[0])]
        if obj=='difference':return [([],self.cancel(v[0]-v[1]))]
        if obj=='spread':return self.extrema([a-b for a in v for b in v])
        return self.extrema([self.s.S.Zero]+[v[0]-b for b in v[1:]])
    def weighted(self,weights,groups):
        return [(c,self.cancel(sum(w*v for w,v in zip(weights,vals)))) for c,vals in self.branches(groups)]
    def risk(self,weights,groups,criterion,alpha,threshold):
        if criterion=='limit' or criterion=='limit_cvar' and alpha==1:return self.weighted(weights,groups)
        out=[]
        for cs,vs in self.branches(groups):
            # Merge equal losses before ordering; retain the exact total mass.
            merged={}
            for v,w in zip(vs,weights):merged[v]=self.cancel(merged.get(v,0)+w)
            vs=[v for v,w in merged.items() if w!=0];ws=[merged[v] for v in vs]
            if criterion=='limit_tail':
                choices=[]
                for v in vs:choices.append([([self.relation(v-threshold,'gt')],self.s.S.One),([self.relation(v-threshold,'le')],self.s.S.Zero)])
                out.extend((cs+c,v) for c,v in self.weighted(ws,choices))
            elif criterion=='limit_excess':out.extend((cs+c,v) for c,v in self.weighted(ws,[self.extrema([v-threshold,self.s.S.Zero]) for v in vs]))
            else:
                # CVaR is min over thresholds in the FINITE support (for each parameter).
                # Enumerate excess signs for each threshold then choose minimum. A more compact
                # alternative is to enumerate descending order and the fractional tail cut.
                from itertools import permutations
                from math import factorial
                if factorial(len(vs))*len(vs)>self.cap:raise CADLimit('CVaR ordering cap')
                for order in permutations(range(len(vs))):
                    order_c=[self.relation(vs[i]-vs[j],'ge') for i,j in zip(order,order[1:])]
                    if any(f['op']=='false' for f in order_c):continue
                    mass=self.s.S.Zero;loss=self.s.S.Zero
                    for j in order:
                        # Fill whole atoms above j and the fractional atom at j.
                        fs=order_c+[self.relation(alpha-mass,'ge'),self.relation(mass+ws[j]-alpha,'ge')]
                        if not any(f['op']=='false' for f in fs):out.append((cs+[f for f in fs if f['op']!='true'],self.cancel((loss+(alpha-mass)*vs[j])/alpha)))
                        mass=self.cancel(mass+ws[j]);loss=self.cancel(loss+ws[j]*vs[j])
            if len(out)>self.cap:raise CADLimit('risk piece cap')
        return out
    def solve(self,A,B):
        # Exact symbolic linear algebra, with explicit residual check. Determinants are
        # nonzero throughout the stratum by finite-chain recurrence/transience.
        M=self.s.Matrix(A);N=self.s.Matrix(B);X=M.inv(method='DM')*N
        X=X.applyfunc(self.cancel)
        need(all(self.cancel(v)==0 for v in M*X-N),'symbolic linear solve residual')
        return X
    def statistics(self,P,mu,R,edges,mask):
        s=self.s;n=len(mu);graph=[[0]*n for _ in range(n)];P0=[[s.S.Zero]*n for _ in range(n)]
        for (i,j),on in zip(edges,mask):
            if on:graph[i][j]=1;P0[i][j]=P[i][j]
        # Derive diagonal from off-diagonal weights: valid on domain, even when row sum
        # equals one only on a lower-dimensional parameter locus.
        for i in range(n):P0[i][i]=1-sum(P0[i])
        Cs=recurrent(graph);T=[i for i in range(n) if not any(i in c for c in Cs)]
        stats=[];weights=[];stationary=[]
        for C in Cs:
            A=[[int(i==j)-P0[C[j]][C[i]] for j in range(len(C))] for i in range(len(C))];A[-1]=[1]*len(C)
            pi=list(self.solve(A,[[0]]*(len(C)-1)+[[1]]));stationary.append(pi)
            g=[self.cancel(sum(w*R[i][k] for i,w in zip(C,pi))) for k in range(len(R[0]))];stats.append(g)
        if T:
            A=[[int(i==j)-P0[i][j] for j in T] for i in T];B=[[sum(P0[i][j] for j in C) for C in Cs] for i in T];H=self.solve(A,B)
        for k,C in enumerate(Cs):weights.append(self.cancel(sum(mu[i] for i in C)+sum(mu[i]*H[t,k] for t,i in enumerate(T))))
        return Cs,stationary,weights,stats
    def rational_object(self,v):
        n,d=self.cancel(v).as_numer_denom();return dict(numerator=ser(self.sparse(n)),denominator=ser(self.sparse(d)))
    def root_relation(self,v,value):
        """Exact preimage of a rational or isolated algebraic endpoint."""
        if 'rational' in value:return self.relation(v-self.rat(value['rational']),'eq')
        l,u=isolate(value,16)
        if l==u:return self.relation(v-self.rat(l),'eq')
        q=self.s.S.Zero
        for c in reversed(value['polynomial']):q=self.cancel(q*v+self.rat(c))
        return conj(self.relation(q,'eq'),self.relation(v-self.rat(l),'gt'),self.relation(v-self.rat(u),'lt'))
    def optimum_region(self,base,pieces,value):
        f=conj(base,disj(*(conj(*c,self.root_relation(v,value)) for c,v in pieces)))
        if formula_size(f)>4096:raise CADLimit('optimizer region cap')
        return f
    def lift(self,f):
        if f['op']=='atom':return dict(f,poly=[dict(t,powers=t['powers']+[0]) for t in f['poly']])
        if f['op']=='not':return dict(f,arg=self.lift(f['arg']))
        if 'args' in f:return dict(f,args=[self.lift(a) for a in f['args']])
        return f
    def value_formula(self,base,pieces):
        if not pieces:raise ValueError('empty objective partition')
        z=self.s.Symbol('value');fs=[]
        for c,v in pieces:
            n,d=self.cancel(v).as_numer_denom()
            fs.append(conj(*(self.lift(f) for f in c),atom(self.sparse(z*d-n,True)),atom(self.sparse(d,True),'ne')))
        f=conj(self.lift(base),disj(*fs))
        if formula_size(f)>4096:raise CADLimit('compiled formula size cap')
        return f

def endpoints(raw):
    r,c,C=run(raw)
    if C is None:return None,None,r,c
    fc=C.free_cells;ids=[i for i,(_,v,_) in enumerate(fc) if v];need(ids,'nonempty support has no objective values')
    def end(i,s):
        if i%2:return dict(status='optimal',value=encode(fc[i][2][0]),attainment='attained')
        j=i+s
        if not 0<=j<len(fc):return dict(status='unbounded',value=None,attainment='not_attained')
        return dict(status='optimal',value=encode(fc[j][2][0]),attainment='not_attained')
    return end(ids[0],-1),end(ids[-1],1),r,c

def compare(a,b):
    if canonical(a)==canonical(b):return 0
    for bits in (8,16,32,64,128,256):
        l,u=isolate(a,bits);v,w=isolate(b,bits)
        if u<v:return -1
        if w<l:return 1
        if l==u==v==w:return 0
    raise CADLimit('endpoint comparison cap')

def combine(ends,sense):
    best=None
    for e in ends:
        if e['status']=='unbounded':return e
        if best is None:best=e;continue
        c=compare(e['value'],best['value'])* (1 if sense=='min' else -1)
        if c<0 or c==0 and e['attainment']=='attained':best=e
    return best

def compute(raw):
    P,mu,R=validate(raw);d=raw['dimension'];cert=dict(support=None,strata=[]);summary=dict(status='unknown',minimum=None,maximum=None,states=len(P),parameters=d,strata=0,completed_strata=0,certificates=1,exact=0)
    try:
        edges,groups,bad,cert['support']=support_partition(raw,P,mu);summary['strata']=len(groups)
        if bad is not None:return summary|dict(status='invalid_kernel',invalid_parameter=bad,exact=1),cert
        if not groups:return summary|dict(status='infeasible',exact=1),cert
        A=Algebra(d,raw['max_pieces']);Pe=[[A.expr(p) for p in r] for r in P];me=[A.expr(p) for p in mu];Re=[[A.expr(p) for p in r] for r in R];mins=[];maxs=[];regions=[]
        varying=[len({mask[i] for mask in groups})>1 for i in range(len(edges))]
        for mask,sample in sorted(groups.items()):
            cs,pi,weights,gains=A.statistics(Pe,me,Re,edges,mask)
            fs=[atom(P[i][j],'gt' if on else 'eq') for (i,j),on,change in zip(edges,mask,varying) if change]
            # Drop repeated edge predicates; constants are known valid from support CAD.
            fs=list({canonical(f):f for f in fs}.values());base=conj(raw['domain'],*fs)
            if raw['criterion']=='average_stage':
                w=[A.cancel(weights[k]*pi[k][j]) for k,C in enumerate(cs) for j in range(len(C))];pieces=A.weighted(w,[A.payoff(Re[i],raw['objective']) for C in cs for i in C])
            else:pieces=A.risk(weights,[A.payoff(g,raw['objective']) for g in gains],raw['criterion'],A.rat(raw['alpha']),A.rat(raw['threshold']))
            pieces=[(c,v) for c,v in pieces if not any(f['op']=='false' for f in c)]
            pieces=[([f for f in c if f['op']!='true'],v) for c,v in pieces]
            item=dict(support=[list(e) for e,on in zip(edges,mask) if on],sample=sample,classes=cs,stationary=[[A.rational_object(v) for v in p] for p in pi],absorption=[A.rational_object(v) for v in weights],gains=[[A.rational_object(v) for v in g] for g in gains],pieces=[dict(conditions=c,value=A.rational_object(v)) for c,v in pieces]);cert['strata'].append(item)
            if len(pieces)==1 and not pieces[0][0] and pieces[0][1].is_Rational:
                val=pieces[0][1];lo=hi=dict(status='optimal',value=dict(rational=Q(int(val.p),int(val.q))),attainment='attained');item['range_method']='constant';item['elimination']=None;item['cad']=None
            else:
                f=A.value_formula(base,pieces)
                # Preserve the value variable during elimination of affine equalities.
                dd,ff,zz=affine_reduce(d+1,f,ser(var(d+1,d)),keep_coordinate=True)
                target=next(i for i in range(dd) if poly(zz,dd)==var(dd,i));rawqe=raw_eliminate(dd,ff,free_variables=[target],limits=raw['limits']);lo,hi,r,c=endpoints(rawqe);item['range_method']='cad';item['elimination']=r;item['cad']=c
                if lo is None:raise CADLimit('value CAD: '+r['reason'])
            item.update(minimum=lo,maximum=hi);mins.append(lo);maxs.append(hi);regions.append((base,pieces));summary['completed_strata']+=1
        lo=combine(mins,'min');hi=combine(maxs,'max');opt={}
        for key,e,es in [('minimum',lo,mins),('maximum',hi,maxs)]:
            try:
                opt[key]=[] if e['attainment']!='attained' else [dict(stratum=i,formula=A.optimum_region(*regions[i],e['value'])) for i,a in enumerate(es) if a['status']=='optimal' and a['attainment']=='attained' and compare(a['value'],e['value'])==0]
            except CADLimit:opt[key]=None # endpoint remains exact; optional preimage too large
        return summary|dict(status='optimal',minimum=lo,maximum=hi,optimizer_regions=opt,exact=1),cert
    except CADLimit as e:return summary|dict(reason=str(e)),cert

def eval_poly(p,x):return sum((c*prod(v**j for v,j in zip(x,e)) for e,c in p.items()),Q(0))

def rational_truth(f,x):
    o=f['op']
    if o=='atom':
        v=eval_poly(poly(f['poly'],len(x)),x);return {'eq':v==0,'ne':v!=0,'ge':v>=0,'gt':v>0,'le':v<=0,'lt':v<0}[f['relation']]
    if o in ('true','false'):return o=='true'
    if o=='not':return not rational_truth(f['arg'],x)
    if o=='and':return all(rational_truth(a,x) for a in f['args'])
    if o=='or':return any(rational_truth(a,x) for a in f['args'])
    return not rational_truth(f['args'][0],x) or rational_truth(f['args'][1],x)

def fixed(raw,point):
    P,mu,R=validate(raw);x=list(map(rat,point));need(len(x)==raw['dimension'] and rational_truth(raw['domain'],x),'point outside domain');P=[[eval_poly(v,x) for v in r] for r in P];mu=[eval_poly(v,x) for v in mu];R=[[eval_poly(v,x) for v in r] for r in R];n=len(P);need(all(min(r)>=0 and sum(r)==1 for r in P+[mu]),'invalid stochastic point')
    cs=recurrent(P);T=[i for i in range(n) if not any(i in c for c in cs)];g=[];w=[];stage=[];obj=raw['objective']
    def payoff(v):return v[0] if obj=='stage' else v[0]-v[1] if obj=='difference' else max(v)-min(v) if obj=='spread' else max(Q(0),v[0]-min(v[1:]))
    for C in cs:
        A=[[Q(int(i==j))-P[C[j]][C[i]] for j in range(len(C))] for i in range(len(C))];A[-1]=[Q(1)]*len(C);pi=linear_solve(A,[Q(0)]*(len(C)-1)+[Q(1)]);g.append([sum(pi[j]*R[i][k] for j,i in enumerate(C)) for k in range(len(R[0]))]);stage.append(sum(pi[j]*payoff(R[i]) for j,i in enumerate(C)))
        h=linear_solve([[Q(int(i==j))-P[i][j] for j in T] for i in T],[sum(P[i][j] for j in C) for i in T]) if T else [];w.append(sum(mu[i] for i in C)+sum(mu[i]*v for i,v in zip(T,h)))
    vals=[payoff(v) for v in g];c=raw['criterion'];u=rat(raw['threshold']);a=rat(raw['alpha']);need(min(w)>=0 and sum(w)==1,'class mass')
    if c=='average_stage':v=sum(p*z for p,z in zip(w,stage))
    elif c=='limit':v=sum(p*z for p,z in zip(w,vals))
    elif c=='limit_tail':v=sum(p for p,z in zip(w,vals) if z>u)
    elif c=='limit_excess':v=sum(p*max(Q(0),z-u) for p,z in zip(w,vals))
    else:
        left=a;v=Q(0)
        for z,p in sorted(zip(vals,w),reverse=True):m=min(p,left);v+=z*m;left-=m
        need(left==0,'tail mass');v/=a
    return dict(value=v,classes=cs,absorption=w,gains=g,certificates=1,exact=1)

def dynamic_compile(raw):
    """Compile products of independent source rows, including reuse of the same block.
    Coordinates are all but the last component of each simplex, in sorted name order.
    """
    from .dynamic_causal_contract import Model,eval_score
    M=Model(raw['graph'],raw['worlds']);d=max(1,sum(k-1 for k in M.dims));need(d<=6,'dynamic free parameter cap 6');domain=[];rows={};pos=0
    for name,k in zip(M.pnames,M.dims):
        r=[var(d,pos+j) for j in range(k-1)];pos+=k-1;r.append(plus(const(d,1),sum_poly(r),-1));rows[name]=r;domain.extend(atom(p,'ge') for p in r)
    if not M.dims:domain.append(atom(var(d,0)))
    if raw['parameter_domain'] is not None:domain.append(raw['parameter_domain'])
    scores=[M.score(s,1) for s in raw['scores']];need(1<=len(scores)<=6,'dynamic score count')
    def draws(rs):
        for a in product(*[[(i,v) for i,v in enumerate(rows[r] if isinstance(r,str) else [const(d,p) for p in r]) if v] for r in rs]):
            p=const(d,1)
            for _,v in a:p=times(p,v)
            if p:yield tuple(i for i,v in a),p
    initial={}
    for u,p in draws([s[2] for s in M.sources]):
        st=(0,u,M.step(u,M.base,0));initial[st]=plus(initial.get(st,{}),p)
    states=list(initial);seen=set(states);P=[];R=[];work=0
    for ph,u,cur in states:
        need(len(states)<=12,'dynamic reachable state cap 12');R.append([eval_score(s,(M.snapshot(u,cur),)) for s in scores]);dd={};ph1=(ph+1)%M.period
        for v,p in draws([s[3][ph][u[i]] for i,s in enumerate(M.sources)]):
            work+=1;need(work<=100000,'dynamic polynomial chain work cap');q=(ph1,v,M.step(v,cur,ph1));dd[q]=plus(dd.get(q,{}),p)
            if q not in seen:states.append(q);seen.add(q);need(len(states)<=12,'dynamic reachable state cap 12')
        P.append(dd)
    model=dict(dimension=d,domain=conj(*domain),transitions=[[ser(r.get(s,{})) for s in states] for r in P],initial=[ser(initial.get(s,{})) for s in states],rewards=R,**{k:raw[k] for k in ('objective','criterion','alpha','threshold','limits','max_strata','max_pieces')})
    return model,dict(parameter_blocks=list(zip(M.pnames,M.dims)),states=states)

def verify(job):
    k=job['kind'];need(k in KINDS,'polynomial average kind');raw=job['model']
    if k=='polynomial_average_fixed':r=fixed(raw,job['point']);c=None
    elif k=='polynomial_dynamic_average':
        m,layout=dynamic_compile(raw);r,c=compute(m);r=dict(r,layout=layout);c=dict(compiled_model=m,proof=c)
    else:r,c=compute(raw)
    need(canonical(r)==canonical(job['summary']) and canonical(c)==canonical(job['certificate']),'polynomial average replay mismatch');return r
