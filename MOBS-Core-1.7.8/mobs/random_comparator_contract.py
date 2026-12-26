"""Infinite random comparators on finite Markov reward chains.
All verification uses exact rational arithmetic. Couplings are bicausal on
full chain histories, not a single multi-world structural equation.
"""
from fractions import Fraction as Q
from itertools import product,combinations
from functools import lru_cache
from collections import defaultdict
from .protocol import need,canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .counterfactual_contract import transport,fixed_joint,payoff,law_data
from .asymptotic_contract import recurrent,markov_gain_bias
from .controller_synthesis_contract import hit,chain,menu,dot
from .verify_infinite import linear_solve
from .undiscounted_contract import epoch_radius,horizon_list
Z=Q(0); ONE=Q(1)
KINDS={'random_comparator_limit','random_comparator_quantile','random_comparator_discounted','random_comparator_uniform','random_comparator_synthesis','random_comparator_profile','random_comparator_cvar','random_comparator_crossing'}
MODES=('causal','independent','shared_uniform')
OBJECTIVES=('tail','excess','mean')

def parse(raw):
    need(isinstance(raw,dict) and set(raw)=={'initial','transitions','losses'},'Markov reward chain fields')
    r=tuple(map(rat,raw['losses']));n=len(r);need(1<=n<=16 and all(0<=x<=1 for x in r),'chain loss range/dimension')
    p=tuple(simplex(raw['initial'],n));P=tuple(tuple(simplex(v,n)) for v in raw['transitions']);need(len(P)==n,'transition row count')
    return P,r,p

def law(P,r,p):
    g,h=markov_gain_bias(P,r);d=defaultdict(Q);classes=recurrent(P)
    for C in classes:d[g[C[0]]]+=dot(p,hit(P,C))
    need(sum(d.values())==1,'gain law');return tuple(sorted((x,w) for x,w in d.items() if w)),g,h,set(x for C in classes for x in C)

def joint(p,q,c,mode,sense):
    if mode=='causal':return transport(p,q,c,sense)
    need(mode in MODES,'coupling mode');f=fixed_joint(p,q,mode);return dict(plan=f,value=sum(f[i][j]*c[i][j] for i in range(len(p)) for j in range(len(q))))

def init_plan(p,q,v,initial,mode,sense):
    n,m=len(p),len(q);c=[v[i*m:(i+1)*m] for i in range(n)]
    if initial=='free':return joint(p,q,c,mode,sense)['plan']
    if initial=='shared':
        need(p==q,'shared initial requires identical indexed distributions');return [[p[i] if i==j else Z for j in range(m)] for i in range(n)]
    if initial=='independent':return fixed_joint(p,q,'independent')
    need(isinstance(initial,list) and len(initial)==n and all(len(row)==m for row in initial),'initial joint shape')
    f=[[rat(x) for x in row] for row in initial];need(all(x>=0 for row in f for x in row) and all(sum(f[i])==p[i] for i in range(n)) and all(sum(f[i][j] for i in range(n))==q[j] for j in range(m)),'initial joint marginals');return f

def init_value(p,q,v,initial,mode,sense):
    return dot(sum(init_plan(p,q,v,initial,mode,sense),[]),v)

def mixture_chain(chains,weights):
    """Arbitrary finite lottery of reward chains, sampled once at time zero."""
    need(isinstance(chains,list) and 1<=len(chains)<=16,'mixture size');w=simplex(weights,len(chains));C=[parse(c) for c in chains];n=sum(len(c[1]) for c in C);need(n<=16,'mixture chain dimension');P=[];r=[];p=[];k=0
    for (A,b,q),v in zip(C,w):
        P.extend([[Z]*k+list(row)+[Z]*(n-k-len(b)) for row in A]);r.extend(b);p.extend(v*x for x in q);k+=len(b)
    return dict(transitions=P,losses=r,initial=p)

class Pair:
    def __init__(self,left,right,threshold=0,objective='tail',initial='free'):
        self.P,self.r,self.p=parse(left);self.Q,self.s,self.q=parse(right);self.n=len(self.r);self.m=len(self.s);self.N=self.n*self.m
        need(self.N<=64,'pair product dimension <=64');need(objective in OBJECTIVES,'objective');self.u=rat(threshold);self.obj=objective;self.initial=initial
        self.L,self.g,self.h,A=law(self.P,self.r,self.p);self.R,self.k,self.b,B=law(self.Q,self.s,self.q)
        self.ends={i*self.m+j:payoff(self.g[i]-self.k[j],self.u,objective) for i in A for j in B};self.trans=[i for i in range(self.N) if i not in self.ends]
        self.points=sorted({x-y for x in set(self.g[i] for i in A) for y in set(self.k[j] for j in B)})
        self.terminal=[joint([p for _,p in self.L],[p for _,p in self.R],[[payoff(x-y,self.u,objective) for y,_ in self.R] for x,_ in self.L],'causal',s)['value'] for s in ('min','max')]
        init_value(self.p,self.q,[Z]*self.N,initial,'causal','max')
    def rows(self,v,mode,sense):
        c=[v[i*self.m:(i+1)*self.m] for i in range(self.n)];return [sum(joint(self.P[z//self.m],self.Q[z%self.m],c,mode,sense)['plan'],[]) for z in range(self.N)]
    def evaluate(self,rows,ends=None):
        T=self.trans;E=self.ends if ends is None else ends;v=[E.get(i,Z) for i in range(self.N)]
        if T:
            w=linear_solve([[Q(i==j)-rows[i][j] for j in T] for i in T],[sum(rows[i][j]*x for j,x in E.items()) for i in T]);
            for i,x in zip(T,w):v[i]=x
        return v
    def check_rows(self,rows):
        need(len(rows)==self.N and all(len(row)==self.N for row in rows),'joint row dimension');rows=[list(map(rat,row)) for row in rows]
        for z,row in enumerate(rows):
            need(all(x>=0 for x in row) and all(sum(row[i*self.m:(i+1)*self.m])==self.P[z//self.m][i] for i in range(self.n)) and all(sum(row[i*self.m+j] for i in range(self.n))==self.Q[z%self.m][j] for j in range(self.m)),'joint transition marginals')
        return rows
    def solve(self,sense,iterations):
        rows=self.rows([Z]*self.N,'independent',sense)
        for _ in range(iterations):
            v=self.evaluate(rows);new=self.rows(v,'causal',sense);better=[i for i in self.trans if (dot(new[i],v)>v[i] if sense=='max' else dot(new[i],v)<v[i])]
            if not better:break
            for i in better:rows[i]=new[i]
        return rows
    def attained_law(self,rows,sense,mode='causal'):
        rows=self.check_rows(rows);v=self.evaluate(rows);p=sum(init_plan(self.p,self.q,v,self.initial,mode,sense),[]);out=[]
        for z in self.points:
            E={i:Q(self.g[i//self.m]-self.k[i%self.m]==z) for i in self.ends};mass=dot(p,self.evaluate(rows,E))
            if mass:out.append((z,mass))
        need(sum(w for _,w in out)==1 and all(w>=0 for _,w in out),'joint gain law');return out
    def summary(self,cert):
        out={};details={};count=0;exact=0
        for sense in ('min','max'):
            rows=self.check_rows(cert[sense]);v=self.evaluate(rows);best=self.rows(v,'causal',sense);ok=all((dot(best[i],v)<=v[i] if sense=='max' else dot(best[i],v)>=v[i]) for i in self.trans)
            achieved=init_value(self.p,self.q,v,self.initial,'causal',sense)
            bounds=[achieved if ok else self.terminal[0],achieved] if sense=='min' else [achieved,achieved if ok else self.terminal[1]]
            need(bounds[0]<=bounds[1],'causal bounds');details[sense]=dict(bounds=bounds,bellman_optimal=ok,achieved=achieved);count+=1;exact+=int(bounds[0]==bounds[1])
        for mode in ('independent','shared_uniform'):
            v=self.evaluate(self.rows([Z]*self.N,mode,'max'));x=init_value(self.p,self.q,v,self.initial,mode,'max');out[mode]=x;count+=1;exact+=1
        need(details['min']['bounds'][0]<=min(out.values())<=max(out.values())<=details['max']['bounds'][1],'causal hierarchy')
        return dict(terminal_extrema=self.terminal,causal_minimum=details['min'],causal_maximum=details['max'],fixed=out,left_gain_law=self.L,right_gain_law=self.R,expected_difference=dot(self.p,self.g)-dot(self.q,self.k),certificates=count+2,exact=exact+2)

def limit_summary(job):return Pair(**job['model']).summary(job['certificate'])

def quantile_summary(job):
    raw=job['model'];a=rat(job['alpha']);need(0<=a<1 and raw['objective']=='tail','failure probability / tail objective');mode=job['coupling'];need(mode in MODES,'quantile coupling');pair=Pair(**raw);pts=pair.points;checks=job['checks'];need(len(checks)==len(pts),'quantile coverage');lo=0;hi=len(pts)-1;count=exact=0
    for j,(u,c) in enumerate(zip(pts,checks)):
        r=Pair(**(raw|{'threshold':u})).summary(c);l,h=r['causal_maximum']['bounds'] if mode=='causal' else [r['fixed'][mode]]*2
        if l>a:lo=max(lo,j+1)
        if h<=a:hi=min(hi,j)
        count+=r['certificates'];exact+=r['exact']
    need(lo<=hi,'quantile bracket');return dict(bounds=[pts[lo],pts[hi]],alpha=a,coupling=mode,support=pts,certificates=count+1,exact=exact+int(lo==hi))

def discounted_summary(left,right,horizon,discount,threshold=0,objective='tail',initial='free',coupling='causal'):
    P,r,p=parse(left);Qm,s,q=parse(right);n,m=len(r),len(s);b=rat(discount);u=rat(threshold)
    need(n*m<=64 and type(horizon)is int and 1<=horizon<=12 and 0<b<1 and coupling in MODES and objective in OBJECTIVES,'discounted contract');B=b**horizon/(1-b);work=0
    def solve(targ,sense):
        @lru_cache(None)
        def f(t,i,j,z):
            nonlocal work
            work+=1;need(work<=100000,'discounted pair work limit');zz=z+b**t*(r[i]-s[j]);
            if t==horizon-1:return payoff(zz,targ,objective)
            c=[[f(t+1,k,l,zz) if P[i][k] and Qm[j][l] else Z for l in range(m)] for k in range(n)]
            return joint(P[i],Qm[j],c,coupling,sense)['value']
        return init_value(p,q,[f(0,i,j,Z) for i in range(n) for j in range(m)],initial,coupling,sense)
    if objective=='mean':
        def val(A,r,p):return dot(p,linear_solve([[Q(i==j)-b*x for j,x in enumerate(row)] for i,row in enumerate(A)],r))
        init_value(p,q,[Z]*(n*m),initial,coupling,'max');z=val(P,r,p)-val(Qm,s,q);return dict(extrema={'min':[z,z],'max':[z,z]},truncation_error=Z,work=0,certificates=2,exact=2)
    # For each extreme, both truncated objectives bound the same infinite objective.
    out={}
    for sense in ('min','max'):
        if objective=='mean':
            v=solve(u,sense);bounds=[v-B,v+B]
        else:bounds=[solve(u+B,sense),solve(u-B,sense)]
        cap=ONE if objective=='tail' else max(Z,1/(1-b)-u) if objective=='excess' else 1/(1-b)
        floor=-cap if objective=='mean' else Z
        out[sense]=[max(floor,bounds[0]),min(cap,bounds[1])]
    return dict(extrema=out,truncation_error=B,work=work,certificates=2,exact=sum(l==h for l,h in out.values()))

def crossing_summary(job):
    raw=job['model'];left,right=raw['left'],raw['right'];P,r,p=parse(left);Qm,s,q=parse(right);n,m=len(r),len(s);H=raw['horizon'];b=rat(raw['intercept']);k=rat(raw['slope']);mode=raw['coupling'];initial=raw['initial'];need(n*m<=64 and type(H)is int and 1<=H<=12 and mode in MODES,'crossing contract');work=0
    def solve(sense):
        @lru_cache(None)
        def f(t,i,j,z):
            nonlocal work
            work+=1;need(work<=100000,'crossing work limit');zz=z+r[i]-s[j]
            if zz>b+k*(t+1):return ONE
            if t==H-1:return Z
            c=[[f(t+1,a,bj,zz) if P[i][a] and Qm[j][bj] else Z for bj in range(m)] for a in range(n)]
            return joint(P[i],Qm[j],c,mode,sense)['value']
        return init_value(p,q,[f(0,i,j,Z) for i in range(n) for j in range(m)],initial,mode,sense)
    pair=Pair(left,right,k,'tail',initial);rs=pair.summary(job['gain_certificate']);g,h=pair.g,pair.h;G,v=pair.k,pair.b;finite=[solve(a) for a in ('min','max')];err=ONE;rate=None
    if len(set(g))==len(set(G))==1:
        d=g[0]-G[0];B=max(h)-min(h)+max(v)-min(v);gap=k-d;W=conditional_span(P,h)+conditional_span(Qm,v)
        if gap>0:
            if W==0:err=Z if b+gap*(H+1)>=B else ONE
            else:
                exponent=4*gap*(b-B)/(W*W)+2*gap*gap*(H+1)/(W*W)
                # e^{-x} <= 2^{-floor(x)}, cap exponent to keep output bounded.
                err=Q(1,2**min(1024,max(0,exponent.numerator//exponent.denominator)))
            rate=dict(gap=gap,bias_oscillation=B,martingale_width=W,late_crossing_upper=err)
    out={}
    for i,sense in enumerate(('min','max')):
        gain=rs['causal_minimum' if i==0 else 'causal_maximum']['bounds'][0] if mode=='causal' else rs['fixed'][mode]
        out[sense]=[max(finite[i],gain),min(ONE,finite[i]+err)]
        # If each reward is conserved along every transition, R_t=t R_1.
        # For nonnegative intercept the crossing event is exactly gain>slope.
        if b>=0 and all(not P[x][y] or r[x]==r[y] for x in range(n) for y in range(n)) and all(not Qm[x][y] or s[x]==s[y] for x in range(m) for y in range(m)):
            out[sense]=rs['causal_minimum' if i==0 else 'causal_maximum']['bounds'] if mode=='causal' else [rs['fixed'][mode]]*2
        need(out[sense][0]<=out[sense][1],'crossing bounds')
    return dict(finite_extrema=finite,infinite_extrema=out,late_crossing_upper=err,drift=rate,work=work,certificates=rs['certificates']+2,exact=rs['exact']+sum(a==b for a,b in out.values()))

def conditional_span(P,h):
    return max(max(h[j] for j,p in enumerate(row) if p)-min(h[j] for j,p in enumerate(row) if p) for row in P)

def uniform_summary(left,right,horizons,alpha='1/20'):
    P,r,p=parse(left);Qm,s,q=parse(right);a=rat(alpha);need(0<a<1,'alpha');ts=horizon_list(horizons);g,h=markov_gain_bias(P,r);k,b=markov_gain_bias(Qm,s)
    need(len(set(g))==len(set(k))==1,'constant marginal gains required for this certificate')
    B=max(h)-min(h)+max(b)-min(b);d=g[0]-k[0];width=conditional_span(P,h)+conditional_span(Qm,b)
    vals=[min(Q(t),t*d+B+epoch_radius(t.bit_length()-1,width,a)) for t in ts]
    return dict(gain_difference=d,bias_oscillation=B,martingale_width=width,horizons=ts,upper_bounds=vals,alpha=a,sublinear_upper=d<=0,certificates=len(ts),exact=0)

def controller_reward_chain(model,controller):
    """Expand a supplied finite controller to (physical state,memory,action).
    The resulting Markov reward chain preserves the realized reward process.
    Bicausal coupling on this expanded chain exposes the selected action to
    the coupling, not to the other controller. The controller still uses only
    its own observations. Initial independent action draw within each chain.
    """
    from .regret_contract import prepare
    M=prepare([model],0)['models'][0];n=M['n_states'];A=len(M['actions']);O=len(M['observations']);nodes=controller['nodes'];m=len(nodes);j0=controller['initial'];need(1<=m<=4 and type(j0)is int and 0<=j0<m,'controller memory');U=[];V=[]
    for nd in nodes:
        U.append(simplex(nd['action'],A));rows=nd['update'];need(len(rows)==A and all(len(row)==O for row in rows),'controller update shape');V.append([[simplex(w,m) for w in row] for row in rows])
    states=[(x,j,a) for j in range(m) for x in range(n) for a in range(A) if U[j][a]];need(len(states)<=16,'realized chain dimension');P=[];r=[];p=[]
    for x,j,a in states:
        r.append(M['losses'][a][x]);p.append(M['initial'][x]*U[j][a] if j==j0 else Z);row=M['rows'][a*n+x];P.append([U[k][b]*sum(row[o*n+y]*V[j][a][o][k] for o in range(O)) for y,k,b in states])
    c=dict(initial=p,transitions=P,losses=r);parse(c);return c

def model_chains(models,memory,denominator,max_controllers):
    ms,cs,total,complete=menu(models,memory,denominator,max_controllers);need(complete,'complete controller grid required');need(len(cs)<=64 and len(ms)<=8,'random comparator synthesis menu limit')
    def convert(M,c):
        P,r,p=chain(M,c);return dict(transitions=P,losses=r,initial=p)
    return ms,cs,[[convert(M,c) for c in cs] for M in ms]

def synthesis_data(raw):
    ms,cs,chains=model_chains(raw['models'],raw['memory'],raw['denominator'],raw['max_controllers']);mode=raw['coupling'];need(mode in MODES,'synthesis coupling');ref=raw['reference'];need(ref in ('first_optimal','worst_optimal','random_optimal','specified'),'reference contract');need(raw['objective'] in OBJECTIVES,'objective')
    n=len(cs);pairs=[];rows=[];ww=raw.get('reference_weights');need((ref=='specified' and isinstance(ww,list) and len(ww)==len(ms)) or (ref!='specified' and ww is None),'specified reference weights')
    for i,C in enumerate(chains):
        av=[sum(z*w for z,w in law(*parse(c))[0]) for c in C];opts=[j for j,x in enumerate(av) if x==min(av)]
        if ref=='first_optimal':opts=opts[:1]
        sets=[[(j,ONE)] for j in opts] if ref!='random_optimal' else [[(j,Q(1,len(opts))) for j in opts]]
        if ref=='specified':sets=[[(j,w) for j,w in enumerate(simplex(ww[i],n)) if w]]
        for js in sets:
            rows.append((i,js))
            for j,_ in js:
                for k in range(n):
                    # Shared physical state, distinct memory dimensions (initial memory always zero).
                    if raw['initial']=='shared':
                        l,r=parse(C[k]),parse(C[j]);m0=ms[i]['n_states'];f=[[Z]*len(r[2]) for _ in l[2]]
                        for x in range(m0):f[x][x]=l[2][x]
                        init=f
                    else:init=raw['initial']
                    pairs.append((i,j,k,dict(left=C[k],right=C[j],threshold=raw['threshold'],objective=raw['objective'],initial=init)))
    need(len(pairs)<=512,'pair synthesis limit');return cs,rows,pairs

def synthesis_matrix(raw,certs):
    cs,rows,pairs=synthesis_data(raw);need(len(certs)==len(pairs),'synthesis pair coverage');D={};U={};mode=raw['coupling'];count=exact=0
    for (i,j,k,r),cert in zip(pairs,certs):
        v=Pair(**r).summary(cert);l,h=v['causal_maximum']['bounds'] if mode=='causal' else [v['fixed'][mode]]*2;D[i,j,k]=l;U[i,j,k]=h;count+=v['certificates'];exact+=v['exact']
    low=[[sum(w*D[i,j,k] for j,w in js) for k in range(len(cs))] for i,js in rows];up=[[sum(w*U[i,j,k] for j,w in js) for k in range(len(cs))] for i,js in rows]
    return cs,rows,low,up,count,exact

def synthesis_summary(job):
    cs,rows,L,U,count,exact=synthesis_matrix(job['model'],job['pairs']);w=simplex(job['weights'],len(cs));p=simplex(job['prior'],len(rows));D=min(sum(p[i]*L[i][j] for i in range(len(rows))) for j in range(len(cs)));V=max(dot(w,row) for row in U);need(D<=V,'minimax bounds')
    return dict(bounds=[D,V],controllers=len(cs),reference_rows=rows,policy=[dict(weight=x,controller=c) for x,c in zip(w,cs) if x],certificates=count+1,exact=exact+int(D==V))

def profile_summary(job):
    raw=job['model'];n=len(raw['models']);need(1<=n<=4 and raw['reference']!='specified','profile dimension / reference');subs=job['subproblems'];levels=[];count=exact=0;seen=set()
    for k in range(1,n+1):
        D=[];U=[]
        for J in combinations(range(n),k):
            key=','.join(map(str,J));seen.add(key);a=subs[key];need(a['kind']=='random_comparator_synthesis' and canonical(a['model'])==canonical(raw|{'models':[raw['models'][j] for j in J]}),'profile submodel');r=verify(a);l,u=r['bounds'];D.append(l);U.append(u);count+=r['certificates'];exact+=r['exact']
        levels.append([max(D),max(U)])
    need(set(subs)==seen,'profile coverage');return dict(levels=levels,bounds=levels[-1],certificates=count,exact=exact)

def cvar_summary(job):
    from .cvar_contract import alpha_value,cvar_law,common_risk
    a=alpha_value(job['alpha']);raw=job['model'];p=Pair(**(raw|{'objective':'excess','threshold':0}));pts=p.points;need(len(pts)<=64,'CVaR support limit')
    checks=job['minimum_checks'];need(len(checks)==len(pts),'CVaR minimum threshold coverage');low=[];up=[];count=exact=0
    for u,c in zip(pts,checks):
        r=Pair(**(raw|{'objective':'excess','threshold':u})).summary(c);l,h=r['causal_minimum']['bounds'];low.append(u+l/a);up.append(u+h/a);count+=r['certificates'];exact+=r['exact']
    # For each feasible causal law, its quantile is on the global finite support.
    min_bounds=[min(low),min(up)]
    laws=[];upper=[];seen=set();items=job['maximum_checks'];need(1<=len(items)<=64,'CVaR maximum checks')
    for item in items:
        u=rat(item['threshold']);need(pts[0]<=u<=pts[-1] and u not in seen,'CVaR threshold');seen.add(u);q=Pair(**(raw|{'objective':'excess','threshold':u}));c=item['certificate'];r=q.summary(c);L=q.attained_law(c['max'],'max');laws.append(L);upper.append(u+r['causal_maximum']['bounds'][1]/a);count+=r['certificates'];exact+=r['exact']
    lower,t,prior=common_risk(laws,a);max_bounds=[lower,min(upper)];need(min_bounds[0]<=min_bounds[1]<=max_bounds[1] and max_bounds[0]<=max_bounds[1],'CVaR brackets')
    return dict(minimum=min_bounds,maximum=max_bounds,lower_witness_threshold=t,lower_witness_mixture=prior,thresholds_examined=len(items),certificates=count+2,exact=exact+int(min_bounds[0]==min_bounds[1])+int(max_bounds[0]==max_bounds[1]))

def verify(job):
    kind=job['kind'];need(kind in KINDS,'random comparator kind')
    if kind=='random_comparator_limit':r=limit_summary(job)
    elif kind=='random_comparator_quantile':r=quantile_summary(job)
    elif kind=='random_comparator_discounted':r=discounted_summary(**job['model'])
    elif kind=='random_comparator_uniform':r=uniform_summary(**job['model'])
    elif kind=='random_comparator_crossing':r=crossing_summary(job)
    elif kind=='random_comparator_synthesis':r=synthesis_summary(job)
    elif kind=='random_comparator_cvar':r=cvar_summary(job)
    else:r=profile_summary(job)
    need(canonical(r)==canonical(job['summary']),'random comparator summary mismatch');return r
