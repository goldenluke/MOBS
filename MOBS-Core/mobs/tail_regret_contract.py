"""Exact finite risk-of-regret contracts; accumulated loss is NOT observable.
All probabilities, terminal losses and oracle references are rational.
"""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import isqrt
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import prepare, simplex, feasible, bayes, submodel, subsets, key
Z=Q(0); ONE=Q(1)

class TailGame:
    def __init__(self,s,reference='expected_oracle'):
        need(reference in ('expected_oracle','independent_oracle'),'reference')
        self.s=s; self.ms=s['models']; self.H=s['horizon']; self.beta=s['discount']; self.N=len(self.ms)
        self.O=len(self.ms[0]['observations']); self.cost=s['action_costs']; self.B=s['budget']
        self.reference=reference; self.cap=sum((self.beta**t for t in range(self.H)),Z)
        self.work=0
        self.oracle=[];self.oracle_laws=[];self.oracle_policies=[]
        for i,m in enumerate(self.ms):
            c,p=bayes(submodel(s,[i]),[1]);self.oracle.append(c);self.oracle_policies.append(p)
            law=self.laws(p,False,indices=[i])[0]
            need(sum(z*w for z,w in law)==c,'oracle expectation inconsistency');self.oracle_laws.append(law)
    def tick(self,n=1):
        self.work+=n;need(self.work<=8_000_000,'tail calculation work limit')
    def start(self,weights):
        return tuple(tuple((x,Z,w*p) for x,p in enumerate(m['initial']) if w*p) for m,w in zip(self.ms,weights))
    def step(self,v,a,o,t):
        out=[]
        for m,row in zip(self.ms,v):
            n=m['n_states'];d=defaultdict(Q)
            self.tick(len(row)*n*(self.O if o is None else 1))
            for x,z,w in row:
                zz=z+self.beta**t*m['losses'][a][x];r=m['rows'][a*n+x]
                for y in range(n):
                    p=sum(r[k*n+y] for k in range(self.O)) if o is None else r[o*n+y]
                    if p:d[y,zz]+=w*p
            need(len(d)<=20000,'augmented loss support limit')
            out.append(tuple((x,z,w) for (x,z),w in sorted(d.items()) if w))
        return tuple(out)
    def ref_law(self,i):
        return [(self.oracle[i],ONE)] if self.reference=='expected_oracle' else self.oracle_laws[i]
    def loss(self,i,z,u,objective):
        if objective=='tail':return sum((p for c,p in self.ref_law(i) if z-c>u),Z)
        return sum((p*max(Z,z-c-u) for c,p in self.ref_law(i)),Z)
    def best(self,prior,threshold,objective='tail',open_loop=False):
        prior=simplex(prior,self.N);u=rat(threshold);need(objective in ('tail','excess'),'objective');self.work=0
        @lru_cache(None)
        def rec(t,b,v):
            self.tick()
            if t==self.H:return sum((w*self.loss(i,z,u,objective) for i,row in enumerate(v) for x,z,w in row),Z), (() if open_loop else None)
            best=None
            for a in feasible(self.s,self.H-t,b):
                if open_loop:
                    r,p=rec(t+1,b-self.cost[a],self.step(v,a,None,t));candidate=(r,(a,)+p)
                else:
                    r=Z;children=[]
                    for o in range(self.O):
                        val,p=rec(t+1,b-self.cost[a],self.step(v,a,o,t));r+=val;children.append(p)
                    candidate=(r,[a,children])
                if best is None or candidate[0]<best[0]:best=candidate
            return best
        val,p=rec(0,self.B,self.start(prior));return val,list(p) if open_loop else p
    def laws(self,policy,open_loop=False,indices=None):
        """Forward distribution with validation of every history, even null branches."""
        self.work=0;indices=list(range(self.N)) if indices is None else indices
        v=self.start([int(i in indices) for i in range(self.N)]);out=[defaultdict(Q) for _ in self.ms]
        def terminal(v):
            for d,row in zip(out,v):
                for x,z,w in row:d[z]+=w
        def rec(t,b,v,p):
            self.tick()
            if t==self.H:need(p is None,'terminal policy');terminal(v);return
            need(isinstance(p,list) and len(p)==2 and type(p[0])is int and p[0] in feasible(self.s,self.H-t,b) and isinstance(p[1],list) and len(p[1])==self.O,'policy tree / budget')
            a,cs=p
            for o,c in enumerate(cs):rec(t+1,b-self.cost[a],self.step(v,a,o,t),c)
        if open_loop:
            need(isinstance(policy,list) and len(policy)==self.H,'schedule length');b=self.B
            for t,a in enumerate(policy):
                need(type(a)is int and a in feasible(self.s,self.H-t,b),'schedule / budget');b-=self.cost[a];v=self.step(v,a,None,t)
            terminal(v)
        else:rec(0,self.B,v,policy)
        laws=[sorted(out[i].items()) for i in indices];need(all(sum(p for z,p in law)==1 for law in laws),'law normalization');return laws
    def regret_laws(self,policy,open_loop=False):
        result=[]
        for i,law in enumerate(self.laws(policy,open_loop)):
            d=defaultdict(Q)
            for z,p in law:
                for c,w in self.ref_law(i):d[z-c]+=p*w
            result.append(sorted(d.items()))
        return result
    def values(self,p,u,objective,open_loop=False):
        return [sum((w*(int(z>u) if objective=='tail' else max(Z,z-u)) for z,w in law),Z) for law in self.regret_laws(p,open_loop)]
    def breakpoints(self):
        """Superset of achievable regret values: ignores budget and reachability."""
        result=set()
        for i,m in enumerate(self.ms):
            costs={c for a in m['losses'] for c in a};v={Z}
            for t in range(self.H):
                need(len(v)*len(costs)<=200000,'quantile support work limit');v={z+self.beta**t*c for z in v for c in costs};need(len(v)<=4096,'quantile support limit')
            need(len(v)*len(self.ref_law(i))<=200000,'quantile reference support limit')
            result.update(z-c for z in v for c,w in self.ref_law(i));need(len(result)<=4096,'quantile support limit')
        return sorted(result)


def check_certificate(game,c,u,objective='tail',open_loop=False):
    pol=c['policies'];need(isinstance(pol,list) and 1<=len(pol)<=256,'policy count')
    w=simplex(c['weights'],len(pol));prior=simplex(c['prior'],game.N)
    d=game.best(prior,u,objective,open_loop)[0];laws=[defaultdict(Q) for _ in game.ms]
    for p,weight in zip(pol,w):
        for a,law in zip(laws,game.regret_laws(p,open_loop)):
            for z,v in law:a[z]+=weight*v
    risks=[];means=[];out=[]
    for law in laws:
        law=sorted((z,v) for z,v in law.items() if v);need(sum(v for z,v in law)==1,'mixture mass');out.append([list(x) for x in law])
        risks.append(sum((v*(int(z>u) if objective=='tail' else max(Z,z-u)) for z,v in law),Z));means.append(sum(z*v for z,v in law))
    U=max(risks);need(0<=d<=U and min(means)>=0,'tail primal/dual bounds')
    return dict(bounds=[d,U],risks=risks,mean_regrets=means,regret_laws=out,certificates=1,exact=int(d==U))

def tail_summary(job):
    s=prepare(**job['model']);u=rat(job['threshold']);obj=job['objective'];need(obj in ('tail','excess'),'objective');ref=job['reference'];compare=job['compare_open_loop'];need(type(compare)is bool,'compare')
    Js=subsets(len(s['models']),job['profile']);need(set(job['subproblems'])=={key(J) for J in Js},'subset coverage');out={};count=exact=0
    for J in Js:
        g=TailGame(submodel(s,J),ref);certs=job['subproblems'][key(J)];need(set(certs)==({'adaptive','open_loop'} if compare else {'adaptive'}),'policy class coverage')
        row={mode:check_certificate(g,c,u,obj,mode=='open_loop') for mode,c in certs.items()};out[key(J)]=row;count+=sum(r['certificates'] for r in row.values());exact+=sum(r['exact'] for r in row.values())
    full=out[key(tuple(range(len(s['models']))))];r=full['adaptive'];result=dict(bounds=r['bounds'],risks=r['risks'],mean_regrets=r['mean_regrets'],regret_laws=r['regret_laws'],oracle_losses=TailGame(s,ref).oracle,subproblems=out,certificates=count,exact=exact)
    if compare:result['open_loop_bounds']=full['open_loop']['bounds']
    if job['profile']:
        result['levels']=[[max(out[key(J)]['adaptive']['bounds'][i] for J in Js if len(J)<=k) for i in (0,1)] for k in range(1,len(s['models'])+1)]
    return result

def quantile_summary(job):
    s=prepare(**job['model']);g=TailGame(s,job['reference']);alpha=rat(job['alpha']);need(0<=alpha<1,'alpha');pts=g.breakpoints();need(job['points']==len(pts),'support count')
    lo=0;hi=len(pts)-1;count=exact=0;seen=set();checks=[]
    # Strict exceedance; largest support point always feasible. Smallest is universal lower.
    for item in job['checks']:
        j=item['index'];need(type(j)is int and 0<=j<len(pts) and j not in seen,'quantile index');seen.add(j)
        r=check_certificate(g,item['certificate'],pts[j]);D,U=r['bounds'];checks.append(dict(index=j,threshold=pts[j],bounds=[D,U]));count+=1;exact+=r['exact']
        if D>alpha:lo=max(lo,j+1)
        if U<=alpha:hi=min(hi,j)
    need(lo<=hi and hi<len(pts),'quantile bracket');need(len(seen)<=64,'quantile check limit')
    # Ensure a policy attaining the claimed upper bound was explicitly checked.
    need(any(c['index']==hi and c['bounds'][1]<=alpha for c in checks),'missing upper quantile witness')
    bounds=[pts[lo],pts[hi]]
    return dict(bounds=bounds,alpha=alpha,checks=checks,support_size=len(pts),certificates=count+1,exact=exact+int(lo==hi))

def discounted_summary(job):
    inner=job['finite_job'];need(inner['kind']=='quantile_regret','finite quantile required');r=verify(inner);s=prepare(**inner['model']);need(s['discount']<1 and not any(s['action_costs']) and inner['reference']=='expected_oracle','discounted extension: no resource constraints and expected oracle only')
    b=s['discount'];tail=b**s['horizon']/(1-b);D,U=r['bounds'];bounds=[max(-1/(1-b),D-tail),min(1/(1-b),U+tail)]
    return dict(bounds=bounds,normalized_bounds=[(1-b)*x for x in bounds],tail=tail,finite_bounds=r['bounds'],certificates=r['certificates']+1,exact=r['exact']+int(bounds[0]==bounds[1]))

def nonstationary_summary(job):
    from .nonstationary_contract import path_contract,lift
    s,paths,_=path_contract(**job['path_model']);need(canonical(paths)==canonical(job['paths']),'path coverage');inner=job['finite_job'];need(inner['kind'] in ('tail_regret','quantile_regret'),'finite tail job');dec=job['decision'];expected=prepare([lift(s['models'],p) for p in paths],s['horizon'],**dec);need(canonical(expected)==canonical(prepare(**inner['model'])),'clock reduction mismatch');r=verify(inner);return r|{'paths':len(paths)}

def concentration_summary(job):
    """Hoeffding-Azuma for bounded conditional ranges, not expected regret."""
    ranges=list(map(rat,job['ranges']));alpha=rat(job['alpha']);need(1<=len(ranges)<=10000 and min(ranges)>=0 and 0<alpha<1,'concentration inputs')
    anytime=job['anytime'];need(type(anytime)is bool,'anytime');v=Z;out=[]
    for t,c in enumerate(ranges,1):
        v+=c*c
        if not anytime and t<len(ranges):continue
        a=alpha/Q(t*(t+1)) if anytime else alpha
        k=0
        while Q(1,2**k)>a:k+=1
        # exp(-k) <= 2^-k <= a. Round sqrt(v*k/2) upward to 10^-9.
        target=v*k/2;scale=10**9;ceil=(target.numerator*scale**2+target.denominator-1)//target.denominator;z=isqrt(ceil);z+=int(z*z<ceil);r=Q(z,scale)
        out.append(dict(time=t,alpha=a,log_bound=k,variance_proxy=v,radius=min(sum(ranges[:t]),r)))
    return dict(bounds=[Z,out[-1]['radius']],radii=out,certificates=len(out),exact=len(out))

def verify(job):
    fun={'tail_regret':tail_summary,'quantile_regret':quantile_summary,'discounted_quantile_regret':discounted_summary,'nonstationary_tail_regret':nonstationary_summary,'regret_concentration':concentration_summary,'continuous_tail_regret':continuous_summary}[job['kind']]
    r=fun(job);need(canonical(r)==canonical(job['summary']),'tail regret summary mismatch');return r


def continuous_spec(spec):
    from .regret_continuous import family,interpolate,cover
    s=family(**spec);d=spec['dimension'];m=spec['grid'];B,radii=cover(s,d,m);H=s['horizon'];cap=sum((s['discount']**t for t in range(H)),Z)
    shift=cap*radii['loss']+B
    eps=1-(1-radii['initial'])*(1-radii['kernel'])**max(0,H-1) if H else Z
    points=list(product([Q(i,m) for i in range(m+1)],repeat=d));ss=s|{'models':[interpolate(s['models'],p) for p in points]};return ss,shift,eps,radii

def continuous_summary(job):
    s,shift,eps,radii=continuous_spec(job['model']);u=rat(job['threshold']);reports=[]
    for name,v in [('lower_job',u),('upper_job',u-shift)]:
        inner=job[name];need(inner['kind']=='tail_regret' and inner['reference']=='expected_oracle' and inner['objective']=='tail' and not inner['profile'] and not inner['compare_open_loop'],'grid tail contract');need(canonical(prepare(**inner['model']))==canonical(s) and rat(inner['threshold'])==v,'grid model / threshold mismatch');reports.append(verify(inner))
    D=reports[0]['bounds'][0];U=min(ONE,reports[1]['bounds'][1]+eps);need(D<=U,'continuous tail bounds')
    return dict(bounds=[D,U],grid_bounds=reports[0]['bounds'],shifted_grid_bounds=reports[1]['bounds'],threshold_shift=shift,coupling_failure=eps,radii=radii,certificates=sum(r['certificates'] for r in reports)+1,exact=sum(r['exact'] for r in reports)+int(D==U))
