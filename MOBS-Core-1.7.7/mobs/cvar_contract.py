"""Exact CVaR contracts. alpha is the upper-tail mass, NOT confidence.
Static/precommitment risk of the complete loss distribution, not nested CVaR.
"""
from fractions import Fraction as Q
from collections import defaultdict
from itertools import product
from .adaptive_contract import rat
from .protocol import need, canonical
from .regret_contract import prepare, simplex, subsets, key, submodel
from .tail_regret_contract import TailGame
Z=Q(0); ONE=Q(1)


def alpha_value(alpha):
    a=rat(alpha);need(0<a<=1,'CVaR tail mass in (0,1]');return a


def law_input(law):
    need(isinstance(law,(tuple,list)) and 1<=len(law)<=20000,'law size')
    out=defaultdict(Q)
    for x,p in law:
        x,p=rat(x),rat(p);need(p>=0,'negative probability');out[x]+=p
    need(sum(out.values())==1,'law normalization');return sorted((x,p) for x,p in out.items() if p)


def cvar_law(law,alpha='1/20'):
    """Upper-tail average with fractional boundary atom; exact dual density witness."""
    a=alpha_value(alpha);law=law_input(law);left=a;total=Z;weights=[];eta=None
    for x,p in reversed(law):
        take=min(left,p);left-=take;total+=x*take
        if take:eta=x
        weights.append([x,take/a])
    need(left==0,'tail mass');return dict(value=total/a,threshold=eta,tail_law=list(reversed(weights)),mean=sum(x*p for x,p in law))


def phi(z,t,a):return t+max(Z,z-t)/a

def slopes(law,t,a):
    return (ONE-sum(p for z,p in law if z>=t)/a,ONE-sum(p for z,p in law if z>t)/a)

def stoploss(law,t,a):return sum(p*phi(z,t,a) for z,p in law)


def common_risk(laws,a):
    """sup over model mixtures CVaR = min_t max_i E_i phi.
    Locate interval containing minimum of convex piecewise-linear envelope;
    check endpoints and every line intersection in that interval exactly.
    """
    pts=sorted({z for law in laws for z,p in law});need(len(pts)<=20000,'common support')
    def eval_at(t):return [stoploss(law,t,a) for law in laws]
    def right(t):
        v=eval_at(t);m=max(v);return max(slopes(law,t,a)[1] for law,x in zip(laws,v) if x==m)
    lo=0;hi=len(pts)-1
    while lo<hi:
        mid=(lo+hi)//2
        if right(pts[mid])>=0:hi=mid
        else:lo=mid+1
    b=pts[lo];c=pts[max(0,lo-1)];candidates={b,c}
    if c<b:
        vals=eval_at(c);ds=[slopes(law,c,a)[1] for law in laws]
        for i in range(len(laws)):
            for j in range(i):
                if ds[i]!=ds[j]:
                    x=c+(vals[j]-vals[i])/(ds[i]-ds[j])
                    if c<=x<=b:candidates.add(x)
    val,t=min((max(eval_at(t)),t) for t in candidates)
    # Subgradient certificate: convex combination of active rows with zero slope.
    active=[i for i,x in enumerate(eval_at(t)) if x==val];prior=[Z]*len(laws);negative=positive=None
    for i in active:
        l,r=slopes(laws[i],t,a)
        if l<=0<=r:prior[i]=ONE;break
        if r<0:negative=(i,r)
        if l>0:positive=(i,l)
    if not sum(prior):
        need(negative is not None and positive is not None,'envelope subgradient')
        i,l=negative;j,r=positive;prior[i]=r/(r-l);prior[j]=-l/(r-l)
    mix=defaultdict(Q)
    for w,law in zip(prior,laws):
        for z,p in law:mix[z]+=w*p
    need(cvar_law(list(mix.items()),a)['value']==val,'model-mixture dual')
    return val,t,prior


class CVaRGame(TailGame):
    def __init__(self,s,alpha,target='regret',reference='expected_oracle'):
        need(target in ('loss','regret'),'CVaR target');need(target!='loss' or reference=='expected_oracle','loss has no oracle reference')
        self.target=target;self.alpha=alpha_value(alpha)
        super().__init__(s,reference)
        self.intervals=None
        self.supports=[]
        for i,m in enumerate(self.ms):
            costs={c for a in m['losses'] for c in a};v={Z}
            for t in range(self.H):
                need(len(v)*len(costs)<=200000,'CVaR support work limit');v={z+self.beta**t*c for z in v for c in costs};need(len(v)<=4096,'CVaR support limit')
            need(len(v)*len(self.ref_law(i))<=200000,'CVaR reference support work limit')
            p=sorted({z-c for z in v for c,w in self.ref_law(i)});need(len(p)<=4096,'CVaR support limit');self.supports.append(p)
        self.points=sorted(set().union(*map(set,self.supports)));need(len(self.points)<=4096,'joint support limit')
    def ref_law(self,i):return [(Z,ONE)] if self.target=='loss' else super().ref_law(i)
    def loss(self,i,z,u,objective):
        lo,hi=self.intervals[i]
        return sum(p*phi(z-c,min(hi,max(lo,z-c)),self.alpha) for c,p in self.ref_law(i))
    def lower_best(self,prior,intervals,open_loop=False):
        self.intervals=intervals;return self.best(prior,Z,'excess',open_loop)
    def row(self,laws,intervals):
        return [sum(p*phi(z,min(hi,max(lo,z)),self.alpha) for z,p in law) for law,(lo,hi) in zip(laws,intervals)]
    def policy_laws(self,policies,weights,open_loop=False):
        need(isinstance(policies,list) and 1<=len(policies)<=256,'policy count');weights=simplex(weights,len(policies));laws=[defaultdict(Q) for _ in self.ms]
        for p,w in zip(policies,weights):
            for d,law in zip(laws,self.regret_laws(p,open_loop)):
                for z,v in law:d[z]+=w*v
        return [law_input(list(d.items())) for d in laws]
    def objective_value(self,laws,aggregation):
        individual=[cvar_law(law,self.alpha) for law in laws]
        if aggregation=='scenario':return max(x['value'] for x in individual),[x['threshold'] for x in individual],None,individual
        v,t,p=common_risk(laws,self.alpha);return v,[t],p,individual
    def root(self,aggregation):
        return tuple((0,len(p)-1) for p in self.supports) if aggregation=='scenario' else ((self.points[0],self.points[-1]),)
    def bounds(self,box,aggregation):
        if aggregation=='scenario':return [(p[l],p[h]) for p,(l,h) in zip(self.supports,box)]
        return [box[0]]*self.N
    def partition(self,box,aggregation,axis=None):
        if aggregation=='scenario':
            j=max(range(self.N),key=lambda j:box[j][1]-box[j][0]) if axis is None else axis
            need(type(j)is int and 0<=j<self.N,'CVaR split axis');l,h=box[j];need(l<h,'empty CVaR split');c=(l+h)//2
            a=list(box);b=list(box);a[j]=(l,c);b[j]=(c+1,h);return j,tuple(a),tuple(b)
        need(axis is None or (type(axis)is int and axis==0),'common axis');l,h=box[0];need(l<h,'empty common split');c=(l+h)/2;return 0,((l,c),),((c,h),)
    def prior_bound(self,prior,open_loop):
        """For fixed model mixture, min over policy & common eta: support enumeration.
        Randomized policies cannot improve this concave-in-law objective.
        """
        need(len(self.points)<=64,'mixture witness support limit');p=simplex(prior,self.N)
        return min(self.lower_best(p,[(t,t)]*self.N,open_loop)[0] for t in self.points)


def check_cvar_certificate(g,c,aggregation,open_loop):
    need(aggregation in ('scenario','mixture'),'aggregation');laws=g.policy_laws(c['policies'],c['weights'],open_loop)
    U,thresholds,prior,individual=g.objective_value(laws,aggregation);nodes=0
    def rec(node,box,depth):
        nonlocal nodes
        nodes+=1;need(nodes<=255 and depth<=64,'CVaR partition limit');p=simplex(node['prior'],g.N);D=max(Z,g.lower_best(p,g.bounds(box,aggregation),open_loop)[0])
        if 'children' in node:
            need(set(node)=={'prior','axis','children'} and len(node['children'])==2,'CVaR split coverage');_,a,b=g.partition(box,aggregation,node['axis']);D=max(D,min(rec(node['children'][0],a,depth+1),rec(node['children'][1],b,depth+1)))
        else:need(set(node)=={'prior'},'CVaR leaf fields')
        return D
    D=rec(c['partition'],g.root(aggregation),0);pd=None
    if 'mixture_prior' in c:
        need(aggregation=='mixture' or g.N==1,'mixture prior is not a scenario bound');pd=g.prior_bound(c['mixture_prior'],open_loop);D=max(D,pd)
    need(0<=D<=U,'CVaR certificate bounds');return dict(bounds=[D,U],thresholds=thresholds,scenario_cvars=[x['value'] for x in individual],means=[x['mean'] for x in individual],laws=[[list(z) for z in law] for law in laws],tail_laws=[x['tail_law'] for x in individual],worst_model_mixture=prior,mixture_lower=pd,nodes=nodes,certificates=1,exact=int(D==U))


def cvar_summary(job):
    s=prepare(**job['model']);alpha=alpha_value(job['alpha']);agg=job['aggregation'];need(agg in ('scenario','mixture'),'aggregation');compare=job['compare_open_loop'];need(type(compare)is bool,'compare flag');Js=subsets(len(s['models']),job['profile']);need(set(job['subproblems'])=={key(J) for J in Js},'CVaR subset coverage');out={}
    for J in Js:
        g=CVaRGame(submodel(s,J),alpha,job['target'],job['reference']);c=job['subproblems'][key(J)];need(set(c)==({'adaptive','open_loop'} if compare else {'adaptive'}),'CVaR policy classes');out[key(J)]={mode:check_cvar_certificate(g,v,agg,mode=='open_loop') for mode,v in c.items()}
    full=out[key(tuple(range(len(s['models']))))];result=full['adaptive']|{'subproblems':out,'alpha':alpha,'confidence':1-alpha,'certificates':sum(r['certificates'] for rows in out.values() for r in rows.values()),'exact':sum(r['exact'] for rows in out.values() for r in rows.values())}
    if compare:result['open_loop_bounds']=full['open_loop']['bounds']
    if job['profile']:result['levels']=[[max(out[key(J)]['adaptive']['bounds'][i] for J in Js if len(J)<=k) for i in (0,1)] for k in range(1,len(s['models'])+1)]
    return result


def continuous_spec(spec):
    from .regret_continuous import family,interpolate,cover
    s=family(**spec);d=spec['dimension'];m=spec['grid'];B,radii=cover(s,d,m);points=product([Q(i,m) for i in range(m+1)],repeat=d);return s|{'models':[interpolate(s['models'],p) for p in points]},B,radii


def continuous_summary(job):
    s,B,radii=continuous_spec(job['model']);inner=job['grid_job'];need(inner['kind']=='minimax_cvar' and inner['reference']=='expected_oracle' and not inner['profile'] and not inner['compare_open_loop'],'continuous CVaR grid contract');need(canonical(prepare(**inner['model']))==canonical(s),'CVaR grid mismatch');r=verify(inner);a=r['alpha'];radius=B/a+(B if inner['target']=='regret' else Z);cap=sum((s['discount']**t for t in range(s['horizon'])),Z);D,U=r['bounds'];U=min(cap,U+radius);need(D<=U,'continuous CVaR bounds');return dict(bounds=[D,U],grid_bounds=r['bounds'],radius=radius,uniform_loss_error=B,radii=radii,certificates=r['certificates']+1,exact=r['exact']+int(D==U))


def discounted_summary(job):
    inner=job['finite_job'];need(inner['kind']=='minimax_cvar' and inner['reference']=='expected_oracle' and not inner['profile'] and not inner['compare_open_loop'],'discounted CVaR prefix');s=prepare(**inner['model']);need(s['discount']<1 and not any(s['action_costs']),'discounted extension requires free actions');r=verify(inner);b=s['discount'];tail=b**s['horizon']/(1-b);D,U=r['bounds'];bounds=[max(Z,D-tail),min(1/(1-b),U+tail)];return dict(bounds=bounds,normalized_bounds=[(1-b)*x for x in bounds],finite_bounds=r['bounds'],tail=tail,certificates=r['certificates']+1,exact=r['exact']+int(bounds[0]==bounds[1]))


def nonstationary_summary(job):
    from .nonstationary_contract import path_contract,lift
    s,paths,_=path_contract(**job['path_model']);need(canonical(paths)==canonical(job['paths']),'CVaR path coverage');inner=job['finite_job'];need(inner['kind']=='minimax_cvar','nonstationary CVaR contract');expected=prepare([lift(s['models'],p) for p in paths],s['horizon'],**job['decision']);need(canonical(expected)==canonical(prepare(**inner['model'])),'CVaR clock reduction mismatch');return verify(inner)|{'paths':len(paths)}


def verify(job):
    f={'minimax_cvar':cvar_summary,'continuous_cvar':continuous_summary,'discounted_cvar':discounted_summary,'nonstationary_cvar':nonstationary_summary}[job['kind']];r=f(job);need(canonical(r)==canonical(job['summary']),'CVaR summary mismatch');return r
