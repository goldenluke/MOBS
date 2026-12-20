"""Unbounded observable-history comparators; exact rational certification.

Expected discounted objective is normalized by 1-beta. Average objective is
limsup of expected Cesaro loss. No assertion that arbitrary history policies
have almost-sure limiting gains. Fixed causal transducers are reexecuted.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from functools import lru_cache
from collections import defaultdict
from math import isqrt, comb
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import prepare, simplex
from .infinite_endogenous_contract import regimes, rule_data, controller_data
from .controller_synthesis_contract import physical_rows, row_maps, dot, hit
from .asymptotic_contract import markov_gain_bias, recurrent
from .verify_infinite import linear_solve

Z=Q(0); ONE=Q(1)
KINDS={'unlimited_oracle','unlimited_comparator_game','unlimited_comparator_profile',
       'unlimited_comparator_quantile','unlimited_passive_pair','unlimited_passive_oracle','unlimited_binary_memory','unlimited_oscillation'}

def collapse(models,rule=None):
    """Known rule, unknown physical and adversary memory. Expected loss only."""
    if rule is None:
        need(isinstance(models,list) and len(models)==1,'one model without rule')
        return prepare(models,0)['models'][0]
    ms=regimes(models);m=ms[0];n=m['n_states'];A=len(m['actions']);O=len(m['observations']);w,choose,update=rule_data(ms,rule);K=len(w);N=n*K
    need(N<=12 and N*N*A*O+N<=2048,'collapsed POMDP dimension')
    info=rule['state_information'];post=rule['timing']=='post';rows=[];cost=[[] for _ in range(A)]
    for a,x,k in product(range(A),range(n),range(K)):
        row=[Z]*(O*N);c=Z
        for i,pi in enumerate(choose[k,x if info else 0,a if post else 0]):
            if not pi:continue
            c+=pi*ms[i]['losses'][a][x]
            for o,y in product(range(O),range(n)):
                p=pi*ms[i]['rows'][a*n+x][o*n+y]
                if p:
                    for l,pl in enumerate(update[k,x if info else 0,a,i,o,y if info else 0]):
                        row[o*N+y*K+l]+=p*pl
        rows.append(row);cost[a].append(c)
    out=dict(n_states=N,actions=m['actions'],observations=m['observations'],initial=[p*q for p in m['initial'] for q in w],rows=rows,losses=cost)
    return prepare([out],0)['models'][0]

def const_controller(m,a):
    A=len(m['actions']);O=len(m['observations'])
    return dict(initial=0,nodes=[dict(action=[int(a==j) for j in range(A)],update=[[[1] for _ in range(O)] for _ in range(A)])])

def controller_chain(m,c):
    """Mean one-step losses. Gain along sample paths unchanged a.s. by averaging
    bounded losses conditional on pre-action state (martingale SLLN)."""
    j0,U,V=controller_data([m],c);n=m['n_states'];A=len(m['actions']);O=len(m['observations']);K=len(U);N=n*K
    need(N<=48,'learner/tail augmented state cap')
    P=[];r=[]
    for j,x in product(range(K),range(n)):
        row=[Z]*N;c=Z
        for a,pa in enumerate(U[j]):
            if not pa:continue
            c+=pa*m['losses'][a][x]
            for o,y in product(range(O),range(n)):
                p=pa*m['rows'][a*n+x][o*n+y]
                if p:
                    for k,pk in enumerate(V[j][a][o]):row[k*n+y]+=p*pk
        need(sum(row)==1,'induced row');P.append(row);r.append(c)
    mu=[Z]*N;mu[j0*n:(j0+1)*n]=m['initial'];return P,r,mu,j0

def discounted_vector(P,r,b):
    return linear_solve([[Q(i==j)-b*p for j,p in enumerate(row)] for i,row in enumerate(P)],[(1-b)*x for x in r])

def genie_vector(m,criterion,b):
    """Fully observed optimal values, or a certified coarse fallback."""
    n=m['n_states'];rows=physical_rows(m);A=len(m['actions']);floor=min(c for row in rows for _,c in row)
    if A**n>4096:
        return [floor]*n,False
    vals=[]
    for P,r in row_maps(rows):
        vals.append(discounted_vector(P,r,b) if criterion=='discounted' else markov_gain_bias(P,r)[0])
    return [min(v[x] for v in vals) for x in range(n)],True

def passive_groups(m):
    """Action-independent IID observations conditional on static hidden type."""
    n=m['n_states'];A=len(m['actions']);O=len(m['observations']);groups=defaultdict(list)
    for x in range(n):
        p=tuple(m['rows'][x][o*n+x] for o in range(O))
        for a in range(A):
            row=m['rows'][a*n+x]
            if any(row[o*n+y]!=(p[o] if y==x else Z) for o,y in product(range(O),range(n))):return None
        if m['initial'][x]:groups[p].append(x)
    return sorted(groups.items())

def passive_data(m):
    groups=passive_groups(m);need(groups is not None,'requires passive static type with action-independent observations')
    A=len(m['actions']);value=Z;law=defaultdict(Q);out=[]
    for p,J in groups:
        w=sum(m['initial'][x] for x in J)
        costs=[sum(m['initial'][x]*m['losses'][a][x] for x in J) for a in range(A)]
        a=min(range(A),key=lambda a:costs[a]);value+=costs[a]
        for x in J:law[m['losses'][a][x]]+=m['initial'][x]
        out.append(dict(observation_law=p,states=J,mass=w,action=a,conditional_loss=costs[a]/w))
    return value,out,sorted(law.items())

def passive_action(m,counts):
    """Full-history consistent group-MAP selector, not finite-memory truncation."""
    _,groups,_=passive_data(m);O=len(m['observations']);need(isinstance(counts,list) and len(counts)==O and all(type(c)is int and c>=0 for c in counts) and sum(counts)<=10000,'count vector')
    def mass(g):
        p=g['observation_law'];v=g['mass']
        for q,k in zip(p,counts):v*=q**k
        return v
    best=max(groups,key=mass);need(mass(best)>0,'impossible observation counts');return best['action']

def oracle_data(raw):
    m=collapse(raw['models'],raw['rule']);criterion=raw['criterion'];b=rat(raw['discount']);H=raw['horizon'];n=m['n_states'];A=len(m['actions']);O=len(m['observations'])
    need(criterion in ('discounted','average') and 0<b<1,'criterion/discount');need(type(H)is int and 0<=H<=12,'prefix horizon')
    need(sum((A*O)**t for t in range(H+1))*n*n<=2_000_000,'history Bellman work cap')
    tails=raw['tails'];need(tails is None or isinstance(tails,list) and len(tails)<=16,'tail menu <=16')
    cs=[const_controller(m,a) for a in range(A)]+(tails or [])
    G,full=genie_vector(m,criterion,b);vectors=[];labels=[]
    for i,c in enumerate(cs):
        P,r,mu,j0=controller_chain(m,c);v=discounted_vector(P,r,b) if criterion=='discounted' else markov_gain_bias(P,r)[0]
        # Every tail may start at any of its memory nodes (known to the agent).
        for j in range(len(c['nodes'])):
            vectors.append(v[j*n:(j+1)*n]);labels.append([i,j])
    @lru_cache(None)
    def solve(t,v,lower):
        if not any(v):return Z,None
        if t==0:
            if lower:return dot(v,G),None
            k=min(range(len(vectors)),key=lambda k:dot(v,vectors[k]));return dot(v,vectors[k]),labels[k]
        best=None
        for a in range(A):
            val=(1-b)*dot(v,m['losses'][a]) if criterion=='discounted' else Z
            children=[]
            for o in range(O):
                vv=tuple(sum(v[x]*m['rows'][a*n+x][o*n+y] for x in range(n)) for y in range(n))
                c,tree=solve(t-1,vv,lower);val+=(b if criterion=='discounted' else ONE)*c;children.append(tree)
            if best is None or val<best[0]:best=(val,[a,children])
        return best
    mu=tuple(m['initial']);D,lt=solve(H,mu,True);U,ut=solve(H,mu,False)
    # For passive static types the full-history consistent classifier certifies
    # exact average optimality, even if no finite prefix-tail attains it.
    prefix_tail_bound=U;special=None
    if criterion=='average' and passive_groups(m) is not None:
        z,groups,law=passive_data(m);special=dict(value=z,groups=groups,gain_law=law,policy='group_MAP_counts');D=U=z
    need(0<=D<=U<=1,'oracle bounds')
    return m,dict(bounds=[D,U],criterion=criterion,normalized=criterion=='discounted',prefix=H,
                  genie_exact=full,genie_vector=G,tail_controllers=cs,tail_labels=labels,tail_vectors=vectors,
                  prefix_tail_policy=ut,prefix_tail_bound=prefix_tail_bound,passive_exact=special,certificates=1,exact=int(D==U))

def oracle_summary(job):return oracle_data(job['model'])[1]

def gain_law(P,r,mu):
    g,_=markov_gain_bias(P,r);d=defaultdict(Q)
    for C in recurrent(P):d[g[C[0]]]+=dot(mu,hit(P,C))
    need(sum(d.values())==1,'gain law');return sorted((x,w) for x,w in d.items() if w)

def game_data(raw):
    models=raw['models'];rules=raw['rules'];cs=raw['controllers'];criterion=raw['criterion'];objective=raw['objective'];u=rat(raw['threshold'])
    need(isinstance(cs,list) and 1<=len(cs)<=64,'learner menu <=64');need(objective in ('mean','tail') and (objective=='mean' or criterion=='average'),'tail only for average gain')
    # Without an adversarial catalogue, models are persistent unknown scenarios.
    if rules is None:
        need(isinstance(models,list) and 1<=len(models)<=64,'model catalogue');spec=[([m],None) for m in models]
        prepare(models,0)
    else:
        need(isinstance(rules,list) and 1<=len(rules)<=64,'rule catalogue');spec=[(models,r) for r in rules]
    need(len(cs)*len(spec)<=512,'comparison cap')
    L=[];U=[];C=[];values=[];laws=[];oracles=[];points=set()
    for ms,rule in spec:
        m,s=oracle_data(dict(models=ms,rule=rule,criterion=criterion,discount=raw['discount'],horizon=raw['horizon'],tails=raw['tails']))
        d,e=s['bounds'];C.append([d,e]);oracles.append(s);lo=[];hi=[];vals=[];rl=[]
        for c in cs:
            P,r,mu,_=controller_chain(m,c)
            if criterion=='discounted':v=dot(mu,discounted_vector(P,r,rat(raw['discount'])));law=None
            else:law=gain_law(P,r,mu);v=sum(x*w for x,w in law)
            # A learner controller is itself an admissible unrestricted comparator.
            vals.append(v);rl.append(law)
        e=min([e]+vals);need(d<=e,'oracle enclosure inconsistent');C[-1]=[d,e]
        for v,law in zip(vals,rl):
            if objective=='mean':lo.append(v-e);hi.append(v-d)
            else:
                lo.append(sum(w for x,w in law if x-e>u));hi.append(sum(w for x,w in law if x-d>u))
                points.update(x-z for x,_ in law for z in (d,e))
        L.append(lo);U.append(hi);values.append(vals);laws.append(rl)
    return L,U,C,values,laws,oracles,sorted(points)

def game_summary(job,data=None):
    L,U,C,values,laws,oracles,points=game_data(job['model']) if data is None else data
    w=simplex(job['weights'],len(L[0]));p=simplex(job['prior'],len(L));D=min(sum(p[i]*L[i][j] for i in range(len(L))) for j in range(len(w)));B=max(dot(w,row) for row in U)
    need(0<=D<=B<=1,'game bounds')
    return dict(bounds=[D,B],oracle_bounds=C,learner_values=values,weights=w,prior=p,lower_matrix=L,upper_matrix=U,
                objective=job['model']['objective'],certificates=1+len(C),exact=int(D==B)+sum(d==e for d,e in C))

def profile_summary(job):
    raw=job['model'];n=len(raw['models'] if raw['rules'] is None else raw['rules']);need(1<=n<=5,'profile size');subs=job['subproblems'];levels=[];count=exact=0
    expected=set()
    for k in range(1,n+1):
        ls=[];us=[]
        for J in combinations(range(n),k):
            key=','.join(map(str,J));expected.add(key);s=subs[key];field='models' if raw['rules'] is None else 'rules';need(s['kind']=='unlimited_comparator_game' and canonical(s['model'])==canonical(raw|{field:[raw[field][j] for j in J]}),'profile subproblem mismatch');r=verify(s);ls.append(r['bounds'][0]);us.append(r['bounds'][1]);count+=r['certificates'];exact+=r['exact']
        levels.append([max(ls),max(us)])
    need(set(subs)==expected,'profile coverage');return dict(levels=levels,bounds=levels[-1],certificates=count,exact=exact)

def quantile_summary(job):
    raw=job['model'];need(raw['criterion']=='average' and raw['objective']=='tail' and rat(raw['threshold'])==0,'quantile model');a=rat(job['alpha']);need(0<=a<1,'alpha');*_,pts=game_data(raw);need(1<=len(pts)<=256,'quantile support cap');checks=job['checks'];need(len(checks)==len(pts),'quantile coverage');lo=min(pts);hi=max(pts);count=exact=0
    # Exact lower matrix is the quantile for the upper oracle endpoints, exact
    # upper matrix for the lower endpoints (modulo LP primal/dual gap).
    for u,s in zip(pts,checks):
        need(s['kind']=='unlimited_comparator_game' and canonical(s['model'])==canonical(raw|{'threshold':u}),'quantile threshold mismatch');r=verify(s);d,e=r['bounds'];count+=r['certificates'];exact+=r['exact']
        if d>a:
            idx=pts.index(u);need(idx+1<len(pts),'max support must be feasible');lo=max(lo,pts[idx+1])
        if e<=a:hi=min(hi,u)
    need(lo<=hi,'quantile bounds');return dict(bounds=[lo,hi],alpha=a,points=pts,certificates=count+1,exact=exact+int(lo==hi))

def passive_summary(models,rule=None):
    m=collapse(models,rule);v,groups,law=passive_data(m);return dict(bounds=[v,v],groups=groups,gain_law=law,policy='group_MAP_counts',certificates=1,exact=1)

def sqrt_bounds(x,bits):
    need(x>=0 and type(bits)is int and 8<=bits<=256,'sqrt precision');a=isqrt(x.numerator);b=isqrt(x.denominator)
    if a*a==x.numerator and b*b==x.denominator:return Q(a,b),Q(a,b)
    scale=1<<bits;k=isqrt((x.numerator*scale*scale)//x.denominator);l=Q(k,scale);u=l if l*l==x else Q(k+1,scale);return l,u

def binary_summary(p='3/4',memory_radius=2,denominator=2,discount='9/10',bits=64,horizon=20):
    p=rat(p);b=rat(discount);need(Q(1,2)<p<1 and 0<b<1,'noisy informative binary family');need(type(memory_radius)is int and 0<=memory_radius<=128,'memory radius');need(type(denominator)is int and 1<=denominator<=64,'grid denominator');need(type(horizon)is int and 0<=horizon<=1024,'analytic prefix cap')
    q=1-p;d=2*p-1;k=memory_radius;m=2*k+1;r=p/q
    v=[r**j for j in range(m)];finite=(sum(v[:k])+v[k]/2)/sum(v)
    eps=q/denominator**2;grid=eps**(2*(m-1))/(2*m)
    # Majority error decreases only after an odd sample count; exact generating function.
    s,t=sqrt_bounds(1-4*p*q*b*b,bits);need(s>0,'sqrt lower bound; increase precision')
    D=max(Z,Q(1,2)-(p-Q(1,2))*b/s);U=Q(1,2)-(p-Q(1,2))*b/t
    # e_t <= 1/2 * (1-d^2/2)^t, Bhattacharyya bound.
    rho=1-d*d/2;e=Q(1,2);prefix=Z
    for j in range(horizon):
        prefix+=(1-b)*b**j*e
        if j%2==0:e-=(p-Q(1,2))*comb(j,j//2)*(p*q)**(j//2)
    D=max(D,prefix);U=min(U,prefix+(1-b)*(b*rho)**horizon/(2*(1-b*rho)))
    need(0<=D<=U<=Q(1,2) and 0<grid<=finite,'binary bounds')
    return dict(bounds=[Z,Z],discounted_bounds=[D,U],discounted_prefix=prefix,finite_memory_states=m,finite_memory_witness=finite,
                grid_lower=grid,grid_denominator=denominator,any_finite_memory_attains_zero=False,unlimited_memory_attains_zero=True,
                expected_total_errors_upper=1/(2*(1-rho)),error_at_time_upper=rho**horizon/2,
                certificates=3,exact=2+int(D==U))

def oscillation_summary(blocks=8):
    need(type(blocks)is int and 2<=blocks<=128,'block count');T=0;loss=0;records=[]
    for j in range(1,blocks+1):
        n=max(1,j*T);T+=n;loss+=n*(j%2);records.append(dict(horizon=T,average=Q(loss,T),action=j%2))
    return dict(bounds=[Z,ONE],liminf=Z,limsup=ONE,endpoint_records=records,certificates=1,exact=1)

def verify(job):
    kind=job['kind'];need(kind in KINDS,'kind')
    if kind=='unlimited_oracle':s=oracle_summary(job)
    elif kind=='unlimited_comparator_game':s=game_summary(job)
    elif kind=='unlimited_comparator_profile':s=profile_summary(job)
    elif kind=='unlimited_comparator_quantile':s=quantile_summary(job)
    elif kind=='unlimited_passive_pair':s=passive_pair_summary(**job['model'])
    elif kind=='unlimited_passive_oracle':s=passive_summary(**job['model'])
    elif kind=='unlimited_binary_memory':s=binary_summary(**job['model'])
    else:s=oscillation_summary(**job['model'])
    need(canonical(s)==canonical(job['summary']),'unlimited comparator summary mismatch');return s

# For a passive static type, the unlimited-history comparator's eventual action
# is fixed almost surely by the type's observation equivalence class. This
# collapses its genuinely random asymptotic comparison to an initial transport.
def passive_pair_summary(models,controller,rule=None,initial='shared',objective='tail',threshold=0,alpha='1/20',max_thresholds=16):
    from .counterfactual_contract import transport, payoff, fixed_joint
    from .cvar_contract import common_risk, cvar_law
    m=collapse(models,rule);v,groups,oraclelaw=passive_data(m);n=m['n_states'];P,r,mu,j0=controller_chain(m,controller)
    I=[x for x,p in enumerate(m['initial']) if p];p=[m['initial'][x] for x in I];actions={x:g['action'] for g in groups for x in g['states']}
    left=[];right=[]
    for x in I:
        init=[Q(int(i==j0*n+x)) for i in range(len(P))];left.append(gain_law(P,r,init));right.append(m['losses'][actions[x]][x])
    need(initial in ('shared','independent','free','terminal'),'passive initial coupling')
    if initial=='terminal':
        total=defaultdict(Q)
        for a,law in zip(p,left):
            for z,b in law:total[z]+=a*b
        l=sorted(total.items());q=[w for z,w in oraclelaw];right=[z for z,w in oraclelaw];p=[w for z,w in l];left=[[(z,ONE)] for z,w in l]
    else:q=p
    pts=sorted({z-y for law in left for z,_ in law for y in right});need(1<=len(pts)<=256,'passive gain support cap')
    fixed=None
    if initial=='shared':fixed=[[a if i==j else Z for j in range(len(q))] for i,a in enumerate(p)]
    elif initial=='independent':fixed=fixed_joint(p,q,'independent')
    def attained(f):
        d=defaultdict(Q)
        for i,law in enumerate(left):
            for j,y in enumerate(right):
                for z,w in law:d[z-y]+=f[i][j]*w
        return sorted((z,w) for z,w in d.items() if w)
    def extremum(u,obj,sense):
        c=[[sum(w*payoff(z-y,u,obj) for z,w in law) for y in right] for law in left]
        result=transport(p,q,c,sense) if fixed is None else dict(value=sum(fixed[i][j]*c[i][j] for i in range(len(p)) for j in range(len(q))),plan=fixed)
        return result['value'],attained(result['plan'])
    u=rat(threshold);a=rat(alpha);need(objective in ('mean','tail','excess','quantile','cvar'),'passive pair objective');need(type(max_thresholds)is int and 1<=max_thresholds<=64,'threshold cap')
    if objective in ('mean','tail','excess'):
        l,ll=extremum(u,objective,'min');h,hl=extremum(u,objective,'max');return dict(bounds=[l,h],minimum=[l,l],maximum=[h,h],minimum_law=ll,maximum_law=hl,oracle_gain_law=oraclelaw,certificates=2,exact=2)
    if objective=='quantile':
        need(0<=a<1,'quantile alpha');l=next(z for z in pts if extremum(z,'tail','min')[0]<=a);h=next(z for z in pts if extremum(z,'tail','max')[0]<=a)
        return dict(bounds=[l,h],minimum=[l,l],maximum=[h,h],oracle_gain_law=oraclelaw,certificates=2,exact=2)
    need(0<a<=1,'CVaR tail mass')
    if fixed is not None:
        z=cvar_law(attained(fixed),a)['value'];return dict(bounds=[z,z],minimum=[z,z],maximum=[z,z],oracle_gain_law=oraclelaw,certificates=2,exact=2)
    l=min(z+extremum(z,'excess','min')[0]/a for z in pts);seen=set();laws=[];U=None;u=pts[0]
    for _ in range(max_thresholds):
        if u in seen:break
        seen.add(u);e,law=extremum(u,'excess','max');laws.append(law);h=u+e/a;U=h if U is None else min(U,h);L,u,_=common_risk(laws,a)
        if L==U:break
    need(l<=L<=U,'passive CVaR bracket');return dict(bounds=[l,U],minimum=[l,l],maximum=[L,U],oracle_gain_law=oraclelaw,thresholds_examined=len(seen),certificates=2,exact=1+int(L==U))
