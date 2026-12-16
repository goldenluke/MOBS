"""Exact support-stratified rational forest bounds for undiscounted optimization.
No third-party dependency in verification. All outer bounds cover continuous laws.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod
from collections import defaultdict
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .structural_multiworld_contract import dyn_spec, affine, induced, payoff, dot
from .asymptotic_contract import recurrent, markov_gain_bias
from .verify_infinite import linear_solve
from .nested_cvar_contract import rho
Z=Q(0); ONE=Q(1)
KINDS={'structural_global_average','parametric_global_average'}

def vertices(A,b):
    """All vertices of {p>=0: A p=b}, including degenerate vertices."""
    n=len(A[0]);need(n<=32,'vertex enumeration type limit 32');free,a,B=affine(A,b);d=len(free);need(comb(n,d)<=50000,'vertex basis enumeration limit');out=set()
    for ids in combinations(range(n),d):
        try:w=linear_solve([B[i] for i in ids],[-a[i] for i in ids]) if d else []
        except ValueError:continue
        p=tuple(a[i]+dot(B[i],w) for i in range(n))
        if min(p)>=0 and all(dot(row,p)==v for row,v in zip(A,b)):out.add(p)
        need(len(out)<=6,'at most six vertices in this global solver')
    need(out,'empty structural polytope');return sorted(out)

def setup(raw,kind):
    if kind=='structural_global_average':
        data=dyn_spec(raw);T,A,b,S,mu,J,R=data;vs=vertices(A,b);Ps=[induced(data,list(p)) for p in vs]
    else:
        Ps0=raw['transitions'];need(isinstance(Ps0,list) and 1<=len(Ps0)<=6,'one to six kernel vertices');R0=raw['rewards'];n=len(R0);need(1<=n<=16 and isinstance(R0[0],list) and 2<=len(R0[0])<=6,'parametric rewards shape');R=[list(map(rat,row)) for row in R0];need(all(len(row)==len(R[0]) and all(0<=x<=1 for x in row) for row in R),'reward bounds');mu=simplex(raw['initial'],n);Ps=[]
        for P in Ps0:need(len(P)==n,'kernel dimensions');Ps.append([simplex(row,n) for row in P])
        vs=[tuple(Q(i==j) for j in range(len(Ps))) for i in range(len(Ps))]
    return vs,Ps,mu,R

def restrict(Ps,mu,R):
    ids={i for i,x in enumerate(mu) if x};todo=list(ids)
    while todo:
        i=todo.pop()
        for j in range(len(mu)):
            if j not in ids and any(P[i][j] for P in Ps):ids.add(j);todo.append(j)
    ids=sorted(ids);need(len(ids)<=12,'reachable state limit 12')
    return [[[P[i][j] for j in ids] for i in ids] for P in Ps],[mu[i] for i in ids],[R[i] for i in ids]

def pairs_for(n,objective):
    return list(combinations(range(n),2)) if objective=='spread' else [(0,1)] if objective=='difference' else [(0,j) for j in range(1,n)]

def delta_payoff(v,objective,u):
    if objective=='difference':return v[0]
    if objective=='spread':return max(map(abs,v))
    z=max(Z,max(v))
    if objective=='tail':return Q(z>u)
    if objective=='excess':return max(Z,z-u)
    return z

def forest_polynomial(Ps,mu,R,criterion,objective,u):
    """Maximum directed in-forests, expanded in barycentric weights.
    Each coefficient contains a positive denominator and numerator statistics.
    """
    Ps,mu,R=restrict(Ps,mu,R);n=len(mu);k=len(Ps);nw=len(R[0]);P0=[[sum(P[i][j] for P in Ps)/k for j in range(n)] for i in range(n)];Cs=recurrent(P0);deg=n-len(Cs);edges=[[j for j in range(n) if j!=i and P0[i][j]] for i in range(n)];lin={(i,j):[(h,P[i][j]) for h,P in enumerate(Ps) if P[i][j]] for i in range(n) for j in edges[i]};stage=[payoff(r,objective,u) for r in R];pairs=pairs_for(nw,objective);d=1 if criterion=='average_stage' else len(Cs)*(len(pairs)+1);terms={};count=work=attempts=0
    for roots in product(*Cs):
        rootset=set(roots);nodes=[i for i in range(n) if i not in rootset];attempts+=prod(len(edges[i]) for i in nodes);need(attempts<=250000,'forest enumeration cap');
        for dest in product(*(edges[i] for i in nodes)):
            m=dict(zip(nodes,dest));root={i:i for i in roots};ok=True
            for i in nodes:
                j=i;path=[];seen=set()
                while j not in root:
                    if j in seen:ok=False;break
                    path.append(j);seen.add(j);j=m[j]
                if not ok:break
                for q in path:root[q]=root[j]
            if not ok:continue
            count+=1
            if criterion=='average_stage':stats=[sum(mu[i]*stage[root[i]] for i in range(n))]
            else:
                stats=[]
                for C,r in zip(Cs,roots):stats.extend([sum(mu[i] for i in range(n) if root[i]==r)]+[R[root[C[0]]][i]-R[root[C[0]]][j] for i,j in pairs])
            poly={(0,)*k:ONE}
            for i,j in zip(nodes,dest):
                nxt=defaultdict(Q)
                for ex,c in poly.items():
                    for h,v in lin[i,j]:
                        z=list(ex);z[h]+=1;nxt[tuple(z)]+=c*v;work+=1
                poly=nxt;need(work<=3000000,'forest polynomial expansion cap')
            for e,c in poly.items():
                if e not in terms:terms[e]=[Z]*(d+1)
                row=terms[e];row[0]+=c
                for j,v in enumerate(stats,1):row[j]+=c*v
            need(len(terms)<=256,'forest monomial cap')
    need(terms and all(sum(e)==deg and row[0]>0 for e,row in terms.items()),'forest polynomial');return dict(terms=sorted(terms.items()),degree=deg,forests=count,classes=len(Cs),worlds=nw,components=len(pairs),states=n)

def ratio_eval(terms,w):
    v=[Z]*len(terms[0][1]);
    for e,c in terms:
        a=prod(x**j for x,j in zip(w,e));v=[x+a*y for x,y in zip(v,c)]
    need(v[0]>0,'positive chart denominator');return [x/v[0] for x in v[1:]]

def risk_stats(s,criterion,objective,u,nw,alpha=ONE):
    if criterion=='average_stage':return s[0]
    p=[s[i] for i in range(0,len(s),nw+1)];v=[delta_payoff(s[i+1:i+1+nw],objective,u) for i in range(0,len(s),nw+1)]
    return rho(p,v,alpha) if criterion=='limit_cvar' else dot(p,v)

def box_mean(vals,lo,hi,maximum):
    """Extremal ratio of nonnegative independent box weights (one fixed positive)."""
    p=sum(lo);v=dot(vals,lo);need(p>0,'positive pivot weight');out=v/p
    for i in sorted(range(len(vals)),key=lambda j:vals[j],reverse=maximum):
        d=hi[i]-lo[i];p+=d;v+=d*vals[i];z=v/p;out=max(out,z) if maximum else min(out,z)
    return out

def probability_box(vals,lo,hi,maximum,alpha=ONE):
    p=ONE-sum(lo);weights=list(lo);need(p>=0 and sum(hi)>=1,'probability box')
    for i in sorted(range(len(vals)),key=lambda j:vals[j],reverse=maximum):
        d=min(p,hi[i]-lo[i]);weights[i]+=d;p-=d
    need(p==0,'probability box mass');return rho(weights,vals,alpha)

def risk_box(bounds,criterion,objective,u,nw,alpha=ONE):
    if criterion=='average_stage':return bounds[0]
    if criterion!='limit_cvar':alpha=ONE
    pl=[];ph=[];vl=[];vh=[]
    for i in range(0,len(bounds),nw+1):
        a,b=bounds[i];pl.append(a);ph.append(b);l,h=zip(*bounds[i+1:i+1+nw]);lo=max(Z,max(l));hi=max(Z,max(h))
        if objective=='difference':lo,hi=l[0],h[0]
        elif objective=='spread':lo=max(max(Z,a,-b) for a,b in zip(l,h));hi=max(max(abs(a),abs(b)) for a,b in zip(l,h))
        elif objective=='tail':lo,hi=Q(lo>u),Q(hi>u)
        elif objective=='excess':lo,hi=max(Z,lo-u),max(Z,hi-u)
        vl.append(lo);vh.append(hi)
    return probability_box(vl,pl,ph,False,alpha),probability_box(vh,pl,ph,True,alpha)

def fm(rows,n,cap=12000):
    """Rational Fourier-Motzkin with back substitution. None=infeasible;
    False=resource cap (must retain cell); list=feasible witness."""
    if len(rows)>cap:return False
    rr={}
    for a,b in rows:
        a=tuple(map(Q,a));b=Q(b);z=next((abs(x) for x in a if x),None)
        if z is None:
            if b<0:return None
            continue
        a=tuple(x/z for x in a);b/=z;rr[a]=min(rr.get(a,b),b)
    rows=list(rr.items())
    if n==0:return []
    pos=[(a,b) for a,b in rows if a[-1]>0];neg=[(a,b) for a,b in rows if a[-1]<0];new=[(a[:-1],b) for a,b in rows if not a[-1]]
    if len(pos)*len(neg)+len(new)>cap:return False
    for a,b in pos:
        for c,d in neg:new.append((tuple(x/a[-1]-y/c[-1] for x,y in zip(a[:-1],c[:-1])),b/a[-1]-d/c[-1]))
    x=fm(new,n-1,cap)
    if x is None or x is False:return x
    lo=max(((b-dot(a[:-1],x))/a[-1] for a,b in neg),default=None);hi=min(((b-dot(a[:-1],x))/a[-1] for a,b in pos),default=None);need(lo is None or hi is None or lo<=hi,'FM back substitution');z=max(Z,lo) if lo is not None else Z;z=min(z,hi) if hi is not None else z;return x+[z]

def log_feasible(es,pivot,box):
    rows=[];p=es[pivot]
    for e,(l,h) in zip(es,box):
        a=tuple(x-y for x,y in zip(e[:-1],p[:-1]));rows.append((tuple(-x for x in a),-l))
        if h is not None:rows.append((a,h))
    return fm(rows,len(p)-1)

def log_cover(poly,criterion,objective,u,resolution,cutoff,budget,alpha=ONE):
    terms=poly['terms'];es=[e for e,c in terms];ds=[c[0] for e,c in terms];vs=[[c[j]/c[0] for e,c in terms] for j in range(1,len(terms[0][1]))];q=ONE+Q(1,resolution);powers=[q**(-i) for i in range(cutoff+1)];leaves=[];excluded=unknown=0;witness=[];k=len(es[0]);nw=poly['components']
    def evaluate(pivot,box):
        nonlocal excluded,unknown
        x=log_feasible(es,pivot,box)
        if x is None:excluded+=1;return None
        if x is False:unknown+=1
        else:
            x=x+[Z];m=min(x);ex=[int(z-m+Q(1,2)) for z in x]
            if max(ex)<=512:
                w=[q**(-j) for j in ex];s=sum(w);w=[z/s for z in w];witness.append(w)
        l=[d*(Z if h is None else powers[h]) for d,(a,h) in zip(ds,box)];h=[d*powers[a] for d,(a,b) in zip(ds,box)];bds=[(box_mean(v,l,h,False),box_mean(v,l,h,True)) for v in vs];a,b=risk_box(bds,criterion,objective,u,nw,alpha);return (a,b,pivot,box)
    for i in range(len(es)):
        b=[(0,None)]*len(es);b[i]=(0,0);v=evaluate(i,b)
        if v is not None:leaves.append(v)
    # Deterministic subdivision. Keeping every unsplit cell is essential for coverage.
    for _ in range(budget):
        best=None
        for i,(a,b,p,box) in enumerate(leaves):
            if a==b:continue
            for j,(l,h) in enumerate(box):
                if (h is None and l<cutoff) or (h is not None and h-l>1):
                    size=ds[j]*(powers[l]-(Z if h is None else powers[h]));score=(b-a,size)
                    if best is None or score>best[0]:best=(score,i,j)
        if best is None:break
        _,i,j=best;a,b,p,box=leaves.pop(i);l,h=box[j];mid=cutoff if h is None else (l+h)//2
        for interval in ((l,mid),(mid,h)):
            bb=box[:];bb[j]=interval;v=evaluate(p,bb)
            if v is not None:leaves.append(v)
    need(leaves,'log cover empty');return min(x[0] for x in leaves),max(x[1] for x in leaves),witness,dict(cells=len(leaves),excluded_cells=excluded,unknown_feasibility=unknown)

def casteljau(c):
    l=[c[0]];r=[c[-1]]
    while len(c)>1:c=[[(a+b)/2 for a,b in zip(x,y)] for x,y in zip(c,c[1:])];l.append(c[0]);r.append(c[-1])
    return l,list(reversed(r))

def bernstein(poly,criterion,objective,u,depth,alpha=ONE):
    terms=poly['terms'];a=min(e[0] for e,c in terms);b=min(e[1] for e,c in terms);d=poly['degree']-a-b;C=[[Z]*len(terms[0][1]) for _ in range(d+1)]
    for e,c in terms:i=e[1]-b;C[i]=[v/comb(d,i) for v in c]
    need(C[0][0]>0 and C[-1][0]>0,'endpoint cancellation');nw=poly['components'];witness=[[Q(1,2)]*2];limits=[]
    if criterion=='average_stage':
        vals=[c[1]/c[0] for c in C if c[0]]
        if vals==sorted(vals) or vals==sorted(vals,reverse=True):
            x,y=vals[0],vals[-1];return min(x,y),max(x,y),witness,[x,y],dict(cells=1,monotone=True,strict=x!=y)
    if criterion=='average_stage' or objective!='tail':limits=[risk_stats([x/c[0] for x in c[1:]],criterion,objective,u,nw,alpha) for c in [C[0],C[-1]]]
    cells=[(Z,ONE,C)]
    for _ in range(depth):
        nxt=[]
        for l,h,c in cells:
            m=(l+h)/2;L,R=casteljau(c);nxt.extend([(l,m,L),(m,h,R)]);witness.append([1-m,m])
        cells=nxt
    bb=[]
    for l,h,c in cells:
        vals=[[x[j]/x[0] for x in c if x[0]] for j in range(1,len(c[0]))];bb.append(risk_box([(min(x),max(x)) for x in vals],criterion,objective,u,nw,alpha));m=(l+h)/2;witness.append([1-m,m])
    return min(a for a,b in bb),max(b for a,b in bb),witness,limits,dict(cells=len(cells),monotone=False,strict=False)

def simplex_cover(poly,criterion,objective,u,depth,alpha=ONE):
    terms=poly['terms'];k=len(terms[0][0]);nw=poly['components'];common=[min(e[i] for e,c in terms) for i in range(k)];terms=[(tuple(a-b for a,b in zip(e,common)),c) for e,c in terms];basis=[[Q(i==j) for j in range(k)] for i in range(k)];witness=[]
    def box(T):
        vs=[[c[j]/c[0] for e,c in T if c[0]] for j in range(1,len(T[0][1]))];return risk_box([(min(v),max(v)) for v in vs],criterion,objective,u,nw,alpha)
    def split(T,i,j):
        # Replace vertex j with (i+j)/2: w_i=t_i+t_j/2, w_j=t_j/2.
        out={}
        for e,c in T:
            for h in range(e[i]+1):
                z=list(e);z[i]-=h;z[j]+=h;z=tuple(z);a=Q(comb(e[i],h),2**(h+e[j]));old=out.setdefault(z,[Z]*len(c))
                for m,v in enumerate(c):old[m]+=a*v
        return sorted(out.items())
    a,b=box(terms);cells=[(a,b,basis,terms)];need(len(terms)*k<=1536,'simplex polynomial limit')
    for _ in range(min(2**depth-1,128)):
        i=max(range(len(cells)),key=lambda i:cells[i][1]-cells[i][0]);a,b,V,T=cells[i]
        if a==b:break
        cells.pop(i);j,l=max(combinations(range(k),2),key=lambda e:sum((x-y)**2 for x,y in zip(V[e[0]],V[e[1]])));m=[(x+y)/2 for x,y in zip(V[j],V[l])]
        for u0,v0 in ((j,l),(l,j)):
            W=V[:];W[v0]=m;U=split(T,u0,v0);a,b=box(U);cells.append((a,b,W,U))
            witness.append([sum(v[i] for v in W)/k for i in range(k)])
    return min(c[0] for c in cells),max(c[1] for c in cells),witness,len(cells)

def average_summary(job):
    raw=job['model'];kind=job['kind'];criterion=job['criterion'];obj=job['objective'];u=rat(job['threshold']);alpha=rat(job['alpha']);need(0<alpha<=1,'CVaR tail mass');depth=job['depth'];res=job['resolution'];cut=job['cutoff'];budget=job['max_cells'];need(criterion in ('average_stage','limit','limit_cvar') and obj in ('max_regret','tail','excess','spread','difference') and -1<=u<=1,'objective contract');need(type(depth)is int and 0<=depth<=8 and type(res)is int and 1<=res<=64 and type(cut)is int and 2<=cut<=256 and type(budget)is int and 0<=budget<=512,'cover limits');V,Ps,mu,R=setup(raw,kind);nv=len(V);charts=[];bestlo=None;besthi=None;totalforest=0;totalterms=0
    for k in range(1,nv+1):
        for J in combinations(range(nv),k):
            poly=forest_polynomial([Ps[j] for j in J],mu,R,criterion,obj,u);terms=poly['terms'];totalforest+=poly['forests'];totalterms+=len(terms);need(totalforest<=350000 and totalterms<=4096,'total chart resource limit');nw=poly['components'];limits=[];stats={}
            if k==1:
                ws=[[ONE]];l=h=risk_stats(ratio_eval(terms,ws[0]),criterion,obj,u,nw,alpha);stats=dict(cells=1,monotone=True,strict=False)
            elif k==2:l,h,ws,limits,stats=bernstein(poly,criterion,obj,u,depth,alpha)
            else:
                l,h,ws,stats=log_cover(poly,criterion,obj,u,res,cut,budget,alpha);a,b,ww,ncells=simplex_cover(poly,criterion,obj,u,depth,alpha);l=max(l,a);h=min(h,b);ws.extend(ww);ws.append([Q(1,k)]*k);stats['simplex_cells']=ncells
            values=[];seen=set()
            for w in ws:
                t=tuple(w)
                if t in seen:continue
                seen.add(t);v=risk_stats(ratio_eval(terms,w),criterion,obj,u,nw,alpha);values.append(v);p=[sum(w[i]*V[j][z] for i,j in enumerate(J)) for z in range(len(V[0]))];weights=[Z]*nv
                for i,j in enumerate(J):weights[j]=w[i]
                rec=dict(value=v,law=p,weights=weights,support=list(J));
                if bestlo is None or v<bestlo['value']:bestlo=rec
                if besthi is None or v>besthi['value']:besthi=rec
            need(values and all(l<=v<=h for v in values+limits),'chart bounds')
            charts.append(dict(support=list(J),minimum=[l,min(values+limits)],maximum=[max(values+limits),h],sample_minimum=min(values),sample_maximum=max(values),endpoint_limits=limits,**{x:poly[x] for x in ('degree','forests','states','classes')},monomials=len(terms),**stats))
    mn=[min(c['minimum'][i] for c in charts) for i in (0,1)];mx=[max(c['maximum'][i] for c in charts) for i in (0,1)]
    def attained(bounds,w,sense):
        if bounds[0]!=bounds[1]:return 'undetermined'
        z=bounds[0]
        if w['value']==z:return 'attained'
        if all((c[sense][0]>z if sense=='minimum' else c[sense][1]<z) or (c.get('strict',False) and c[sense]==[z,z]) for c in charts):return 'not_attained'
        return 'undetermined'
    # Independently validate attained witnesses by ordinary rational Markov equations.
    for w in (bestlo,besthi):
        P=[[sum(w['weights'][i]*A[x][y] for i,A in enumerate(Ps)) for y in range(len(mu))] for x in range(len(mu))]
        if criterion=='average_stage':v=dot(mu,markov_gain_bias(P,[payoff(r,obj,u) for r in R])[0])
        else:
            from .controller_synthesis_contract import hit
            g=[markov_gain_bias(P,[r[j] for r in R])[0] for j in range(len(R[0]))];Cs=recurrent(P);p=[dot(mu,hit(P,C)) for C in Cs];z=[payoff([a[C[0]] for a in g],obj,u) for C in Cs];v=rho(p,z,alpha) if criterion=='limit_cvar' else dot(p,z)
        need(v==w['value'],'forest / direct gain witness mismatch')
    return dict(minimum=mn,maximum=mx,minimum_attainment=attained(mn,bestlo,'minimum'),maximum_attainment=attained(mx,besthi,'maximum'),best_feasible_minimum=bestlo,best_feasible_maximum=besthi,vertices=V,charts=charts,criterion=criterion,alpha=alpha,forests=totalforest,certificates=len(charts)+2,exact=sum(c['minimum'][0]==c['minimum'][1] and c['maximum'][0]==c['maximum'][1] for c in charts)+int(mn[0]==mn[1])+int(mx[0]==mx[1]))

def verify(job):
    need(job['kind'] in KINDS,'global average kind');r=average_summary(job);need(canonical(r)==canonical(job['summary']),'global average summary mismatch');return r
