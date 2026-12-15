"""Exact cardinal laws: joint balanced witnesses, additive mixing, policy dimension.
No numerical solver imports. All structural plans are reconstructed from the model.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb,prod
from collections import defaultdict
from .protocol import need,canonical
from .dynamic_contract import contract,structure
from .profile_contract import normalize,subsets,key
from .expected_contract import finite_model

MAX_PLANS=128

def ratio(k,h,d):
    """Probability factor with d = edge cardinality; includes saturated case."""
    return Q(comb(k-1,d-1),comb(h-1,d-1)) if d<=k<=h else Q(0)

def separated_ratio(k,ell,q,r=1):
    """Balanced allocation of k scenario slots among q plans (r=1 in Core)."""
    if q*(r+1)>k:return Q(0)
    a,b=divmod(k,q)
    den=(q-b)*Q(1,comb(a-1,r))+b*Q(1,comb(a,r))
    return 1/(comb(ell-1,r)*den)

def static_tree(t):
    return all(all(all(v==0 for j,v in enumerate(row) if j!=i) for i,row in enumerate(o['M'])) and static_tree(o['next']) for a in t['actions'].values() for o in a['outcomes'])

def remove_stops(t):
    # When hidden state is unchanged and cost penalty is zero, any continuation
    # can ignore all subsequent observations and duplicate the earlier estimate.
    return {'stop':t['stop'] and not t['actions'],'actions':{a:{'cost':v['cost'],'outcomes':[{'M':o['M'],'next':remove_stops(o['next'])} for o in v['outcomes']]} for a,v in t['actions'].items()}}

def plan_count(t):
    return int(t['stop'])+sum(prod(plan_count(o['next']) for o in a['outcomes']) for a in t['actions'].values())

def plans(t):
    if t['stop']:yield None
    for a,v in t['actions'].items():
        for ch in product(*(list(plans(o['next'])) for o in v['outcomes'])):yield (a,ch)

def move(I,M):
    return [[sum(v*M[i][j] for i,v in enumerate(row)) for j in range(len(M))] for row in I]

def plan_data(t,p,I):
    """Terminal joint distributions indexed by scenario and current hidden state; expected cost."""
    if p is None:return [I],[Q(0)]*len(I)
    a,ch=p;v=t['actions'][a];leaves=[];cost=[v['cost']*sum(row) for row in I]
    for o,p2 in zip(v['outcomes'],ch):
        ls,cs=plan_data(o['next'],p2,move(I,o['M']));leaves.extend(ls);cost=[x+y for x,y in zip(cost,cs)]
    return leaves,cost

def balanced_edges(data,g,s,lam,gamma):
    """Pair extreme target atoms of equal mass. Check independently by weighted medians."""
    leaves,cost=data;E=defaultdict(Q);B=Q(0)
    for i,(w,c) in enumerate(zip(lam,cost)):
        E[1<<i]+=w*gamma*c;B+=w*gamma*c
    for I in leaves:
        atoms=sorted([ [g[x],i,lam[i]*v/s[x]] for i,row in enumerate(I) for x,v in enumerate(row) if lam[i]*v>0 ])
        direct=min((sum(w*abs(z-t) for z,i,w in atoms) for t in set(g)),default=Q(0));B+=direct
        lo,hi=0,len(atoms)-1;pair_sum=Q(0)
        while lo<hi and atoms[lo][0]<atoms[hi][0]:
            x,i,w=atoms[lo];y,j,v=atoms[hi];u=min(w,v);c=u*(y-x)
            E[(1<<i)|(1<<j)]+=c;pair_sum+=c
            atoms[lo][2]-=u;atoms[hi][2]-=u
            if atoms[lo][2]==0:lo+=1
            if atoms[hi][2]==0:hi-=1
        need(pair_sum==direct,'balanced pairing value mismatch')
    E={T:w for T,w in E.items() if w>0};need(sum(E.values())==B,'balanced weights mismatch');return E,B

def couple(edges,D):
    """Product coupling of normalized edge measures, pushed forward by union."""
    if not D:return {}
    W={0:D}
    for E,B in edges:
        need(B>=D>0,'positive coupling mass')
        V=defaultdict(Q)
        for S,w in W.items():
            for T,v in E.items():V[S|T]+=w*v/B
        W=dict(V)
    need(sum(W.values())==D and all(S and w>0 for S,w in W.items()),'coupling mass mismatch')
    return W

def mask(J):return sum(1<<i for i in J)
def members(T,n):return [i for i in range(n) if T>>i&1]

def witness(data,g,s,lam,gamma,D):
    n=len(lam);h=sum(x>0 for x in lam);need(h>0 and sum(lam)==1 and min(lam)>=0,'witness prior')
    es=[balanced_edges(p,g,s,lam,gamma) for p in data];need(min(B for E,B in es)==D,'plan menu differs from Bellman')
    W=couple(es,D);dist=defaultdict(Q)
    for T,w in W.items():
        size=T.bit_count();need(size<=min(h,2*len(data)) and all(lam[i]>0 for i in members(T,n)),'union support');dist[size]+=w
    # Verify every dominance inequality, independently of the product construction.
    point=[]
    for J in subsets(n):
        S=mask(J);mass=sum(lam[i] for i in J);weight=sum(w for T,w in W.items() if T&S==T)
        need(all(weight<=sum(w for T,w in E.items() if T&S==T) for E,B in es),'coupling dominance')
        # Independently evaluate restricted Bayes via a weighted median for each plan.
        restricted=[lam[i] if i in J else Q(0) for i in range(n)]
        # Direct check without reconstructing balanced pairings.
        direct=min(sum(restricted[i]*gamma*c for i,c in enumerate(cost))+sum(min(sum(restricted[i]*v*abs(t-g[x])/s[x] for i,row in enumerate(L) for x,v in enumerate(row)) for t in set(g)) for L in leaves) for leaves,cost in data)
        need(weight<=direct,'restricted Bayes dominance')
        point.append((len(J),weight/mass if mass else Q(0),direct/mass if mass else Q(0)))
    simple=[];adaptive=[];explicit=[];restricted=[]
    for k in range(1,n+1):
        z=min(k,h);simple.append(D*ratio(z,h,min(2*len(data),h)));adaptive.append(sum(w*ratio(z,h,d) for d,w in dist.items()));explicit.append(max(v for j,v,b in point if j<=k));restricted.append(max(b for j,v,b in point if j<=k))
        need(simple[-1]<=adaptive[-1]<=explicit[-1]<=restricted[-1],'cardinal averaging contradiction')
    return dict(prior=lam,support=h,bayes=D,plan_bayes=[B for E,B in es],union_weights={key(members(T,n)):w for T,w in sorted(W.items())},size_weights={str(d):w for d,w in sorted(dist.items())},universal=simple,adaptive=adaptive,explicit=explicit,restricted_bayes=restricted)

def basis(vectors):
    """Exact echelon basis for a span; normalize leading coordinates."""
    rows={}
    for v in vectors:
        x=list(map(Q,v))
        for j,b in sorted(rows.items()):
            if x[j]:
                z=x[j];x=[a-z*c for a,c in zip(x,b)]
        j=next((j for j,a in enumerate(x) if a),None)
        if j is not None:rows[j]=[a/x[j] for a in x]
    return list(rows.values())

def dependency(rows):
    """Return a rational linear dependence between row vectors, or None."""
    piv={};m=len(rows)
    for i,row in enumerate(rows):
        x=list(map(Q,row));c=[Q(int(i==j)) for j in range(m)]
        for j,(b,v) in sorted(piv.items()):
            z=x[j];x=[a-z*u for a,u in zip(x,b)];c=[a-z*u for a,u in zip(c,v)]
        j=next((j for j,a in enumerate(x) if a),None)
        if j is None:return c
        piv[j]=([a/x[j] for a in x],[a/x[j] for a in c])
    return None

def compress(weights,rows):
    """Conic Caratheodory by exact dependency elimination; preserve weighted row sum."""
    p=list(map(Q,weights));q=p.copy();need(len(q)==len(rows) and min(q)>=0,'compression weights')
    while True:
        J=[i for i,v in enumerate(q) if v>0]
        if not J:break
        a=dependency([rows[i] for i in J])
        if a is None:break
        if max(a)<=0:a=[-x for x in a]
        step=min(q[i]/v for i,v in zip(J,a) if v>0)
        for i,v in zip(J,a):q[i]-=step*v
        need(min(q)>=0 and sum(x>0 for x in q)<len(J),'compression step')
    need(all(sum(p[i]*row[j] for i,row in enumerate(rows))==sum(q[i]*row[j] for i,row in enumerate(rows)) for j in range(len(rows[0]))),'compressed moment mismatch')
    need(sum(q)==sum(p) and sum(x>0 for x in q)<=len(basis(rows)),'compressed mass/rank')
    return q

def compress_dual(spec,J,job):
    c=job.get('certificate')
    if c is None:return None
    I=[spec['initial'][i] for i in J];p=list(map(Q,c['prior']));mu=list(map(Q,c.get('multipliers',[0]*len(J))))
    pp=compress(p,I);uu=compress(mu,[row+[spec['expected_budget'][i]] for row,i in zip(I,J)]) if 'expected_budget' in spec else mu
    before=sum(x>0 or y>0 for x,y in zip(p,mu));S=[i for i,x,y in zip(J,pp,uu) if x>0 or y>0];need(bool(S) and len(S)<=before,'compressed support')
    e=c['evaluation'];infeas=c.get('mode')=='infeasible';D=Q(e['violation_lower']) if infeas else Q(e['D'] if 'D' in e else e['bounds'][0])
    return dict(prior=pp,multipliers=uu,support=S,before=before,after=len(S),lower=D,infeasible=infeas)


def affine_hull(t,g,s,gamma,with_cost):
    """Baseline and span of risk(/cost) vectors conditional on hidden state.
    At an acquisition, independent child decisions form a Minkowski sum.
    Union with other actions/stops adds differences of baselines.
    """
    n=len(g);dim=n*(2 if with_cost else 1)
    def transform(M,v):
        return [sum(M[i][j]*v[b*n+j] for j in range(n)) for b in range(dim//n) for i in range(n)]
    choices=[]
    if t['stop']:
        for a in sorted(set(g)):
            choices.append(([abs(a-g[i])/s[i] for i in range(n)]+([Q(0)]*n if with_cost else []),[]))
    for a in t['actions'].values():
        c=a['cost'];base=([Q(0)]*n+[c]*n) if with_cost else [gamma*c]*n;directions=[]
        for o in a['outcomes']:
            b,B=affine_hull(o['next'],g,s,gamma,with_cost);z=transform(o['M'],b);base=[x+y for x,y in zip(base,z)];directions.extend(transform(o['M'],v) for v in B)
        choices.append((base,directions))
    need(bool(choices),'empty affine hull');b=choices[0][0];directions=[]
    for c,C in choices:directions.append([x-y for x,y in zip(c,b)]);directions.extend(C)
    return b,basis(directions)

def effective_dimension(t,g,s,I,gamma,with_cost=False):
    _,B=affine_hull(t,g,s,gamma,with_cost);n=len(g)
    return len(basis([ [sum(row[j]*v[b*n+j] for j in range(n)) for b in range(2 if with_cost else 1) for row in I] for v in B ]))

def structure_info(spec):
    g=spec['g'];s=spec['s'];I=spec['initial'];kind=spec['kind'];span=max(g)-min(g)
    if kind=='dynamic':
        _,t,_,_,_,b,gamma=contract(spec['tree'],g,s,I,spec['budget'],spec['gamma'])
        if t is None:return None,None,None,None,False,None
        reduced=gamma==0 and static_tree(t)
        if reduced:t=remove_stops(t)
        dim=sum((len(set(g)) if node['stop'] else 0)+len(node['actions'])-1 for node in structure(t))
        return t,dim,plan_count(t),span/min(s)+gamma*b,reduced,effective_dimension(t,g,s,I,gamma)
    if kind=='expected_cost':
        _,m=finite_model(spec['tree'],g,s,I,spec['expected_budget'],spec['path_budget'])
        if m is None:return None,None,None,None,False,None
        raw,t,*_=contract(spec['tree'],g,s,I,0 if spec['path_budget'] is None else spec['path_budget'],0)
        if spec['path_budget'] is None:t=raw
        return None,sum(len(options)-1 for options in m[0]),None,None,False,effective_dimension(t,g,s,I,Q(0),True)
    if kind=='infinite':
        M=(span/min(s)+spec['gamma']*max(a['cost'] for a in spec['actions'].values()))/(1-spec['discount'])
        return None,None,None,M,False,None
    return None,None,None,None,False,None

def summarize(o):
    from .verify import verify_job
    P=o['profile'];need(P['kind']=='adaptive_profile','profile kind');R=verify_job(P);spec=normalize(P['model']);n=len(spec['initial']);t,d,q,M,reduced,eff=structure_info(spec);bounds=R['levels'];out=dict(scenario_count=n,policy_dimension=d,effective_dimension=eff,helly_order=min(n,d+1,eff+1) if d is not None else None,plan_count=q,dominated_stops_removed=reduced,loss_bound=M,levels=bounds,critical_order=R['critical_order'],infeasibility_order=R['infeasibility_order'],witnesses={},coupling_status='not_applicable' if q is None else 'plan_limit' if q>MAX_PLANS else 'verified')
    rank_I=len(basis(spec['initial']));expected='expected_budget' in spec
    rank_aug=len(basis([row+[b] for row,b in zip(spec['initial'],spec['expected_budget'])])) if expected else None
    # For infinite processes, these are dimension UPPER bounds, not exact ranks.
    dim_upper=eff if eff is not None else rank_I*(2 if expected else 1)
    helly=min(n,dim_upper+1)
    if d is not None:need(eff<=d,'effective dimension exceeds sequence dimension')
    # Compress least favourable mixtures by Caratheodory. In finite expected-cost
    # models, risk and cost multipliers can be compressed independently.
    rank_order=min(n,rank_I) if not expected else min(n,rank_I+rank_aug) if spec['kind']=='expected_cost' else None
    inf_order=min(n,rank_aug) if spec['kind']=='expected_cost' else None
    sat=min(helly,rank_order) if rank_order is not None else helly
    if bounds[-1]['status']=='infeasible' and inf_order is not None:sat=min(sat,inf_order)
    out.update(initial_rank=rank_I,augmented_budget_rank=rank_aug,effective_dimension_upper=dim_upper,helly_order=helly,rank_order=rank_order,rank_infeasibility_order=inf_order,saturation_order=sat)
    a=bounds[sat-1];b=bounds[-1]
    if a['status']=='infeasible' or b['status']=='infeasible':need(a['bounds'] is None or a['bounds'][1] is None,'saturation infeasibility contradiction')
    elif a['bounds'][1] is not None:need(Q(a['bounds'][1])>=Q(b['bounds'][0]),'saturation contradiction')
    if R['critical_order'] is not None:need(R['critical_order'][0]<=sat,'saturation order contradiction')
    if R['infeasibility_order'] is not None:need(R['infeasibility_order'][0]<=sat,'saturation infeasibility order contradiction')
    Js=subsets(n)
    if t is not None and q<=MAX_PLANS:
        PP=list(plans(t));need(len(PP)==q,'plan coverage');g,s,I=spec['g'],spec['s'],spec['initial'];gamma=spec['gamma'];all_data=[plan_data(t,p,I) for p in PP]
        # Compute coupling at every reference subfamily, not only a maximizing one.
        for J in Js:
            C=P['subproblems'][key(J)]['certificate'];lam=list(map(Q,C['prior']));D=Q(C['evaluation']['D']);data=[([ [L[i] for i in J] for L in leaves],[cost[i] for i in J]) for leaves,cost in all_data]
            out['witnesses'][key(J)]=witness(data,g,s,lam,gamma,D)
    laws=[]
    for ell in range(1,n+1):
        L=bounds[ell-1];
        for k in range(1,ell+1):
            A=bounds[k-1];U=None if A['bounds'] is None or A['bounds'][1] is None else Q(A['bounds'][1]);D=None if L['bounds'] is None else Q(L['bounds'][0]);add=None;binom=None;sep=None;actual=None;explicit=None;restricted=None
            if M is not None and D is not None:add=max(Q(0),(ell*D-(ell-k)*M)/k)
            if q is not None and D is not None:
                binom=D*ratio(k,ell,min(2*q,ell));sep=D*separated_ratio(k,ell,q)
            if out['witnesses']:
                ws=[w for J in Js if len(J)==ell for w in [out['witnesses'][key(J)]]]
                actual=max(w['adaptive'][k-1] for w in ws);explicit=max(w['explicit'][k-1] for w in ws);restricted=max(w['restricted_bayes'][k-1] for w in ws)
                # The aggregate profile lower may include monotonicity from smaller subfamilies;
                # do not compare it to the prior of an unrelated subset.
            vals=[x for x in (add,binom,sep,actual,explicit,restricted) if x is not None]
            if U is not None:need(all(x<=U for x in vals),'cardinal law exceeds certified upper bound')
            laws.append(dict(k=k,ell=ell,additive=add,binomial=binom,separated=sep,coupled=actual,explicit=explicit,restricted_bayes=restricted))
    # Transfer compressed dual certificates and cardinal lower bounds to levels.
    comp={key(J):c for J in Js if (c:=compress_dual(spec,J,P['subproblems'][key(J)])) is not None}
    D=[None if a['bounds'] is None else Q(a['bounds'][0]) for a in bounds];U=[None if a['bounds'] is None or a['bounds'][1] is None else Q(a['bounds'][1]) for a in bounds];F=[a['status']=='infeasible' for a in bounds]
    for c in comp.values():
        for j in range(c['after']-1,n):
            if c['infeasible']:need(U[j] is None,'compressed infeasibility contradiction');F[j]=True;D[j]=None
            elif not F[j]:D[j]=max(D[j],c['lower'])
    for a in laws:
        j=a['k']-1
        if not F[j]:D[j]=max([D[j]]+[a[z] for z in ('additive','binomial','separated','coupled','explicit','restricted_bayes') if a[z] is not None])
    for j in range(1,n):
        if F[j-1]:need(U[j] is None,'monotone infeasibility contradiction');F[j]=True;D[j]=None
        elif not F[j]:D[j]=max(D[j],D[j-1])
    if F[-1]:
        sat=min(sat,next(j+1 for j,f in enumerate(F) if f));F[sat-1:]=[True]*(n-sat+1);D[sat-1:]=[None]*(n-sat+1)
        need(all(v is None for v in U[sat-1:]),'saturation infeasibility upper contradiction')
    else:
        us=[u for u in U[sat-1:] if u is not None];ub=min(us) if us else None
        for j in range(sat-1,n):D[j]=D[-1];U[j]=ub
        for j in reversed(range(n-1)):
            if U[j+1] is not None:U[j]=U[j+1] if U[j] is None else min(U[j],U[j+1])
    need(all(f or u is None or d<=u for d,u,f in zip(D,U,F)),'refined cardinal bounds contradiction')
    out['compressed_duals']=comp;out['refined_levels']=[dict(order=j+1,status='infeasible' if f else 'unresolved' if u is None else 'optimal' if d==u else 'interval',bounds=None if f else [d,u]) for j,(d,u,f) in enumerate(zip(D,U,F))]
    if F[-1]:
        out['refined_critical_order']=None;out['refined_infeasibility_order']=[next(j+1 for j,u in enumerate(U) if u is None),next(j+1 for j,f in enumerate(F) if f)]
    elif U[-1] is not None:
        lo=next(j+1 for j,u in enumerate(U) if u is None or u>=D[-1]);hi=min(sat,next((j+1 for j,d in enumerate(D) if d>=U[-1]),n));need(lo<=hi,'refined critical order contradiction');out['refined_critical_order']=[lo,hi];out['refined_infeasibility_order']=None
    else:out['refined_critical_order']=out['refined_infeasibility_order']=None
    out['laws']=laws
    return out|dict(certificates=R['certificates'],exact=R['exact'])

def verify_cardinal_law(o):
    need(set(o)=={'kind','profile','summary'},'cardinal law fields');r=summarize(o);need(canonical(r)==canonical(o['summary']),'cardinal law summary mismatch');return r
