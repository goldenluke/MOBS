"""Finite-memory controller synthesis: exact infinite-horizon evaluation.
The verifier uses rational arithmetic, with exhaustive bounded-grid coverage.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import prepare, simplex
from .asymptotic_contract import markov_gain_bias, recurrent
from .verify_infinite import linear_solve
from .undiscounted_contract import controller_summary

Z=Q(0); ONE=Q(1)
KINDS={'synthesize_controller','synthesize_switching','synthesize_uniform','controller_memory_profile','controller_cardinal_profile'}
OBJECTIVES={'average','discounted','safety','limit_tail','average_regret','limit_regret'}

def dot(a,b):return sum((x*y for x,y in zip(a,b)),Z)

def composition(d,n):
    if n==1:yield (d,);return
    for j in range(d,-1,-1):
        for v in composition(d-j,n-1):yield (j,)+v

def distributions(d,n):return [tuple(Q(x,d) for x in v) for v in composition(d,n)]

def grid_setup(models,memory,denominator,max_controllers):
    ms=prepare(models,0)['models'];n=ms[0]['n_states'];A=len(ms[0]['actions']);O=len(ms[0]['observations'])
    need(all(M['n_states']==n for M in ms),'common state count')
    need(type(memory)is int and 1<=memory<=4 and n*memory<=32,'memory 1..4, augmented size <=32')
    need(type(denominator)is int and 1<=denominator<=8,'grid denominator 1..8')
    need(type(max_controllers)is int and 1<=max_controllers<=4096,'controller enumeration limit')
    acts=distributions(denominator,A);updates=distributions(denominator,memory)
    base=len(updates);blocks=[base**(sum(x>0 for x in a)*O) for a in acts];radix=sum(blocks);total=radix**memory
    # Preflight conservative rational evaluation work bound.
    need(min(total,max_controllers)*len(ms)*(n*memory)**3<=35_000_000,'controller work limit')
    return ms,n,A,O,acts,updates,blocks,radix,total

def node_at(i,acts,updates,blocks,O,m):
    k=0
    while i>=blocks[k]:i-=blocks[k];k+=1
    a=acts[k];nxt=[];base=len(updates);default=(ONE,)+(Z,)*(m-1)
    for p in a:
        row=[]
        for _ in range(O):
            if p:row.append(updates[i%base]);i//=base
            else:row.append(default)
        nxt.append(row)
    return {'action':a,'update':nxt}

def canonical_controller(nodes):
    # Remove structurally inaccessible memory; rename in discovery order.
    m=len(nodes);order=[0];seen={0};k=0
    while k<len(order):
        node=nodes[order[k]];k+=1
        for a,p in enumerate(node['action']):
            if p:
                for row in node['update'][a]:
                    for j,q in enumerate(row):
                        if q and j not in seen:order.append(j);seen.add(j)
    out=[];default=[ONE]+[Z]*(len(order)-1)
    for i in order:
        node=nodes[i];out.append(dict(action=list(node['action']),update=[[[row[j] for j in order] if node['action'][a] else default[:] for row in rows] for a,rows in enumerate(node['update'])]))
    return {'nodes':out,'initial':0}

def menu(models,memory,denominator,max_controllers):
    ms,n,A,O,acts,updates,blocks,radix,total=grid_setup(models,memory,denominator,max_controllers)
    out=[];seen=set()
    def add(c):
        k=canonical(c)
        if k not in seen:seen.add(k);out.append(c)
    # Always include constant actions (even when the enumeration is truncated).
    for a in range(A):add({'nodes':[{'action':[Q(j==a) for j in range(A)],'update':[[[ONE] for _ in range(O)] for _ in range(A)]}],'initial':0})
    for idx in range(min(total,max_controllers)):
        nodes=[]
        for _ in range(memory):nodes.append(node_at(idx%radix,acts,updates,blocks,O,memory));idx//=radix
        add(canonical_controller(nodes))
    return ms,out,total,total<=max_controllers

def chain(M,c):
    n=M['n_states'];A=len(M['actions']);O=len(M['observations']);nodes=c['nodes'];m=len(nodes);N=n*m;P=[];r=[]
    for node in nodes:
        for x in range(n):
            p=[Z]*N;loss=Z
            for a,w in enumerate(node['action']):
                if not w:continue
                loss+=w*M['losses'][a][x];row=M['rows'][a*n+x]
                for o in range(O):
                    for y in range(n):
                        q=w*row[o*n+y]
                        if q:
                            for j,v in enumerate(node['update'][a][o]):p[j*n+y]+=q*v
            need(sum(p)==1,'induced chain');P.append(p);r.append(loss)
    return P,r,list(M['initial'])+[Z]*(N-n)

def hit(P,target):
    """Least nonnegative reachability solution, removing non-reaching states."""
    n=len(P);target=set(target);reach=set(target);todo=list(target)
    while todo:
        j=todo.pop()
        for i in range(n):
            if P[i][j] and i not in reach:reach.add(i);todo.append(i)
    T=sorted(reach-target);v=[Q(i in target) for i in range(n)]
    if T:
        z=linear_solve([[Q(i==j)-P[i][j] for j in T] for i in T],[sum(P[i][j] for j in target) for i in T])
        for i,x in zip(T,z):v[i]=x
    need(all(0<=x<=1 for x in v),'hitting probability')
    return v

def metric(P,r,initial,objective,discount,threshold,bad,n):
    if objective=='safety':return dot(initial,hit(P,[i for i in range(len(P)) if i%n in bad]))
    if objective=='discounted':
        b=discount;v=linear_solve([[Q(i==j)-b*p for j,p in enumerate(row)] for i,row in enumerate(P)],r)
        return (1-b)*dot(initial,v)
    g,_=markov_gain_bias(P,r)
    if objective=='limit_tail':return dot(initial,hit(P,[i for C in recurrent(P) if g[C[0]]>threshold for i in C]))
    return dot(initial,g)

def physical_rows(M):
    n=M['n_states'];O=len(M['observations']);return [[([sum(M['rows'][a*n+x][o*n+y] for o in range(O)) for y in range(n)],M['losses'][a][x]) for a in range(len(M['actions']))] for x in range(n)]

def row_maps(rows,limit=4096):
    count=1
    for row in rows:count*=len(row)
    need(count<=limit,'stationary row-map limit')
    for choice in product(*rows):yield [p for p,c in choice],[c for p,c in choice]

def genie(M,objective,b,threshold,bad):
    # Fully observed stationary deterministic MDP optimum for these three criteria.
    n=M['n_states'];rows=physical_rows(M)
    if objective=='limit_tail':return Z
    if len(rows[0])**n>4096:
        return Z if objective=='safety' else min(c for row in rows for p,c in row)
    return min(metric(P,r,M['initial'],objective,b,threshold,bad,n) for P,r in row_maps(rows))

def options(models,memory,denominator,max_controllers,objective,discount,threshold,bad_states,mix):
    need(objective in OBJECTIVES and type(mix)is bool,'synthesis objective/mix')
    b=rat(discount);u=rat(threshold);need(0<b<1,'discount in (0,1)')
    ms,cs,total,complete=menu(models,memory,denominator,max_controllers);n=ms[0]['n_states']
    bad=[] if bad_states is None else bad_states
    need(isinstance(bad,list) and all(type(x)is int and 0<=x<n for x in bad) and len(set(bad))==len(bad),'bad states')
    need(objective=='safety' or not bad,'bad states only for safety')
    return ms,cs,total,complete,b,u,bad

def matrices(raw):
    ms,cs,total,complete,b,u,bad=options(**raw);obj=raw['objective'];n=ms[0]['n_states'];reg=obj in ('average_regret','limit_regret');base='average' if reg else obj
    chains=[[chain(M,c) for c in cs] for M in ms]
    L=[genie(M,base,b,u,bad) for M in ms]
    values=[[metric(P,r,mu,base,b,u,bad,n) for P,r,mu in row] for row in chains]
    C_low=[min(v) if complete else l for v,l in zip(values,L)] if reg else None
    C_high=[min(v) for v in values] if reg else None
    if obj=='average_regret':
        upper=[[v-c for v in row] for row,c in zip(values,C_low)];lower=[[max(Z,v-c) for v in row] for row,c in zip(values,C_high)]
    elif obj=='limit_regret':
        upper=[[metric(P,r,mu,'limit_tail',b,u+c,bad,n) for P,r,mu in row] for row,c in zip(chains,C_low)]
        lower=[[metric(P,r,mu,'limit_tail',b,u+c,bad,n) for P,r,mu in row] for row,c in zip(chains,C_high)]
    else:upper=lower=values
    return ms,cs,total,complete,L,C_low,C_high,lower,upper

def summary(job,computed=None):
    raw=job['model'];ms,cs,total,complete,L,CL,CU,lower,upper=matrices(raw) if computed is None else computed
    n=len(cs);m=len(ms);w=simplex(job['weights'],n);p=simplex(job['prior'],m);mix=raw['mix']
    need(mix or sum(x>0 for x in w)==1,'pure controller required')
    U=max(dot(w,row) for row in upper)
    unrestricted=Z if CL is not None else max(L)
    if raw['objective']=='discounted':
        # A Bayes lower bound valid for arbitrary histories: the first action
        # precedes all observations and all later losses are nonnegative.
        beta=rat(raw['discount']);first=(1-beta)*min(sum(p[i]*dot(M['initial'],M['losses'][a]) for i,M in enumerate(ms)) for a in range(len(ms[0]['actions'])))
        unrestricted=max(unrestricted,first)
    D=unrestricted
    if complete:
        dual=min(sum(p[i]*lower[i][j] for i in range(m)) for j in range(n)) if mix else min(max(row[j] for row in lower) for j in range(n))
        D=max(D,dual)
    need(D<=U,'synthesis bounds')
    continuous=None;rounding=None
    if raw['objective']=='discounted':
        # Largest-remainder rounding of each probability row: TV <= (k-1)/d.
        # Couple action and update draws; after a disagreement charge the full loss.
        d=raw['denominator'];m0=raw['memory'];A=len(ms[0]['actions']);beta=rat(raw['discount']);e=min(ONE,Q(A+m0-2,d));rounding=e/(1-beta+beta*e)
        continuous=[max(unrestricted,D-rounding),U]
    return dict(bounds=[D,U],continuous_memory_bounds=continuous,discounted_rounding_error=rounding,enumeration_complete=complete,labelled_grid_size=total,controllers_evaluated=n,controller_support=[dict(weight=x,controller=c) for x,c in zip(w,cs) if x],scenario_upper=[dot(w,row) for row in upper],oracle_lower=CL,oracle_upper=CU,fully_observed_lower=L,unrestricted_risk_lower=None if CL is not None else unrestricted,unrestricted_optimal=CL is None and D==U==unrestricted,certificates=1,exact=int(D==U))

def switching_rows(ms,c):
    chains=[chain(M,c) for M in ms];N=len(chains[0][0]);rows=[]
    for x in range(N):rows.append(list(dict.fromkeys((tuple(P[x]),r[x]) for P,r,mu in chains)))
    return rows,[mu for P,r,mu in chains]

def switching_values(raw):
    ms,cs,total,complete,b,u,bad=options(**raw);need(raw['denominator']==1 and not raw['mix'],'switching uses disclosed deterministic controllers');obj=raw['objective'];need(obj in ('average','discounted','safety'),'switching objective')
    n=ms[0]['n_states'];work=0;values=[]
    for c in cs:
        rows,mus=switching_rows(ms,c);cnt=1
        for row in rows:cnt*=len(row)
        work+=cnt;need(work<=20000,'switching row-map total limit')
        values.append(max(metric(P,r,mu,obj,b,u,bad,n) for P,r in row_maps(rows) for mu in mus))
    L=max(genie(M,obj,b,u,bad) for M in ms)
    return ms,cs,total,complete,values,L,work

def switching_summary(job,computed=None):
    ms,cs,total,complete,values,L,work=switching_values(job['model']) if computed is None else computed
    j=job['controller_index'];need(type(j)is int and 0<=j<len(cs),'controller index');U=values[j];D=min(values) if complete else L;need(D<=U,'switching bounds')
    return dict(bounds=[D,U],enumeration_complete=complete,labelled_grid_size=total,controllers_evaluated=len(cs),row_maps_evaluated=work,controller=cs[j],unrestricted_risk_lower=L,unrestricted_optimal=D==U==L,certificates=1,exact=int(D==U))

def deterministic(c):
    actions=[];nxt=[]
    for node in c['nodes']:
        a=node['action'].index(ONE);actions.append(a);nxt.append([p.index(ONE) for p in node['update'][a]])
    return dict(initial=0,actions=actions,next=nxt)

def scalar_gain(rows,upper):
    ext=max if upper else min
    return ext(ext(markov_gain_bias(P,r)[0]) for P,r in row_maps(rows))

def uniform_scores(models,memory,max_controllers,switching):
    need(type(switching)is bool,'switching flag');ms,cs,total,complete=menu(models,memory,1,max_controllers)
    phys=[physical_rows(M) for M in ms]
    groups=[list(range(len(ms)))] if switching else [[i] for i in range(len(ms))]
    lower=[]
    for G in groups:
        rows=[list(dict.fromkeys((tuple(p),c) for i in G for p,c in phys[i][x])) for x in range(ms[0]['n_states'])]
        lower.append(scalar_gain(rows,False))
    scores=[];work=0
    for c in cs:
        costs=[]
        for G,l in zip(groups,lower):
            rows,_=switching_rows([ms[i] for i in G],c);cnt=1
            for row in rows:cnt*=len(row)
            work+=cnt;need(work<=20000,'uniform row-map total limit')
            costs.append(scalar_gain(rows,True)-l)
        scores.append(max(costs))
    return ms,cs,total,complete,scores,work

def uniform_summary(job,computed=None):
    ms,cs,total,complete,scores,work=uniform_scores(**job['model']) if computed is None else computed
    j=job['controller_index'];need(type(j)is int and 0<=j<len(cs),'controller index');d=deterministic(cs[j]);cert=job['potential_certificate'];need(cert['kind']=='undiscounted_controller' and canonical(cert['models'])==canonical(ms) and canonical(cert['controller'])==canonical(d) and cert['switching']==job['model']['switching'],'potential binding')
    r=controller_summary(cert);need(canonical(r)==canonical(cert['summary']),'potential summary mismatch');U=max(g['gap'] for g in r['models']);D=min(scores) if complete else Z;need(D<=scores[j]<=U,'uniform slope bounds')
    return dict(bounds=[D,U],criterion='minimum all-state scalar drift gap',enumeration_complete=complete,labelled_grid_size=total,controllers_evaluated=len(cs),row_maps_evaluated=work,controller=d,selected_exact_slope=scores[j],uniform_certificate=r,sublinear_certified=r['sublinear_certified'],certificates=1+r['certificates'],exact=int(D==U))

def profile_summary(job):
    raw=job['model'];levels=[];reports=[]
    need(type(job['max_memory']) is int and 1<=job['max_memory']<=4 and len(job['levels'])==job['max_memory'],'memory profile coverage')
    for m,c in enumerate(job['levels'],1):
        need(c['kind']=='synthesize_controller' and canonical(c['model'])==canonical(raw|{'memory':m}),'memory level binding');r=verify(c);reports.append(r);levels.append(r['bounds'])
    # The oracle for regret depends on the memory bound, so do not propagate
    # monotonicity for these criteria. Risk objectives have nested classes.
    nested=raw['objective'] not in ('average_regret','limit_regret')
    if nested:
        for j in range(len(levels)-2,-1,-1):levels[j]=[max(levels[j][0],levels[j+1][0]),levels[j][1]]
        for j in range(1,len(levels)):levels[j]=[levels[j][0],min(levels[j][1],levels[j-1][1])]
    need(all(l<=u for l,u in levels),'memory profile interval')
    return dict(levels=levels,nested_risk_classes=nested,certificate_levels=reports,certificates=len(levels)+sum(r['certificates'] for r in reports),exact=sum(l==u for l,u in levels)+sum(r['exact'] for r in reports))

def cardinal_summary(job):
    from itertools import combinations
    raw=job['model'];n=len(raw['models']);need(1<=n<=6,'cardinal profile up to 6 models');subs=job['subproblems'];levels=[];reports={}
    for k in range(1,n+1):
        for J in combinations(range(n),k):
            key=','.join(map(str,J));need(key in subs,'missing cardinal subproblem');c=subs[key];need(c['kind']=='synthesize_controller' and canonical(c['model'])==canonical(raw|{'models':[raw['models'][j] for j in J]}),'cardinal model binding');reports[key]=verify(c)
        vals=[v['bounds'] for key,v in reports.items()];levels.append([max(l for l,u in vals),max(u for l,u in vals)])
    need(set(subs)==set(reports),'extra cardinal subproblem')
    return dict(levels=levels,subproblems=reports,collective_excess_bounds=[max(Z,levels[-1][0]-levels[1][1]),levels[-1][1]-levels[1][0]] if n>=2 else None,certificates=len(levels)+sum(r['certificates'] for r in reports.values()),exact=sum(l==u for l,u in levels)+sum(r['exact'] for r in reports.values()))

def verify(job):
    f={'synthesize_controller':summary,'synthesize_switching':switching_summary,'synthesize_uniform':uniform_summary,'controller_memory_profile':profile_summary,'controller_cardinal_profile':cardinal_summary}[job['kind']];r=f(job);need(canonical(r)==canonical(job['summary']),'synthesis summary mismatch');return r
