"""Infinite endogenous comparators: finite causal transducers, rational verification.
The rule is chosen before a private controller lottery and rerun in each world.
Pairwise bicausal ambiguity is on full expanded Markov histories, not an SCM.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from collections import defaultdict, deque
from .protocol import need, canonical
from .regret_contract import prepare, simplex
from .adaptive_contract import rat
from .random_comparator_contract import (Pair, parse, law, MODES, OBJECTIVES,
    uniform_summary, discounted_summary, verify as verify_pair)
from .controller_synthesis_contract import menu, dot
Z=Q(0); ONE=Q(1)
KINDS={'infinite_endogenous_pair','infinite_endogenous_game','infinite_endogenous_quantile','infinite_endogenous_profile','infinite_endogenous_lockin','infinite_endogenous_enumerated'}

def regimes(models):
    ms=prepare(models,0)['models'];m=ms[0]
    need(len(ms)<=8 and all(x['n_states']==m['n_states'] and x['initial']==m['initial'] for x in ms),'common state space and initial distribution')
    need(m['n_states']<=8 and len(m['actions'])<=4 and len(m['observations'])<=4,'regime dimensions')
    return ms

def rule_shape(ms,memory,timing,state_information):
    need(type(memory)is int and 1<=memory<=4,'adversary memory 1..4');need(timing in ('pre','post') and type(state_information)is bool,'adversary information')
    n=ms[0]['n_states'] if state_information else 1;A=len(ms[0]['actions']);O=len(ms[0]['observations']);R=len(ms)
    return (memory,n,A if timing=='post' else 1),(memory,n,A,R,O,n)

def enumerate_rules(models,memory=1,timing='pre',state_information=False,max_rules=64):
    """Complete labelled deterministic class; initial memory zero WLOG."""
    ms=regimes(models);d,e=rule_shape(ms,memory,timing,state_information);n=prod(d);m=prod(e);R=len(ms);need(type(max_rules)is int and 1<=max_rules<=64,'rule enumeration cap');total=R**n*memory**m;need(total<=max_rules,'rule class exceeds exact enumeration cap')
    return [dict(initial=[1]+[0]*(memory-1),timing=timing,state_information=state_information,mode_rows=[[int(i==j) for j in range(R)] for i in a],update_rows=[[int(i==j) for j in range(memory)] for i in b]) for a in product(range(R),repeat=n) for b in product(range(memory),repeat=m)]

def rule_data(ms,raw):
    need(isinstance(raw,dict) and set(raw)=={'initial','timing','state_information','mode_rows','update_rows'},'rule fields')
    m=len(raw['initial']);dims,udims=rule_shape(ms,m,raw['timing'],raw['state_information']);R=len(ms)
    from math import prod
    need(len(raw['mode_rows'])==prod(dims) and len(raw['update_rows'])==prod(udims),'rule table shape')
    return simplex(raw['initial'],m),dict(zip(product(*(range(d) for d in dims)),[simplex(row,R) for row in raw['mode_rows']])),dict(zip(product(*(range(d) for d in udims)),[simplex(row,m) for row in raw['update_rows']]))

def controller_data(ms,c):
    need(isinstance(c,dict) and set(c)=={'nodes','initial'},'controller fields');nodes=c['nodes'];m=len(nodes);j0=c['initial'];A=len(ms[0]['actions']);O=len(ms[0]['observations']);need(1<=m<=4 and type(j0)is int and 0<=j0<m,'controller memory');U=[];V=[]
    for nd in nodes:
        need(set(nd)=={'action','update'},'controller node fields');U.append(simplex(nd['action'],A));rows=nd['update'];need(len(rows)==A and all(len(row)==O for row in rows),'controller update shape');V.append([[simplex(w,m) for w in row] for row in rows])
    return j0,U,V

def induced(ms,rule,controller):
    """Reachable pre-reward states (x,j,k,a,i); no reward averaging."""
    w,choose,update=rule_data(ms,rule);j0,U,V=controller_data(ms,controller);n=ms[0]['n_states'];O=len(ms[0]['observations']);info=rule['state_information'];post=rule['timing']=='post'
    def stage(x,j,k):
        for a,pa in enumerate(U[j]):
            if pa:
                for i,pi in enumerate(choose[k,x if info else 0,a if post else 0]):
                    if pi:yield (x,j,k,a,i),pa*pi
    init=defaultdict(Q)
    for x,px in enumerate(ms[0]['initial']):
        for k,pk in enumerate(w):
            if px and pk:
                for s,p in stage(x,j0,k):init[s]+=px*pk*p
    states=list(init);seen=set(states);rows=[];r=[];work=0
    for x,j,k,a,i in states:
        need(len(states)<=16,'reachable reward-chain dimension <=16');d=defaultdict(Q);r.append(ms[i]['losses'][a][x]);row=ms[i]['rows'][a*n+x]
        for o,y in product(range(O),range(n)):
            p=row[o*n+y]
            if not p:continue
            for l,pl in enumerate(V[j][a][o]):
                for b,pb in enumerate(update[k,x if info else 0,a,i,o,y if info else 0]):
                    if pl and pb:
                        for s,ps in stage(y,l,b):
                            work+=1;need(work<=200000,'chain work limit');d[s]+=p*pl*pb*ps
                            if s not in seen:seen.add(s);states.append(s);need(len(states)<=16,'reachable reward-chain dimension <=16')
        need(sum(d.values())==1,'induced row mass');rows.append(d)
    c=dict(initial=[init[s] for s in states],transitions=[[row.get(s,Z) for s in states] for row in rows],losses=r);parse(c);return c,states

def initial_joint(left,right,ls,rs,initial):
    need(initial in ('free','independent','shared_physical'),'initial coupling')
    if initial!='shared_physical':return initial
    p=left['initial'];q=right['initial'];d=defaultdict(Q);e=defaultdict(Q)
    for a,x in zip(p,ls):d[x[0]]+=a
    for b,y in zip(q,rs):e[y[0]]+=b
    need(d==e,'shared physical initial marginals')
    return [[a*b/d[x[0]] if a and b and x[0]==y[0] else Z for b,y in zip(q,rs)] for a,x in zip(p,ls)]

def pair_raw(models,rule,controller,comparator,initial):
    ms=regimes(models);l,ls=induced(ms,rule,controller);r,rs=induced(ms,rule,comparator);return l,r,initial_joint(l,r,ls,rs,initial)

def gain(c):return sum(x*w for x,w in law(*parse(c))[0])

def criterion_gain(c,discount):
    if discount is None:return gain(c)
    from .verify_infinite import linear_solve
    P,r,p=parse(c);b=rat(discount)
    return dot(p,linear_solve([[Q(i==j)-b*x for j,x in enumerate(row)] for i,row in enumerate(P)],r))

def pair_summary(job):
    raw=job['model'];l,r,init=pair_raw(**raw);inner=job['inner'];kind=inner['kind'];need(kind in ('random_comparator_limit','random_comparator_quantile','random_comparator_cvar','random_comparator_discounted','random_comparator_crossing','random_comparator_uniform'),'pair objective');expected=job['analysis'];need(expected==kind,'analysis kind');m=inner['model'];need(canonical(m['left'])==canonical(l) and canonical(m['right'])==canonical(r),'counterfactual induced chains mismatch')
    if kind!='random_comparator_uniform':need(canonical(m['initial'])==canonical(init),'initial coupling mismatch')
    # The entire nested analysis is bound to the original request, not just its chains.
    need(canonical({k:v for k,v in inner.items() if k in ('alpha','coupling')})==canonical(job['analysis_options']),'analysis options mismatch')
    need(canonical({k:v for k,v in m.items() if k not in ('left','right','initial')})==canonical(job['analysis_model']),'analysis model mismatch')
    s=verify_pair(inner);return dict(analysis=kind,result=s,left_gain=gain(l),right_gain=gain(r),chain_sizes=[len(l['losses']),len(r['losses'])],certificates=s['certificates'],exact=s['exact'])

def game_data(raw):
    ms=regimes(raw['models']);rules=raw['rules'];cs=raw['controllers'];os=raw['comparators'];need(isinstance(rules,list) and 1<=len(rules)<=64,'rule catalogue size');need(isinstance(cs,list) and 1<=len(cs)<=64,'controller catalogue size');need(os is None or isinstance(os,list) and 1<=len(os)<=64,'comparator catalogue size');os=cs if os is None else os
    ref=raw['reference'];mode=raw['coupling'];need(ref in ('expected_oracle','first_optimal','worst_optimal','random_optimal','specified'),'reference contract');need(mode in MODES+('terminal',),'coupling');need(raw['initial'] in ('free','independent','shared_physical'),'initial');need(mode!='terminal' or raw['initial']=='free','terminal transport requires free initial');need(raw['objective'] in OBJECTIVES,'objective');rat(raw['threshold']);need(raw['reference_weights'] is None if ref!='specified' else isinstance(raw['reference_weights'],list) and len(raw['reference_weights'])==len(rules),'reference weights')
    discount=raw['discount'];H=raw['prefix'];need((discount is None and H is None) or (discount is not None and 0<rat(discount)<1 and type(H)is int and 1<=H<=12 and mode!='terminal'),'discounted contract / prefix')
    rows=[];pairs=[];gains=[];points=set();n=len(cs)
    for i,s in enumerate(rules):
        left=[induced(ms,s,c) for c in cs];right=left if os is cs else [induced(ms,s,c) for c in os];av=[criterion_gain(c,discount) for c,_ in right];C=min(av);gains.append(dict(oracle=C,controller=[criterion_gain(c,discount) for c,_ in left],comparator=av));opts=[j for j,x in enumerate(av) if x==C]
        if ref=='expected_oracle':choices=[[(-1,ONE)]]
        elif ref=='first_optimal':choices=[[(opts[0],ONE)]]
        elif ref=='worst_optimal':choices=[[(j,ONE)] for j in opts]
        elif ref=='random_optimal':choices=[[(j,Q(1,len(opts))) for j in opts]]
        else:choices=[[(j,w) for j,w in enumerate(simplex(raw['reference_weights'][i],len(os))) if w]]
        for js in choices:
            rows.append((i,js))
            for j,_ in js:
                for k,(l,ls) in enumerate(left):
                    if j==-1:r=dict(initial=[ONE],transitions=[[ONE]],losses=[C if discount is None else C*(1-rat(discount))]);init='free'
                    else:r,rs=right[j];init=initial_joint(l,r,ls,rs,raw['initial'])
                    p=dict(left=l,right=r,threshold=raw['threshold'],objective=raw['objective'],initial=init)
                    if discount is None:points.update(x-y for x,_ in law(*parse(l))[0] for y,_ in law(*parse(r))[0])
                    pairs.append((i,j,k,p));need(len(pairs)<=512,'pair catalogue limit')
    return rows,pairs,gains,sorted(points)

def matrix(raw,certs,data=None):
    rows,pairs,gains,pts=game_data(raw) if data is None else data;need(len(certs)==len(pairs),'pair coverage');L={};U={};mode=raw['coupling'];count=exact=0
    for (i,j,k,p),cert in zip(pairs,certs):
        if raw['objective']=='mean':
            need(cert is None,'mean requires no transport certificate');l=h=criterion_gain(p['left'],raw['discount'])-criterion_gain(p['right'],raw['discount']);count+=1;exact+=1
        elif raw['discount'] is not None:
            need(cert is None,'discounted replay needs no transport proposal');s=discounted_summary(**p,horizon=raw['prefix'],discount=raw['discount'],coupling=mode);l,h=s['extrema']['max'];count+=s['certificates'];exact+=s['exact']
        else:
            s=Pair(**p).summary(cert);l,h=s['causal_maximum']['bounds'] if mode=='causal' else [s['terminal_extrema'][1] if mode=='terminal' else s['fixed'][mode]]*2;count+=s['certificates'];exact+=s['exact']
        L[i,j,k]=l;U[i,j,k]=h
    n=len(raw['controllers']);low=[[sum(w*L[i,j,k] for j,w in js) for k in range(n)] for i,js in rows];up=[[sum(w*U[i,j,k] for j,w in js) for k in range(n)] for i,js in rows];return rows,low,up,gains,pts,count,exact

def game_summary(job):
    raw=job['model'];rows,L,U,gains,pts,count,exact=matrix(raw,job['pairs']);w=simplex(job['weights'],len(raw['controllers']));p=simplex(job['prior'],len(rows));D=min(sum(p[i]*L[i][j] for i in range(len(rows))) for j in range(len(w)));V=max(dot(w,row) for row in U);need(D<=V,'game bounds');return dict(bounds=[D,V],rule_count=len(raw['rules']),controllers=len(w),reference_rows=rows,oracle_gains=gains,support=pts,policy=[dict(index=i,weight=x) for i,x in enumerate(w) if x],certificates=count+1,exact=exact+int(D==V))

def quantile_summary(job):
    raw=job['model'];a=rat(job['alpha']);need(0<=a<1 and raw['objective']=='tail' and raw['discount'] is None,'quantile alpha / objective');pts=game_data(raw)[3];need(len(pts)<=64,'quantile support limit');checks=job['checks'];need(len(checks)==len(pts),'quantile support coverage');lo=0;hi=len(pts)-1;count=exact=0
    for j,(u,c) in enumerate(zip(pts,checks)):
        need(c['kind']=='infinite_endogenous_game' and canonical(c['model'])==canonical(raw|{'threshold':u}),'quantile game mismatch');s=verify(c);l,h=s['bounds'];count+=s['certificates'];exact+=s['exact']
        if l>a:lo=max(lo,j+1)
        if h<=a:hi=min(hi,j)
    need(lo<=hi,'quantile bracket');return dict(bounds=[pts[lo],pts[hi]],alpha=a,support=pts,certificates=count+1,exact=exact+int(lo==hi))

def profile_summary(job):
    raw=job['model'];n=len(raw['rules']);need(1<=n<=5 and raw['reference']!='specified','profile limit / reference');subs=job['subproblems'];seen=set();levels=[];count=exact=0
    for k in range(1,n+1):
        D=[];U=[]
        for J in combinations(range(n),k):
            key=','.join(map(str,J));seen.add(key);c=subs[key];need(c['kind']=='infinite_endogenous_game' and canonical(c['model'])==canonical(raw|{'rules':[raw['rules'][j] for j in J]}),'profile game mismatch');s=verify(c);l,h=s['bounds'];D.append(l);U.append(h);count+=s['certificates'];exact+=s['exact']
        levels.append([max(D),max(U)])
    need(set(subs)==seen,'profile coverage');return dict(levels=levels,bounds=levels[-1],certificates=count,exact=exact)

def lockin_summary(actions=2,alpha='1/20',threshold=0):
    need(type(actions)is int and 2<=actions<=1000000,'actions');a=rat(alpha);u=rat(threshold);need(0<a<1,'alpha');q=1-Q(1,actions);return dict(mean=q,tail=ONE if u<0 else q if u<1 else Z,quantile=ONE if a<q else Z,cvar=min(ONE,q/a),sublinear_crossing=q,certificates=5,exact=5)

def enumerated_summary(job):
    spec=job['enumeration'];inner=job['inner'];need(inner['kind']=='infinite_endogenous_game','enumerated game');raw=inner['model'];rules=enumerate_rules(raw['models'],**spec);need(canonical(rules)==canonical(raw['rules']),'deterministic rule enumeration coverage');s=verify(inner);return dict(s,enumerated_rules=len(rules),enumeration=spec)

def verify(job):
    kind=job['kind'];need(kind in KINDS,'infinite endogenous kind')
    f={'infinite_endogenous_pair':pair_summary,'infinite_endogenous_game':game_summary,'infinite_endogenous_quantile':quantile_summary,'infinite_endogenous_profile':profile_summary,'infinite_endogenous_enumerated':enumerated_summary}
    s=lockin_summary(**job['model']) if kind=='infinite_endogenous_lockin' else f[kind](job);need(canonical(s)==canonical(job['summary']),'infinite endogenous summary mismatch');return s
