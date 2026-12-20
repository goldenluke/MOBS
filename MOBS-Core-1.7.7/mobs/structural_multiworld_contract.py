"""Finite response-function laws and shared-noise dynamics. Rational verifier."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod
from collections import defaultdict
from .protocol import need, canonical
from .adaptive_contract import rat
from .regret_contract import simplex
from .asymptotic_contract import recurrent, markov_gain_bias
from .controller_synthesis_contract import hit
from .verify_infinite import linear_solve
Z=Q(0); ONE=Q(1)
KINDS={'structural_audit','structural_profile','structural_bounds','structural_cvar','structural_fixed','structural_dynamic_bounds','structural_game','structural_global_discounted','structural_persistent_bounds','structural_endogenous'}

def dot(x,y):return sum((a*b for a,b in zip(x,y)),Z)
def spec(marginals, constraints=None):
    need(isinstance(marginals,list) and 1<=len(marginals)<=10,'context count 1..10');need(all(isinstance(p,list) and len(p)>0 for p in marginals),'nonempty marginal');m=[simplex(p,len(p)) for p in marginals];dims=[len(p) for p in m];need(all(1<=d<=8 for d in dims) and prod(dims)<=1024,'response type limit');T=list(product(*(range(d) for d in dims)));N=len(T)
    A=[[ONE]*N];b=[ONE]
    for j,p in enumerate(m):
        for k,q in enumerate(p):A.append([Q(t[j]==k) for t in T]);b.append(q)
    events=[];targets=[];scopes=[];constraints=[] if constraints is None else constraints;need(isinstance(constraints,list) and len(constraints)<=128,'constraint limit')
    for e in constraints:
        need(set(e)=={'scope','event','target'},'constraint fields');s=e['scope'];need(isinstance(s,list) and len(s)>0 and all(type(i)is int and 0<=i<len(m) for i in s) and len(set(s))==len(s),'constraint scope');ev=e['event'];need(isinstance(ev,list) and all(isinstance(t,list) and len(t)==len(s) and all(type(x)is int and 0<=x<dims[i] for i,x in zip(s,t)) for t in ev),'event assignments');E=set(map(tuple,ev));need(len(E)==len(ev),'duplicate event assignment');q=rat(e['target']);need(0<=q<=1,'target probability');events.append([Q(tuple(t[i] for i in s) in E) for t in T]);targets.append(q);scopes.append(set(s))
    return T,A,b,events,targets,scopes

def lpcheck(P,cert):
    """Min c*x; Ax=b, Bx<=d, 0<=x<=1. Dual residual bound on box."""
    c,A,b,B,d=P;n=len(c);x=list(map(rat,cert['x']));y=list(map(rat,cert['y']));z=list(map(rat,cert['z']));need(len(x)==n and len(y)==len(A) and len(z)==len(B),'LP witness dimensions');need(all(0<=v<=1 for v in x) and all(dot(r,x)==v for r,v in zip(A,b)) and all(dot(r,x)<=v for r,v in zip(B,d)),'LP primal infeasible');need(all(v<=0 for v in z),'LP dual sign');D=dot(b,y)+dot(d,z)+sum(min(Z,c[j]-sum((r[j]*v for r,v in zip(A,y)),Z)-sum((r[j]*v for r,v in zip(B,z)),Z)) for j in range(n));U=dot(c,x);need(D<=U,'LP weak duality');return [D,U]

def audit_lp(raw,subset=None):
    T,A,b,E,t,S=spec(**raw);N=len(T);ids=[j for j,s in enumerate(S) if subset is None or s<=subset];B=[];d=[]
    for j in ids:B.extend([E[j]+[-ONE],[-v for v in E[j]]+[-ONE]]);d.extend([t[j],-t[j]])
    return ([Z]*N+[ONE],[r+[Z] for r in A],b,B,d),ids

def audit_summary(raw,cert,subset=None):
    P,ids=audit_lp(raw,subset);l,u=lpcheck(P,cert);l=max(Z,l);u=min(ONE,u);return dict(bounds=[l,u],status='coherent' if u==0 else 'incoherent' if l>0 else 'undetermined',constraints=len(ids),certificates=1,exact=int(l==u))

def subsets(raw):
    n=len(raw['marginals']);need(n<=6,'profile up to six contexts');return [J for k in range(1,n+1) for J in combinations(range(n),k)]

def profile_summary(job):
    raw=job['model'];Js=subsets(raw);certs=job['checks'];need(len(certs)==len(Js),'profile coverage');rs=[audit_summary(raw,c,set(J)) for J,c in zip(Js,certs)];levels=[[max(r['bounds'][i] for J,r in zip(Js,rs) if len(J)<=k) for i in (0,1)] for k in range(1,len(raw['marginals'])+1)];l,u=levels[-1];pair=levels[min(1,len(levels)-1)];return dict(levels=levels,bounds=[l,u],collective_excess=[max(Z,l-pair[1]),u-pair[0]],first_proven_inconsistent=next((i+1 for i,(a,b) in enumerate(levels) if a>0),None),certificates=len(rs)+len(levels),exact=sum(r['exact'] for r in rs)+sum(a==b for a,b in levels))

def static_lp(raw):
    T,A,b,E,t,_=spec(raw['marginals'],raw['constraints']);c=list(map(rat,raw['costs']));need(len(c)==len(T),'one cost per response type');return c,A+E,b+t,[],[]

def bounds_summary(job):
    P=static_lp(job['model']);c,A,b,B,d=P;lo=lpcheck(P,job['minimum']);hi=lpcheck(([-v for v in c],A,b,B,d),job['maximum']);return dict(minimum=lo,maximum=[-hi[1],-hi[0]],certificates=2,exact=int(lo[0]==lo[1])+int(hi[0]==hi[1]))

def cvar_lps(raw):
    c,A,b,B,d=static_lp(raw['base']);a=rat(raw['alpha']);need(0<a<=1,'tail mass');n=len(c);pts=sorted(set(c));need(len(pts)<=64 and n<=512,'CVaR support limit');mins=[([max(Z,v-t)/a for v in c],A,b,B,d) for t in pts];maxP=([Z]*n+[-v for v in c],[r+[Z]*n for r in A]+[[Z]*n+[ONE]*n],b+[ONE],[[-Q(i==j) for j in range(n)]+[a*Q(i==j) for j in range(n)] for i in range(n)],[Z]*n);return pts,mins,maxP

def cvar_summary(job):
    pts,mins,maxP=cvar_lps(job['model']);need(len(job['minimum_checks'])==len(pts),'CVaR threshold coverage');rows=[[(t+x) for x in lpcheck(P,c)] for t,P,c in zip(pts,mins,job['minimum_checks'])];lo=[min(r[i] for r in rows) for i in (0,1)];v=lpcheck(maxP,job['maximum']);hi=[-v[1],-v[0]];return dict(minimum=lo,maximum=hi,thresholds=len(pts),certificates=len(pts)+2,exact=sum(a==b for a,b in rows)+int(lo[0]==lo[1])+int(hi[0]==hi[1]))

def dyn_spec(raw):
    T,A,b,E,t,_=spec(raw['marginals'],raw['constraints']);W=raw['worlds'];need(isinstance(W,list) and 2<=len(W)<=6,'world count');dims=[];contexts=[];dest=[];loss=[]
    for w in W:
        need(set(w)=={'contexts','next','losses'},'world fields');n=len(w['contexts']);need(1<=n<=16 and len(w['next'])==len(w['losses'])==n,'world dimension');c=w['contexts'];need(all(type(i)is int and 0<=i<len(raw['marginals']) for i in c),'context index');need(all(len(row)==len(raw['marginals'][i]) and all(type(j)is int and 0<=j<n for j in row) for i,row in zip(c,w['next'])),'next state table');r=list(map(rat,w['losses']));need(all(0<=v<=1 for v in r),'world losses');dims.append(n);contexts.append(c);dest.append(w['next']);loss.append(r)
    need(prod(dims)<=64 and prod(dims)*len(T)<=32768,'joint state work limit');S=list(product(*(range(n) for n in dims)));index={s:i for i,s in enumerate(S)};mu=simplex(raw['initial'],len(S));J=[[index[tuple(dest[j][x][f[contexts[j][x]]] for j,x in enumerate(s))] for f in T] for s in S];R=[[loss[j][x] for j,x in enumerate(s)] for s in S];return T,A+E,b+t,S,mu,J,R

def feasible_law(A,b,p,n):
    p=simplex(p,n);need(all(dot(r,p)==v for r,v in zip(A,b)),'structural law constraints');return p

def induced(data,p):
    T,A,b,S,mu,J,R=data;p=feasible_law(A,b,p,len(T));P=[]
    for row in J:
        v=[Z]*len(S)
        for k,w in zip(row,p):v[k]+=w
        P.append(v)
    return P

def payoff(r,objective,threshold):
    z=max((r[0]-v for v in r[1:]),default=Z);z=max(Z,z)
    if objective=='max_regret':return z
    if objective=='tail':return Q(z>threshold)
    if objective=='excess':return max(Z,z-threshold)
    if objective=='spread':return max(r)-min(r)
    if objective=='difference':return r[0]-r[1]
    raise ValueError('unknown objective')

def fixed_result(data,p,objective,threshold,discount):
    T,A,b,S,mu,J,R=data;P=induced(data,p);n=len(S);u=rat(threshold);need(-1<=u<=1,'threshold in [-1,1]');gains=[markov_gain_bias(P,[r[j] for r in R])[0] for j in range(len(R[0]))];law=defaultdict(Q)
    for C in recurrent(P):law[tuple(g[C[0]] for g in gains)]+=dot(mu,hit(P,C))
    law={k:v for k,v in law.items() if v};need(sum(law.values())==1,'gain law');avg=sum(w*payoff(k,objective,u) for k,w in law.items());stage=[payoff(r,objective,u) for r in R];stage_gain=dot(mu,markov_gain_bias(P,stage)[0]);disc=None;v=None
    if discount is not None:
        beta=rat(discount);need(0<beta<1,'discount');v=linear_solve([[Q(i==j)-beta*x for j,x in enumerate(row)] for i,row in enumerate(P)],stage);disc=(1-beta)*dot(mu,v)
    return dict(limit_risk=avg,average_stage_risk=stage_gain,discounted_stage_risk=disc,gain_law=sorted(law.items()),world_gains=[dot(mu,g) for g in gains],states=n,value=v)

def fixed_summary(job):
    r=fixed_result(dyn_spec(job['model']),job['law'],job['objective'],job['threshold'],job['discount']);return dict(r,certificates=1,exact=1)

def row_lp(data,v,i,sense):
    T,A,b,S,mu,J,R=data;return ([sense*v[j] for j in J[i]],A,b,[],[])

def dynamic_summary(job):
    data=dyn_spec(job['model']);T,A,b,S,mu,J,R=data;beta=rat(job['discount']);u=rat(job['threshold']);need(0<beta<1 and -1<=u<=1,'dynamic contract');stage=[payoff(r,job['objective'],u) for r in R];laws=job['laws'];need(1<=len(laws)<=64,'law menu');vals=[fixed_result(data,p,job['objective'],u,beta)['discounted_stage_risk'] for p in laws];out={};total=0;exact=0
    for name,sign in [('minimum',ONE),('maximum',-ONE)]:
        c=job[name];v=list(map(rat,c['value']));need(len(v)==len(S) and len(c['rows'])==len(S),'Bellman coverage');ds=[];us=[]
        for i,w in enumerate(c['rows']):
            l,h=lpcheck(row_lp(data,v,i,sign),w);exact+=int(l==h);ds.append(sign*stage[i]+beta*l-v[i]*sign);us.append(sign*stage[i]+beta*h-v[i]*sign)
        # Solve minimum of signed reward; shift rational vector for global lower bound.
        D=sign*(1-beta)*dot(mu,v)+min(ds);U=sign*(1-beta)*dot(mu,v)+max(us)
        # feasible stationary menu provides opposite bound for fixed iid class.
        if sign==ONE:bounds=[max(min(stage),D),min(vals)];rect=[max(min(stage),D),min(max(stage),U)]
        else:bounds=[max(vals),min(max(stage),-D)];rect=[max(min(stage),-U),min(max(stage),-D)]
        need(bounds[0]<=bounds[1] and rect[0]<=rect[1],'dynamic bound ordering');out[name]=dict(fixed_iid_bounds=bounds,adaptive_rectangular_bounds=rect);total+=len(S)+2;exact+=int(bounds[0]==bounds[1])+int(rect[0]==rect[1])
    return dict(out,menu_values=vals,certificates=total,exact=exact)

def game_data(raw):
    # A single response-function law chosen before the private decision lottery.
    T,A,b,E,t,_=spec(raw['marginals'],raw['constraints']);G=[list(map(rat,r)) for r in raw['loss_matrix']];need(1<=len(G)<=64 and all(len(r)==len(T) for r in G),'decision loss matrix');return T,A+E,b+t,G

def game_summary(job):
    T,A,b,G=game_data(job['model']);w=simplex(job['weights'],len(G));p=feasible_law(A,b,job['prior'],len(T));c=[-sum(wi*r[j] for wi,r in zip(w,G)) for j in range(len(T))];L,U=lpcheck((c,A,b,[],[]),job['upper']);D=min(dot(p,r) for r in G);need(D<=-L,'game bounds');return dict(bounds=[D,-L],weights=w,prior=p,certificates=1,exact=int(D==-L))

def discounted_value(data,p,stage,beta):
    P=induced(data,p);n=len(P);v=linear_solve([[Q(i==j)-beta*x for j,x in enumerate(row)] for i,row in enumerate(P)],stage);return (1-beta)*dot(data[4],v)

def affine(A,b):
    n=len(A[0]);M=[list(r)+[v] for r,v in zip(A,b)];piv=[];k=0
    for j in range(n):
        i=next((i for i in range(k,len(M)) if M[i][j]),None)
        if i is None:continue
        M[k],M[i]=M[i],M[k];z=M[k][j];M[k]=[x/z for x in M[k]]
        for i in range(len(M)):
            if i!=k and M[i][j]:z=M[i][j];M[i]=[a-z*b for a,b in zip(M[i],M[k])]
        piv.append(j);k+=1
    need(all(not any(r[:-1]) and r[-1]==0 for r in M[k:]),'inconsistent affine constraints');free=[j for j in range(n) if j not in piv];a=[Z]*n;B=[[Q(i==j) for j in free] for i in range(n)]
    for i,j in enumerate(piv):a[j]=M[i][-1];B[j]=[-M[i][t] for t in free]
    return free,a,B

def cover_data(raw,depth):
    data=dyn_spec(raw);T,A,b,S,mu,J,R=data;need(len(T)<=32 and type(depth)is int and 0<=depth<=8,'global cover resource limit');free,a,B=affine(A,b);need(len(free)<=8,'affine dimension limit');m=raw['marginals'];box=[(Z,min(rat(m[i][x]) for i,x in enumerate(T[j]))) for j in free];boxes=[box]
    for _ in range(depth):
        nxt=[]
        for box in boxes:
            if not box or all(l==h for l,h in box):nxt.append(box);continue
            j=max(range(len(box)),key=lambda i:box[i][1]-box[i][0]);l,h=box[j];mid=(l+h)/2;nxt.extend([box[:j]+[(l,mid)]+box[j+1:],box[:j]+[(mid,h)]+box[j+1:]])
        boxes=nxt
    need(len(boxes)*len(S)**3<=8_000_000,'global cover evaluation limit');return data,free,a,B,boxes

def cell_lp(data,free,box):
    T,A,b,*_=data;n=len(T);B=[];d=[]
    for j,(l,h) in zip(free,box):B.extend([[Q(i==j) for i in range(n)]+[-ONE],[-Q(i==j) for i in range(n)]+[-ONE]]);d.extend([h,-l])
    return ([Z]*n+[ONE],[r+[Z] for r in A],b,B,d)

def global_summary(job):
    raw=job['model'];data,free,a,B,boxes=cover_data(raw,job['depth']);beta=rat(job['discount']);u=rat(job['threshold']);need(0<beta<1 and -1<=u<=1,'global discounted contract');stage=[payoff(r,job['objective'],u) for r in data[-1]];span=max(stage)-min(stage);checks=job['checks'];need(len(checks)==len(boxes),'cover completeness');L=[];U=[];values=[];empty=0;exact=0;max_error=Z
    for box,c in zip(boxes,checks):
        l,h=lpcheck(cell_lp(data,free,box),c);exact+=int(l==h)
        if l>0:empty+=1;continue
        p=list(map(rat,c['x'][:-1]));v=discounted_value(data,p,stage,beta);values.append(v);distance=Z
        for i,(offset,row) in enumerate(zip(a,B)):
            lo=max(Z,offset+sum(min(w*l,w*h) for w,(l,h) in zip(row,box)));hi=min(ONE,offset+sum(max(w*l,w*h) for w,(l,h) in zip(row,box)));distance+=max(abs(lo-p[i]),abs(hi-p[i]))
        e=min(ONE,distance/2);err=span*beta*e/(1-beta+beta*e);max_error=max(max_error,err);L.append(max(min(stage),v-err));U.append(min(max(stage),v+err))
    need(values,'no feasible cells');mn=[min(L),min(values)];mx=[max(values),max(U)];need(mn[0]<=mn[1] and mx[0]<=mx[1],'cover bounds');return dict(minimum=mn,maximum=mx,affine_dimension=len(free),cells=len(boxes),excluded_cells=empty,max_cell_error=max_error,certificates=len(boxes)+2,exact=exact+int(mn[0]==mn[1])+int(mx[0]==mx[1]))

def persistent_lp(raw,objective,threshold,discount,criterion):
    data=dyn_spec(raw);T,A,b,S,mu,J,R=data;u=rat(threshold);need(-1<=u<=1 and criterion in ('limit','average_stage','discounted_stage'),'persistent criterion');beta=None if discount is None else rat(discount);need(criterion!='discounted_stage' or beta is not None and 0<beta<1,'discount');need(len(T)*len(S)**2<=32768,'persistent work limit');stage=[payoff(r,objective,u) for r in R];vals=[]
    # Each response table is sampled once. Deterministic trajectories reach cycles.
    for f in range(len(T)):
        total=Z
        for x,p in enumerate(mu):
            if not p:continue
            path=[];seen={};y=x
            while y not in seen:seen[y]=len(path);path.append(y);y=J[y][f]
            k=seen[y];cyc=path[k:];n=len(cyc)
            if criterion=='limit':v=payoff([sum(R[s][i] for s in cyc)/n for i in range(len(R[0]))],objective,u)
            elif criterion=='average_stage':v=sum(stage[s] for s in cyc)/n
            else:v=(1-beta)*(sum(beta**t*stage[s] for t,s in enumerate(path[:k]))+beta**k*sum(beta**t*stage[s] for t,s in enumerate(cyc))/(1-beta**n))
            total+=p*v
        vals.append(total)
    return vals,A,b,[],[]

def persistent_summary(job):
    P=persistent_lp(job['model'],job['objective'],job['threshold'],job['discount'],job['criterion']);c,A,b,B,d=P;l=lpcheck(P,job['minimum']);h=lpcheck(([-x for x in c],A,b,B,d),job['maximum']);return dict(minimum=l,maximum=[-h[1],-h[0]],criterion=job['criterion'],type_values=c,certificates=2,exact=int(l[0]==l[1])+int(h[0]==h[1]))

def endogenous_model(models,rule,controllers,initial_mode='shared_physical'):
    from .infinite_endogenous_contract import regimes,rule_data,controller_data
    ms=regimes(models);w,C,D=rule_data(ms,rule);n=ms[0]['n_states'];need(2<=len(controllers)<=6 and initial_mode in ('shared_physical','independent'),'endogenous worlds / initial mode')
    def one(p):need(ONE in p,'adapter requires deterministic controller and rule');return p.index(ONE)
    k0=one(w);C={k:one(v) for k,v in C.items()};D={k:one(v) for k,v in D.items()};info=rule['state_information'];post=rule['timing']=='post';keys=[];marg=[];W=[];I=[]
    for c in controllers:
        j0,U,V=controller_data(ms,c);U=list(map(one,U));V=[[[one(p) for p in row] for row in a] for a in V];states=[(x,j0,k0) for x,p in enumerate(ms[0]['initial']) if p];ix={s:i for i,s in enumerate(states)};start=dict(ix);contexts=[];trans=[];loss=[]
        for x,j,k in states:
            a=U[j];i=C[k,x if info else 0,a if post else 0];key=(i,x,a);row=ms[i]['rows'][a*n+x];pos=[z for z,p in enumerate(row) if p];p=[row[z] for z in pos];need(len(p)<=8,'positive output limit')
            if key not in keys:keys.append(key);marg.append(p)
            contexts.append(keys.index(key));loss.append(ms[i]['losses'][a][x]);dest=[]
            for z in pos:
                o,y=divmod(z,n);s=(y,V[j][a][o],D[k,x if info else 0,a,i,o,y if info else 0]);
                if s not in ix:ix[s]=len(states);states.append(s);need(len(states)<=16,'reachable world limit')
                dest.append(ix[s])
            trans.append(dest)
        W.append(dict(contexts=contexts,next=trans,losses=loss));I.append([start.get((x,j0,k0)) for x in range(n)])
    dims=[len(w['contexts']) for w in W];need(prod(dims)<=64,'joint state limit');S=list(product(*(range(n) for n in dims)));ids={s:i for i,s in enumerate(S)};mu=[Z]*len(S);p=ms[0]['initial']
    if initial_mode=='shared_physical':
        for x,q in enumerate(p):
            if q:mu[ids[tuple(row[x] for row in I)]]+=q
    else:
        for xs in product(*([i for i,q in enumerate(p) if q] for _ in W)):mu[ids[tuple(row[x] for row,x in zip(I,xs))]]+=prod(p[x] for x in xs)
    raw=dict(marginals=marg,worlds=W,initial=mu,constraints=None);dyn_spec(raw);return raw,keys

def endogenous_summary(job):
    raw,keys=endogenous_model(**job['model']);inner=job['inner'];need(inner['kind'] in ('structural_fixed','structural_dynamic_bounds','structural_global_discounted','structural_persistent_bounds','structural_global_average') and canonical(inner['model'])==canonical(raw),'endogenous structural binding');r=verify(inner) if inner['kind']!='structural_global_average' else __import__('mobs.global_average_contract',fromlist=['verify']).verify(inner);return dict(context_keys=keys,analysis=inner['kind'],result=r,certificates=r['certificates'],exact=r['exact'])

def verify(job):
    k=job['kind'];need(k in KINDS,'structural kind');f={'structural_audit':lambda j:audit_summary(j['model'],j['certificate']),'structural_profile':profile_summary,'structural_bounds':bounds_summary,'structural_cvar':cvar_summary,'structural_fixed':fixed_summary,'structural_dynamic_bounds':dynamic_summary,'structural_game':game_summary,'structural_global_discounted':global_summary,'structural_persistent_bounds':persistent_summary,'structural_endogenous':endogenous_summary};r=f[k](job);need(canonical(r)==canonical(job['summary']),'structural summary mismatch');return r
