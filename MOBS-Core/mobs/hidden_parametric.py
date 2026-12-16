"""Polynomial hidden-state likelihoods and anytime confidence sets.

Bernstein control kernels are stochastic, and parameters persist across episodes.
No hidden state labels are used. The verifier uses only rational arithmetic.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod,comb
from .protocol import need,canonical
from .adaptive_contract import rat
from .active_learning_contract import normalize
from .multidimensional_contract import (const,add,mul,evaluate,degree,serialize,parse_poly,feasible,basis,tensor_bernstein,tensor_split,envelope,MAX_TENSOR,prepare_multi,tensor_weights,indices)
from .learning_contract import finite_tree


def prepare(models,initial,degrees,*,episodes=None,alpha='1/20',constraints=None,reference_points=None,seeds=None,splits=64,tol='1/1000000',plan=None):
    A,I,_,_=normalize(models,initial);alpha=rat(alpha);tol=rat(tol)
    need(isinstance(degrees,list) and 1<=len(degrees)<=4 and all(type(j)is int and 0<=j<=4 for j in degrees),'parameter degrees');d=len(degrees);need(prod(j+1 for j in degrees)==len(A),'Bernstein control count');need(0<alpha<1 and tol>=0 and type(splits)is int and 0<=splits<=1024,'inference parameters')
    G=[parse_poly(p,d) for p in (constraints or [])];need(len(G)<=16,'domain constraints');base=A[0];episodes=[] if episodes is None else episodes
    need(isinstance(episodes,list) and len(episodes)<=32 and all(isinstance(ep,list) for ep in episodes),'episode log');T=sum(map(len,episodes));need(T<=32 and prod(T*j+1 for j in degrees)<=MAX_TENSOR,'likelihood tensor limit')
    for ep in episodes:
        need(all(isinstance(z,list) and len(z)==2 and z[0] in base and z[1] in base[z[0]]['outcomes'] for z in ep),'action/observation log')
    def points(P):
        need(isinstance(P,list) and 1<=len(P)<=16,'rational feasible points required');S=[tuple(map(rat,x)) for x in P];need(all(len(x)==d and feasible(x,G) for x in S) and len(set(S))==len(S),'point feasibility/duplicates');return S
    if seeds is None:seeds=[list(x) for x in [(Q(1,2),)*d]+list(product((Q(0),Q(1)),repeat=d)) if feasible(x,G)][:16]
    S=points(seeds);R=points(reference_points) if reference_points is not None else S
    if plan is not None:
        need(isinstance(plan,dict) and set(plan)<={'g','s','initial','horizon','allow_stop','expected_budget','path_budget','gamma','rounds','profile','tol','norm'} and 'g' in plan,'reset planning options');need(len(G)+T<=16 and all(T*j<=8 for j in degrees),'confidence constraints exceed planning limits')
    spec=dict(models=A,initial=I,degrees=degrees,episodes=episodes,alpha=alpha,constraints=[serialize(p) for p in G],reference_points=[list(x) for x in R],seeds=[list(x) for x in S],splits=splits,tol=tol,plan=plan)
    return spec,G,S,R


def forward(spec):
    d=len(spec['degrees']);A=spec['models'];n=len(spec['initial']);base=A[0];B=basis(spec['degrees']);P={}
    for a in base:
        for o in base[a]['outcomes']:
            P[a,o]=[[sum_poly([(b,M[a]['outcomes'][o][x][y]) for b,M in zip(B,A)]) for y in range(n)] for x in range(n)]
    L=const(d,1);w=[const(d,i) for i in spec['initial']];trace=[];R=[tuple(x) for x in spec['reference_points']];C=[]
    for e,ep in enumerate(spec['episodes']):
        w=[sum_poly([(L,i)]) for i in spec['initial']]
        for t,(a,o) in enumerate(ep):
            w=[sum_poly([(mul(w[x],P[a,o][x][y]),1) for x in range(n)]) for y in range(n)];L=sum_poly([(z,1) for z in w]);mix=sum(evaluate(L,x) for x in R)/len(R);C.append(add(dict(L),const(d,-spec['alpha']*mix)));trace.append(dict(episode=e,step=t,mixture=mix,likelihood=serialize(L)))
    return L,w,C,trace


def sum_poly(terms):
    p={}
    for f,c in terms:add(p,f,c)
    return p


def common_tensor(p,D):
    # Elevate to a common degree in each variable, using the exact power transform.
    need(prod(j+1 for j in D)<=MAX_TENSOR,'posterior tensor limit');B={k:p.get(k,Q(0)) for k in indices(D)}
    for j,n in enumerate(D):
        if n:B={k:sum(B[k[:j]+(i,)+k[j+1:]]*Q(comb(k[j],i),comb(n,i)) for i in range(k[j]+1)) for k in B}
    return D,B


def confidence_cover(L,w,G,S,splits,den_floor):
    """Outer cover, never declare empty from failure to find rational points.
    Bounds on posterior masses use joint numerator/denominator enclosures.
    """
    d=len(S[0]);n=len(w);ng=len(G);D=tuple(max(degree(p,d)[j] for p in [L]+w) for j in range(d));root=(tuple(Q(0) for _ in range(d)),tuple(Q(1) for _ in range(d)),[tensor_bernstein(p,d) for p in G]+[common_tensor(p,D) for p in [L]+w]);leaves=[];samples=set();excluded=0
    def sample(x):
        if feasible(x,G):samples.add(x)
    for x in S:sample(x)
    def insert(cell):
        nonlocal excluded
        l,u,ts=cell
        if any(max(b.values())<0 for _,b in ts[:ng]):excluded+=1;return
        for x in [tuple((a+b)/2 for a,b in zip(l,u))]+list(product(*zip(l,u))):sample(x)
        leaves.append(cell)
    insert(root);used=0
    active=[j for j in range(d) if any(t[0][j] for t in root[2])]
    for _ in range(splits):
        if not leaves or not active:break
        # Prefer ambiguous feasibility, then wide cells. Refine posterior intervals too.
        i=max(range(len(leaves)),key=lambda i:(any(min(b.values())<0 for _,b in leaves[i][2][:ng]),max(leaves[i][1][j]-leaves[i][0][j] for j in active),-i));l,u,ts=leaves.pop(i);j=max(active,key=lambda j:(u[j]-l[j],-j));mid=(l[j]+u[j])/2;left=[];right=[]
        for t in ts:
            a,b=tensor_split(t,j);left.append(a);right.append(b)
        insert((l,u[:j]+(mid,)+u[j+1:],left));insert((l[:j]+(mid,)+l[j+1:],u,right));used+=1
    if not leaves:return dict(status='empty_proven',parameter_bounds=None,posterior_bounds=None,seeds=[],boxes=0,excluded=excluded,splits=used)
    bounds=[[min(l[j] for l,u,ts in leaves),max(u[j] for l,u,ts in leaves)] for j in range(d)];pb=[]
    for x in range(n):
        intervals=[]
        for l,u,ts in leaves:
            DL=max(Q(0),den_floor,min(ts[ng][1].values()));DU=max(Q(0),max(ts[ng][1].values()));NL=max(Q(0),min(ts[ng+1+x][1].values()));NU=max(Q(0),max(ts[ng+1+x][1].values()))
            low=max(Q(0),NL/DU) if DU else Q(0);high=min(Q(1),NU/DL) if DL else Q(1)
            db=ts[ng][1];nb=ts[ng+1+x][1]
            # With nonnegative denominator Bernstein coefficients, a rational
            # Bernstein function is a convex combination of coefficient ratios.
            if all(v>=0 for v in db.values()) and all(db[k] or nb[k]==0 for k in db):
                ratios=[nb[k]/v for k,v in db.items() if v]
                if ratios:low=max(low,min(ratios));high=min(high,max(ratios))
            intervals.append((low,high))
        pb.append([min(a for a,b in intervals),max(b for a,b in intervals)])
    # Deterministic feasible representatives, best likelihood first.
    points=sorted(samples,key=lambda x:(-evaluate(L,x),x))[:16]
    return dict(status='confidence_set' if points else 'unresolved_nonemptiness',parameter_bounds=bounds,posterior_bounds=pb,seeds=[list(x) for x in points],boxes=len(leaves),excluded=excluded,splits=used)


def inference(spec,G,S,R):
    L,w,C,trace=forward(spec);mle=envelope(L,G,S,spec['splits'],spec['tol']);best=tuple(mle['theta']);p=mle['lower'];posterior=[evaluate(z,best)/p for z in w] if p else None
    # Every prefix constraint is kept; mixture fixed before observing data.
    floor=spec['alpha']*trace[-1]['mixture'] if trace else Q(1);cover=confidence_cover(L,w,G+C,S+[best],spec['splits'],floor)
    kernel,radii=kernel_bounds(spec,best,cover['parameter_bounds'])
    return dict(kernel_estimate=kernel,row_tv_radii=radii,coverage=1-spec['alpha'],coverage_mode='all_log_prefixes',likelihood=serialize(L),trace=trace,confidence_constraints=[serialize(p) for p in G+C],mle=dict(bounds=[p,mle['upper']],theta=list(best),posterior=posterior,status='optimal' if p==mle['upper'] else 'interval'),confidence=cover,model_misspecification_proven=mle['upper']==0,certificates=1,exact=int(p==mle['upper']))


def kernel_bounds(spec,theta,bounds):
    # Couple independent Bernoulli trials generating the tensor Bernstein index.
    # Maximal coupling of the index yields a row-TV bound times the row diameter.
    A=spec['models'];base=A[0];n=len(spec['initial']);w=tensor_weights(spec['degrees'],theta);r=[];K={}
    eta=None if bounds is None else 1-prod((1-max(abs(a-t),abs(b-t)))**d for (a,b),t,d in zip(bounds,theta,spec['degrees']))
    for a,v in base.items():
        O=list(v['outcomes']);K[a]=dict(cost=v['cost'],outcomes={o:[[sum(z*M[a]['outcomes'][o][x][y] for z,M in zip(w,A)) for y in range(n)] for x in range(n)] for o in O})
        for x in range(n):
            diameter=max(sum(abs(B[a]['outcomes'][o][x][y]-C[a]['outcomes'][o][x][y]) for o in O for y in range(n))/2 for B in A for C in A)
            r.append(dict(action=a,state=x,diameter=diameter,radius=None if eta is None else eta*diameter))
    return K,r


def plan_args(spec,r):
    P=spec['plan'];S=r['confidence']['seeds']
    if P is None or not S or r['model_misspecification_proven']:return None
    P=dict(P);g=P.pop('g');s=P.pop('s',None);H=P.pop('horizon',1);stop=P.pop('allow_stop',False);P.setdefault('initial',[spec['initial']]);P.setdefault('profile',False)
    return dict(trees=[finite_tree(A,H,stop) for A in spec['models']],g=[[x] for x in g],s=s,degrees=spec['degrees'],constraints=r['confidence_constraints'],seeds=S[:4],splits=spec['splits'],**P)


def summary(o):
    need(set(o)=={'kind','model','downstream','summary'},'parametric learning job fields');spec,G,S,R=prepare(**o['model']);need(canonical(spec)==canonical(o['model']),'parametric learning normalization');r=inference(spec,G,S,R);kw=plan_args(spec,r);job=o['downstream'];r['planning']=None
    if kw is None:need(job is None,'unexpected reset planning')
    else:
        from .verify import verify_job
        target=prepare_multi(**kw)[0];need(job is not None and job['kind']=='multidimensional_robust' and canonical(target)==canonical(job['model']),'reset plan confidence set mismatch');v=verify_job(job);r['planning']=v;r['certificates']+=v['certificates'];r['exact']+=v['exact']
    return r


def learn_hidden_parametric(models,initial,degrees,**kwargs):
    spec,G,S,R=prepare(models,initial,degrees,**kwargs);r=inference(spec,G,S,R);kw=plan_args(spec,r);job=None
    if kw is not None:
        from .multidimensional import multidimensional_robust
        job=multidimensional_robust(**kw)
    out=dict(kind='learn_hidden_parametric',model=spec,downstream=job,summary=None);out['summary']=summary(out);return out


def verify_hidden_parametric(o):
    r=summary(o);need(canonical(r)==canonical(o['summary']),'parametric learning summary mismatch');return r
