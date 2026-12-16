"""Finite controlled hidden-model identification, exact rational contracts.

Model identity is persistent and hidden; logged actions are common predictable
choices. Decisions operate on observable histories, not augmented states.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from .protocol import need,canonical
from .adaptive_contract import rat
from .infinite_contract import contract,multiply
from .learning_contract import catalog,identifiability
from .verify_expected import policy_values,evaluate


def normalize(models,initial,g=None,s=None):
    I=list(map(rat,initial));n=len(I)
    need(1<=n<=8 and min(I)>=0 and sum(I)==1,'initial probability')
    g=[Q(0)]*n if g is None else list(map(rat,g));s=[Q(1)]*n if s is None else list(map(rat,s))
    need(len(g)==len(s)==n and min(s)>0,'target/scale dimensions')
    need(isinstance(models,list) and 1<=len(models)<=16,'model catalog limit')
    A=[contract(B,g,s,[I],0,0,1,None)[0] for B in models];base=A[0]
    need(all(list(B)==list(base) and all(list(B[a]['outcomes'])==list(base[a]['outcomes']) and B[a]['cost']==base[a]['cost'] for a in base) for B in A),'common observation and action structure required')
    return A,I,g,s


def posterior(A,I,g,s,episodes,alpha):
    # The previous learning contract retains all prefix confidence tests.
    # It disallows duplicate models. Distinct observationally equivalent models are allowed.
    _,_,_,_,trace,keep=catalog(A,g,s,I,episodes,alpha)
    L=[Q(1)]*len(A);w=[I[:] for _ in A]
    for ep in episodes:
        w=[[l*x for x in I] for l in L]
        for a,o in ep:w=[multiply(v,B[a]['outcomes'][o]) for v,B in zip(w,A)]
        L=[sum(v) for v in w]
    return trace,keep,L,[([v/l for v in z] if l else None) for z,l in zip(w,L)]


def prepare_active(models,initial,*,g=None,s=None,episodes=None,alpha='1/20',horizon=1,allow_stop=True,path_budget=None,expected_budget=None,identification_weight=1,recovery_weight=0,gamma=0,compare_open_loop=False,profile=False):
    A,I,g,s=normalize(models,initial,g,s);alpha=rat(alpha);need(0<alpha<1,'alpha');episodes=[] if episodes is None else episodes
    need(type(horizon)is int and 0<=horizon<=6 and type(allow_stop)is bool and type(compare_open_loop)is bool and type(profile)is bool,'active planning parameters')
    need(len(A)*len(I)<=64,'augmented state limit');need(not profile or len(A)<=6,'profile limit')
    wi,wr,ga=map(rat,(identification_weight,recovery_weight,gamma));need(min(wi,wr,ga)>=0,'nonnegative loss weights')
    P=None if path_budget is None else rat(path_budget);need(P is None or P>=0,'path budget')
    E=[horizon*max(v['cost'] for v in A[0].values())]*len(A) if expected_budget is None else ([rat(expected_budget)]*len(A) if not isinstance(expected_budget,list) else list(map(rat,expected_budget)))
    need(len(E)==len(A) and min(E)>=0,'expected budget')
    trace,keep,L,post=posterior(A,I,g,s,episodes,alpha)
    spec=dict(models=A,initial=I,g=g,s=s,episodes=episodes,alpha=alpha,horizon=horizon,allow_stop=allow_stop,path_budget=P,expected_budget=E,identification_weight=wi,recovery_weight=wr,gamma=ga,compare_open_loop=compare_open_loop,profile=profile)
    return spec,trace,keep,L,post


def tree_model(spec,keep,post,J,fixed=False,component='combined'):
    """Return generic sequence-form model, observable node labels. None = structural infeasibility.
    Fixed schedules are committed before any new observation; terminal decoder remains adaptive.
    All models in keep remain in the decision alphabet even for restricted J.
    """
    A=spec['models'];g=spec['g'];s=spec['s'];n=len(g);q=len(keep);N=n*q;H=spec['horizon'];base=A[keep[0]];B=[spec['expected_budget'][j] for j in J];P=spec['path_budget'];stop=spec['allow_stop'];wi=spec['identification_weight'];wr=spec['recovery_weight'];ga=spec['gamma'];zero=[Q(0)]*N
    I=[[post[j][x] if j==m else Q(0) for m in keep for x in range(n)] for j in J]
    # Component evaluation must preserve exactly the same choices as combined.
    labels=keep if wi else [keep[0]];targets=sorted(set(g)) if wr else [g[0]]
    terminals=[];terminal_labels=[]
    for label in labels:
        for d in targets:
            r=[(wi*int(m!=label)+wr*abs(d-g[x])/s[x] if component=='combined' else Q(int(m!=label)) if component=='identification' else abs(d-g[x])/s[x]) for m in keep for x in range(n)]
            terminals.append((r,zero,[]));terminal_labels.append(dict(stop=label,estimate=d))
    matrices={a:{o:[[A[m][a]['outcomes'][o][x][y] if m==l else Q(0) for l in keep for y in range(n)] for m in keep for x in range(n)] for o in v['outcomes']} for a,v in base.items()}
    nodes=[];info=[];cells=0
    def new(hist):
        need(len(nodes)<3000,'active experiment node limit');j=len(nodes);nodes.append([]);info.append(dict(history=hist,choices=[]));return j
    def choice(j,label,r,c,ch):
        nonlocal cells
        cells+=N*(2+N*len(ch));need(cells<=4000000,'active experiment cell limit');nodes[j].append((r,c,ch));info[j]['choices'].append(label)
    mincost=min(v['cost'] for v in base.values())
    def build(t,cost,hist,schedule=None):
        j=new(hist);end=(t==H if schedule is None else t==len(schedule));canstop=end or (stop and schedule is None)
        if canstop:
            for label,(r,c,ch) in zip(terminal_labels,terminals):choice(j,label,r,c,ch)
        if not end:
            for a in (list(base) if schedule is None else [schedule[t]]):
                c=base[a]['cost'];future=0 if stop or schedule is not None else (H-t-1)*mincost
                if P is not None and cost+c+future>P:continue
                ch=[(M,build(t+1,cost+c,hist+[[a,o]],schedule)) for o,M in matrices[a].items()]
                choice(j,dict(action=a),[ga*c if component=='combined' else Q(0)]*N,[c]*N,ch)
        need(bool(nodes[j]),'empty experiment node');return j
    if not fixed:
        if P is not None and not stop and H*mincost>P:return None,None
        build(0,Q(0),[])
    else:
        count=sum(len(base)**t for t in (range(H+1) if stop else [H]));need(count<=128,'schedule count limit');schedules=[z for t in (range(H+1) if stop else [H]) for z in product(base,repeat=t) if P is None or sum(base[a]['cost'] for a in z)<=P]
        if not schedules:return None,None
        j=new([]);identity=[[Q(int(x==y)) for y in range(N)] for x in range(N)]
        for z in schedules:choice(j,dict(schedule=list(z)),zero,zero,[(identity,build(0,Q(0),[dict(schedule=list(z))],z))])
    return (nodes,I,B,Q(1),None,Q(0),Q(0)),info


def evaluate_active(spec,keep,post,J,c,fixed=False):
    model,info=tree_model(spec,keep,post,J,fixed)
    if model is None:need(c is None,'structural infeasibility certificate');return dict(status='infeasible',bounds=None,certificates=0,exact=0)
    v=evaluate(model,c);need(canonical(v)==canonical(c['evaluation']),'active certificate evaluation mismatch')
    out=v|dict(certificates=1,exact=int(v['status']=='optimal'))
    if c['mode']=='risk':
        pp=c['policy'];out['first_decision']=[dict(choice=x,probability=rat(y)) for x,y in zip(info[0]['choices'],pp[0]) if rat(y)]
        for component,w in [('identification',spec['identification_weight']),('recovery',spec['recovery_weight'])]:
            if w:
                cm,_=tree_model(spec,keep,post,J,fixed,component);out[component+'_risk']=policy_values(cm,pp)[0]
    return out


def word_law(A,I,word):
    w={():I}
    for a in word:
        w={h+(o,):multiply(v,M) for h,v in w.items() for o,M in A[a]['outcomes'].items()}
    return {h:sum(v) for h,v in w.items()}


def design_data(models,initial,words,alpha):
    A,I,_,_=normalize(models,initial);alpha=rat(alpha);need(0<alpha<1 and len(A)>=2,'design confidence/catalog')
    need(isinstance(words,list) and 1<=len(words)<=128,'experiment menu limit');base=A[0];need(all(isinstance(w,list) and 1<=len(w)<=8 and all(a in base for a in w) for w in words),'experiment word')
    need(len(set(map(tuple,words)))==len(words),'duplicate experiment');need(sum(__import__('math').prod(len(base[a]['outcomes']) for a in w) for w in words)*len(A)<=100000,'word outcome limit')
    pairs=list(combinations(range(len(A)),2));laws=[[word_law(B,I,w) for B in A] for w in words]
    T=[[sum(abs(L[i][h]-L[j][h]) for h in L[i])/2 for L in laws] for i,j in pairs]
    return A,I,alpha,pairs,T


def design_summary(o):
    need(set(o)=={'kind','model','weights','prior','summary'},'design fields');m=o['model'];need(set(m)=={'models','initial','words','alpha'},'design model fields');A,I,a,pairs,T=design_data(**m)
    p=list(map(rat,o['weights']));l=list(map(rat,o['prior']));need(len(p)==len(m['words']) and len(l)==len(pairs) and min(p+l)>=0 and sum(p)==sum(l)==1,'design simplexes')
    D=min(sum(x*y for x,y in zip(row,p)) for row in T);U=max(sum(l[i]*T[i][j] for i in range(len(l))) for j in range(len(p)));need(D<=U,'design dual contradiction')
    # For iid reset experiments with public sampled word, MLE error <= (q-1)*(1-D^2/2)^N.
    # Rational sufficient N via Bernoulli blocks: (1-u)^ceil(1/u)<=1/2.
    # Sharpen via integer powers of the exact rational bound for moderate N.
    u=D*D/2;N=None
    if u:
        block=(u.denominator+u.numerator-1)//u.numerator;b=0
        while Q(len(A)-1,2**b)>a:b+=1
        N=block*b
    return dict(status='optimal' if D==U else 'interval',bounds=[D,U],pairs=[list(x) for x in pairs],pair_tv=T,weighted_pair_tv=[sum(x*y for x,y in zip(row,p)) for row in T],sufficient_iid_episodes=N,coverage=1-a,certificates=1,exact=int(D==U),equivalence=identifiability(A,I,list(range(len(A)))))
