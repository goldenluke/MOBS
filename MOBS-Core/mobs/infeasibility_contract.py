"""Solver-free Positivstellensatz checker; optional separate CAD replay.
All identity checks use rational coefficient arithmetic. No solver status is evidence.
"""
from fractions import Fraction as Q
from itertools import combinations
from .protocol import need, canonical
from .adaptive_contract import rat
from .exact_real_contract import poly, ser, const, var, plus, times, scale, atom, conj, compile_formula
KINDS={'infeasibility_certificate','infeasibility_bound','infeasibility_profile','infeasibility_dynamic'}
NEG={'eq':'ne','ne':'eq','ge':'lt','gt':'le','le':'gt','lt':'ge'}
MAX_BRANCHES=128
MAX_ATOMS=128

def dnf(d,f):
    need(type(d)is int and 1<=d<=32,'dimension 1..32')
    compile_formula(f,[f'x{i}' for i in range(d)])
    def visit(n,neg=False):
        op=n['op']
        if op in ('true','false'):return [[]] if (op=='true')!=neg else []
        if op=='atom':return [[(poly(n['poly'],d),NEG[n['relation']] if neg else n['relation'])]]
        if op=='not':return visit(n['arg'],not neg)
        if op=='implies':return visit({'op':'or','args':[{'op':'not','arg':n['args'][0]},n['args'][1]]},neg)
        isand=(op=='and')!=neg;out=[[]] if isand else []
        for a in n['args']:
            b=visit(a,neg)
            need((len(out)*len(b) if isand else len(out)+len(b))<=MAX_BRANCHES,'DNF branch cap')
            out=[i+j for i in out for j in b] if isand else out+b
            need(all(len(i)<=MAX_ATOMS for i in out),'DNF atom cap')
        return out
    return visit(f)

def normalize(d,branch):
    """Equisatisfiable lift: g>0 iff exists s:g*s^2=1; g!=0 iff g*s=1."""
    n=d+sum(r in ('gt','lt','ne') for p,r in branch);need(n<=64,'lifted dimension cap')
    G=[];H=[];i=d
    for p,r in branch:
        p={k+(0,)*(n-d):c for k,c in p.items()}
        if r in ('lt','le'):p=scale(p,-1);r={'lt':'gt','le':'ge'}[r]
        if r=='ge':G.append(p)
        elif r=='eq':H.append(p)
        else:
            s=var(n,i);i+=1
            H.append(plus(times(p,times(s,s) if r=='gt' else s),const(n,-1)))
    return n,G,H

def degree(p):return max(map(sum,p),default=0)

def gram_poly(raw,n):
    """Exact LDL-style Schur complements; zero pivots require zero row."""
    need(isinstance(raw,dict) and set(raw)=={'basis','matrix'},'Gram fields')
    B=raw['basis'];M=raw['matrix'];need(isinstance(B,list) and 1<=len(B)<=64 and isinstance(M,list) and len(M)==len(B),'Gram dimension')
    B=[poly(p,n) for p in B];k=len(B)
    need(all(isinstance(r,list) and len(r)==k for r in M),'Gram shape')
    A=[list(map(rat,r)) for r in M];need(all(A[i][j]==A[j][i] for i in range(k) for j in range(k)),'Gram symmetry')
    S=[r[:] for r in A]
    for i in range(k):
        v=S[i][i];need(v>=0,'Gram negative pivot')
        if not v:need(all(S[i][j]==0 for j in range(i+1,k)),'Gram zero pivot nonzero row');continue
        for j in range(i+1,k):
            for l in range(i+1,k):S[j][l]-=S[i][j]*S[i][l]/v
    p={}
    for i in range(k):
        for j in range(k):
            if A[i][j]:p=plus(p,times(B[i],B[j]),A[i][j])
    return p

def check_identity(n,G,H,proof):
    need(isinstance(proof,dict) and set(proof)=={'sos','ideal','gram'},'identity fields')
    need(all(isinstance(proof[k],list) for k in proof) and sum(map(len,proof.values()))<=4096,'proof terms cap')
    def product(ids):
        need(isinstance(ids,list) and len(ids)<=64 and all(type(j)is int and 0<=j<len(G) for j in ids),'inequality indices')
        p=const(n,1)
        for j in ids:p=times(p,G[j])
        return p
    total={}
    for t in proof['sos']:
        need(isinstance(t,dict) and set(t)=={'weight','square','factors'},'square fields');w=rat(t['weight']);need(w>=0,'negative square weight');s=poly(t['square'],n);total=plus(total,times(times(s,s),product(t['factors'])),w)
    for t in proof['gram']:
        need(isinstance(t,dict) and set(t)=={'gram','factors'},'Gram term fields');total=plus(total,times(gram_poly(t['gram'],n),product(t['factors'])))
    for t in proof['ideal']:
        need(isinstance(t,dict) and set(t)=={'index','multiplier'},'ideal fields');j=t['index'];need(type(j)is int and 0<=j<len(H),'equality index');total=plus(total,times(poly(t['multiplier'],n),H[j]))
    need(total==const(n,-1),'identity must equal -1 exactly')
    return True

def model(dimension,formula,quantifiers=None):
    need(type(dimension)is int and 1<=dimension<=32,'dimension 1..32');compile_formula(formula,[f'x{i}' for i in range(dimension)])
    if quantifiers is None:quantifiers=[dict(kind='exists',variables=list(range(dimension)))];
    need(isinstance(quantifiers,list) and bool(quantifiers),'quantifier blocks');seen=[]
    for q in quantifiers:
        need(isinstance(q,dict) and set(q)=={'kind','variables'} and q['kind'] in ('exists','forall') and isinstance(q['variables'],list) and q['variables'],'quantifier block');need(all(type(j)is int and 0<=j<dimension for j in q['variables']),'quantifier index');seen+=q['variables']
    need(sorted(seen)==list(range(dimension)),'closed formula required')
    return dict(dimension=dimension,formula=formula,quantifiers=quantifiers)

def identity_branches(m):
    if all(q['kind']=='exists' for q in m['quantifiers']):return dnf(m['dimension'],m['formula']),'false'
    if all(q['kind']=='forall' for q in m['quantifiers']):return dnf(m['dimension'],{'op':'not','arg':m['formula']}),'true'
    return None,None

def evaluate(d,f,point):
    need(isinstance(point,list) and len(point)==d,'witness dimension');x=list(map(rat,point))
    def go(n):
        o=n['op']
        if o=='atom':
            from math import prod
            v=sum(c*prod(a**e for a,e in zip(x,k)) for k,c in poly(n['poly'],d).items());return {'eq':v==0,'ne':v!=0,'ge':v>=0,'gt':v>0,'le':v<=0,'lt':v<0}[n['relation']]
        if o in ('true','false'):return o=='true'
        if o=='not':return not go(n['arg'])
        if o=='and':return all(go(a) for a in n['args'])
        if o=='or':return any(go(a) for a in n['args'])
        return not go(n['args'][0]) or go(n['args'][1])
    return go(f)

def check(m,c):
    need(canonical(m)==canonical(model(**m)),'model normalization');need(isinstance(c,dict) and 'method' in c,'certificate type')
    method=c['method'];truth=None;covered=0;branches=None
    if method=='identity':
        need(set(c)=={'method','branches'},'identity certificate fields');B,target=identity_branches(m);need(B is not None and isinstance(c['branches'],list) and len(B)==len(c['branches']),'complete branch coverage');branches=len(B)
        for b,p in zip(B,c['branches']):
            if p is not None:check_identity(*normalize(m['dimension'],b),p);covered+=1
        if covered==branches:truth=target=='true'
    elif method=='witness':
        need(set(c)=={'method','point'},'witness fields');kinds={q['kind'] for q in m['quantifiers']};need(len(kinds)==1,'witness requires homogeneous quantifiers');truth=evaluate(m['dimension'],m['formula'],c['point']);need(truth==('exists' in kinds),'invalid rational witness')
    elif method=='cad':
        from .cad_contract import verify as cad_verify, raw_eliminate
        j=c['job'];need(set(c)=={'method','job'} and j['kind']=='cad_eliminate','CAD refutation kind');need(canonical(j['model'])==canonical(raw_eliminate(**m,limits=j['model']['limits'])),'CAD model binding');r=cad_verify(j);truth=r['truth']
    else:need(method=='unknown' and set(c)=={'method'},'unknown certificate')
    return dict(status='unknown' if truth is None else 'true' if truth else 'false',truth=truth,method=method,branches=branches,refuted_branches=covered,certificates=1,exact=int(truth is not None))

def bound_value(bound):
    if isinstance(bound,dict):
        from .exact_real_backend import isolate
        isolate(bound,16)
        return bound
    return rat(bound)

def bound_model(dimension,domain,objective,bound,sense='min',strict=False):
    need(sense in ('min','max') and type(strict)is bool,'bound contract');model(dimension,domain);p=poly(objective,dimension)
    relation=('le' if strict else 'lt') if sense=='min' else ('ge' if strict else 'gt')
    if not isinstance(bound,dict):return model(dimension,conj(domain,atom(plus(p,const(dimension,-rat(bound))),relation)))
    # Root isolation relies only on rational Sturm arithmetic, not decision by Z3.
    from .exact_real_backend import isolate
    l,u=isolate(bound,16)
    if l==u:return model(dimension,conj(domain,atom(plus(p,const(dimension,-l)),relation)))
    n=dimension+1;b=var(n,dimension)
    def lift(f):
        if f['op']=='atom':return dict(f,poly=ser({k+(0,):v for k,v in poly(f['poly'],dimension).items()}))
        if f['op']=='not':return dict(f,arg=lift(f['arg']))
        if 'args' in f:return dict(f,args=[lift(a) for a in f['args']])
        return f
    root={(0,)*dimension+(i,):rat(c) for i,c in enumerate(bound['polynomial']) if rat(c)}
    p={k+(0,):v for k,v in p.items()}
    return model(n,conj(lift(domain),atom(root),atom(plus(b,const(n,-l)),'gt'),atom(plus(const(n,u),b,-1),'gt'),atom(plus(p,b,-1),relation)))

def profile_summary(m,checks):
    cs=m['constraints'];need(isinstance(cs,list) and 1<=len(cs)<=6,'profile size');i=0;levels=[];count=exact=0
    for k in range(1,len(cs)+1):
        truths=[]
        for J in combinations(range(len(cs)),k):
            need(i<len(checks),'missing profile proof');j=checks[i];i+=1;need(j['kind']=='infeasibility_certificate' and canonical(j['model'])==canonical(model(m['dimension'],conj(m['domain'],*(cs[j] for j in J)))),'profile binding');r=verify(j);truths.append(r['truth']);count+=1;exact+=r['exact']
        levels.append('incompatible' if False in truths else 'compatible' if all(t is True for t in truths) else 'unknown')
    need(i==len(checks),'extra profile proof');return dict(levels=levels,critical_order=next((i+1 for i,t in enumerate(levels) if t=='incompatible' and all(x=='compatible' for x in levels[:i])),None),certificates=count,exact=exact)

def verify(j):
    k=j['kind'];m=j['model'];need(k in KINDS,'infeasibility kind')
    if k=='infeasibility_certificate':r=check(m,j['certificate'])
    elif k=='infeasibility_bound':
        inner=j['inner'];need(inner['kind']=='infeasibility_certificate' and canonical(inner['model'])==canonical(bound_model(**m)),'bound model binding');r=verify(inner);r=dict(r,bound_certified=r['truth'] is False,bound=bound_value(m['bound']),sense=m['sense'],strict=m['strict'])
    elif k=='infeasibility_profile':r=profile_summary(m,j['checks'])
    else:
        from .exact_dynamic_contract import compile_problem
        d,f,_,_=compile_problem(m,'feasibility');inner=j['inner'];need(inner['kind']=='infeasibility_certificate' and canonical(inner['model'])==canonical(model(d,f)),'dynamic model binding');r=verify(inner)
    need(canonical(r)==canonical(j['summary']),'infeasibility summary mismatch');return r
