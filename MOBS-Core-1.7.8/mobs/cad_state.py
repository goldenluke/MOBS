"""Explicit, portable CAD continuation (full, partial and equational projection/lifting).
No Python stack, pickle or operation-prefix replay is required to resume.
Checkpoints are untrusted until cold state-machine replay succeeds.
"""
from copy import deepcopy
from fractions import Fraction as Q
from functools import cmp_to_key
from itertools import combinations
from pathlib import Path
import os, tempfile
from .protocol import canonical, json_read, need, MAX_BYTES
from .cad_checkpoint import digest, normalized, checkpoint_model, validate_model
from .cad_core import CAD, CADLimit, encode
from .cad_contract import layout
from .partial_cad_contract import reorder
from .exact_real_contract import poly, conj, disj, ser
from .equational_cad_contract import EquationalCAD, ECNullification, guards

SCHEMA='mobs-cad-state-1'; KIND='cad_state_eliminate'; MAX_STEPS=1000000

def engine_id():
    import sympy
    return 'cad-state-v1/sympy-'+sympy.__version__

def state_model(*args,**kwargs):
    m=checkpoint_model(*args,**kwargs)
    need(m['route'] in ('integral','partial','equational') and m['acquisition'] is None,'explicit state supports integral, conventional partial and equational only')
    return m

def _model(m):
    validate_model(m);need(m['route'] in ('integral','partial','equational') and m['acquisition'] is None,'unsupported explicit state route')

def _seal(body):
    body=normalized(body);need(len(canonical(body).encode())<=MAX_BYTES-1024,'state byte cap');return body|{'sha256':digest(body)}

def _validate(cp):
    need(isinstance(cp,dict) and set(cp)=={'schema','engine','model','state','sha256'},'state fields')
    need(cp['schema']==SCHEMA and cp['engine']==engine_id(),'state engine mismatch')
    need(cp['sha256']==digest({k:v for k,v in cp.items() if k!='sha256'}),'state digest mismatch')
    _model(cp['model']);s=cp['state'];need(isinstance(s,dict) and set(s)=={'phase','steps','levels','work','stack_count','nullifications','degree_drops','atoms','atom_cursor','level','projection','frames','cells','free_cells','answer','result','equational'},'state payload fields')
    d=cp['model']['raw']['dimension'];need(s['phase'] in ('atoms','projection','lifting','finished') and type(s['steps']) is int and 0<=s['steps']<=MAX_STEPS,'state phase/steps')
    need(type(s['work']) is int and 0<=s['work']<=10010000,'state work')
    need(isinstance(s['levels'],list) and len(s['levels'])==d and sum(map(len,s['levels']))<=2001,'state levels')
    need(isinstance(s['frames'],list) and len(s['frames'])<=d+1 and isinstance(s['cells'],list) and len(s['cells'])<=100000,'state frontier bounds')
    need((s['result'] is not None)==(s['phase']=='finished'),'state terminal status')

def _scalar(c,v):
    need(isinstance(v,dict),'sample format')
    if set(v)=={'rational'}:
        q=Q(v['rational']);need(max(q.numerator.bit_length(),q.denominator.bit_length())<=16384,'sample size');return c.s.Rational(q.numerator,q.denominator)
    need(set(v)=={'polynomial','root'},'root format');cs=v['polynomial'];i=v['root'];need(isinstance(cs,list) and 2<=len(cs)<=129 and all(type(a)is int and a.bit_length()<=16384 for a in cs) and cs[-1]!=0 and type(i)is int and 1<=i<len(cs),'root bounds')
    z=c.s.Symbol('_cad_root');return c.s.CRootOf._new(c.s.PurePoly(sum(a*z**j for j,a in enumerate(cs)),z),i-1)

def _expr(c,v):
    return c.s.Add(*(c.s.Rational(q.numerator,q.denominator)*c.s.prod(x**j for x,j in zip(c.x,e)) for e,q in poly(v,c.n).items()))

def _machine(m,s):
    raw=m['raw'];order,qs=layout(raw) if m['route']=='integral' else reorder(raw,m['options']['ordering']);c=EquationalCAD(raw['dimension'],order,raw['limits'],poly(s['equational']['guard'],raw['dimension'])) if s['equational'] and s['equational']['mode']=='reduced' else CAD(raw['dimension'],order,raw['limits'])
    if isinstance(c,EquationalCAD):c.ec_stats=dict(s['equational']['statistics'])
    # Primitive memo caches are deliberately not part of state; disable them so
    # logical work is slice-independent. Field/isolation caches are pure speedups.
    c._factors=c.factors;c._sign=c.sign;c._roots=c.roots
    c.levels=[set(_expr(c,p) for p in row) for row in s['levels']]
    c.work=s['work'];c.stack_count=list(s['stack_count']);c.nullifications=s['nullifications'];c.degree_drops=s['degree_drops'];return c,qs

def _sync(c,s):
    if isinstance(c,EquationalCAD):s['equational']['statistics']=dict(c.ec_stats)
    s.update(levels=[[c.sparse(p,c.n) for p in c.ordered(k)] for k in range(c.n)],work=c.work,stack_count=c.stack_count,nullifications=c.nullifications,degree_drops=c.degree_drops)

def _atoms(f):
    if f['op']=='atom':return [f]
    if f['op']=='not':return _atoms(f['arg'])
    return [a for x in f.get('args',[]) for a in _atoms(x)]

def _truth(c,f,base):
    op=f['op']
    if op in ('true','false'):return op=='true'
    if op=='atom':
        p=c.expr(poly(f['poly'],c.n));k=1+max((i for i,x in enumerate(c.x) if x in p.free_symbols),default=-1)
        if k>len(base):return None
        z=c._sign(p,base[:k]);return {'eq':z==0,'ne':z!=0,'lt':z<0,'le':z<=0,'gt':z>0,'ge':z>=0}[f['relation']]
    if op=='not':
        v=_truth(c,f['arg'],base);return None if v is None else not v
    if op=='implies':
        a=_truth(c,f['args'][0],base)
        if a is False:return True
        b=_truth(c,f['args'][1],base);return True if b is True else False if a is True and b is False else None
    unk=False
    for a in f['args']:
        v=_truth(c,a,base)
        if (op=='and' and v is False) or (op=='or' and v is True):return v
        unk|=v is None
    return None if unk else op=='and'

def _frame(base,signs,parent):return dict(base=base,signs=signs,parent=parent,stage='enter',roots=[],indices=[],cursor=0,values=[],seen=[])

def _finish_frame(s,value,free):
    f=s['frames'].pop();idx=f['parent'];k=len(f['base'])
    if idx>=0:
        s['cells'][idx]['truth']=value
        if k==free:s['free_cells'].append(dict(signs=f['signs'],truth=value,base=f['base']))
    if s['frames']:s['frames'][-1]['values'].append(value)
    else:s['answer']=value

def _projection(c,s):
    k=s['level'];p=s['projection']
    if k<0:
        s['phase']='lifting';s['frames']=[_frame([],[],-1)];return
    if p is None:
        if isinstance(c,EquationalCAD) and k==c.n-1:
            c.add(c.guard);ec={a for a in c._factors(c.guard) if c.x[k] in a.free_symbols};need(bool(ec),'EC factor missing')
            ps=c.ordered(k);s['projection']=dict(stage='truncations',polys=[c.sparse(a,c.n) for a in ps],tr=[],cursor=0,pairs=[],ec=[a in ec for a in ps]);return
        c.closure(k)
        if k==0:s['level']-=1;return
        s['projection']=dict(stage='truncations',polys=[c.sparse(a,c.n) for a in c.ordered(k)],tr=[],cursor=0,pairs=[]);return
    if p['stage']=='truncations':
        if p['cursor']<len(p['polys']):
            a=_expr(c,p['polys'][p['cursor']]);p['tr'].append([c.sparse(x,c.n) for x in c.truncations(a,k)]);p['cursor']+=1;return
        tr=[[_expr(c,a) for a in row] for row in p['tr']];pairs=[];seen=set()
        def add(a,b):
            key=tuple(sorted((a,b),key=c.s.default_sort_key))
            if key not in seen:
                need(len(pairs)<MAX_STEPS,'projection obligation cap');seen.add(key);pairs.append([c.sparse(a,c.n),c.sparse(b,c.n)])
        ec=p.get('ec');omitted=0
        for i,row in enumerate(tr):
            if ec is None or ec[i]:
                for a in row:add(a,c.s.diff(a,c.x[k]))
            else:omitted+=len(row)
        for i,j in combinations(range(len(tr)),2):
            if ec is None or ec[i] or ec[j]:
                for a in tr[i]:
                    for b in tr[j]:add(a,b)
            else:omitted+=len(tr[i])*len(tr[j])
        if ec is not None:c.ec_stats.update(top_polynomials=len(tr),ec_factors=sum(ec),psc_pairs=len(pairs),omitted_pairs=omitted)
        p.update(stage='pairs',pairs=pairs,cursor=0);return
    need(p['stage']=='pairs','projection cursor')
    if p['cursor']<len(p['pairs']):
        a,b=p['pairs'][p['cursor']];c.psc(_expr(c,a),_expr(c,b),k);p['cursor']+=1
    else:s['projection']=None;s['level']-=1

def _lift(c,qs,m,s):
    raw=m['raw'];free=len(raw['free_variables']);partial=m['route']!='integral';pruning=partial and m['options']['pruning'];d=c.n
    if not s['frames']:
        fc=s['free_cells'];levels=[c.ordered(i) for i in range(d)]
        if not free:qf={'op':'true' if s['answer'] else 'false'}
        else:
            ps=[c.sparse(p,free) for row in levels[:free] for p in row];selected=[a['signs'] for a in fc if a['truth']];need(len({tuple(a['signs']) for a in fc})==len(fc),'free CAD signatures not unique')
            qf={'op':'false'} if not selected else {'op':'true'} if len(selected)==len(fc) else disj(*(conj(*({'op':'atom','poly':p,'relation':{-1:'lt',0:'eq',1:'gt'}[v]} for p,v in zip(ps,sg))) for sg in selected))
        s['result']=dict(status='eliminated',truth=s['answer'] if not free else None,formula=qf,free_variables=raw['free_variables'],projection_polynomials=sum(map(len,levels)),cells_per_level=c.stack_count,nullifications=c.nullifications,degree_drops=c.degree_drops,true_free_cells=sum(a['truth'] is True for a in fc),work=c.work,certificates=1,exact=1);s['phase']='finished';return
    f=s['frames'][-1];base=tuple(_scalar(c,a) for a in f['base']);k=len(base)
    if f['stage']=='enter':
        if k==d or (pruning and k>=free):
            v=_truth(c,raw['formula'],base)
            if v is not None:_finish_frame(s,v,free);return
            need(k<d,'undecided leaf')
        roots=set();polys=c.ordered(k);reduced=isinstance(c,EquationalCAD) and k==d-1
        if reduced:roots=c.equational_roots(base)
        else:
            for p in polys:
                r=c._roots(p,base)
                if r is None:c.nullifications+=1
                else:
                    roots.update(r);c.degree_drops+=int(c.specialized(p,base).degree()<c.s.Poly(p,c.x[k]).degree())
        roots=sorted(roots,key=cmp_to_key(c.compare));indices=list(range(1,2*len(roots),2)) if reduced else list(range(2*len(roots)+1))
        if pruning and k>=free:
            strategy=m['options']['strategy']
            if strategy=='sections_first':indices.sort(key=lambda i:(not i%2,i))
            elif strategy=='zero_first':
                zero=next((2*j+1 for j,r in enumerate(roots) if r==0),None)
                if zero is None:zero=2*sum(c.compare(r,c.s.S.Zero)<0 for r in roots)
                indices.sort(key=lambda i:(i!=zero,not i%2,i))
        f.update(stage='children',roots=[encode(a) for a in roots],indices=indices);return
    need(f['stage']=='children','lifting stage')
    vals=f['values'];need(len(vals)==f['cursor'],'child return mismatch')
    if f['cursor']==len(f['indices']) or (pruning and k>=free and vals and vals[-1]==(qs[k-free]=='exists')):
        v=(any(vals) if qs[k-free]=='exists' else all(vals)) if k>=free else None
        _finish_frame(s,v,free);return
    i=f['indices'][f['cursor']];roots=[_scalar(c,a) for a in f['roots']];j=i//2
    c.tick();need(len(s['cells'])<=100000,'state cell cap')
    if len(s['cells'])>=c.limits['max_cells']:raise CADLimit('cell cap')
    a=roots[j] if i%2 else c.between(roots[j-1] if j else None,roots[j] if j<len(roots) else None)
    coords=base+(a,);sg=[c._sign(p,coords) for p in c.ordered(k)];need((isinstance(c,EquationalCAD) and k==d-1) or sg not in f['seen'],'CAD signatures not distinct');f['seen'].append(sg)
    idx=len(s['cells']);sample=encode(a);s['cells'].append(dict(parent=f['parent'],level=k+1,index=i,section=bool(i%2),sample=sample,signs=sg,truth=None));c.stack_count[k]+=1;f['cursor']+=1;s['frames'].append(_frame(f['base']+[sample],f['signs']+sg,idx))

def _advance(m,s,count):
    c,qs=_machine(m,s);raw=m['raw']
    for _ in range(count):
        if s['phase']=='finished':break
        need(s['steps']<MAX_STEPS,'state transition cap');s['steps']+=1
        try:
            if s['phase']=='atoms':
                if s['atom_cursor']==len(s['atoms']):s['phase']='projection'
                else:
                    a=s['atoms'][s['atom_cursor']];c.add(c.expr(poly(a['poly'],c.n)));s['atom_cursor']+=1
            elif s['phase']=='projection':_projection(c,s)
            else:_lift(c,qs,m,s)
        except ECNullification as e:
            # Same conservative fallback as the existing EC motor. Retain a
            # record of the discarded attempt; start a new full projection.
            detail=dict(s['equational'],mode='fallback',fallback_reason=str(e),discarded_attempt=dict(c.ec_stats),discarded_work=c.work)
            if m['options']['fallback']:
                steps=s['steps'];s=_initial(m);s.update(steps=steps,equational=detail);c,qs=_machine(m,s)
            else:
                s['equational']=detail|{'mode':'unresolved'};s['phase']='finished';s['result']=dict(status='unknown',reason=str(e),truth=None,formula=None,free_variables=raw['free_variables'],work=c.work,certificates=1,exact=0)
        except CADLimit as e:
            s['phase']='finished';s['result']=dict(status='unknown',reason=str(e),truth=None,formula=None,free_variables=raw['free_variables'],work=c.work,certificates=1,exact=0)
        # Canonicalize in-memory state at every boundary, making split/cold equal.
        _sync(c,s)
        if s['phase']=='finished' and s['equational'] is not None:s['result']['equational']=deepcopy(s['equational'])
        s=normalized(s)
    return s

def _initial(m):
    raw=m['raw'];d=raw['dimension'];ec=None
    if m['route']=='equational':
        order,qs=reorder(raw,m['options']['ordering']);cs=[p for p in guards(raw['formula'],d,qs[-1]=='exists') if any(e[order[-1]] for e in p)] if qs else []
        chosen=min(cs,key=lambda p:(max(e[order[-1]] for e in p),max(map(sum,p)),len(p),canonical(ser(p)))) if cs else None
        ec=dict(guard=ser(chosen) if chosen is not None else None,quantifier=qs[-1] if qs else None,mode='reduced' if chosen is not None else 'fallback',fallback_reason=None if chosen is not None else 'no syntactic EC at innermost quantified coordinate',statistics=dict(top_polynomials=0,ec_factors=0,psc_pairs=0,omitted_pairs=0,section_stacks=0,omitted_sectors=0,empty_section_stacks=0))
    out=dict(phase='atoms',steps=0,levels=[[] for _ in range(d)],work=0,stack_count=[0]*d,nullifications=0,degree_drops=0,atoms=_atoms(m['raw']['formula']),atom_cursor=0,level=d-1,projection=None,frames=[],cells=[],free_cells=[],answer=None,result=None,equational=ec)
    if ec is not None and ec['mode']=='fallback' and not m['options']['fallback']:
        ec['mode']='unresolved';out.update(phase='finished',result=dict(status='unknown',reason=ec['fallback_reason'],truth=None,formula=None,free_variables=raw['free_variables'],work=0,certificates=1,exact=0,equational=deepcopy(ec)))
    return out

def _wrap(m,s):return _seal(dict(schema=SCHEMA,engine=engine_id(),model=m,state=s))

def state_start(model,max_steps=64):
    _model(model);need(type(max_steps)is int and 0<=max_steps<=MAX_STEPS,'slice cap');return _wrap(model,_advance(model,_initial(model),max_steps))

def state_resume(cp,max_steps=64,verify_prefix=False):
    _validate(cp);need(cp['state']['phase']!='finished','state finished');need(type(max_steps)is int and 1<=max_steps<=MAX_STEPS and type(verify_prefix)is bool,'slice cap')
    if verify_prefix:verify_state(cp)
    return _wrap(cp['model'],_advance(cp['model'],deepcopy(cp['state']),max_steps))

def verify_state(cp):
    _validate(cp);fresh=state_start(cp['model'],cp['state']['steps']);need(canonical(fresh)==canonical(cp),'cold continuation replay mismatch');return dict(verified=True,phase=cp['state']['phase'],steps=cp['state']['steps'])

def state_job(cp):
    need(cp['state']['phase']=='finished','unfinished state');verify_state(cp);return dict(kind=KIND,checkpoint=deepcopy(cp),summary=deepcopy(cp['state']['result']))

def verify_state_job(job):
    need(set(job)=={'kind','checkpoint','summary'} and job['kind']==KIND,'state job fields');cp=job['checkpoint'];verify_state(cp);need(cp['state']['phase']=='finished' and canonical(job['summary'])==canonical(cp['state']['result']),'state job mismatch');return job['summary']

def save_state(path,cp):
    _validate(cp);path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',dir=path.parent)
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as f:f.write(canonical(cp)+'\n');f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
        if hasattr(os,'O_DIRECTORY'):
            dfd=os.open(path.parent,os.O_DIRECTORY)
            try:os.fsync(dfd)
            finally:os.close(dfd)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

def load_state(path):
    cp=json_read(Path(path));_validate(cp);return cp

def main():
    import argparse
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    a=sub.add_parser('start');a.add_argument('source',type=Path);a.add_argument('checkpoint',type=Path);a.add_argument('--steps',type=int,default=64)
    a=sub.add_parser('resume');a.add_argument('checkpoint',type=Path);a.add_argument('--steps',type=int,default=64);a.add_argument('--verify-prefix',action='store_true')
    a=sub.add_parser('verify');a.add_argument('checkpoint',type=Path)
    a=sub.add_parser('certify');a.add_argument('checkpoint',type=Path);a.add_argument('out',type=Path)
    a=p.parse_args()
    if a.command=='start':
        need(not a.checkpoint.exists(),'state exists');cp=state_start(state_model(**json_read(a.source)),a.steps);save_state(a.checkpoint,cp)
    elif a.command=='resume':cp=state_resume(load_state(a.checkpoint),a.steps,a.verify_prefix);save_state(a.checkpoint,cp)
    elif a.command=='verify':print(canonical(verify_state(load_state(a.checkpoint))));return
    else:
        from .cli import publish
        publish(a.out,{'state':state_job(load_state(a.checkpoint))},{'source':a.checkpoint.name});return
    print(canonical(dict(phase=cp['state']['phase'],steps=cp['state']['steps'],verified=False)))

if __name__=='__main__':main()
