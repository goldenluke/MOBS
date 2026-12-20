"""Conservative inter-engine CAD state transfer and portable primitive bank.

Explicit state transfer is restricted to a common execution prefix. Other
routes can share pure primitive results, never projection deltas or cells.
Certificates cold-replay both engines; a hash is not proof of correctness.
"""
from copy import deepcopy
from pathlib import Path
from .protocol import canonical, need, json_read, MAX_BYTES
from . import cad_state as S, cad_checkpoint as J
from .cad_contract import layout
from .partial_cad_contract import reorder

KIND='cad_interengine_transfer'; STATE_KIND='cad_explicit_transfer'
BANK_SCHEMA='mobs-cad-primitive-bank-1'
OPS=('factor','sign','roots')

def _seal(body):
    body=J.normalized(body);need(len(canonical(body).encode())<=MAX_BYTES-1024,'transfer byte cap');return body|{'sha256':J.digest(body)}

def _order(model):
    return layout(model['raw']) if model['route']=='integral' else reorder(model['raw'],model['options']['ordering'])

def _compatible(source,target):
    J.validate_model(source);J.validate_model(target)
    need(source['raw']==target['raw'],'transfer requires identical formula, quantifiers, free variables and limits')
    need(source['route']!=target['route'],'different engines required')

def migrate_state(source,target_model,verify_prefix=True):
    """Transfer an explicit atom/projection prefix, or pristine lifting boundary.

    No copying of completed cells across different lifting policies. A reduced
    equational projection cannot be treated as a full projection.
    """
    S._validate(source);S._model(target_model);_compatible(source['model'],target_model)
    need(type(verify_prefix)is bool,'verify prefix flag')
    need(_order(source['model'])==_order(target_model),'CAD variable order mismatch')
    if verify_prefix:S.verify_state(source)
    st=deepcopy(source['state']);initial=S._initial(target_model);phase=st['phase']
    need(initial['phase']!='finished','target has no admissible initial state')
    need(phase in ('atoms','projection','lifting'),'terminal state cannot be migrated')
    ec=st['equational'];tc=initial['equational']
    need(ec is None or 'discarded_attempt' not in ec,'fallback restart has different prefix')
    if phase!='atoms':
        # Only full projection on both sides. EC with absent guard uses full
        # projection from the start; reduced EC projection is never promoted.
        need((ec is None or ec['mode']=='fallback') and (tc is None or tc['mode']=='fallback'),'incompatible projection operators')
    if phase=='lifting':
        need(not st['cells'] and not st['free_cells'] and st['frames']==[S._frame([],[],-1)],'lifting already started; use primitive bank')
    st['equational']=deepcopy(tc)
    return S._wrap(target_model,st)

def explicit_transfer_job(source,target_model,max_steps=S.MAX_STEPS):
    start=migrate_state(source,target_model)
    done=S.state_resume(start,max_steps) if start['state']['phase']!='finished' else start
    need(done['state']['phase']=='finished','target not finished')
    S.verify_state(done)
    return J.normalized(dict(kind=STATE_KIND,source=source,target_start=start,target=done,summary=done['state']['result']|{'reused_transitions':start['state']['steps']}))

def verify_explicit_transfer(job):
    need(set(job)=={'kind','source','target_start','target','summary'} and job['kind']==STATE_KIND,'explicit transfer fields')
    target=job['target'];S.verify_state(target)
    start=migrate_state(job['source'],target['model']);need(canonical(start)==canonical(job['target_start']),'migrated state mismatch')
    S.verify_state(start)
    need(target['state']['phase']=='finished' and target['state']['steps']>=start['state']['steps'],'target completion')
    expected=target['state']['result']|{'reused_transitions':start['state']['steps']};need(canonical(expected)==canonical(job['summary']),'transfer summary mismatch');return expected

class _PrimitiveBank:
    def __init__(self,entries=None,collect=False):
        self.entries={} if entries is None else deepcopy(entries);self.collect=collect
        self.stats={op:{'hits':0,'misses':0,'logical_work_reused':0} for op in OPS}
    def lookup(self,key,op,remaining):
        if self.collect:return None
        rec=self.entries.get(key)
        # If a primitive would cross the work cap, execute normally so that
        # the precise interruption point and counter remain unchanged.
        if rec is None or rec['op']!=op or rec['work']>remaining:return None
        return rec
    def observe(self,key,rec,hit):
        op=rec['op'];entry={k:rec[k] for k in ('op','work','value')}
        if self.collect:
            if key in self.entries:need(self.entries[key]==entry,'primitive not reproducible')
            else:need(len(self.entries)<J.MAX_RECORDS,'bank capacity');self.entries[key]=entry
        else:
            self.stats[op]['hits' if hit else 'misses']+=1
            if hit:self.stats[op]['logical_work_reused']+=rec['work']

def build_bank(source_model,max_source_ops=None):
    """Execute source once, collecting completed pure primitives; can pause."""
    J.validate_model(source_model)
    need(max_source_ops is None or (type(max_source_ops)is int and 0<=max_source_ops<=J.MAX_RECORDS),'source operation cap')
    bank=_PrimitiveBank(collect=True);source=J.run(source_model,[],max_source_ops,bank)
    return _seal(dict(schema=BANK_SCHEMA,engine=J.engine_id(),source=source,entries=bank.entries))

def _validate_bank(bank):
    need(isinstance(bank,dict) and set(bank)=={'schema','engine','source','entries','sha256'},'bank fields')
    need(bank['schema']==BANK_SCHEMA and bank['engine']==J.engine_id(),'bank version')
    need(bank['sha256']==J.digest({k:v for k,v in bank.items() if k!='sha256'}),'bank digest')
    J.validate_checkpoint(bank['source']);entries=bank['entries'];need(isinstance(entries,dict) and len(entries)<=J.MAX_RECORDS,'bank size')
    for key,rec in entries.items():
        need(isinstance(key,str) and len(key)==64 and isinstance(rec,dict) and set(rec)=={'op','work','value'} and rec['op'] in OPS and type(rec['work'])is int and 0<=rec['work']<=10000000,'bank entry')

def verify_bank(bank):
    _validate_bank(bank);source=bank['source'];cold=build_bank(source['model'],len(source['records']) if source['status']=='paused' else None)
    need(canonical(cold)==canonical(bank),'bank cold replay mismatch');return dict(verified=True,entries=len(bank['entries']),source_status=source['status'])

def transfer_from_bank(bank,target_model,verify_source=False):
    _validate_bank(bank);_compatible(bank['source']['model'],target_model)
    need(type(verify_source)is bool,'verify source flag')
    if verify_source:verify_bank(bank)
    shared=_PrimitiveBank(bank['entries']);target=J.run(target_model,[],None,shared)
    need(target['status']=='finished','target not finished')
    return J.normalized(dict(kind=KIND,bank=bank,target=target,stats=shared.stats,summary=target['result']['summary']|{'transfer_hits':sum(s['hits'] for s in shared.stats.values()),'logical_work_reused':sum(s['logical_work_reused'] for s in shared.stats.values())}))

def verify_transfer_job(job):
    need(set(job)=={'kind','bank','target','stats','summary'} and job['kind']==KIND,'transfer job fields')
    verify_bank(job['bank']);J.verify_checkpoint(job['target'])
    fresh=transfer_from_bank(job['bank'],job['target']['model']);need(canonical(fresh)==canonical(job),'transfer replay mismatch');return job['summary']

def save_bank(path,bank):
    _validate_bank(bank)
    # Same atomic JSON protocol as checkpoints, with separate schema.
    import os,tempfile
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);fd,tmp=tempfile.mkstemp(dir=p.parent,prefix='.'+p.name+'.')
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as f:f.write(canonical(bank)+'\n');f.flush();os.fsync(f.fileno())
        os.replace(tmp,p)
        if hasattr(os,'O_DIRECTORY'):
            dfd=os.open(p.parent,os.O_DIRECTORY)
            try:os.fsync(dfd)
            finally:os.close(dfd)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

def load_bank(path):
    bank=json_read(Path(path));_validate_bank(bank);return bank

def main():
    import argparse
    from .cli import publish
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest='command',required=True)
    a=s.add_parser('bank');a.add_argument('source',type=Path);a.add_argument('out',type=Path);a.add_argument('--ops',type=int)
    a=s.add_parser('transfer');a.add_argument('bank',type=Path);a.add_argument('target',type=Path);a.add_argument('out',type=Path)
    a=s.add_parser('migrate');a.add_argument('state',type=Path);a.add_argument('target',type=Path);a.add_argument('out',type=Path)
    a=s.add_parser('verify-bank');a.add_argument('bank',type=Path)
    a=p.parse_args()
    if a.command=='bank':
        b=build_bank(J.checkpoint_model(**json_read(a.source)),a.ops);save_bank(a.out,b);print(canonical({'entries':len(b['entries']),'status':b['source']['status'],'verified':False}))
    elif a.command=='verify-bank':print(canonical(verify_bank(load_bank(a.bank))))
    else:
        model=J.checkpoint_model(**json_read(a.target))
        job=transfer_from_bank(load_bank(a.bank),model) if a.command=='transfer' else explicit_transfer_job(S.load_state(a.state),model)
        publish(a.out,{'transfer':job},{'scope':'inter-engine transfer'})

if __name__=='__main__':main()
