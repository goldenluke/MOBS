"""Shared, precharged logical CAD work across a finite serial session.
The budget measures CAD.tick units, not CPU, wall time, memory, or verification.
Persistent sessions are untrusted until cold replay; no pickle or mutable global balance.
"""
from copy import deepcopy
from pathlib import Path
import os, tempfile
from .protocol import canonical, need, json_read, MAX_BYTES
from . import cad_checkpoint as J, cad_state as S, cad_transfer as T
from .cad_core import GLOBAL_WORK_METER

SCHEMA='mobs-cad-global-budget-1'
KIND='cad_global_budget'
MAX_WORK=10**9
MAX_ACTIONS=1000

class BudgetStop(Exception):
    """Distinct from CADLimit: local fallback must not swallow global exhaustion."""

class Meter:
    def __init__(self,remaining):
        self.remaining=remaining;self.spent=0;self.ticks=0;self.denied=None
    def charge(self,n):
        need(type(n)is int and n>=0,'invalid global work debit')
        if n>self.remaining:
            self.denied=n;raise BudgetStop('global logical work cap')
        self.remaining-=n;self.spent+=n;self.ticks+=1

class SessionBank(T._PrimitiveBank):
    """Collect only completed pure primitives; hits still incur full logical debit."""
    def observe(self,key,rec,hit):
        super().observe(key,rec,hit)
        value={k:rec[k] for k in ('op','work','value')}
        if key in self.entries:need(self.entries[key]==value,'inconsistent primitive')
        else:
            need(len(self.entries)<J.MAX_RECORDS,'global bank cap');self.entries[key]=value


def _seal(body):
    body=J.normalized(body);need(len(canonical(body).encode())<=MAX_BYTES-1024,'global budget byte cap')
    return body|{'sha256':J.digest(body)}


def budget_start(max_work,max_actions=MAX_ACTIONS,share_primitives=True):
    need(type(max_work)is int and 0<=max_work<=MAX_WORK,'global work limit')
    need(type(max_actions)is int and 1<=max_actions<=MAX_ACTIONS,'action limit')
    need(type(share_primitives)is bool,'bank flag')
    return _seal(dict(schema=SCHEMA,engine=[J.engine_id(),S.engine_id()],max_work=max_work,max_actions=max_actions,share_primitives=share_primitives,spent=0,exhausted=False,events=[],active=None,bank={}))


def _validate(session):
    keys={'schema','engine','max_work','max_actions','share_primitives','spent','exhausted','events','active','bank','sha256'}
    need(isinstance(session,dict) and set(session)==keys,'budget session fields')
    need(session['schema']==SCHEMA and session['engine']==[J.engine_id(),S.engine_id()],'budget engine/schema')
    need(session['sha256']==J.digest({k:v for k,v in session.items() if k!='sha256'}),'budget digest')
    budget_start(session['max_work'],session['max_actions'],session['share_primitives'])
    need(type(session['spent'])is int and 0<=session['spent']<=session['max_work'] and type(session['exhausted'])is bool,'budget balance')
    events=session['events'];need(isinstance(events,list) and len(events)<=session['max_actions'],'event cap')
    balance=0
    for i,e in enumerate(events):
        need(isinstance(e,dict) and set(e)=={'command','route','debit','ticks','denied','remaining','outcome','active_sha256','bank_hits','bank_work'},'event fields')
        need(type(e['debit'])is int and e['debit']>=0 and type(e['ticks'])is int and e['ticks']>=0,'event debit')
        balance+=e['debit'];need(e['remaining']==session['max_work']-balance and balance<=session['max_work'],'event balance')
        need(e['outcome'] in ('paused','finished','migrated','exhausted'),'event outcome')
        need((e['denied'] is not None)==(e['outcome']=='exhausted'),'denied consistency')
        if e['denied'] is not None:need(type(e['denied'])is int and e['denied']>e['remaining'] and i==len(events)-1,'invalid denied debit')
    need(balance==session['spent'] and session['exhausted']==bool(events and events[-1]['outcome']=='exhausted'),'ledger balance')
    a=session['active']
    if a is not None:
        need(isinstance(a,dict) and set(a)=={'mode','checkpoint'} and a['mode'] in ('state','journal'),'active state fields')
        (S._validate if a['mode']=='state' else J.validate_checkpoint)(a['checkpoint'])
    need(isinstance(session['bank'],dict) and len(session['bank'])<=J.MAX_RECORDS,'bank cap')
    need(session['share_primitives'] or not session['bank'],'disabled bank')
    for key,rec in session['bank'].items():
        need(isinstance(key,str) and len(key)==64 and isinstance(rec,dict) and set(rec)=={'op','work','value'} and rec['op'] in T.OPS and type(rec['work'])is int and 0<=rec['work']<=10000000,'bank record')
    if events:need(events[-1]['active_sha256']==(a['checkpoint']['sha256'] if a else None),'active binding')
    else:need(a is None and not session['bank'],'nonempty initial session')


def _command(command,active):
    need(isinstance(command,dict) and command.get('op') in ('start','resume','migrate'),'budget command')
    op=command['op']
    if op=='start':
        need(set(command)=={'op','model','mode','slice'},'start fields')
        m=command['model'];J.validate_model(m);mode=command['mode'];need(mode in ('state','journal'),'execution mode')
        if mode=='state':S._model(m)
        cap=command['slice'];need(type(cap)is int and 0<=cap<=(S.MAX_STEPS if mode=='state' else J.MAX_RECORDS),'slice cap')
    else:
        need(active is not None,'no active checkpoint');cp=active['checkpoint'];mode=active['mode']
        need((cp['state']['phase']!='finished' if mode=='state' else cp['status']=='paused'),'active attempt finished')
        if op=='resume':
            need(set(command)=={'op','slice'},'resume fields');cap=command['slice'];need(type(cap)is int and 1<=cap<=(S.MAX_STEPS if mode=='state' else J.MAX_RECORDS),'slice cap');m=cp['model']
        else:
            need(set(command)=={'op','model'} and mode=='state','migration requires explicit state');m=command['model'];S._model(m)
    return op,m,mode


def budget_advance(session,command,verify_prefix=False):
    """One atomic slice; on denied tick roll back state, never roll back debits.
    verify_prefix is optional cold audit outside the solving budget. Use it on untrusted files.
    """
    _validate(session);need(type(verify_prefix)is bool,'verify flag')
    if verify_prefix:verify_budget(session)
    need(not session['exhausted'],'global budget exhausted');need(len(session['events'])<session['max_actions'],'global action cap')
    need(GLOBAL_WORK_METER.get() is None,'nested budget session')
    active=session['active'];op,m,mode=_command(command,active)
    shared=SessionBank(session['bank']) if session['share_primitives'] and mode=='journal' else None
    meter=Meter(session['max_work']-session['spent']);token=GLOBAL_WORK_METER.set(meter)
    new=active;bank=session['bank'];outcome=None
    try:
        if op=='migrate':
            cp=T.migrate_state(active['checkpoint'],m,verify_prefix=False);outcome='migrated'
        elif mode=='state':
            cp=S.state_start(m,command['slice']) if op=='start' else S.state_resume(active['checkpoint'],command['slice'])
        else:
            old=[] if op=='start' else active['checkpoint']['records']
            cp=J.run(m,old,command['slice'],shared)
        new={'mode':mode,'checkpoint':cp}
        if outcome is None:outcome=('finished' if cp['state']['phase']=='finished' else 'paused') if mode=='state' else cp['status']
        if shared is not None:bank=shared.entries
    except BudgetStop:
        outcome='exhausted' # discarded slice and new bank entries, retained all debits
    finally:
        GLOBAL_WORK_METER.reset(token)
    spent=session['spent']+meter.spent
    event=dict(command=command,route=m['route'],debit=meter.spent,ticks=meter.ticks,denied=meter.denied,remaining=session['max_work']-spent,outcome=outcome,active_sha256=new['checkpoint']['sha256'] if new else None,bank_hits=sum(v['hits'] for v in shared.stats.values()) if shared else 0,bank_work=sum(v['logical_work_reused'] for v in shared.stats.values()) if shared else 0)
    return _seal({k:v for k,v in session.items() if k not in ('sha256','spent','exhausted','events','active','bank')}|dict(spent=spent,exhausted=outcome=='exhausted',events=session['events']+[event],active=new,bank=bank))


def run_budget(max_work,commands,max_actions=MAX_ACTIONS,share_primitives=True):
    need(isinstance(commands,list) and len(commands)<=max_actions,'plan action cap')
    s=budget_start(max_work,max_actions,share_primitives)
    for command in commands:
        if s['exhausted']:break
        s=budget_advance(s,command)
    return s


def _summary(s):
    a=s['active'];result=None
    if a and not s['exhausted']:
        cp=a['checkpoint'];result=cp['state']['result'] if a['mode']=='state' else (cp['result']['summary'] if cp['result'] else None)
    exact=int(bool(result and result['exact']))
    status='exhausted' if s['exhausted'] else ('finished' if result else ('action_cap' if len(s['events'])==s['max_actions'] else 'paused'))
    return dict(status=status,max_work=s['max_work'],spent=s['spent'],remaining=s['max_work']-s['spent'],actions=len(s['events']),bank_hits=sum(e['bank_hits'] for e in s['events']),bank_work=sum(e['bank_work'] for e in s['events']),result=result,certificates=1,exact=exact)


def verify_budget(session):
    """Cold replay the full ledger, rebuild bank, independently check final prefix."""
    _validate(session);need(GLOBAL_WORK_METER.get() is None,'verification outside solving scope')
    fresh=run_budget(session['max_work'],[e['command'] for e in session['events']],session['max_actions'],session['share_primitives'])
    need(canonical(fresh)==canonical(session),'global budget cold replay mismatch')
    a=session['active']
    if a:(S.verify_state if a['mode']=='state' else J.verify_checkpoint)(a['checkpoint'])
    return _summary(session)


def budget_job(session):
    return dict(kind=KIND,session=deepcopy(session),summary=verify_budget(session))


def verify_budget_job(job):
    need(set(job)=={'kind','session','summary'} and job['kind']==KIND,'budget job fields');r=verify_budget(job['session']);need(canonical(r)==canonical(job['summary']),'budget job summary mismatch');return r


def save_budget(path,session):
    _validate(session);p=Path(path);p.parent.mkdir(parents=True,exist_ok=True);fd,tmp=tempfile.mkstemp(dir=p.parent,prefix='.'+p.name+'.')
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as f:f.write(canonical(session)+'\n');f.flush();os.fsync(f.fileno())
        os.replace(tmp,p)
        if hasattr(os,'O_DIRECTORY'):
            dfd=os.open(p.parent,os.O_DIRECTORY)
            try:os.fsync(dfd)
            finally:os.close(dfd)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)


def load_budget(path):
    s=json_read(Path(path));_validate(s);return s


def main():
    import argparse
    from .cli import publish
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='op',required=True)
    a=sub.add_parser('run');a.add_argument('plan',type=Path);a.add_argument('out',type=Path)
    a=sub.add_parser('advance');a.add_argument('session',type=Path);a.add_argument('command',type=Path);a.add_argument('--verify-prefix',action='store_true')
    a=sub.add_parser('verify');a.add_argument('session',type=Path)
    a=sub.add_parser('certify');a.add_argument('session',type=Path);a.add_argument('out',type=Path)
    a=p.parse_args()
    if a.op=='run':s=run_budget(**json_read(a.plan));save_budget(a.out,s);print(canonical(_summary(s)))
    elif a.op=='advance':s=budget_advance(load_budget(a.session),json_read(a.command),a.verify_prefix);save_budget(a.session,s);print(canonical(_summary(s)))
    elif a.op=='verify':print(canonical(verify_budget(load_budget(a.session))))
    else:publish(a.out,{'global-budget':budget_job(load_budget(a.session))},{'scope':'global logical CAD budget'})

if __name__=='__main__':main()
