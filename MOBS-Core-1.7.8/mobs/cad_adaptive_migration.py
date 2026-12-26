"""Adaptive route scheduler on a finite catalogue. Not an optimality claim.
Portable logical simulation and process-supervised execution share decisions.
"""
from .protocol import canonical, need, MAX_BYTES
from . import cad_checkpoint as J, cad_state as S, cad_transfer as T, cad_global_budget as B, cad_supervisor as V, cad_atomic_budget as A
import time

KIND='cad_adaptive_migration'

def configuration(models,slice=4,max_actions=64,switch_work=1,restart_work=1000):
    need(isinstance(models,list) and 1<=len(models)<=4,'route catalogue')
    for m in models:J.validate_model(m)
    need(len({m['route'] for m in models})==len(models) and all(m['raw']==models[0]['raw'] for m in models),'route catalogue must share raw model')
    for n,lo,hi in ((slice,1,10000),(max_actions,1,1000),(switch_work,0,10**9),(restart_work,1,10**9)):
        need(type(n)is int and lo<=n<=hi,'scheduler parameter')
    return J.normalized(dict(models=models,slice=slice,max_actions=max_actions,switch_work=switch_work,restart_work=restart_work))

def _mode(m):return 'journal' if m['route']=='local' or m['acquisition'] is not None else 'state'
def _model(c):return c['model'] if c['op'] in ('start','migrate') else c['checkpoint']['model']

def _compatible_prefix(cp,m):
    # Conservative structural gate, then the existing migration contract checks
    # all conditions again inside the worker. No recomputation of source prefix.
    if _mode(m)!='state' or cp['model']['raw']!=m['raw'] or cp['model']['route']==m['route']:return False
    if T._order(cp['model'])!=T._order(m):return False
    s=cp['state'];phase=s['phase'];ec=s['equational']
    if ec is not None and 'discarded_attempt' in ec:return False
    # Only integral -> conventional partial is attempted by the adaptive rule.
    if (cp['model']['route'],m['route'])!=('integral','partial'):return False
    return phase in ('atoms','projection') or (phase=='lifting' and not s['cells'] and not s['free_cells'] and s['frames']==[S._frame([],[],-1)])

def choose(config,history,remaining):
    """Return (command, reason), or (None, terminal reason). Observed states only."""
    need(config==configuration(**config),'scheduler configuration');need(type(remaining)is int and remaining>=0,'remaining')
    if history and history[-1]['status']=='returned' and history[-1]['output']['result'] and history[-1]['output']['result']['exact']:return None,'certifiable_result'
    if len(history)>=config['max_actions']:return None,'action_cap'
    if remaining==0:return None,'logical_budget'
    models=config['models'];sl=config['slice'];byroute={m['route']:m for m in models}
    if not history:return V.start_command(models[0],_mode(models[0]),sl),'initial_route'
    last=history[-1];current=_model(last['command']);route=current['route'];used={_model(x['command'])['route'] for x in history};unused=[m for m in models if m['route'] not in used]
    bank={}
    for e in history:
        if e['status']=='returned' and e['output']['mode']=='journal':
            for k,v in e['output']['bank'].items():
                need(k not in bank or bank[k]==v,'conflicting primitive bank');bank[k]=v
    def restart(reason):
        if not unused:return None,reason+'_no_route'
        target=unused[0];mode=_mode(target);return V.start_command(target,mode,sl,bank if mode=='journal' else None),reason
    if last['status']!='returned':return restart('retry_after_'+last['status'])
    out=last['output'];cp=out['checkpoint']
    if out['status']=='finished':return restart('retry_inconclusive')
    route_spent=0
    for e in reversed(history):
        if _model(e['command'])['route']!=route:break
        route_spent+=e['spent']
    target=byroute.get('partial')
    if (route=='integral' and target is not None and 'partial' not in used and out['mode']=='state' and current['raw']['quantifiers'] and route_spent>=config['switch_work'] and _compatible_prefix(cp,target)):
        return V.migrate_command(out,target,sl),'compatible_projection_to_partial'
    if unused and route_spent>=config['restart_work']:return restart('restart_after_work_threshold')
    return V.resume_command(out,sl),'resume_current'


def _summary(history,spent,remaining,stop):
    last=history[-1] if history else None;result=last['output']['result'] if last and last['status']=='returned' else None
    return dict(status=stop,spent=spent,remaining=remaining,actions=len(history),migrations=sum(e['command']['op']=='migrate' for e in history),restarts=max(0,sum(e['command']['op']=='start' for e in history)-1),bank_hits=sum(e['output']['bank_hits'] for e in history if e['status']=='returned'),result=result,certificates=1,exact=int(bool(result and result['exact'])))


def run_logical(config,max_work):
    need(type(max_work)is int and 0<=max_work<=B.MAX_WORK,'work cap');need(config==configuration(**config),'configuration');history=[];spent=0
    while True:
        command,reason=choose(config,history,max_work-spent)
        if command is None:break
        meter=B.Meter(max_work-spent);out=None;status='returned'
        try:out=V._execute(command,meter)
        except B.BudgetStop:status='budget_exhausted'
        history.append(dict(command=command,reason=reason,status=status,output=out,spent=meter.spent,denied=meter.denied));spent+=meter.spent
        need(len(canonical(history).encode())<=MAX_BYTES-2048,'adaptive trace cap')
    return J.normalized(dict(kind=KIND,configuration=config,max_work=max_work,history=history,summary=_summary(history,spent,max_work-spent,reason)))


def verify_adaptive_job(job):
    need(set(job)=={'kind','configuration','max_work','history','summary'} and job['kind']==KIND,'adaptive job')
    fresh=run_logical(job['configuration'],job['max_work']);need(canonical(fresh)==canonical(job),'adaptive cold replay mismatch')
    for e in job['history']:
        if e['status']=='returned':
            cp=e['output']['checkpoint'];(S.verify_state if e['output']['mode']=='state' else J.verify_checkpoint)(cp)
    return job['summary']


def run_supervised(db,config,limits,total_wall_ms=None):
    """Serial adaptive scheduler over the same DB as concurrent workers.
    Total wall deadline is optional and includes launch overhead, not cold audit.
    """
    need(config==configuration(**config),'configuration');limits=A._limits(limits)
    need(total_wall_ms is None or (type(total_wall_ms)is int and 1<=total_wall_ms<=86400000),'total wall limit')
    end=None if total_wall_ms is None else time.monotonic()+total_wall_ms/1000
    history=[];receipts=[];decisions=[]
    while True:
        ledger=A.snapshot(db);remaining=A.audit_snapshot(ledger)['remaining'];command,reason=choose(config,history,remaining)
        if command is None:break
        l=limits.copy()
        if end is not None:
            left=int((end-time.monotonic())*1000)
            if left<=0:reason='total_wall_deadline';break
            l['wall_ms']=min(l['wall_ms'],left)
        receipt=V.run_attempt(db,command,l);ledger=A.snapshot(db);spent=next((r['spent'] for r in ledger['attempts'] if r['attempt']==receipt['attempt']),0)
        decisions.append(dict(reason=reason,remaining_before=remaining));receipts.append(receipt);history.append(dict(command=command,status=receipt['status'],output=receipt['output'],spent=spent))
        if receipt['status']=='reservation_refused':reason='reservation_refused';break
    return J.normalized(dict(configuration=config,limits=limits,total_wall_ms=total_wall_ms,receipts=receipts,decisions=decisions,stop=reason,ledger=A.snapshot(db)))


def verify_supervised(run):
    need(set(run)=={'configuration','limits','total_wall_ms','receipts','decisions','stop','ledger'},'supervised run fields');ledger=run['ledger'];report=A.audit_snapshot(ledger);cfg=run['configuration'];need(cfg==configuration(**cfg),'configuration');limits=A._limits(run['limits']);history=[];seen=set();results=[]
    need(len(run['receipts'])==len(run['decisions'])<=cfg['max_actions'],'decision coverage')
    for receipt,d in zip(run['receipts'],run['decisions']):
        need(set(d)=={'reason','remaining_before'} and receipt['attempt'] not in seen,'decision fields');seen.add(receipt['attempt'])
        # Check observed balance is a possible ledger prefix before reservation.
        reserve=next((e['seq'] for e in ledger['events'] if e['kind'] in ('reserve','refuse') and e['body']['attempt']==receipt['attempt']),len(ledger['events'])+1)
        balances={ledger['config']['max_work']}|{e['body']['remaining'] for e in ledger['events'] if e['kind']=='debit' and e['seq']<reserve}
        need(d['remaining_before'] in balances,'decision balance not observed in ledger prefix')
        command,reason=choose(cfg,history,d['remaining_before']);need(command==receipt['command'] and reason==d['reason'],'adaptive policy replay mismatch')
        l=receipt['limits'];need(l['memory_bytes']==limits['memory_bytes'] and l['cpu_seconds']==limits['cpu_seconds'] and l['wall_ms']<=limits['wall_ms'],'physical limits mismatch')
        result=V.verify_receipt(receipt,ledger);results.append(result);history.append(dict(command=command,status=receipt['status'],output=receipt['output'],spent=result.get('spent',0)))
    command,reason=choose(cfg,history,report['remaining'])
    if run['stop']=='total_wall_deadline':need(run['total_wall_ms'] is not None,'no declared total wall deadline')
    elif run['stop']=='reservation_refused':need(history and history[-1]['status']=='reservation_refused','reservation stop')
    else:need(command is None and reason==run['stop'],'scheduler terminal decision')
    return dict(ledger=report,receipts=results,exact=results[-1]['exact'] if results else 0,stop=run['stop'],physical_telemetry_authenticated=False)
