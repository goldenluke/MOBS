"""Durable, process-shared CAD accounting (SQLite, single host, trusted DB).
Each debit commits before the corresponding CAD.tick can execute. No refunds.
Memory reservations bound the sum of worker address-space caps, not host RSS.
"""
from contextlib import contextmanager
from pathlib import Path
import sqlite3, time
from .protocol import canonical, json_loads, need
from .cad_checkpoint import digest
from .cad_global_budget import BudgetStop

SCHEMA='mobs-atomic-cad-budget-1'
MAX_WORK=10**9

def _integer(x,lo,hi,name):
    need(type(x) is int and lo<=x<=hi,name);return x

def _boot():return Path('/proc/sys/kernel/random/boot_id').read_text().strip()

def _config(work,actions,memory,workers,cpu=None,wall=None,start_ns=None,boot=None):
    need(cpu is None or (type(cpu)is int and 1<=cpu<=10**9),'global CPU reservation cap')
    need(wall is None or (type(wall)is int and 1<=wall<=86400000),'global wall cap')
    need((wall is None and start_ns is None and boot is None) or (wall is not None and type(start_ns)is int and start_ns>=0 and isinstance(boot,str) and len(boot)==36),'global deadline fields')
    return dict(max_work=_integer(work,0,MAX_WORK,'work cap'),max_actions=_integer(actions,1,10000,'action cap'),max_memory_bytes=_integer(memory,1,2**50,'memory reservation cap'),max_workers=_integer(workers,1,128,'worker cap'),max_cpu_seconds=cpu,max_wall_ms=wall,start_ns=start_ns,boot_id=boot)

def _check_config(cfg):
    need(cfg==_config(cfg['max_work'],cfg['max_actions'],cfg['max_memory_bytes'],cfg['max_workers'],cfg['max_cpu_seconds'],cfg['max_wall_ms'],cfg['start_ns'],cfg['boot_id']),'bad budget config');return cfg

def _clock(cfg):
    return dict(at_ns=time.monotonic_ns(),boot_id=_boot()) if cfg['max_wall_ms'] is not None else dict(at_ns=None,boot_id=None)

def _expired(cfg,clock):
    need(set(clock)=={'at_ns','boot_id'},'clock fields')
    if cfg['max_wall_ms'] is None:need(clock=={'at_ns':None,'boot_id':None},'unexpected clock');return False
    need(type(clock['at_ns'])is int and clock['at_ns']>=0 and isinstance(clock['boot_id'],str) and len(clock['boot_id'])==36,'clock value')
    return clock['boot_id']!=cfg['boot_id'] or clock['at_ns']<cfg['start_ns'] or clock['at_ns']>=cfg['start_ns']+cfg['max_wall_ms']*1000000

def remaining_wall_seconds(path):
    with _connection(path) as c:cfg=_cfg(c)
    if cfg['max_wall_ms'] is None:return None
    now=_clock(cfg)
    if _expired(cfg,now):return 0.0
    return max(0.0,(cfg['start_ns']+cfg['max_wall_ms']*1000000-now['at_ns'])/1e9)

@contextmanager
def _connection(path,write=False):
    c=sqlite3.connect(str(path),timeout=15,isolation_level=None)
    try:
        c.execute('PRAGMA busy_timeout=15000');c.execute('PRAGMA synchronous=FULL')
        c.execute('BEGIN IMMEDIATE' if write else 'BEGIN')
        yield c;c.execute('COMMIT')
    except BaseException:
        if c.in_transaction:c.execute('ROLLBACK')
        raise
    finally:c.close()

def _event(c,kind,body):
    c.execute('INSERT INTO events(kind,body) VALUES (?,?)',(kind,canonical(body)))

def create_budget(path,max_work,max_actions,max_memory_bytes,max_workers,max_cpu_seconds=None,max_wall_ms=None):
    cfg=_config(max_work,max_actions,max_memory_bytes,max_workers,max_cpu_seconds,max_wall_ms,time.monotonic_ns() if max_wall_ms is not None else None,_boot() if max_wall_ms is not None else None)
    p=Path(path);p.parent.mkdir(parents=True,exist_ok=True)
    # Exclusive creation: never silently replenish a preexisting budget.
    with p.open('xb'):pass
    with _connection(p,True) as c:
        c.execute('CREATE TABLE config (body TEXT NOT NULL)');c.execute('INSERT INTO config VALUES (?)',(canonical(cfg),))
        c.execute('CREATE TABLE attempts (id TEXT PRIMARY KEY, memory INTEGER NOT NULL, command TEXT NOT NULL, limits TEXT NOT NULL, status TEXT NOT NULL, spent INTEGER NOT NULL DEFAULT 0, denied INTEGER NOT NULL DEFAULT 0)')
        c.execute('CREATE TABLE events (seq INTEGER PRIMARY KEY AUTOINCREMENT, kind TEXT NOT NULL, body TEXT NOT NULL)')
    return cfg

def _cfg(c):
    return _check_config(json_loads(c.execute('SELECT body FROM config').fetchone()[0]))

def _limits(limits):
    need(isinstance(limits,dict) and set(limits)=={'memory_bytes','wall_ms','cpu_seconds'},'physical limits fields')
    return dict(memory_bytes=_integer(limits['memory_bytes'],1,2**50,'address space cap'),wall_ms=_integer(limits['wall_ms'],1,86400000,'wall cap'),cpu_seconds=_integer(limits['cpu_seconds'],1,86400,'CPU cap'))

def reserve(path,attempt,command,limits,*,_managed=False):
    need(isinstance(attempt,str) and 0<len(attempt)<=128,'attempt id');limits=_limits(limits)
    need(isinstance(command,str) and len(command)==64 and all(x in '0123456789abcdef' for x in command),'command digest')
    with _connection(path,True) as c:
        cfg=_cfg(c);need(c.execute('SELECT 1 FROM attempts WHERE id=?',(attempt,)).fetchone() is None and c.execute("SELECT 1 FROM events WHERE kind='refuse' AND json_extract(body,'$.attempt')=?",(attempt,)).fetchone() is None,'duplicate attempt')
        count,active,mem=c.execute("SELECT COUNT(*), COALESCE(SUM(status='active'),0), COALESCE(SUM(CASE WHEN status='active' THEN memory ELSE 0 END),0) FROM attempts").fetchone()
        cpu=c.execute("SELECT COALESCE(SUM(json_extract(limits,'$.cpu_seconds')),0) FROM attempts").fetchone()[0];clock=_clock(cfg)
        event=dict(attempt=attempt,command=command,limits=limits,clock=clock)
        if count>=cfg['max_actions'] or active>=cfg['max_workers'] or mem+limits['memory_bytes']>cfg['max_memory_bytes'] or (cfg['max_cpu_seconds'] is not None and cpu+limits['cpu_seconds']>cfg['max_cpu_seconds']) or _expired(cfg,clock):
            _event(c,'refuse',event);return False
        c.execute('INSERT INTO attempts(id,memory,command,limits,status) VALUES (?,?,?,?,?)',(attempt,limits['memory_bytes'],command,canonical(limits),'active'))
        if _managed:
            c.execute('CREATE TABLE IF NOT EXISTS managed_attempts (id TEXT PRIMARY KEY)')
            c.execute('INSERT INTO managed_attempts VALUES (?)',(attempt,))
        _event(c,'reserve',event);return True

def charge(path,attempt,n):
    _integer(n,0,MAX_WORK,'work debit')
    with _connection(path,True) as c:
        cfg=_cfg(c);row=c.execute('SELECT status,denied FROM attempts WHERE id=?',(attempt,)).fetchone();need(row==('active',0),'inactive or denied attempt')
        spent=c.execute('SELECT COALESCE(SUM(spent),0) FROM attempts').fetchone()[0];remaining=cfg['max_work']-spent
        if n>remaining:
            c.execute('UPDATE attempts SET denied=1 WHERE id=?',(attempt,));_event(c,'deny',dict(attempt=attempt,work=n,remaining=remaining));ok=False
        else:
            c.execute('UPDATE attempts SET spent=spent+? WHERE id=?',(n,attempt));_event(c,'debit',dict(attempt=attempt,work=n,remaining=remaining-n));ok=True
    if not ok:raise BudgetStop('atomic global logical work cap')

class AtomicMeter:
    def __init__(self,path,attempt):self.path=path;self.attempt=attempt
    def charge(self,n):charge(self.path,self.attempt,n)

STATUSES=('returned','budget_exhausted','wall_timeout','memory_limit','cpu_limit','worker_error','signal','launch_error')
def finish(path,attempt,status,output=None):
    need(status in STATUSES,'attempt status');need((output is not None)==(status=='returned'),'output binding')
    if output is not None:need(isinstance(output,str) and len(output)==64 and all(x in '0123456789abcdef' for x in output),'output digest')
    with _connection(path,True) as c:
        row=c.execute('SELECT status,denied FROM attempts WHERE id=?',(attempt,)).fetchone();need(row is not None and row[0]=='active','inactive attempt')
        need(status!='budget_exhausted' or row[1]==1,'missing denial');need(not (status=='returned' and row[1]),'returned after denial')
        c.execute('UPDATE attempts SET status=? WHERE id=?',(status,attempt));_event(c,'finish',dict(attempt=attempt,status=status,output=output))

def snapshot(path):
    with _connection(path) as c:
        cfg=_cfg(c);events=[dict(seq=s,kind=k,body=json_loads(b)) for s,k,b in c.execute('SELECT seq,kind,body FROM events ORDER BY seq')]
        rows=[dict(attempt=i,command=h,limits=json_loads(l),status=st,spent=w) for i,h,l,st,w in c.execute('SELECT id,command,limits,status,spent FROM attempts ORDER BY id')]
    out=dict(schema=SCHEMA,config=cfg,events=events,attempts=rows);audit_snapshot(out);return out

def audit_snapshot(s):
    """Portable integer ledger replay. Does not authenticate external telemetry."""
    need(isinstance(s,dict) and set(s)=={'schema','config','events','attempts'} and s['schema']==SCHEMA,'ledger schema')
    cfg=_check_config(s['config'])
    rows={};spent=mem=active=peak_mem=peak_active=cpu=0;denied=set();refused=set()
    for i,e in enumerate(s['events'],1):
        need(set(e)=={'seq','kind','body'} and e['seq']==i,'event sequence');b=e['body'];k=e['kind'];a=b['attempt'];need(isinstance(a,str) and 0<len(a)<=128,'attempt id')
        if k in ('reserve','refuse'):
            need(set(b)=={'attempt','command','limits','clock'} and a not in rows and a not in refused,'duplicate reservation');l=_limits(b['limits']);h=b['command'];need(isinstance(h,str) and len(h)==64 and all(x in '0123456789abcdef' for x in h),'command digest')
            blocked=len(rows)>=cfg['max_actions'] or active>=cfg['max_workers'] or mem+l['memory_bytes']>cfg['max_memory_bytes'] or (cfg['max_cpu_seconds'] is not None and cpu+l['cpu_seconds']>cfg['max_cpu_seconds'])
            expired=_expired(cfg,b['clock'])
            if k=='refuse':
                need(blocked or expired,'false reservation refusal');refused.add(a);continue
            need(not blocked and not expired,'unauthorized reservation');cpu+=l['cpu_seconds']
            rows[a]=dict(attempt=a,command=h,limits=l,status='active',spent=0);mem+=l['memory_bytes'];active+=1
            need(len(rows)<=cfg['max_actions'] and mem<=cfg['max_memory_bytes'] and active<=cfg['max_workers'],'reservation cap');peak_mem=max(peak_mem,mem);peak_active=max(peak_active,active)
        else:
            need(a in rows and rows[a]['status']=='active','event for inactive attempt');r=rows[a]
            if k in ('debit','deny'):
                need(set(b)=={'attempt','work','remaining'} and a not in denied,'invalid debit');n=_integer(b['work'],0,MAX_WORK,'debit')
                if k=='deny':need(n>cfg['max_work']-spent,'false denial');denied.add(a)
                else:spent+=n;r['spent']+=n;need(spent<=cfg['max_work'],'overspend')
                need(b['remaining']==cfg['max_work']-spent,'balance mismatch')
            elif k=='finish':
                need(set(b)=={'attempt','status','output'} and b['status'] in STATUSES,'finish fields');need((b['output'] is not None)==(b['status']=='returned'),'finish output')
                if b['output'] is not None:need(isinstance(b['output'],str) and len(b['output'])==64 and all(x in '0123456789abcdef' for x in b['output']),'finish digest')
                need(b['status']!='budget_exhausted' or a in denied,'missing denial');need(not (a in denied and b['status']=='returned'),'returned after denial')
                r['status']=b['status'];mem-=r['limits']['memory_bytes'];active-=1
            else:raise ValueError('unknown ledger event')
    need(s['attempts']==[rows[a] for a in sorted(rows)],'attempt table mismatch')
    return dict(spent=spent,remaining=cfg['max_work']-spent,attempts=len(rows),active=active,reserved_memory_bytes=mem,peak_reserved_memory_bytes=peak_mem,peak_workers=peak_active,denials=len(denied),refusals=len(refused),reserved_cpu_seconds_total=cpu,events=len(s['events']))
