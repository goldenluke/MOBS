"""Opt-in Linux managed workers: lifetime leases and delegated cgroup v2.
Trusted single host/filesystem, no malicious worker/administrator. No CPU refunds.
"""
import os, fcntl, hashlib, uuid
from pathlib import Path
from contextlib import contextmanager
from . import cad_atomic_budget as A, cad_supervisor as V
from .protocol import need


def _lease_path(db, attempt):
    need(isinstance(attempt,str) and 0<len(attempt)<=128,'attempt id')
    return Path(str(Path(db).resolve())+'.leases')/hashlib.sha256(attempt.encode()).hexdigest()

@contextmanager
def lease(db,attempt):
    """Exclusive durable marker, locked before reservation; inherited by worker."""
    p=_lease_path(db,attempt);p.parent.mkdir(mode=0o700,exist_ok=True)
    fd=os.open(p,os.O_CREAT|os.O_EXCL|os.O_RDWR|os.O_NOFOLLOW,0o600)
    try:
        fcntl.flock(fd,fcntl.LOCK_EX)
        yield fd
    finally:
        # Do not LOCK_UN: a surviving child shares the open file description.
        os.close(fd)


def recover_orphans(db):
    """Only managed reservations whose inherited lifetime lock is no longer held.
    Preserve spent work and CPU reservations. Legacy attempts remain fail closed.
    """
    recovered=[];busy=[];unmanaged=[]
    with A._connection(db) as c:
        known={r[0] for r in c.execute("SELECT id FROM managed_attempts")} if c.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='managed_attempts'").fetchone() else set()
    for row in A.snapshot(db)['attempts']:
        if row['status']!='active':continue
        a=row['attempt'];p=_lease_path(db,a)
        if a not in known:unmanaged.append(a);continue
        try:fd=os.open(p,os.O_RDWR|os.O_NOFOLLOW)
        except FileNotFoundError:unmanaged.append(a);continue
        try:
            try:fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:busy.append(a);continue
            # A finishing supervisor held the same lock until after finish.
            current=next(r for r in A.snapshot(db)['attempts'] if r['attempt']==a)
            if current['status']=='active':A.finish(db,a,'signal');recovered.append(a)
        finally:os.close(fd)
    return dict(recovered=recovered,busy=busy,unmanaged=unmanaged,ledger=A.audit_snapshot(A.snapshot(db)))


def _cgroup_path(parent):
    p=Path(parent).resolve();need(p.is_dir() and (p/'cgroup.controllers').is_file(),'not a cgroup v2 parent')
    mounts=[]
    for line in Path('/proc/self/mountinfo').read_text().splitlines():
        left,right=line.split(' - ',1)
        if right.split()[0]=='cgroup2':mounts.append(Path(left.split()[4].replace('\\040',' ')))
    need(any(p==m or m in p.parents for m in mounts),'not mounted cgroup v2')
    return p


def create_cgroup(parent,memory_bytes,swap_bytes=0):
    """Fresh delegated cgroup v2; memory.max limits charged memory, not pure RSS.
    Fail closed on absent delegation. Parent must enable memory controller.
    """
    need(type(memory_bytes)is int and memory_bytes>0 and type(swap_bytes)is int and swap_bytes>=0,'memory limit')
    p=_cgroup_path(parent)
    g=p/('mobs-'+uuid.uuid4().hex);g.mkdir()
    try:
        (g/'memory.max').write_text(str(memory_bytes))
        (g/'memory.swap.max').write_text(str(swap_bytes))
        (g/'memory.oom.group').write_text('1')
        need((g/'memory.max').read_text().strip()==str(memory_bytes),'memory cap mismatch')
        need((g/'memory.swap.max').read_text().strip()==str(swap_bytes),'swap cap mismatch')
        return g
    except BaseException:
        g.rmdir();raise


def close_cgroup(group):
    g=_cgroup_path(group);need((g/'cgroup.events').is_file(),'invalid group')
    need('populated 0' in (g/'cgroup.events').read_text().splitlines(),'group still populated')
    g.rmdir()


def run_managed(db,command,limits,attempt=None,group=None):
    a=uuid.uuid4().hex if attempt is None else attempt
    if group is not None:
        g=_cgroup_path(group);need((g/'memory.max').is_file() and (g/'memory.max').read_text().strip().isdigit(),'finite cgroup memory limit required')
    # Opportunistic automatic recovery before every managed admission.
    recover_orphans(db)
    with lease(db,a) as fd:
        return V.run_attempt(db,command,limits,a,_lease_fd=fd,_cgroup=group)


def recover_boundary(db,prior_receipt,failed_receipt,limits,target=None,group=None):
    """Retry a lost atomic slice from the last returned explicit boundary.
    Only serial continuation of a failed resume/migrate command; never restore
    an in-flight SymPy operation. Existing debits remain in the same ledger.
    """
    from . import cad_adaptive_migration as M
    ledger=A.snapshot(db)
    V.verify_receipt(prior_receipt,ledger);V.verify_receipt(failed_receipt,ledger)
    ends={e['body']['attempt']:e['seq'] for e in ledger['events'] if e['kind']=='finish'}
    need(ends[prior_receipt['attempt']]<ends[failed_receipt['attempt']],'receipt order')
    need(prior_receipt['status']=='returned' and failed_receipt['status'] in A.STATUSES and failed_receipt['status']!='returned','expected failed slice')
    out=prior_receipt['output'];c=failed_receipt['command'];need(out['mode']=='state' and out['status']=='paused','explicit paused boundary required')
    need(c['op'] in ('resume','migrate') and c['checkpoint']==out['checkpoint'],'failure must start at saved boundary')
    need(c['mode']=='state','explicit failed slice')
    if target is not None:
        need(M._compatible_prefix(out['checkpoint'],target),'incompatible boundary migration')
        command=V.migrate_command(out,target,c['slice'])
    else:command=V.resume_command(out,c['slice'])
    return run_managed(db,command,limits,group=group)


def run_managed_parallel(db,commands,limits,max_workers,group=None):
    from concurrent.futures import ThreadPoolExecutor
    need(type(max_workers)is int and 1<=max_workers<=128 and len(commands)==len(limits),'parallel configuration')
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        jobs=[pool.submit(run_managed,db,c,l,group=group) for c,l in zip(commands,limits)]
        return [x.result() for x in jobs]
