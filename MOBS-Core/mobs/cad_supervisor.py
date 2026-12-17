"""Process-isolated CAD slices with an atomic shared ledger (POSIX/Linux).
Wall deadline uses a watchdog, CPU/address-space limits use setrlimit.
The supervisor and independent cold verifier are outside worker resource caps.
"""
import argparse, os, signal, subprocess, sys, tempfile, time, uuid, shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from .protocol import canonical, json_read, need, MAX_BYTES
from . import cad_atomic_budget as A, cad_checkpoint as J, cad_state as S, cad_transfer as T, cad_global_budget as B
from .cad_core import GLOBAL_WORK_METER


def _validate_command(c):
    need(isinstance(c,dict) and c.get('op') in ('start','resume','migrate','probe'),'supervised command')
    op=c['op']
    if op=='probe':
        need(set(c)=={'op','test','amount'} and c['test'] in ('sleep','allocate','spin') and type(c['amount']) is int and 1<=c['amount']<=2**40,'probe command');return
    need(set(c)==({'op','model','mode','slice','bank'} if op=='start' else {'op','checkpoint','mode','slice','bank'} if op=='resume' else {'op','checkpoint','model','mode','slice','bank'}),'command fields')
    mode=c['mode'];need(mode in ('state','journal'),'mode');cap=c['slice'];need(type(cap)is int and 1<=cap<=(S.MAX_STEPS if mode=='state' else J.MAX_RECORDS),'slice cap')
    if op=='start':m=c['model']
    else:
        cp=c['checkpoint'];(S._validate if mode=='state' else J.validate_checkpoint)(cp);m=cp['model']
        need((cp['state']['phase']!='finished' if mode=='state' else cp['status']=='paused'),'checkpoint finished')
    if op=='migrate':need(mode=='state','migration requires explicit state');m=c['model']
    J.validate_model(m)
    if mode=='state':S._model(m);need(c['bank']=={},'explicit mode does not use journal bank')
    need(isinstance(c['bank'],dict) and len(c['bank'])<=J.MAX_RECORDS,'bank cap')
    for k,v in c['bank'].items():need(isinstance(k,str) and len(k)==64 and isinstance(v,dict) and set(v)=={'op','work','value'} and v['op'] in T.OPS and type(v['work'])is int and v['work']>=0,'bank record')


def start_command(model,mode='state',slice=64,bank=None):
    c=dict(op='start',model=model,mode=mode,slice=slice,bank={} if bank is None else bank);_validate_command(c);return c

def resume_command(output,slice=64):
    c=dict(op='resume',checkpoint=output['checkpoint'],mode=output['mode'],slice=slice,bank=output['bank']);_validate_command(c);return c

def migrate_command(output,model,slice=64):
    c=dict(op='migrate',checkpoint=output['checkpoint'],model=model,mode='state',slice=slice,bank={});_validate_command(c);return c


def _execute(c,meter):
    _validate_command(c);op=c['op'];need(op!='probe','diagnostics are not mathematical jobs')
    need(GLOBAL_WORK_METER.get() is None,'nested work meter');token=GLOBAL_WORK_METER.set(meter)
    try:
        mode=c['mode'];old=c.get('checkpoint');shared=B.SessionBank(c['bank']) if mode=='journal' else None
        if mode=='state':
            if op=='start':cp=S.state_start(c['model'],c['slice'])
            else:
                if op=='migrate':old=T.migrate_state(old,c['model'],verify_prefix=False)
                cp=S.state_resume(old,c['slice'])
            result=cp['state']['result'];status='finished' if cp['state']['phase']=='finished' else 'paused'
        else:
            cp=J.run(c['model'] if op=='start' else old['model'],[] if op=='start' else old['records'],c['slice'],shared)
            result=cp['result']['summary'] if cp['result'] else None;status=cp['status']
        return J.normalized(dict(mode=mode,checkpoint=cp,bank=shared.entries if shared else {},bank_hits=sum(v['hits'] for v in shared.stats.values()) if shared else 0,status=status,result=result))
    finally:GLOBAL_WORK_METER.reset(token)


def _set_limits(l):
    import resource
    need(sys.platform.startswith('linux'),'physical supervisor currently supports Linux only')
    l=A._limits(l)
    # Never raise an inherited hard ceiling.
    for kind,n in ((resource.RLIMIT_AS,l['memory_bytes']),(resource.RLIMIT_CPU,l['cpu_seconds']),(resource.RLIMIT_CORE,0)):
        _,hard=resource.getrlimit(kind);target=n if hard==resource.RLIM_INFINITY else min(n,hard);resource.setrlimit(kind,(target,target))


def _atomic_output(path,obj):
    p=Path(path);raw=(canonical(obj)+'\n').encode();need(len(raw)<=MAX_BYTES,'worker output cap')
    with p.with_suffix('.tmp').open('wb') as f:f.write(raw);f.flush();os.fsync(f.fileno())
    os.replace(p.with_suffix('.tmp'),p)


def _worker(db,attempt,input_file,output_file):
    # Read small limits/command first; no SymPy computation before limits.
    req=json_read(Path(input_file));l=req['limits'];_set_limits(l);c=req['command']
    left=max(0,(req['deadline_ns']-time.monotonic_ns())/1e9);gl=A.remaining_wall_seconds(db)
    if gl is not None:left=min(left,gl)
    if left<=0:os.kill(os.getpid(),signal.SIGALRM)
    signal.signal(signal.SIGALRM,signal.SIG_DFL);signal.setitimer(signal.ITIMER_REAL,left)
    try:
        with A._connection(db) as con:
            row=con.execute('SELECT command,limits,status FROM attempts WHERE id=?',(attempt,)).fetchone()
            need(row==(J.digest(c),canonical(l),'active'),'worker reservation mismatch')
        if c['op']=='probe':
            _validate_command(c)
            if c['test']=='sleep':time.sleep(c['amount']/1000)
            elif c['test']=='allocate':x=bytearray(c['amount']);x[0]=1
            else:
                until=time.process_time()+c['amount']/1000
                while time.process_time()<until:pass
            result={'diagnostic':'completed'}
        else:result=_execute(c,A.AtomicMeter(db,attempt))
        _atomic_output(output_file,{'status':'returned','output':result})
    except B.BudgetStop:_atomic_output(output_file,{'status':'budget_exhausted'})
    except MemoryError:
        # Small emergency response; if memory remains exhausted the parent sees a nonzero exit.
        try:_atomic_output(output_file,{'status':'memory_limit'})
        except BaseException:os._exit(72)
    except Exception as e:
        try:_atomic_output(output_file,{'status':'worker_error','error_type':type(e).__name__})
        except BaseException:os._exit(73)


def run_attempt(db,command,limits,attempt=None,*,_lease_fd=None,_cgroup=None):
    """Reserve resources, run one child, reap it, then release the reservation.
    A crashed supervisor leaves reservations active (fail closed). No auto-refund.
    """
    need(sys.platform.startswith('linux'),'Linux required');_validate_command(command);limits=A._limits(limits)
    attempt=uuid.uuid4().hex if attempt is None else attempt;db=str(Path(db).resolve())
    if not A.reserve(db,attempt,J.digest(command),limits,_managed=_lease_fd is not None):return dict(attempt=attempt,command=command,limits=limits,status='reservation_refused',output=None,elapsed_ms=0,returncode=None)
    status='launch_error';output=None;rc=None;started=time.monotonic();p=None
    try:
        with tempfile.TemporaryDirectory(prefix='mobs-cad-') as tmp:
            inp=Path(tmp)/'input.json';out=Path(tmp)/'output.json';_atomic_output(inp,dict(command=command,limits=limits,deadline_ns=int(started*1e9)+limits['wall_ms']*1000000))
            env=os.environ.copy();env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
            launcher=shutil.which('prlimit');need(launcher is not None,'Linux prlimit utility required')
            argv=[launcher,f'--as={limits["memory_bytes"]}:{limits["memory_bytes"]}',f'--cpu={limits["cpu_seconds"]}:{limits["cpu_seconds"]}','--core=0:0','--',sys.executable,'-m','mobs.cad_supervisor','worker',db,attempt,str(inp),str(out)]
            if _cgroup is not None:
                # Move the launcher itself before executing the bounded worker.
                argv=['/bin/sh','-c','printf "%s\\n" "$$" > "$1/cgroup.procs" || exit 74; shift; exec "$@"','mobs-cgroup',str(_cgroup),*argv]
            p=subprocess.Popen(argv,start_new_session=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,env=env,pass_fds=() if _lease_fd is None else (_lease_fd,))
            try:
                left=max(0,limits['wall_ms']/1000-(time.monotonic()-started));global_left=A.remaining_wall_seconds(db)
                rc=p.wait(timeout=min(left,global_left) if global_left is not None else left)
            except subprocess.TimeoutExpired:
                try:os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                rc=p.wait();status='wall_timeout'
            else:
                if rc==0 and out.exists():
                    try:
                        data=json_read(out);status=data['status'];need(status in ('returned','budget_exhausted','memory_limit','worker_error'),'worker status');output=data['output'] if status=='returned' else None
                    except Exception:status='worker_error';output=None
                elif rc==72:status='memory_limit'
                elif rc==-signal.SIGALRM:status='wall_timeout'
                elif rc==-signal.SIGXCPU:status='cpu_limit'
                # SIGKILL is ambiguous; never claim definite CPU exhaustion.
                elif rc<0:status='signal'
                else:status='worker_error'
    except (OSError,ValueError):status='launch_error'
    finally:
        if p is not None and p.poll() is None:
            try:os.killpg(p.pid,signal.SIGKILL)
            except ProcessLookupError:pass
            rc=p.wait()
        A.finish(db,attempt,status,J.digest(output) if status=='returned' else None)
    return J.normalized(dict(attempt=attempt,command=command,limits=limits,status=status,output=output,elapsed_ms=int((time.monotonic()-started)*1000),returncode=rc))


def run_parallel(db,commands,limits,max_workers):
    """Batch of independent attempts on one shared atomic budget.
    Rejected reservations are explicit; no hidden retries or new budgets.
    """
    need(type(max_workers)is int and 1<=max_workers<=128 and len(commands)==len(limits),'parallel configuration')
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        jobs=[pool.submit(run_attempt,db,c,l) for c,l in zip(commands,limits)]
        return [x.result() for x in jobs]


class _Trace:
    def __init__(self):self.debits=[]
    def charge(self,n):self.debits.append(n)


def verify_receipt(receipt,ledger):
    """Cold replay completed math slices and bind to the atomic debit log.
    Physical timestamps/signals are telemetry, not portable proofs of resource use.
    """
    A.audit_snapshot(ledger);need(set(receipt)=={'attempt','command','limits','status','output','elapsed_ms','returncode'},'receipt fields');c=receipt['command'];_validate_command(c);a=receipt['attempt'];rows=[r for r in ledger['attempts'] if r['attempt']==a]
    need(type(receipt['elapsed_ms'])is int and receipt['elapsed_ms']>=0,'elapsed telemetry')
    if receipt['status']=='reservation_refused':
        matches=[e['body'] for e in ledger['events'] if e['kind']=='refuse' and e['body']['attempt']==a];need(not rows and len(matches)==1 and {k:v for k,v in matches[0].items() if k!='clock'}==dict(attempt=a,command=J.digest(c),limits=receipt['limits']) and receipt['output'] is None,'refused reservation binding');return dict(verified=True,mathematical=False,exact=0)
    need(len(rows)==1,'receipt attempt missing');r=rows[0];need(r['command']==J.digest(c) and r['limits']==receipt['limits'] and r['status']==receipt['status'],'receipt binding')
    events=[e for e in ledger['events'] if e['body']['attempt']==a];ends=[e['body'] for e in events if e['kind']=='finish'];need(len(ends)==1,'receipt not completed')
    if receipt['status']!='returned':need(receipt['output'] is None,'failed worker output');return dict(verified=True,mathematical=False,exact=0,spent=r['spent'])
    output=receipt['output'];need(ends[0]['output']==J.digest(output),'receipt output digest')
    if c['op']=='probe':need(output=={'diagnostic':'completed'},'diagnostic output');return dict(verified=True,mathematical=False,exact=0,spent=r['spent'])
    if c['op']!='start':(S.verify_state if c['mode']=='state' else J.verify_checkpoint)(c['checkpoint'])
    trace=_Trace();fresh=_execute(c,trace);need(canonical(fresh)==canonical(output),'cold slice mismatch')
    need(trace.debits==[e['body']['work'] for e in events if e['kind']=='debit'],'cold debit sequence mismatch')
    cp=output['checkpoint'];(S.verify_state if output['mode']=='state' else J.verify_checkpoint)(cp)
    exact=int(bool(output['result'] and output['result']['exact']));return dict(verified=True,mathematical=True,exact=exact,spent=r['spent'])


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='op',required=True)
    w=sub.add_parser('worker');w.add_argument('db');w.add_argument('attempt');w.add_argument('input');w.add_argument('output')
    a=sub.add_parser('init');a.add_argument('db');a.add_argument('--work',type=int,required=True);a.add_argument('--actions',type=int,default=100);a.add_argument('--memory',type=int,required=True);a.add_argument('--workers',type=int,default=1);a.add_argument('--cpu-total',type=int);a.add_argument('--wall-total-ms',type=int)
    a=sub.add_parser('run');a.add_argument('db');a.add_argument('command');a.add_argument('limits');a.add_argument('out')
    a=sub.add_parser('audit');a.add_argument('db');a.add_argument('out')
    a=sub.add_parser('verify');a.add_argument('receipt');a.add_argument('ledger')
    a=p.parse_args()
    if a.op=='worker':_worker(a.db,a.attempt,a.input,a.output)
    elif a.op=='init':print(canonical(A.create_budget(a.db,a.work,a.actions,a.memory,a.workers,a.cpu_total,a.wall_total_ms)))
    elif a.op=='run':_atomic_output(a.out,run_attempt(a.db,json_read(Path(a.command)),json_read(Path(a.limits))))
    elif a.op=='audit':_atomic_output(a.out,A.snapshot(a.db))
    else:print(canonical(verify_receipt(json_read(Path(a.receipt)),json_read(Path(a.ledger)))))

if __name__=='__main__':main()
