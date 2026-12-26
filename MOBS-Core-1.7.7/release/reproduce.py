"""Reproduce one release from source and wheel, without overwriting its evidence.
Run from an environment with the project's pinned dependencies installed.
"""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--timeout',type=int,default=1800)
    p.add_argument('--skip-examples',action='store_true')
    a=p.parse_args();root=a.root.resolve();out=a.out.resolve()
    if root==out or root in out.parents:raise ValueError('output must be outside distribution')
    out.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONHASHSEED='0',PYTHONDONTWRITEBYTECODE='1');env.pop('PYTHONPATH',None)
    results={};versions={}
    for package in ('numpy','scipy','sympy','z3-solver','setuptools','scikit-learn'):
        try:versions[package]=importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:versions[package]=None
    summary={'python':sys.version,'packages':versions,'reference_sha256':sha(root/'reference.json'),'steps':results}
    def save():
        (out/'summary.json').write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')
    def run(label,args,cwd=root,environ=env):
        start=time.monotonic();row={'status':'failed','command':args}
        try:
            with (out/(label+'.stdout')).open('w') as stdout,(out/(label+'.stderr')).open('w') as stderr:
                ret=subprocess.run(args,cwd=cwd,env=environ,stdout=stdout,stderr=stderr,timeout=a.timeout)
            row.update(returncode=ret.returncode,status='passed' if ret.returncode==0 else 'failed')
        except subprocess.TimeoutExpired:row['status']='timeout'
        row['seconds']=round(time.monotonic()-start,3);results[label]=row;save();print(label,row['status'],flush=True)
        return row['status']=='passed'
    py=sys.executable
    run('static_audit',[py,'-m','mobs.release_audit',str(root)])
    run('tests',[py,'-m','unittest','discover','-s','tests','-v'])
    run('source',[py,'-m','mobs.verify',str(root/'reference.json')])
    wheel=list((root/'dist').glob('*.whl'))
    if len(wheel)!=1:raise ValueError('exactly one wheel is required')
    summary['wheel_sha256']=sha(wheel[0]);wheel_env=dict(env,PYTHONPATH=str(wheel[0]))
    run('wheel_origin',[py,'-c','import mobs; print(mobs.__file__); print(mobs.__version__)'],cwd=out,environ=wheel_env)
    run('wheel',[py,'-m','mobs.verify',str(root/'reference.json')],cwd=out,environ=wheel_env)
    run('portable',[py,'-S','-m','mobs.verify',str(root/'release/artifacts/reports/infeasibility_portable.json')])
    if not a.skip_examples:
        run('examples',[py,str(root/'release/run_examples.py'),'--root',str(root),'--out',str(out/'examples')])
    else:results['examples']={'status':'not_run'}
    if results['source']['status']==results['wheel']['status']=='passed':
        s=json.loads((out/'source.stdout').read_text());w=json.loads((out/'wheel.stdout').read_text());r=json.loads((root/'reference.json').read_text());counts={'jobs':len(r['report']),'certificates':sum(x['certificates'] for x in r['report'].values()),'exact':sum(x['exact'] for x in r['report'].values())};expected=dict(counts,report=r['report'])
        summary['source_wheel_reference_equal']=s==w==expected
    else:summary['source_wheel_reference_equal']=False
    origin=(out/'wheel_origin.stdout').read_text().splitlines()
    summary['wheel_origin_confirmed']=bool(origin and origin[0].startswith(str(wheel[0])+os.sep))
    testlog=(out/'tests.stderr').read_text();m=re.search(r'Ran (\d+) tests? in ([\d.]+)s',testlog);summary['tests_count']=int(m.group(1)) if m else None
    if m:
        summary['tests_passed_without_skips']=results['tests']['status']=='passed' and bool(re.search(r'^OK\s*$',testlog,re.M))
    else:summary['tests_passed_without_skips']=False
    summary['success']=all(x['status']=='passed' for x in results.values() if x is not results['examples'] or not a.skip_examples) and summary['source_wheel_reference_equal'] and summary['wheel_origin_confirmed'] and summary['tests_passed_without_skips'];save()
    return 0 if summary['success'] else 1

if __name__=='__main__':sys.exit(main())
