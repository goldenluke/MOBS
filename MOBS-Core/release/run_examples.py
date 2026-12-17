"""Replay every JSON CLI example from a specified distribution; separate outputs."""
import argparse, json, os, subprocess, sys, time
from pathlib import Path


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--timeout', type=int, default=240)
    a = p.parse_args(); root=a.root.resolve(); out=a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', PYTHONHASHSEED='0')
    results={}
    for src in sorted((root/'examples').glob('*.json')):
        dest=out/(src.stem+'.result.json'); start=time.monotonic()
        row={'status':'failed'}
        try:
            with (out/(src.stem+'.log')).open('w') as log:
                command={'internal_cad_acquisition.json':'internal-cad','internal_cad_learning.json':'learned-internal-cad'}.get(src.name,'run')
                c=subprocess.run([sys.executable,'-m','mobs',command,str(src),'--out',str(dest)],cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=a.timeout)
            row['returncode']=c.returncode
            if c.returncode==0:
                report=json.loads(dest.read_text())['report']
                row.update(status='passed',jobs=len(report),certificates=sum(v['certificates'] for v in report.values()),exact=sum(v['exact'] for v in report.values()))
        except subprocess.TimeoutExpired:
            row['status']='timeout'
        except Exception as e:
            row['error']=str(e)
        row['seconds']=round(time.monotonic()-start,3); results[src.name]=row
        (out/'summary.json').write_text(json.dumps(results,indent=2,sort_keys=True)+'\n')
        print(src.name,row,flush=True)
    return int(any(r['status']!='passed' for r in results.values()))

if __name__=='__main__':
    sys.exit(main())
