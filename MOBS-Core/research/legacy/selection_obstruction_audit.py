"""Reproduce the finite retrospective selection audit from the original telemetry."""
import argparse
from pathlib import Path
from collections import defaultdict
from mobs.protocol import canonical,json_read,sha,need
from mobs.selection_obstruction import selection_job,verify_selection_job
from mobs.cli import publish

ROUTES=('integral','partial','equational','local')
CAP=2000000

def inputs(path):
    source=json_read(Path(path)); results={}
    for split in ('training','prospective','combined'):
        rows=source['training']+source['prospective'] if split=='combined' else source[split]
        by=defaultdict(dict)
        for r in rows:
            need(r['route'] in ROUTES and r['route'] not in by[r['instance']],'route duplicate or unknown')
            need(type(r['cost']) is int and r['cost']>=0 and type(r['solved']) is bool,'invalid observed cost/status')
            by[r['instance']][r['route']]=r
        names=sorted(by);losses=[];raw=[];embedded=[]
        for n in names:
            rr=by[n];need(set(rr)==set(ROUTES),'incomplete routes')
            def key(r):return (r['context'],r['task'],tuple(r['vector']),tuple(sorted(r['limits'].items())),r['metric'])
            k=key(rr[ROUTES[0]]);need(all(key(r)==k for r in rr.values()),'inconsistent context')
            raw.append(k);embedded.append(k[:2]+(tuple((v+1).bit_length() for v in k[2]),)+k[3:])
            losses.append([min(rr[a]['cost'],CAP)+CAP*(not rr[a]['solved']) for a in ROUTES])
        results[split]=dict(instances=names,losses=losses,representations={'raw_context':raw,'linucb_embedding':embedded})
    return results

def jobs_from(path):
    jobs={}
    for split,s in inputs(path).items():
        for label,ctx in s['representations'].items():
            for regret in (True,False):
                name=f'selection/history/{split}/{label}/{"regret" if regret else "absolute"}'
                jobs[name]=selection_job('selection_obstruction_partition',contexts=ctx,losses=s['losses'],regret=regret)
    return jobs

def verify_provenance(path,jobs):
    expected={}
    for split,s in inputs(path).items():
        for label,ctx in s['representations'].items():
            for regret in (True,False):
                name=f'selection/history/{split}/{label}/{"regret" if regret else "absolute"}'
                expected[name]=dict(contexts=ctx,losses=s['losses'],regret=regret)
    found={n for n in jobs if n.startswith('selection/history/')};need(found==set(expected),'historical job coverage')
    for name,p in expected.items():
        need(canonical(jobs[name]['params'])==canonical(p),'telemetry mismatch '+name);verify_selection_job(jobs[name])
    return dict(sha256=sha(Path(path)),jobs=len(expected),scope='Recorded costs only; fixed first-attempt cap/penalty, no population inference.')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('telemetry',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--verify',action='store_true');a=p.parse_args()
    if a.verify: print(canonical(verify_provenance(a.telemetry,json_read(a.out)['jobs'])))
    else: publish(a.out,jobs_from(a.telemetry),dict(source_sha256=sha(a.telemetry),scope='retrospective finite recorded costs'))
