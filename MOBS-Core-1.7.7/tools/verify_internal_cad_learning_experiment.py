"""Verify training chain, holdout freeze, and reported comparison from raw jobs."""
from pathlib import Path
import json
from mobs.internal_cad_learning import snapshot, update_internal_policy, verify_learned_internal_cad
from mobs.internal_cad_acquisition import internal_cad_eliminate
from mobs.partial_cad import partial_cad_eliminate
from mobs.cad import cad_eliminate
from mobs.protocol import canonical, need

if __name__=='__main__':
    jobs=json.loads(Path('release/artifacts/reports/internal_cad_learning_controls.json').read_text())['jobs'];report=json.loads(Path('release/artifacts/reports/internal_cad_learning_experiment.json').read_text());spec=json.loads(Path('examples/internal_cad_learning.json').read_text())['jobs']
    train=sorted((j for k,j in jobs.items() if '/train/' in k),key=lambda j:j['model']['config']['seed']);m=snapshot()
    for j in train:
        need(canonical(j['model']['policy'])==canonical(m),'broken training chain');m=update_internal_policy(j)
    need(canonical(m)==canonical(report['model']),'final model');rows={r['case']:r for r in report['rows']};actual=[]
    for name,j in jobs.items():
        if '/holdout/' not in name:continue
        need(canonical(j['model']['policy'])==canonical(m) and j['model']['config']['epsilon']=='0','holdout not frozen');a=verify_learned_internal_cad(j);raw=j['model']['raw'];b=internal_cad_eliminate(**raw)['summary'];c=partial_cad_eliminate(**raw)['summary'];d=cad_eliminate(**raw)['summary'];need(all(s['status']=='eliminated' for s in (a,b,c,d)) and a['truth']==b['truth']==c['truth']==d['truth'],'truth mismatch')
        r=dict(case=name.split('/')[-1],truth=a['truth'],learned_work=a['work'],heuristic_work=b['work'],partial_work=c['work'],learned_cells=sum(a['cells_per_level']),heuristic_cells=sum(b['cells_per_level']),partial_cells=sum(c['cells_per_level']),queries=a['learning']['queries'],known_decisions=sum(e['context'] in m['table'] for e in j['certificate']['trace']));need(canonical(r)==canonical(rows[r['case']]),'holdout row mismatch');actual.append(r)
    need(len(actual)==len(rows)==report['holdout_instances'] and len(train)==report['training_instances'],'coverage');need(set(spec)==set(jobs),'example coverage')
    totals={k:sum(r[k] for r in actual) for k in report['totals']};need(totals==report['totals'],'totals mismatch');need(report['training_actions']==sum(v['n'] for r in m['table'].values() for v in r.values()) and report['contexts']==len(m['table']),'training counts')
    print(canonical(dict(training_chain_verified=True,frozen_holdout_verified=True,training=len(train),holdout=len(actual),totals=totals)))
