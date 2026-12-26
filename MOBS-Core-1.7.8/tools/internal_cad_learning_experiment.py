"""Reproducible synthetic training and frozen family holdout; no timing claims."""
from pathlib import Path
from mobs.protocol import canonical
from mobs.cli import publish
from mobs.internal_cad_learning import learned_internal_cad_eliminate,update_internal_policy,snapshot
from mobs.internal_cad_acquisition import internal_cad_eliminate
from mobs.partial_cad import partial_cad_eliminate
from mobs.cad import cad_eliminate
from mobs.exact_real_contract import var,atom,plus,const,times,conj
from mobs.release_audit import check_inheritance,reference_summary
import json

def formula(degree,k,relation,dimension=1):
    x=var(dimension,0);p=x
    for _ in range(degree-1):p=times(p,x)
    f=atom(plus(p,const(dimension,-k)),relation)
    if dimension==2:f=conj(f,atom(plus(var(2,1),x)))
    return dict(dimension=dimension,formula=f,quantifiers=[dict(kind='exists' if relation=='eq' else 'forall',variables=list(range(dimension)))])

def main():
    train=[(f'linear-{rel}-{k}',formula(1,k,rel)) for rel in ('eq','gt') for k in (-4,-3,-2,-1,0,1,2,3,4)]
    train += [(f'coupled-linear-{k}',formula(1,k,'eq',2)) for k in (-2,1,3)]
    test=[(f'quadratic-{rel}-{k}',formula(2,k,rel)) for rel in ('eq','gt') for k in (-2,0,1,4)]
    test += [(f'coupled-quadratic-{k}',formula(2,k,'eq',2)) for k in (-1,1,4)]
    jobs={};spec={};m=snapshot();rows=[]
    for idx,(name,raw) in enumerate(train):
        opts=raw|dict(model=m,seed=idx,epsilon='1',work_scale=100)
        j=learned_internal_cad_eliminate(**opts);m=update_internal_policy(j);key='internal-learning/train/'+name;jobs[key]=j;spec[key]=opts
    for idx,(name,raw) in enumerate(test):
        opts=raw|dict(model=m,seed=idx,epsilon='0',work_scale=100)
        j=learned_internal_cad_eliminate(**opts);key='internal-learning/holdout/'+name;jobs[key]=j;spec[key]=opts
        baseline=internal_cad_eliminate(**raw);partial=partial_cad_eliminate(**raw);full=cad_eliminate(**raw)
        a,b,c,d=(z['summary'] for z in (j,baseline,partial,full));assert all(z['status']=='eliminated' for z in (a,b,c,d));assert a['truth']==b['truth']==c['truth']==d['truth']
        rows.append(dict(case=name,truth=a['truth'],learned_work=a['work'],heuristic_work=b['work'],partial_work=c['work'],learned_cells=sum(a['cells_per_level']),heuristic_cells=sum(b['cells_per_level']),partial_cells=sum(c['cells_per_level']),queries=a['learning']['queries'],known_decisions=sum(e['context'] in m['table'] for e in j['certificate']['trace'])))
    # Include verified unknown and zero-query cases.
    for name,opts in [('unknown',formula(1,2,'eq')|dict(limits={'max_work':1},model=m)),('zero-queries',formula(1,2,'eq')|dict(max_queries=0,model=m))]:
        key='internal-learning/control/'+name;jobs[key]=learned_internal_cad_eliminate(**opts);spec[key]=opts
    Path('examples/internal_cad_learning.json').write_text(canonical({'jobs':spec})+'\n')
    publish('release/artifacts/reports/internal_cad_learning_controls.json',jobs,dict(scope='Synthetic training, frozen family holdout and replay; no external validation'))
    out=dict(training_instances=len(train),holdout_instances=len(test),training_actions=sum(v['n'] for r in m['table'].values() for v in r.values()),contexts=len(m['table']),rows=rows,totals={k:sum(r[k] for r in rows) for k in ('learned_work','heuristic_work','partial_work','learned_cells','heuristic_cells','partial_cells','queries','known_decisions')},model=m)
    Path('release/artifacts/reports/internal_cad_learning_experiment.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    ref=json.loads(Path('reference.json').read_text());prev=json.loads(Path('reference.json').read_text());new=json.loads(Path('release/artifacts/reports/internal_cad_learning_controls.json').read_text());assert not set(ref['jobs'])&set(new['jobs']);ref['jobs'].update(new['jobs']);ref['report'].update(new['report']);ref['metadata']['internal_cad_learning']='1.6.68';Path('release/artifacts/reports/reference_1.6.67.json').write_text(canonical(prev)+'\n');Path('reference.json').write_text(canonical(ref)+'\n');print(check_inheritance(prev,ref),reference_summary(ref));print(out['totals'])
if __name__=='__main__':main()
