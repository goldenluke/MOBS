from pathlib import Path
from mobs.protocol import canonical
from mobs.partial_cad_benchmark import cases
from mobs.internal_cad_acquisition import internal_cad_eliminate
from mobs.partial_cad import partial_cad_eliminate
from mobs.cad import cad_eliminate
from mobs.cli import publish
from mobs.exact_real_contract import var,atom,plus,const

def specs():
    names=('square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','early-existential','early-universal','early-contradiction','budget')
    out={n:{k:v for k,v in cases()[n].items() if k!='kind'} for n in names}
    out['zero-budget']=dict(out['degree-drop'],max_queries=0)
    out['one-query']=dict(out['degree-drop'],max_queries=1)
    out['work-limit']=dict(out['degree-drop'],limits={'max_work':1})
    out['section-first']=dict(dimension=1,formula=atom(plus(var(1,0),const(1,-2))))
    out['sector-first']=dict(dimension=1,formula=atom(plus(var(1,0),const(1,-2)),'gt'),quantifiers=[dict(kind='forall',variables=[0])])
    return out

if __name__=='__main__':
    cases=specs();Path('examples/internal_cad_acquisition.json').write_text(canonical({'jobs':{'internal-cad/'+k:v for k,v in cases.items()}})+'\n')
    jobs={'internal-cad/'+k:internal_cad_eliminate(**v) for k,v in cases.items()};publish(Path('internal_cad_controls.json'),jobs,dict(scope='Synthetic and inherited CAD controls; no independent external validation'))
    rows=[]
    for k,v in cases.items():
        raw=jobs['internal-cad/'+k]['model']['raw'];j=jobs['internal-cad/'+k];a=j['summary'];b=partial_cad_eliminate(**raw)['summary']
        if a['status']==b['status']=='eliminated':assert canonical(a['formula'])==canonical(b['formula']) and a['truth']==b['truth']
        rows.append(dict(case=k,adaptive_status=a['status'],baseline_status=b['status'],adaptive_work=a['work'],baseline_work=b['work'],adaptive_cells=sum(a.get('cells_per_level',[])) if a['status']=='eliminated' else None,baseline_cells=sum(b.get('cells_per_level',[])) if b['status']=='eliminated' else None,queries=a['acquisition']['queries']))
    Path('internal_cad_comparison.json').write_text(canonical(rows)+'\n')
