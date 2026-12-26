"""Paired comparison of local and prior EC-CAD routes, exact equivalence checks.
Times illustrative; cells/projections count reported successful decompositions,
not discarded internal attempts on nullification. Cap controls kept separate.
"""
from pathlib import Path
from time import perf_counter
from mobs import local_cad as L,equational_cad as E
from mobs.partial_cad import partial_cad_eliminate
from mobs.local_cad_benchmark import cases
from mobs.exact_real_contract import conj,disj
from mobs.protocol import canonical


def metrics(r):
    if 'local_elimination' in r:
        c,p=metrics(r['local_elimination']);cc,pp=metrics(r['elimination']);return c+cc,p+pp
    if 'elimination' in r:return metrics(r['elimination'])
    if 'cells_per_level' in r:return sum(r['cells_per_level']),r['projection_polynomials']
    st=r.get('statistics',{});return st.get('cells',0),st.get('projection_polynomials',0)


def agreement(a,b,d):
    if a['status']!=b['status'] or a['status']=='unknown':return False
    if a['status']=='eliminated':
        if not d:return a['truth']==b['truth']
        f,g=a['formula'],b['formula'];xor=disj(conj(f,{'op':'not','arg':g}),conj(g,{'op':'not','arg':f}))
        return partial_cad_eliminate(d,xor)['summary']['truth'] is False
    return a.get('value')==b.get('value') and a.get('attainment')==b.get('attainment')


def main():
    c=cases();rows=[]
    names=['square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','open-irrational','infinity-path','collective','quantified-optimum','guarded-connected','guarded-connected-universal','lazy-dnf','strict-guard','shared-parameter-five','independent-six']
    for name in names+['lazy-seven']:
        spec=c[name].copy();kind=spec.pop('kind')
        if name=='lazy-seven':spec['limits']={'max_projection':5}
        t=perf_counter();a=getattr(L,kind)(**spec)['summary'];ta=perf_counter()-t
        t=perf_counter();b=getattr(E,kind.replace('local_','equational_'))(**spec)['summary'];tb=perf_counter()-t
        ac,ap=metrics(a);bc,bp=metrics(b);ok=agreement(a,b,len(spec.get('free_variables',[])))
        if a['status']!='unknown' and b['status']!='unknown':assert ok,(name,a,b)
        row=dict(name=name,local_status=a['status'],baseline_status=b['status'],agreement=ok,local_cells=ac,baseline_cells=bc,local_projection=ap,baseline_projection=bp,local_seconds=round(ta,6),baseline_seconds=round(tb,6));rows.append(row);print(canonical(row),flush=True)
    paired=[r for r in rows if r['agreement']]
    result=dict(comparisons=len(rows),exact_agreements=len(paired),baseline_cells=sum(r['baseline_cells'] for r in paired),local_cells=sum(r['local_cells'] for r in paired),baseline_projection=sum(r['baseline_projection'] for r in paired),local_projection=sum(r['local_projection'] for r in paired),rows=rows,metric_scope='reported cells of completed decomposition(s), including final one-dimensional endpoint; not discarded EC attempts')
    Path('release/artifacts/reports/local_cad_validation.json').write_text(canonical(result)+'\n');print({k:v for k,v in result.items() if k!='rows'})
if __name__=='__main__':main()
