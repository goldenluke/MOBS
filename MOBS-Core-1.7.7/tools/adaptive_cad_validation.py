"""Paired synthetic route comparison. Timings are measurements, not proof data."""
from pathlib import Path
from time import perf_counter
from mobs.adaptive_cad_benchmark import cases
from mobs.adaptive_cad import adaptive_cad_eliminate,adaptive_cad_optimize,adaptive_cad_quantified_optimum
from mobs.adaptive_cad_contract import ROUTES
from mobs.exact_real_contract import disj,conj
from mobs.partial_cad import partial_cad_eliminate
from mobs.protocol import canonical


def agree(a,b,d):
    if a['status']=='unknown' or b['status']=='unknown':return None
    if a['status']!=b['status']:return False
    if a['status']!='eliminated':return a.get('value')==b.get('value') and a.get('attainment')==b.get('attainment')
    if not d:return a['truth']==b['truth']
    f,g=a['formula'],b['formula']
    if canonical(f)==canonical(g):return True
    xor=disj(conj(f,dict(op='not',arg=g)),conj(g,dict(op='not',arg=f)))
    r=partial_cad_eliminate(d,xor)['summary']
    return None if r['status']=='unknown' else r['truth'] is False


def main():
    names=['square-root-qe','quadratic-parameters','nullification','degree-drop','common-root','conjugate-filter','irrational-tower','forall-exists-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','open-irrational','infinity-path','unbounded','empty','collective','quantified-optimum','shared-parameter-five','guarded-connected','strict-guard','lazy-seven','inequalities']
    rows=[]
    for name in names:
        spec=cases()[name].copy();kind=spec.pop('kind');fn=globals()[kind];d=len(spec.get('free_variables',[]))
        # Same per-attempt caps for every route. Avoid exhaustive costly lifting
        # on the deliberately difficult controls; no wall-clock timeout claim.
        lim={'max_cells':300,'max_projection':80,'max_work':100000}|spec.get('limits',{})
        spec['limits']=lim
        t=perf_counter();a=fn(**spec,budget_divisors=[4,1])['summary'];elapsed=perf_counter()-t
        row=dict(name=name,adaptive_status=a['status'],selected=a['selected_route'],attempts=len(a['attempts']),adaptive_seconds=round(elapsed,6),adaptive_reported_cells=sum(x['metrics']['cells'] or 0 for x in a['attempts']),routes={})
        for route in ROUTES:
            t=perf_counter();b=fn(**spec,routes=[route],budget_divisors=[1])['summary'];tb=perf_counter()-t
            eq=agree(a,b,d);assert eq is not False,(name,route,a,b)
            row['routes'][route]=dict(status=b['status'],agreement=eq,seconds=round(tb,6),reported_cells=sum(x['metrics']['cells'] or 0 for x in b['attempts']))
        rows.append(row);print(canonical(row),flush=True)
    comparisons=[v for r in rows for v in r['routes'].values()]
    result=dict(controls=len(rows),route_comparisons=len(comparisons),exact_agreements=sum(v['agreement'] is True for v in comparisons),disagreements=sum(v['agreement'] is False for v in comparisons),unresolved_comparisons=sum(v['agreement'] is None for v in comparisons),adaptive_decided=sum(r['adaptive_status']!='unknown' for r in rows),route_decided={k:sum(r['routes'][k]['status']!='unknown' for r in rows) for k in ROUTES},selected={k:sum(r['selected']==k for r in rows) for k in ROUTES},rows=rows,scope='Each isolated route uses full declared caps, EC/local top-level fallback disabled. Adaptive may use multiple capped attempts; reported cells can omit failed work; times not universal or fair fixed-total-budget comparisons.')
    Path('release/artifacts/reports/adaptive_cad_validation.json').write_text(canonical(result)+'\n');print(canonical({k:v for k,v in result.items() if k!='rows'}))
if __name__=='__main__':main()
