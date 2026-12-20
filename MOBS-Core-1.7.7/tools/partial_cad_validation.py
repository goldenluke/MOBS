"""Reproduce the full/partial CAD comparisons; wall times are descriptive only."""
from time import perf_counter
from pathlib import Path
from mobs.partial_cad_benchmark import cases
from mobs import cad,partial_cad
from mobs.protocol import canonical

def main():
    rows=[]
    for name in ('square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','collective','quantified-optimum'):
        c=cases()[name];kind=c.pop('kind');start=perf_counter();full=getattr(cad,kind.removeprefix('partial_'))(**c)['summary'];tf=perf_counter()-start;start=perf_counter();part=getattr(partial_cad,kind)(**c)['summary'];tp=perf_counter()-start
        for key in ('truth','formula','value','status','attainment'):
            assert canonical(full.get(key))==canonical(part.get(key)),(name,key)
        a,b=full.get('elimination',full),part.get('elimination',part);nf=sum(a['cells_per_level']);np=sum(b['cells_per_level']);assert np<=nf
        rows.append(dict(name=name,full_cells=nf,partial_cells=np,full_seconds=round(tf,6),partial_seconds=round(tp,6),full_projection=a['projection_polynomials'],partial_projection=b['projection_polynomials']))
    out=dict(comparisons=len(rows),full_cells=sum(r['full_cells'] for r in rows),partial_cells=sum(r['partial_cells'] for r in rows),rows=rows)
    Path('release/artifacts/reports/partial_cad_validation.json').write_text(canonical(out)+'\n');print(canonical(out))
if __name__=='__main__':main()
