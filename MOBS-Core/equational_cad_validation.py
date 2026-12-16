from pathlib import Path
from time import perf_counter
from mobs.equational_cad_benchmark import cases
from mobs import equational_cad,partial_cad
from mobs.protocol import canonical,json_read
from mobs.verify import verify_job
from mobs.release_audit import totals,check_inheritance
import argparse
p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
jobs={};report={};rows=[]
compare={'square-root-qe','quadratic-parameters','nullification','degree-drop','repeated-roots','common-root','conjugate-filter','irrational-tower','forall-exists-false','forall-exists-true','exists-forall-false','three-blocks','reordered-free','constant-true','irrational-optimum','circle-maximum','linear-crossings','dense-tight-projection','universal-guard','universal-true','disjunctive-product','non-ec-degree-drop','shared-root-change'}
for name,c in cases().items():
    c=dict(c);kind=c.pop('kind');t=perf_counter();j=getattr(equational_cad,kind)(**c);dt=perf_counter()-t
    r=verify_job(j);k='equational-cad/'+name;jobs[k]=j;report[k]=r
    a=r.get('elimination',r);print(name,r.get('status',r.get('levels')),a.get('equational',{}).get('mode'),a.get('projection_polynomials'),a.get('cells_per_level'),round(dt,4),flush=True)
    if name in compare:
        t=perf_counter();b=getattr(partial_cad,kind.replace('equational_','partial_'))(**c)['summary'];bt=perf_counter()-t;ba=b.get('elimination',b)
        if r.get('status')!='unknown' and b.get('status')!='unknown':
            for field in ('status','truth','value','attainment'):assert canonical(r.get(field))==canonical(b.get(field)),(name,field)
            if kind=='equational_cad_eliminate' and r['truth'] is None and canonical(r['formula'])!=canonical(b['formula']):
                from mobs.exact_real_contract import conj,disj
                f,g=r['formula'],b['formula'];xor=disj(conj(f,{'op':'not','arg':g}),conj(g,{'op':'not','arg':f}))
                assert partial_cad.partial_cad_eliminate(len(r['free_variables']),xor)['summary']['truth'] is False,name
            agreement='exact'
        else:agreement='budget_limited'
        rows.append(dict(name=name,agreement=agreement,reduced_mode=a.get('equational',{}).get('mode'),reduced_status=r.get('status'),baseline_status=b.get('status'),reduced_projection=a.get('projection_polynomials'),baseline_projection=ba.get('projection_polynomials'),reduced_cells=sum(a['cells_per_level']) if 'cells_per_level' in a else None,baseline_cells=sum(ba['cells_per_level']) if 'cells_per_level' in ba else None,reduced_seconds=round(dt,6),baseline_seconds=round(bt,6)))
        print(' compare',rows[-1],flush=True)
paired=[r for r in rows if r['agreement']=='exact'];out=dict(comparisons=len(rows),exact_agreements=len(paired),rows=rows)
for k in ('reduced_projection','baseline_projection','reduced_cells','baseline_cells'):out[k]=sum(r[k] for r in paired)
(args.out/'equational_cad_validation.json').write_text(canonical(out)+'\n');print('NEW',totals(report),flush=True)
