from pathlib import Path
from mobs.protocol import canonical,json_read
from mobs.cli import publish
from mobs.internal_cad_minimax import internal_cad_minimax
from mobs.exact_real_contract import var,atom,plus,const,times,conj
from mobs.release_audit import check_inheritance,reference_summary

def main():
    x=var(1,0);trio=[dict(dimension=1,formula=atom(plus(times(x,x),const(1,-1)),r)) for r in ('eq','gt','lt')]
    two=dict(dimension=2,formula=conj(atom(plus(var(2,0),const(2,-1))),atom(plus(var(2,1),var(2,0)))))
    specs={'internal-minimax/regret':dict(instances=trio,exhaustive=True,regret=True), 'internal-minimax/absolute':dict(instances=trio,exhaustive=True), 'internal-minimax/catalog':dict(instances=trio,policies=[{'lifting|*':a} for a in ('zero_first','sections_first','sectors_first')],regret=True), 'internal-minimax/multilevel':dict(instances=[two],exhaustive=True,max_queries=2,max_runs=100), 'internal-minimax/no-query':dict(instances=trio,exhaustive=True,max_queries=0), 'internal-minimax/unknown':dict(instances=[trio[0]|{'limits':{'max_work':1}}],exhaustive=True,failure_penalty=100)}
    Path('examples/internal_cad_minimax.json').write_text(canonical({'jobs':specs})+'\n')
    jobs={k:internal_cad_minimax(**v) for k,v in specs.items()};publish('release/artifacts/reports/internal_cad_minimax_controls.json',jobs,dict(scope='Synthetic CAD scheduling controls, not performance benchmark'))
    previous=json_read(Path('reference.json')); current=json_read(Path('reference.json')); new=json_read(Path('release/artifacts/reports/internal_cad_minimax_controls.json'));current['jobs'].update(new['jobs']);current['report'].update(new['report']);current['metadata']['internal_cad_minimax']='1.6.69';Path('release/artifacts/reports/reference_1.6.68.json').write_text(canonical(previous)+'\n');Path('reference.json').write_text(canonical(current)+'\n');print(check_inheritance(previous,current),reference_summary(current));print(canonical(new['report']))
if __name__=='__main__':main()
