"""New parametric control families; compare with full CAD and known truth."""
from pathlib import Path
from mobs.exact_real_contract import var,atom,plus,times,const,conj
from mobs.internal_cad_acquisition import internal_cad_eliminate,verify_internal_cad
from mobs.cad import cad_eliminate
from mobs.partial_cad import partial_cad_eliminate
from mobs.protocol import canonical

def cases():
    for shift in (-3,-1,0,1,3):
        for threshold in (-1,0,1):
            x=var(1,0);p=plus(x,const(1,-shift));s=plus(times(p,p),const(1,-threshold))
            for quant,rel,truth in [('exists','eq',threshold>=0),('forall','ge',threshold<=0)]:
                yield f'quadratic/{shift}/{threshold}/{quant}',dict(dimension=1,formula=atom(s,rel),quantifiers=[dict(kind=quant,variables=[0])]),truth
    for shift in (-2,-1,0,1,2):
        x,y=var(2,0),var(2,1);p=plus(plus(y,x,-1),const(2,-shift));s=plus(times(p,p),const(2,-1))
        for outer,inner,rel,truth in [('forall','exists','eq',True),('exists','forall','eq',False),('forall','exists','gt',True),('exists','forall','ge',False)]:
            yield f'fiber/{shift}/{outer}/{inner}/{rel}',dict(dimension=2,formula=atom(s,rel),quantifiers=[dict(kind=outer,variables=[0]),dict(kind=inner,variables=[1])]),truth
    for shift in (-2,-1,0,1,2):
        x,y=var(2,0),var(2,1);p=plus(plus(y,const(2,-shift)),x,-1)
        for eq in (True,False):
            formula=conj(atom(p,'eq'),atom(p,'eq' if eq else 'ne'))
            yield f'boolean/{shift}/{eq}',dict(dimension=2,formula=formula),eq

def main():
    out=[]
    for name,raw,expected in cases():
        j=internal_cad_eliminate(**raw);s=verify_internal_cad(j);full=cad_eliminate(**raw);base=partial_cad_eliminate(**raw);f=full['summary'];b=base['summary'];assert s['status']==f['status']==b['status']=='eliminated',name
        assert s['truth']==f['truth']==b['truth']==expected,name
        assert canonical(j['certificate']['cad']['projection'])==canonical(full['certificate']['projection']),name
        assert canonical(s['formula'])==canonical(f['formula']),name
        trace=j['certificate']['trace'];assert len(trace)==s['acquisition']['queries']<=64
        assert all(a['work']<b['work'] for a,b in zip(trace,trace[1:])),name
        out.append(dict(case=name,expected=expected,truth=s['truth'],projection_equal=True,queries=len(trace),adaptive_work=s['work'],baseline_work=b['work'],adaptive_cells=sum(s['cells_per_level']),baseline_cells=sum(b['cells_per_level'])))
    Path('internal_cad_crosscheck.json').write_text(canonical(dict(cases=len(out),all_passed=True,rows=out,scope='Analytic synthetic controls; full CAD shares the underlying algebraic engine.'))+'\n')
    print(len(out),'passed')
if __name__=='__main__':main()
