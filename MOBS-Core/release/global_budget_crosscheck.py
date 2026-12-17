"""Independent prefix arithmetic over traced CAD.tick requests, not a second CAD solver."""
from pathlib import Path
from unittest.mock import patch
from mobs import cad_global_budget as B,cad_checkpoint as J
from mobs.cad_core import CAD
from mobs.protocol import canonical

def atom(terms,relation='eq'):return dict(op='atom',relation=relation,poly=[dict(powers=list(e),coefficient=str(c)) for e,c in terms])
quad=atom([((2,),1),((0,),-2)]);fibre=atom([((0,2),1),((1,0),-1)]);xy=atom([((1,1),1)])
def model(route,f=quad,d=1,**kw):return J.checkpoint_model(d,f,route=route,**kw)
def start(m,mode='journal',n=1000):return dict(op='start',model=m,mode=mode,slice=n)
def resume():return dict(op='resume',slice=1000)
a,b=model('integral'),model('partial')
plans={'two-engines':[start(a),start(b)],'journal-resume':[start(b,n=2),resume()], 'explicit-resume':[start(b,'state',2),resume()], 'migration':[start(model('integral',fibre,2,free_variables=[0]),'state',1),dict(op='migrate',model=model('partial',fibre,2,free_variables=[0])),resume()], 'equational-fallback':[start(model('equational',xy,2,free_variables=[0]))], 'local-instrumented':[start(model('local',acquisition={'max_queries':3}))]}
rows=[]
for name,commands in plans.items():
    # Collect every tick request on a generously budgeted run. Compute the
    # admissible prefix for each cap independently using simple integer sums.
    trace=[];original=CAD.tick
    def traced(c,n=1):trace.append(n);return original(c,n)
    with patch.object(CAD,'tick',traced):s=B.run_budget(100000,commands)
    assert sum(trace)==s['spent'];assert not s['exhausted']
    for cap in range(sum(trace)+2):
        spent=0;denied=None
        for n in trace:
            if spent+n>cap:denied=n;break
            spent+=n
        bounded=B.run_budget(cap,commands)
        assert bounded['spent']==spent,(name,cap)
        assert bounded['exhausted']==(denied is not None),(name,cap)
        if denied is not None:assert bounded['events'][-1]['denied']==denied
        B.verify_budget(bounded)
        rows.append(dict(plan=name,cap=cap,spent=spent,denied=denied,remaining=cap-spent))
    print(name,len(trace),sum(trace),flush=True)
out=Path('release/evidence/global_budget_1.7.3/prefix_crosscheck.json');out.write_text(canonical(dict(scope='independent arithmetic over tick requests from the same motor, not independent algebraic solver',checks=len(rows),rows=rows))+'\n');print('checks',len(rows),flush=True)
