"""Audit every single-transition boundary of the distributed controls."""
from pathlib import Path
from mobs.cad_state import state_model,state_start,state_resume,verify_state,MAX_STEPS
from mobs.protocol import json_read,canonical,need
root=Path('release/evidence/state_1.7.1');cases=json_read(root/'specifications.json');rows=[]
for name,spec in cases.items():
    m=state_model(**spec);ref=state_start(m,MAX_STEPS);cp=state_start(m,0);boundaries=0
    while True:
        verify_state(cp);boundaries+=1
        if cp['state']['phase']=='finished':break
        cp=state_resume(cp,1)
    need(canonical(cp)==canonical(ref),'single-transition state mismatch')
    rows.append(dict(name=name,verified_boundaries=boundaries,final_equal=True))
    print(name,boundaries,flush=True)
(root/'boundary_audit.json').write_text(canonical(dict(cases=rows,verified_boundaries=sum(r['verified_boundaries'] for r in rows)))+'\n')
