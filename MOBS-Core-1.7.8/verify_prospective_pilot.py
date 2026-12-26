"""Verify pilot provenance and the actual certificates, not elapsed clock claims."""
import hashlib,json
from pathlib import Path
from mobs.protocol import canonical
from mobs.verify import verify_file
ROOT=Path('release/evidence/sequential_1.6.63')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify():
    plan=json.loads((ROOT/'protocol.json').read_text()); r=json.loads((ROOT/'results.json').read_text()); c=json.loads((ROOT/'certificates.json').read_text())
    assert plan['source_sha256']==sha(Path('prospective_pilot.py'))
    assert r['protocol_sha256']==c['metadata']['protocol_sha256']==sha(ROOT/'protocol.json')
    out=verify_file(ROOT/'certificates.json');expected={f"{case['name']}/{rep}/{route}" for case in plan['cases'] for rep in range(plan['repetitions']) for route in plan['routes']+['acquisition']}; found=set(); truth={}
    from mobs.cad_contract import raw_eliminate
    from mobs.adaptive_cad_contract import settings
    cases={x['name']:x for x in plan['cases']}
    for row in r['rows']:
        key=f"{row['case']}/{row['repeat']}/{row['route']}";assert key in expected and key not in found;found.add(key)
        j=c['jobs'][key];z=out['report'][key];assert hashlib.sha256(canonical(j).encode()).hexdigest()==row['certificate_sha256'];assert row['status']==z['status'] and row['truth']==z.get('truth') and row['selected']==z.get('selected_route')
        raw=raw_eliminate(**{k:v for k,v in cases[row['case']].items() if k!='name'},limits=plan['limits'])
        if row['route']=='acquisition':
            assert j['kind']=='selection_acquisition_cad' and canonical(j['raw'])==canonical(raw) and canonical(j['model'])==canonical(plan['model']) and j['feature_names']==plan['features'] and j['draw']=='0'
        else:
            assert j['kind']=='adaptive_cad_eliminate' and canonical(j['model'])==canonical(dict(elimination=raw,options=settings(routes=[row['route']],selection='ordered',budget_divisors=[1],max_attempts=1)))
        assert type(row['elapsed_ns']) is int and row['elapsed_ns']>=0 and type(row['replay_ns']) is int and row['replay_ns']>=0
        if row['status']!='unknown':truth.setdefault(row['case'],set()).add(row['truth'])
    assert found==expected==set(c['jobs']); assert r['runs']==len(found);assert r['conclusive']==sum(row['status']!='unknown' for row in r['rows']);assert r['divergences']==sum(len(v)>1 for v in truth.values())
    return dict(runs=r['runs'],conclusive=r['conclusive'],divergences=r['divergences'],certificates=out['certificates'],exact=out['exact'],scope='Hash bindings and mathematical replay; timing measurements not independently verified')
if __name__=='__main__':print(canonical(verify()))
