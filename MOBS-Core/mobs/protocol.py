"""Versioned bundle contract and bounded input helpers (standard library only)."""
import hashlib,json,math,csv,re
from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict

VERSION='1.6.59'
TOL=Q(1,100)
REPS=('coarse','auxiliary','joint')
MAX_BYTES=64*1024*1024
MAX_ROWS=100_000
MAX_SCENARIOS=500
MAX_ALPHABET=2000
MAX_CELLS=100_000
BASE={'certificates.jsonl','profiles.json','transfers.json','catalogs.json','metrics.csv','environment.json'}

def need(ok,msg):
    if not ok: raise ValueError(msg)

def bounded(path):
    need(path.is_file() and not path.is_symlink(),f'not a regular input: {path}')
    need(path.stat().st_size<=MAX_BYTES,f'file exceeds {MAX_BYTES} bytes: {path}')
    return path

def sha(path):
    h=hashlib.sha256()
    with bounded(path).open('rb') as f:
        for chunk in iter(lambda:f.read(65536),b''):h.update(chunk)
    return h.hexdigest()

def canonical(obj):
    return json.dumps(obj,default=lambda v:str(v) if isinstance(v,Q) else v.tolist(),ensure_ascii=False,sort_keys=True,allow_nan=False)

def json_loads(text):
    def unique(pairs):
        d={}
        for k,v in pairs:
            need(k not in d,'duplicate JSON key');d[k]=v
        return d
    def bad(x): raise ValueError('nonfinite JSON: '+x)
    return json.loads(text,object_pairs_hook=unique,parse_constant=bad)

def json_read(path):
    return json_loads(bounded(path).read_text(encoding='utf-8'))

def number(value):
    need(isinstance(value,str) and len(value)<=256,'invalid numeric field')
    match=re.search(r'[eE]([+-]?\d+)$',value.strip())
    need(not match or abs(int(match.group(1)))<=150,'numeric exponent too large')
    q=Q(value)
    need(max(q.numerator.bit_length(),q.denominator.bit_length())<=512,'numeric field too large')
    return q

def dimensions(n,m):
    need(0<n<=MAX_SCENARIOS and 0<m<=MAX_ALPHABET and n*m<=MAX_CELLS,'dimension limit exceeded')

def load_local(path,mode):
    need(mode in ('audit','counts'),'invalid local mode')
    group=defaultdict(lambda:defaultdict(Q));targets={};scales={};labels=set()
    required={'scenario_id','observation','target'} if mode=='audit' else {'scenario_id','cell','count'}
    allowed=required|({'scale','weight'} if mode=='audit' else set())
    with bounded(path).open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f);fields=reader.fieldnames or []
        need(len(fields)==len(set(fields)) and required<=set(fields)<=allowed,'invalid CSV header')
        for j,row in enumerate(reader,1):
            need(j<=MAX_ROWS and None not in row and all(v is not None for v in row.values()),'invalid CSV row or row limit')
            i=row['scenario_id'].strip();v=row['observation' if mode=='audit' else 'cell'].strip()
            need(0<len(i)<=256 and 0<len(v)<=256,'invalid label')
            if mode=='audit':
                g=number(row['target']);s=number(row.get('scale') or '1');w=number(row.get('weight') or '1')
                need(s>0 and w>=0,'invalid scale/weight')
                need(i not in targets or (targets[i]==g and scales[i]==s),'target/scale must be constant within scenario')
                targets[i]=g;scales[i]=s
            else:
                w=number(row['count']);need(w>=0,'negative count')
            group[i][v]+=w;need(max(group[i][v].numerator.bit_length(),group[i][v].denominator.bit_length())<=4096,'accumulated weight too large');labels.add(v)
            dimensions(len(group),len(labels))
    ids=sorted(group);alphabet=sorted(labels if mode=='counts' else {v for row in group.values() for v,w in row.items() if w>0});dimensions(len(ids),len(alphabet))
    K=[];g=[];s=[]
    for i in ids:
        total=sum(group[i].values());need(total>0,'positive total required')
        K.append([group[i][v]/total for v in alphabet]);g.append(targets[i] if mode=='audit' else max(group[i].values())/total);s.append(scales[i] if mode=='audit' else Q(1))
    return ids,alphabet,K,g,s

def artifact_names(mode):
    return BASE|({'scenarios.json'} if mode=='synthetic_benchmark' else {'local_manifest.json'})

def seal(root,meta):
    names=artifact_names(meta['mode'])
    manifest=dict(schema=VERSION,**meta,files={name:sha(root/name) for name in sorted(names)})
    (root/'run_manifest.json').write_text(canonical(manifest)+'\n',encoding='utf-8')
