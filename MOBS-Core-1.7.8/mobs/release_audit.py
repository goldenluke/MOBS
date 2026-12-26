"""Fail-closed release consistency checks (standard library only).

Checks integrity and equality of stored reports; does not turn a stored report
into a newly executed mathematical verification. See release/reproduce.py.
"""
import argparse
from collections import Counter
from hashlib import sha256
from pathlib import Path, PurePosixPath
import json
import re
import stat
import sys
import tomllib
import zipfile
from email.parser import BytesParser
from .protocol import json_loads, canonical


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with Path(path).open('rb') as stream:
        return sha256_stream(stream)


def sha256_stream(stream):
    h=sha256()
    for block in iter(lambda:stream.read(1024*1024),b''):
        h.update(block)
    return h.hexdigest()


def safe_name(name):
    require(isinstance(name,str) and name and '\\' not in name and '\x00' not in name and '\n' not in name and '\r' not in name,'unsafe path')
    p=PurePosixPath(name)
    require(not p.is_absolute() and str(p)==name and all(x not in ('..','.') for x in p.parts) and ':' not in name,'unsafe path: '+name)
    return name


def parse_manifest(text):
    out={}
    for line in text.splitlines():
        m=re.fullmatch(r'([0-9a-f]{64})  (?:\./)?(.+)',line)
        require(m is not None,'invalid SHA256SUMS row')
        h,name=m.groups();safe_name(name)
        require(name!='SHA256SUMS' and name not in out,'duplicate/self manifest entry: '+name)
        out[name]=h
    require(bool(out),'empty manifest')
    return out


def tree_inventory(root):
    root=Path(root);out={}
    for p in sorted(root.rglob('*')):
        require(not p.is_symlink(),'symbolic link: '+str(p))
        if p.is_dir():
            require(p.name not in ('__pycache__','build','.pytest_cache') and not p.name.endswith('.egg-info'),'unclean build/cache directory: '+str(p))
            continue
        require(p.is_file(),'not a regular file: '+str(p))
        name=safe_name(p.relative_to(root).as_posix())
        if name!='SHA256SUMS':out[name]=digest(p)
    return out


def check_manifest(root):
    root=Path(root);manifest=root/'SHA256SUMS'
    require(manifest.is_file() and not manifest.is_symlink(),'missing regular manifest')
    expected=parse_manifest(manifest.read_text(encoding='utf-8'));actual=tree_inventory(root)
    require(expected.keys()==actual.keys(),'manifest coverage mismatch: missing '+str(sorted(expected.keys()-actual.keys()))+'; extra '+str(sorted(actual.keys()-expected.keys())))
    for name,h in expected.items():require(actual[name]==h,'digest mismatch: '+name)
    return len(expected)


def write_manifest(root):
    root=Path(root);entries=tree_inventory(root)
    (root/'SHA256SUMS').write_text(''.join(f'{h}  ./{name}\n' for name,h in entries.items()),encoding='utf-8')
    return len(entries)


def archive_inventory(archive):
    """Read only, no extraction; all regular archive files under one root."""
    names=set();root=None;files={}
    for info in archive.infolist():
        name=safe_name(info.filename.rstrip('/'));require(name not in names,'duplicate archive path: '+name);names.add(name)
        parts=PurePosixPath(name).parts
        if root is None:root=parts[0]
        require(parts[0]==root,'multiple ZIP roots')
        mode=(info.external_attr>>16)&0xffff
        require(not stat.S_ISLNK(mode),'archive symlink: '+name)
        if info.is_dir():continue
        require(len(parts)>1 and (stat.S_IFMT(mode) in (0,stat.S_IFREG)),'invalid archive member: '+name)
        files['/'.join(parts[1:])]=info
    require(root is not None and 'SHA256SUMS' in files,'missing ZIP manifest')
    require(not any(parent.as_posix() in files for f in files for parent in PurePosixPath(f).parents if parent.as_posix()!='.'),'file/directory path collision')
    return root,files


def check_zip(path,root=None):
    with zipfile.ZipFile(path) as z:
        top,files=archive_inventory(z)
        expected=parse_manifest(z.read(files['SHA256SUMS']).decode('utf-8'))
        require(set(files)==set(expected)|{'SHA256SUMS'},'ZIP manifest coverage mismatch')
        for name,h in expected.items():
            with z.open(files[name]) as f:require(sha256_stream(f)==h,'ZIP digest mismatch: '+name)
        if root is not None:
            root=Path(root);require(top==root.name,'ZIP root mismatch')
            require(z.read(files['SHA256SUMS'])==(root/'SHA256SUMS').read_bytes(),'ZIP manifest differs from source')
            check_manifest(root)
        return {'files':len(expected),'sha256':digest(path),'root':top}


def read_json(path):
    return json_loads(Path(path).read_text(encoding='utf-8'))


def totals(report):
    require(isinstance(report,dict) and bool(report),'empty report')
    for name,row in report.items():
        require(isinstance(row,dict),'invalid report row: '+name)
        c,e=row.get('certificates'),row.get('exact')
        require(type(c) is int and type(e) is int and 0<=e<=c,'invalid report counts: '+name)
    return {'jobs':len(report),'certificates':sum(v['certificates'] for v in report.values()),'exact':sum(v['exact'] for v in report.values())}


def reference_summary(ref):
    require(ref.get('schema')=='mobs-1.0','reference schema mismatch')
    jobs,report=ref.get('jobs'),ref.get('report')
    require(isinstance(jobs,dict) and isinstance(report,dict) and jobs.keys()==report.keys(),'reference job/report coverage mismatch')
    require(all(isinstance(v,dict) and isinstance(v.get('kind'),str) for v in jobs.values()),'invalid job kind')
    return dict(totals(report),kinds=len(set(v['kind'] for v in jobs.values())))


def check_report(ref,report):
    reference_summary(ref)
    require(isinstance(report,dict) and set(report)=={'jobs','certificates','exact','report'},'not a fresh verifier-format report')
    require(canonical(report['report'])==canonical(ref['report']),'verified report differs from reference')
    counts=totals(report['report'])
    require(all(type(report[k]) is int and report[k]==v for k,v in counts.items()),'verification totals mismatch')
    return counts


def check_inheritance(previous,current):
    reference_summary(previous);reference_summary(current)
    for field in ('jobs','report'):
        require(set(previous[field])<=set(current[field]),'missing inherited '+field)
        for name,v in previous[field].items():require(canonical(v)==canonical(current[field][name]),'changed inherited '+field+': '+name)
    return len(previous['jobs'])


def check_wheel(root,wheel):
    root=Path(root);project=tomllib.loads((root/'pyproject.toml').read_text())['project'];version=project['version']
    with zipfile.ZipFile(wheel) as z:
        names=z.namelist();require(len(names)==len(set(names)),'duplicate wheel member')
        for name in names:safe_name(name.rstrip('/'))
        metadata=[n for n in names if n.endswith('.dist-info/METADATA')];require(len(metadata)==1,'invalid wheel metadata')
        msg=BytesParser().parsebytes(z.read(metadata[0]));require(msg['Version']==version and msg['Name'].replace('_','-')==project['name'],'wheel metadata mismatch')
        actual={n for n in names if n.startswith('mobs/') and not n.endswith('/')}
        expected={p.relative_to(root).as_posix() for p in (root/'mobs').rglob('*.py')}
        require(actual==expected,'wheel source coverage mismatch')
        for n in expected:require(z.read(n)==(root/n).read_bytes(),'wheel code mismatch: '+n)
    from . import __version__
    from .protocol import VERSION
    require(__version__==VERSION==version,'runtime version mismatch')
    return {'version':version,'python_modules':len(expected),'sha256':digest(wheel)}


def audit(root,archive=None,manifest=True):
    root=Path(root);ref=read_json(root/'reference.json');source=read_json(root/'verification.json');wheel=read_json(root/'wheel_verification.json')
    counts=check_report(ref,source);check_report(ref,wheel)
    require(canonical(source)==canonical(wheel),'source/wheel reports differ')
    wheels=list((root/'dist').glob('*.whl'));require(len(wheels)==1,'expected exactly one wheel')
    result={'reference':reference_summary(ref),'reference_sha256':digest(root/'reference.json'),'report_sha256':digest(root/'verification.json'),'wheel_report_sha256':digest(root/'wheel_verification.json'),'wheel':check_wheel(root,wheels[0]),'reports_equal':True,'scope':'Stored-report consistency and byte integrity, not mathematical replay'}
    if manifest:result['manifest_entries']=check_manifest(root)
    if archive:result['archive']=check_zip(archive,root)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('--zip',type=Path);p.add_argument('--write-manifest',action='store_true');p.add_argument('--skip-manifest',action='store_true');a=p.parse_args()
    if a.write_manifest:write_manifest(a.root)
    print(json.dumps(audit(a.root,a.zip,not a.skip_manifest),indent=2,sort_keys=True))

if __name__=='__main__':main()
