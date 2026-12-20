"""Release integrity regression: deliberate corruptions must fail closed."""
import copy
import json
from pathlib import Path
import stat
import tempfile
import unittest
import zipfile
from mobs import release_audit as a


def ref():
    return {'schema':'mobs-1.0','jobs':{'one':{'kind':'audit','x':1},'two':{'kind':'cad','x':2}},'report':{'one':{'certificates':2,'exact':2},'two':{'certificates':1,'exact':0}}}


def report():
    r=ref()['report'];return dict(a.totals(r),report=r)


class ReleaseAudit(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)/'root';self.root.mkdir();(self.root/'a.txt').write_text('a');(self.root/'sub').mkdir();(self.root/'sub'/'b.txt').write_text('b')
    def pack(self,extra=None):
        p=self.root.parent/'archive.zip'
        with zipfile.ZipFile(p,'w') as z:
            for f in self.root.rglob('*'):
                if f.is_file():z.write(f,'root/'+f.relative_to(self.root).as_posix())
            if extra:extra(z)
        return p
    def test_summary(self):self.assertEqual(a.reference_summary(ref()),{'jobs':2,'certificates':3,'exact':2,'kinds':2})
    def test_report(self):self.assertEqual(a.check_report(ref(),report()),{'jobs':2,'certificates':3,'exact':2})
    def test_stale_report(self):
        r=report();del r['report']['two'];r['jobs']=1
        with self.assertRaises(ValueError):a.check_report(ref(),r)
    def test_report_metadata(self):
        r=report();r['verification_scope']='assembled'
        with self.assertRaises(ValueError):a.check_report(ref(),r)
    def test_report_counts(self):
        r=report();r['exact']=3
        with self.assertRaises(ValueError):a.check_report(ref(),r)
    def test_report_boolean_count(self):
        r=report();r['report']['two']['exact']=True
        with self.assertRaises(ValueError):a.totals(r['report'])
    def test_report_excess_exact(self):
        r=report();r['report']['one']['exact']=3
        with self.assertRaises(ValueError):a.totals(r['report'])
    def test_schema(self):
        r=ref();r['schema']='other'
        with self.assertRaises(ValueError):a.reference_summary(r)
    def test_coverage(self):
        r=ref();del r['jobs']['two']
        with self.assertRaises(ValueError):a.reference_summary(r)
    def test_inherited(self):self.assertEqual(a.check_inheritance(ref(),ref()),2)
    def test_changed_inherited_job(self):
        r=ref();r['jobs']['one']['x']=3
        with self.assertRaises(ValueError):a.check_inheritance(ref(),r)
    def test_changed_inherited_report(self):
        r=ref();r['report']['one']['exact']=1
        with self.assertRaises(ValueError):a.check_inheritance(ref(),r)
    def test_manifest_roundtrip(self):
        self.assertEqual(a.write_manifest(self.root),2);self.assertEqual(a.check_manifest(self.root),2)
    def test_modified_file(self):
        a.write_manifest(self.root);(self.root/'a.txt').write_text('changed')
        with self.assertRaises(ValueError):a.check_manifest(self.root)
    def test_missing_file(self):
        a.write_manifest(self.root);(self.root/'a.txt').unlink()
        with self.assertRaises(ValueError):a.check_manifest(self.root)
    def test_extra_file(self):
        a.write_manifest(self.root);(self.root/'extra').touch()
        with self.assertRaises(ValueError):a.check_manifest(self.root)
    def test_duplicate_manifest(self):
        h='0'*64;line=f'{h}  ./a.txt\n'
        with self.assertRaises(ValueError):a.parse_manifest(line+line)
    def test_traversal_manifest(self):
        for name in ('../a','a/../b','/a','a//b','a\\b','C:/a'):
            with self.subTest(name=name),self.assertRaises(ValueError):a.parse_manifest('0'*64+'  '+name+'\n')
    def test_manifest_self(self):
        with self.assertRaises(ValueError):a.parse_manifest('0'*64+'  SHA256SUMS\n')
    def test_manifest_symlink(self):
        a.write_manifest(self.root);(self.root/'link').symlink_to('a.txt')
        with self.assertRaises(ValueError):a.check_manifest(self.root)
    def test_manifest_cache(self):
        (self.root/'__pycache__').mkdir()
        with self.assertRaises(ValueError):a.write_manifest(self.root)
    def test_zip_roundtrip(self):
        a.write_manifest(self.root);self.assertEqual(a.check_zip(self.pack(),self.root)['files'],2)
    def test_zip_extra(self):
        a.write_manifest(self.root)
        with self.assertRaises(ValueError):a.check_zip(self.pack(lambda z:z.writestr('root/extra','extra')))
    def test_zip_changed(self):
        a.write_manifest(self.root);(self.root/'a.txt').write_text('changed')
        with self.assertRaises(ValueError):a.check_zip(self.pack())
    def test_zip_traversal(self):
        a.write_manifest(self.root)
        with self.assertRaises(ValueError):a.check_zip(self.pack(lambda z:z.writestr('root/../bad','bad')))
    def test_zip_symlink(self):
        a.write_manifest(self.root)
        def extra(z):
            i=zipfile.ZipInfo('root/link');i.create_system=3;i.external_attr=(stat.S_IFLNK|0o777)<<16;z.writestr(i,'a.txt')
        with self.assertRaises(ValueError):a.check_zip(self.pack(extra))
    def test_zip_multiple_roots(self):
        a.write_manifest(self.root)
        with self.assertRaises(ValueError):a.check_zip(self.pack(lambda z:z.writestr('other/x','bad')))
    def test_duplicate_json(self):
        p=self.root/'bad.json';p.write_text('{"x":1,"x":2}')
        with self.assertRaises(ValueError):a.read_json(p)

class WheelAudit(unittest.TestCase):
    def setUp(self):
        from mobs import __version__
        self.version=__version__;self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name)/'root';self.root.mkdir();(self.root/'mobs').mkdir();(self.root/'dist').mkdir();(self.root/'mobs'/'x.py').write_text('x=1\n');(self.root/'pyproject.toml').write_text(f'[project]\nname="mobs-minimax"\nversion="{self.version}"\n');self.wheel=self.root/'dist'/'test.whl'
    def build(self,version=None,code=b'x=1\n',extra=False,missing=False):
        with zipfile.ZipFile(self.wheel,'w') as z:
            z.writestr('mobs_minimax.dist-info/METADATA',f'Metadata-Version: 2.1\nName: mobs-minimax\nVersion: {version or self.version}\n')
            if not missing:z.writestr('mobs/x.py',code)
            if extra:z.writestr('mobs/y.py','y=2')
    def test_wheel(self):
        self.build();self.assertEqual(a.check_wheel(self.root,self.wheel)['python_modules'],1)
    def test_wheel_version(self):
        self.build(version='0.0.0')
        with self.assertRaises(ValueError):a.check_wheel(self.root,self.wheel)
    def test_wheel_code(self):
        self.build(code=b'x=2')
        with self.assertRaises(ValueError):a.check_wheel(self.root,self.wheel)
    def test_wheel_missing(self):
        self.build(missing=True)
        with self.assertRaises(ValueError):a.check_wheel(self.root,self.wheel)
    def test_wheel_extra(self):
        self.build(extra=True)
        with self.assertRaises(ValueError):a.check_wheel(self.root,self.wheel)
    def test_integrated(self):
        self.build();(self.root/'reference.json').write_text(json.dumps(ref()));(self.root/'verification.json').write_text(json.dumps(report()));(self.root/'wheel_verification.json').write_text(json.dumps(report()));a.write_manifest(self.root);self.assertTrue(a.audit(self.root)['reports_equal'])
    def test_integrated_stale_wheel_report(self):
        self.build();(self.root/'reference.json').write_text(json.dumps(ref()));(self.root/'verification.json').write_text(json.dumps(report()));r=report();r['report']['two']['exact']=1;(self.root/'wheel_verification.json').write_text(json.dumps(r));a.write_manifest(self.root)
        with self.assertRaises(ValueError):a.audit(self.root)

if __name__=='__main__':unittest.main()
