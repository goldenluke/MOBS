"""Append verified empirical controls and archived-count jobs to a 1.7.7 reference."""
import argparse,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobs.protocol import canonical,json_read,sha,need
from mobs.verify import verify_file
from mobs.release_audit import check_inheritance

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("base",type=Path);p.add_argument("controls",type=Path);p.add_argument("historical",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    old=json_read(a.base);merged=dict(schema=old["schema"],metadata=dict(old["metadata"],version="1.7.8",
        empirical="Four-split finite empirical decision and lossless count compression",
        inherited_reference_sha256=sha(a.base)),jobs=dict(old["jobs"]),report=dict(old["report"]))
    for path in [a.controls,a.historical]:
        verify_file(path);doc=json_read(path)
        need(not set(doc["jobs"])&set(merged["jobs"]),"job collision")
        merged["jobs"].update(doc["jobs"]);merged["report"].update(doc["report"])
    need(check_inheritance(old,merged)==len(old["jobs"]),"inheritance failure")
    a.out.mkdir(parents=True,exist_ok=False)
    ref=a.out/"reference.json";ref.write_text(canonical(merged)+"\n")
    report=verify_file(ref);(a.out/"verification.json").write_text(canonical(report)+"\n")
    print(canonical({k:v for k,v in report.items() if k!="report"}))
if __name__=="__main__":main()
