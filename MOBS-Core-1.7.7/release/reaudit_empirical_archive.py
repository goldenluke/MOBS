"""Cross-check all archived LP risk values using exact count-compression certificates.

Usage: python release/reaudit_empirical_archive.py /path/to/Archive.zip --out /tmp/output
No extraction, no network, no raw patient/subject data; reads only frozen JSON.
"""
import argparse,hashlib,json,sys,zipfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobs.empirical_counts import empirical_count_job
from mobs.verify import verify_job,verify_file
from mobs.protocol import canonical,json_loads

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("archive",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    jobs={};reports={};unique_sources=set()
    with zipfile.ZipFile(a.archive) as z:
        files=sorted(n for n in z.namelist() if n.startswith("results/multi_dataset") and n.endswith("_validation.json"))
        files+=["results/bike_sharing_validation.json"]
        for f in files:
            raw=z.read(f);doc=json_loads(raw.decode());sourcehash=hashlib.sha256(raw).hexdigest()
            for name,r in (doc.get("datasets") or {"bike_sharing":doc}).items():
                m=r["mobs"];source=dict(dataset=name,result=Path(f).name,sha256=sourcehash,reported_risk=str(m["train_lp_risk"]))
                job=empirical_count_job(m["class_conditional_counts"],[0,1],mode="pairs",source=source)
                k=Path(f).stem+"/"+name;need_unique=k not in jobs
                if not need_unique:raise ValueError("duplicate record")
                jobs[k]=job;reports[k]=verify_job(job)
            unique_sources.add(sourcehash)
    bundle=dict(schema="mobs-1.0",metadata=dict(scope="retrospective count-kernel arithmetic only",source_files=len(unique_sources)),jobs=jobs,report=reports)
    out=a.out/"historical_count_certificates.json";out.write_text(canonical(bundle)+"\n")
    replay=verify_file(out)
    summary=dict(records=len(reports),source_files=len(unique_sources),certificates=replay["certificates"],exact=replay["exact"],
        original_columns=sum(r["original_states"] for r in reports.values()),compressed_columns=sum(r["compressed_states"] for r in reports.values()),
        originally_over_limit=sum(r["original_states"]>2000 for r in reports.values()),
        max_original_columns=max(r["original_states"] for r in reports.values()),max_compressed_columns=max(r["compressed_states"] for r in reports.values()),
        agreement_within_1e_7=sum(r["within_1e_7"] for r in reports.values()),
        disagreement=[dict(job=k,distance=r["reported_risk_distance_to_interval"]) for k,r in reports.items() if not r["within_1e_7"]],
        scope="checks archived counts/LP risk; not raw data, generalization, or population risk")
    (a.out/"historical_count_summary.json").write_text(canonical(summary)+"\n")
    print(canonical(summary))
if __name__=="__main__":main()
