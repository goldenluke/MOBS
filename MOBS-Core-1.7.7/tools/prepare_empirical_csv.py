"""Convert an explicitly partitioned numeric CSV into MOBS fit/test JSON.

CSV columns: id, scenario, split, all spec features; optional context, group.
The user is responsible for predeclaring target/scale, feature availability,
time/group split boundaries and inference assumptions. No automatic imputation,
label thresholding or split selection is performed.
"""
import argparse,csv,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobs.empirical_contract import normalize_spec,normalize_rows,validate_disjoint,STAGES
from mobs.protocol import json_read,canonical,bounded,need

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("spec",type=Path);p.add_argument("csv",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    spec=normalize_spec(json_read(a.spec));required={"id","scenario","split",*spec["features"]};reserved={"id","scenario","split","context","group"}
    need(not set(spec["features"])&reserved,"feature name uses reserved column")
    allowed=required|{"context","group"};splits={s:[] for s in STAGES+("test",)}
    with bounded(a.csv).open(newline="",encoding="utf-8-sig") as f:
        r=csv.DictReader(f);need(r.fieldnames is not None and len(r.fieldnames)==len(set(r.fieldnames)) and required<=set(r.fieldnames)<=allowed,"CSV header")
        for row in r:
            need(None not in row and all(v is not None for v in row.values()),"malformed CSV row")
            stage=row["split"];need(stage in splits,"unknown partition")
            v=dict(id=row["id"],scenario=row["scenario"],x=[row[k] for k in spec["features"]])
            for k in ("context","group"):
                if k in row:v[k]=row[k]
            splits[stage].append(v)
    splits={k:normalize_rows(v,spec) for k,v in splits.items()};validate_disjoint(splits)
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/"fit.json").write_text(canonical(dict(spec=spec,splits={k:splits[k] for k in STAGES}))+"\n")
    (a.out/"test.json").write_text(canonical(splits["test"])+"\n")
    print(canonical({"rows":{k:len(v) for k,v in splits.items()},"output":str(a.out)}))
if __name__=="__main__":main()
