"""Build deterministic synthetic controls and offline real-data experiments.

The real-data exercises use sklearn's bundled Iris/Wine records with explicit
ordinal label mappings (not calibrated probability or clinical claims).
"""
import argparse,json,sys,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobs.empirical import empirical_decision,fit_empirical,evaluate_empirical,predict
from mobs.empirical_counts import empirical_count_job
from mobs.protocol import canonical,json_read,sha
from mobs.verify import verify_job,verify_file

def write(path,obj):path.write_text(canonical(obj)+"\n",encoding="utf-8")

def star(N=2400):
    spec=dict(features=["symbol","noise"],scenarios=[dict(id="center",target=0),dict(id="left",target=1),dict(id="right",target=1)],
        representations=[dict(name="symbol",kind="categorical",features=["symbol"],max_states=3)],
        baselines=[dict(name="constant",kind="constant")],threshold="2/5",tol="1/100")
    splits={}
    for stage,k in [("train",24),("kernel",N),("validation",48),("test",N)]:
        splits[stage]=[dict(id=f"{stage}-{i}-{j}",scenario=s,x=[j%2 if i==0 else i-1,j%3])
           for i,s in enumerate(["center","left","right"]) for j in range(k)]
    return spec,splits

def contextual():
    spec=dict(features=["sensor_a","sensor_b"],scenarios=[dict(id="low",target=0),dict(id="high",target=1)],
        contexts=["a","b"],representations=[dict(name="a",kind="categorical",features=["sensor_a"],max_states=3,cost="1/10"),
        dict(name="b",kind="categorical",features=["sensor_b"],max_states=3,cost="1/10")],baselines=[dict(name="midpoint",kind="constant")],
        context_switch=True,objective="regret",**{"lambda":"1/10"},mode="full")
    splits={}
    for stage,k in [("train",24),("kernel",160),("validation",400),("test",400)]:
        rows=[]
        for i,s in enumerate(["low","high"]):
            for c in ["a","b"]:
                for j in range(k):
                    values=[i,j%2] if c=="a" else [j%2,i]
                    rows.append(dict(id=f"{stage}-{i}-{c}-{j}",scenario=s,context=c,x=values))
        splits[stage]=rows
    return spec,splits

def public(name):
    import numpy as np
    from sklearn.datasets import load_iris,load_wine
    data=(load_iris if name=="iris" else load_wine)()
    fields=[f"x{i}" for i in range(data.data.shape[1])]
    spec=dict(features=fields,scenarios=[dict(id=f"s{i}",target=str(i/2)) for i in range(3)],state_budget=12,
        representations=[dict(name="first-quantiles",kind="quantile",features=fields[:2],bins=3,max_states=10,cost="1/10"),
                         dict(name="pca-quantiles",kind="pca",bins=3,components=2,max_states=10,cost="1/5"),
                         dict(name="kmeans",kind="kmeans",max_states=8,cost="1/5"),
                         dict(name="autoencoder",kind="autoencoder",components=2,max_states=10,cost="1/5"),
                         dict(name="supervised-codebook",kind="supervised_kmeans",max_states=8,cost="1/5")],
        baselines=[dict(name="constant",kind="constant"),dict(name="ridge",kind="ridge",cost="1/5"),
                   dict(name="tree",kind="tree",cost="1/5"),dict(name="boost",kind="boost",cost="2/5"),dict(name="mlp",kind="mlp",cost="2/5")],
        threshold="2/5",seed=178,**{"lambda":"1/20"})
    rng=np.random.default_rng(178);splits={s:[] for s in ["train","kernel","validation","test"]}
    for i in range(3):
        indices=np.flatnonzero(data.target==i);rng.shuffle(indices)
        n=len(indices);parts=np.split(indices,[n*4//10,n*6//10,n*8//10])
        for stage,part in zip(splits,parts):
            for j in part:splits[stage].append(dict(id=f"{name}-{int(j)}",scenario=f"s{i}",x=[str(float(x)) for x in data.data[j]]))
    return spec,splits

def build(out):
    out.mkdir(parents=True,exist_ok=False)
    jobs={}
    # Small self-contained example suitable for README/CLI.
    spec,splits=star(N=24)
    fit_source=dict(spec=spec,splits={k:v for k,v in splits.items() if k!="test"})
    write(out/"example_fit_input.json",fit_source);write(out/"example_test_input.json",splits["test"])
    f=fit_empirical(**fit_source);write(out/"example_frozen_fit.json",f)
    write(out/"example_predictions.json",predict(f,[dict(id="new-0",x=[0,9]),dict(id="new-1",x=[1,9]),dict(id="new-unseen",x=[99,9])]))
    jobs["empirical/synthetic-star"]=evaluate_empirical(f,splits["test"])
    for name,fn in [("large-star",star),("contextual-regret",contextual),("iris",lambda:public("iris")),("wine",lambda:public("wine"))]:
        t=time.monotonic();spec,splits=fn();jobs["empirical/"+name]=empirical_decision(spec,splits)
        print(name,"passed",round(time.monotonic()-t,2),flush=True)
    jobs["empirical/proportional-count-columns"]=empirical_count_job([[1,2,0,0],[2,4,3,0],[0,0,5,0]],[0,1,2],mode="full")
    reports={k:verify_job(v) for k,v in jobs.items()}
    doc=dict(schema="mobs-1.0",metadata=dict(version="1.7.8",scope="synthetic controls and exploratory offline real-data studies"),jobs=jobs,report=reports)
    dest=out/"empirical_reference.json";write(dest,doc);report=verify_file(dest);write(out/"empirical_verification.json",report)
    result={}
    for name,r in reports.items():
        if "fit_summary" not in r:continue
        f=r["fit_summary"];t=r["test_summary"];row=t["frozen_policy"]
        result[name]=dict(certificates=r["certificates"],exact=r["exact"],policy=f["selector"]["policy"],
            validation_objective=f["selector"]["objective"],selected_representation=f["representations"]["selected"],
            test_mean_loss=row["mean_loss"],test_worst_scenario_loss=max(row["scenario_losses"]),test_population_risk=row["raw_risk"],
            representation_profiles=[dict(name=v["name"],empirical_risk=v["retrospective_profile"]["empirical_risk"],
                empirical_excess=v["retrospective_profile"].get("collective_excess"),population_excess=v["retrospective_profile"].get("population_collective_excess"),
                population_discordance=v["retrospective_profile"].get("population_discordance")) for v in t["representations"]])
    result["totals"]={k:report[k] for k in ("jobs","certificates","exact")}
    write(out/"empirical_summary.json",result);print(canonical(result))
    return doc

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--out",type=Path,required=True);a=parser.parse_args()
    build(a.out)
if __name__=="__main__":main()
