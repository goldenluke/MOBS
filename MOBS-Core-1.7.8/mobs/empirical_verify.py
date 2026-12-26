"""Independent replay of empirical certificates without NumPy, SciPy or sklearn.

Authenticates arithmetic and internal data linkage, not the origin, temporal
availability, independence, or truth of external inputs or training claims.
"""
from .empirical_contract import *
from .verify import verify_sampling

def _kernels(raw,rows,spec,encoders):
    need(set(raw)==set(encoders),"kernel catalog coverage")
    g,s=targets(spec);alpha=spec["alpha"]/(4*len(encoders))
    count=exact=0
    for name,enc in encoders.items():
        o=raw[name];strict(o,("kind","counts","alpha","radii","audit"))
        need(o["kind"]=="sampling" and o["counts"]==count_rows(rows,spec,enc),"kernel counts mismatch")
        a=o["audit"]
        need(a["kind"]=="audit" and same(list(map(q,a["g"])),g) and same(list(map(q,a["s"])),s),"kernel targets mismatch")
        need(q(o["alpha"])==alpha and a["mode"]==spec["mode"] and q(a["threshold"])==spec["threshold"] and q(a["tol"])==spec["tol"],"kernel audit parameters")
        v=verify_sampling(o);count+=v["certificates"];exact+=v["exact"]
    return count,exact

def verified_fit(fit):
    strict(fit,("schema","spec","splits","encoders","models","kernels","summary","commitment"))
    need(fit["schema"]==SCHEMA+"/fit","fit schema")
    spec=normalize_spec(fit["spec"]);need(same(spec,fit["spec"]),"canonical spec mismatch")
    need(set(fit["splits"])==set(STAGES),"fit split coverage")
    splits={k:normalize_rows(fit["splits"][k],spec) for k in STAGES};validate_disjoint(splits)
    need(same(splits,fit["splits"]),"canonical rows mismatch")
    need(set(fit["encoders"])=={r["name"] for r in spec["representations"]},"encoder coverage")
    encoders={r["name"]:normalize_encoder(fit["encoders"][r["name"]],r,spec,splits["train"]) for r in spec["representations"]}
    need(same(encoders,fit["encoders"]),"canonical encoders mismatch")
    need(set(fit["models"])=={r["name"] for r in spec["baselines"]},"baseline coverage")
    models={r["name"]:normalize_model(fit["models"][r["name"]],r["kind"],len(spec["features"])) for r in spec["baselines"]}
    need(same(models,fit["models"]),"canonical predictors mismatch")
    counts=_kernels(fit["kernels"],splits["kernel"],spec,encoders)
    summary=fit_summary(spec,splits,encoders,fit["kernels"],models)
    need(same(summary,fit["summary"]),"fit summary mismatch")
    need(fit["commitment"]==digest({k:v for k,v in fit.items() if k!="commitment"}),"fit commitment mismatch")
    return dict(schema=fit["schema"],spec=spec,splits=splits,encoders=encoders,models=models,kernels=fit["kernels"],
                summary=summary,commitment=fit["commitment"]),counts

def verify_fit(fit):
    f,(c,e)=verified_fit(fit)
    return dict(commitment=f["commitment"],summary=f["summary"],certificates=c,exact=e,
                scope="conditional on frozen supplied inputs; fitting provenance and IID not established by replay")

def verify_empirical(job):
    strict(job,("kind","fit","test","test_kernels","summary","test_digest"))
    need(job["kind"]=="empirical_decision","empirical job kind")
    f,(c,e)=verified_fit(job["fit"]);spec=f["spec"]
    test=normalize_rows(job["test"],spec)
    need(same(test,job["test"]) and digest(test)==job["test_digest"],"test content/digest")
    validate_disjoint(f["splits"]|{"test":test})
    a,b=_kernels(job["test_kernels"],test,spec,f["encoders"])
    summary=test_summary(f,test,job["test_kernels"]);need(same(summary,job["summary"]),"test summary mismatch")
    return dict(certificates=c+a,exact=e+b,fit_commitment=f["commitment"],test_digest=job["test_digest"],
                fit_summary=f["summary"],test_summary=summary,confidence=1-spec["alpha"],
                assumptions="simultaneous conditional fixed-sample IID within each scenario/split; externally fixed target/scale and observed context; pre-test catalog freeze",
                scope="finite candidate catalog, not global model/representation optimum; no data-origin or temporal proof")
