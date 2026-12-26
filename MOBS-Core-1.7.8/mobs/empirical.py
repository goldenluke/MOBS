"""MOBS 1.7.8 empirical proposer and two-stage workflow.

Training fits a finite catalog of frozen representations/predictors. Kernel
estimation, validation and test are disjoint. Exact Core certificates and a
portable verifier, rather than floating-point solver status, support claims.
"""
from fractions import Fraction as Q
from .empirical_contract import *
from .engine import audit
from .common import tv_radius
from .empirical_verify import verify_fit, verified_fit, verify_empirical

def approximate(x):
    # The serialized rational predictor/encoder IS the deployed model.
    return q(str(float(x))).limit_denominator(10**8)

def fit_encoder(r,spec,train):
    X=[select_x(row,spec,r["features"]) for row in train]
    kind=r["kind"];enc=dict(kind=kind,features=r["features"])
    if kind in ("kmeans","supervised_kmeans"):
        import numpy as np
        from sklearn.cluster import KMeans
        mat=np.asarray(X,dtype=float);n=min(r["max_states"],len(X),len(set(map(tuple,X))))
        if kind=="kmeans":
            est=KMeans(n_clusters=n,random_state=spec["seed"],n_init=10).fit(mat)
            centers=est.cluster_centers_
        else:
            scenario_ids=[s["id"] for s in spec["scenarios"]]
            need(r["max_states"]>=len(scenario_ids),"supervised codebook needs one state per scenario")
            buckets=[mat[[j for j,v in enumerate(train) if v["scenario"]==name]] for name in scenario_ids]
            limits=[len(set(map(tuple,b))) for b in buckets]
            allocation=[1]*len(buckets)
            while sum(allocation)<r["max_states"]:
                remaining=[j for j,b in enumerate(buckets) if allocation[j]<limits[j]]
                if not remaining:break
                j=max(remaining,key=lambda h:(len(buckets[h])/allocation[h],-h));allocation[j]+=1
            centers=np.concatenate([KMeans(n_clusters=k,random_state=spec["seed"],n_init=10).fit(b).cluster_centers_ for b,k in zip(buckets,allocation)],axis=0)
        enc["centers"]=[[approximate(x) for x in row] for row in centers];enc["states"]=len(centers)
    else:
        if kind in ("pca","autoencoder"):
            import numpy as np
            mat=np.asarray(X,dtype=float);need(r["components"]<=min(mat.shape),"PCA components exceed training rank dimensions")
            center=mat.mean(axis=0);scale=mat.std(axis=0);scale[scale==0]=1
            standardized=(mat-center)/scale
            enc["center"]=[approximate(x) for x in center]
            if kind=="pca":
                _,_,vt=np.linalg.svd(standardized,full_matrices=False)
                enc["matrix"]=[[approximate(w) for w in v/scale] for v in vt[:r["components"]]]
            else:
                from sklearn.neural_network import MLPRegressor
                est=MLPRegressor(hidden_layer_sizes=(r["components"],),activation="relu",solver="lbfgs",
                                 max_iter=200,random_state=spec["seed"]).fit(standardized,standardized)
                enc["matrix"]=[[approximate(w) for w in v/scale] for v in est.coefs_[0].T]
                enc["bias"]=[approximate(x) for x in est.intercepts_[0]]
        if kind!="categorical":enc["cuts"]=quantile_cuts([projection(x,enc) for x in X],r["bins"])
        enc["symbols"]=vocab(X,enc,r["max_states"]);enc["states"]=len(enc["symbols"])+1
    return normalize_encoder(enc,r,spec,train)

def export_tree(est):
    t=est.tree_;nodes=[]
    for i in range(t.node_count):
        if t.children_left[i]==t.children_right[i]:
            nodes.append(dict(value=approximate(t.value[i,0,0])))
        else:
            # sklearn inference internally casts features to float32. We
            # explicitly deploy rational thresholds and exact comparisons instead.
            nodes.append(dict(feature=int(t.feature[i]),threshold=approximate(t.threshold[i]),
                              left=int(t.children_left[i]),right=int(t.children_right[i])))
    return dict(nodes=nodes)

def fit_model(b,spec,rows):
    kind=b["kind"];g,_=targets(spec)
    y=[{r["id"]:r["target"] for r in spec["scenarios"]}[v["scenario"]] for v in rows]
    if kind=="constant":return dict(kind=kind,value=(min(g)+max(g))/2)
    import numpy as np
    X=np.asarray([r["x"] for r in rows],dtype=float);Y=np.asarray(y,dtype=float)
    if kind=="ridge":
        from sklearn.linear_model import Ridge
        est=Ridge(alpha=1).fit(X,Y)
        model=dict(kind=kind,coef=[approximate(v) for v in est.coef_],intercept=approximate(est.intercept_))
    elif kind=="tree":
        from sklearn.tree import DecisionTreeRegressor
        est=DecisionTreeRegressor(max_depth=4,min_samples_leaf=5,random_state=spec["seed"]).fit(X,Y)
        model=dict(kind=kind,tree=export_tree(est))
    elif kind=="mlp":
        from sklearn.neural_network import MLPRegressor
        center=X.mean(axis=0);scale=X.std(axis=0);scale[scale==0]=1
        est=MLPRegressor(hidden_layer_sizes=(8,),activation="relu",solver="lbfgs",max_iter=250,random_state=spec["seed"]).fit((X-center)/scale,Y)
        layers=[]
        for j,(w,bias) in enumerate(zip(est.coefs_,est.intercepts_)):
            weights=w.T
            if j==0:
                weights=weights/scale
                bias=bias-weights@center
            layers.append(dict(weights=[[approximate(v) for v in row] for row in weights],bias=[approximate(v) for v in bias]))
        model=dict(kind=kind,layers=layers)
    else:
        from sklearn.ensemble import GradientBoostingRegressor
        est=GradientBoostingRegressor(n_estimators=32,max_depth=2,min_samples_leaf=5,learning_rate=0.1,random_state=spec["seed"]).fit(X,Y)
        model=dict(kind=kind,initial=approximate(est.init_.constant_[0,0]),rate=approximate(est.learning_rate),
                   trees=[export_tree(v[0]) for v in est.estimators_])
    return normalize_model(model,kind,len(spec["features"]))

def sampling_job(C,spec):
    g,s=targets(spec);alpha=spec["alpha"]/(4*len(spec["representations"]))
    K=[[Q(x,sum(row)) for x in row] for row in C]
    radii=[tv_radius(sum(row),len(row),len(C),alpha) for row in C]
    eta=max((max(g)-min(g))*r/z for r,z in zip(radii,s))
    return dict(kind="sampling",counts=C,alpha=alpha,radii=radii,
                audit=audit(K,g,s,mode=spec["mode"],threshold=spec["threshold"],epsilon=eta,tol=spec["tol"]))

def fit_empirical(spec,splits):
    spec=normalize_spec(spec);need(set(splits)==set(STAGES),"only train/kernel/validation allowed at fit")
    splits={name:normalize_rows(splits[name],spec) for name in STAGES};validate_disjoint(splits)
    train=splits["train"];enc={r["name"]:fit_encoder(r,spec,train) for r in spec["representations"]}
    kernels={name:sampling_job(count_rows(splits["kernel"],spec,e),spec) for name,e in enc.items()}
    models={r["name"]:fit_model(r,spec,train) for r in spec["baselines"]}
    o=dict(schema=SCHEMA+"/fit",spec=spec,splits=splits,encoders=enc,kernels=kernels,models=models,
           summary=fit_summary(spec,splits,enc,kernels,models))
    o["commitment"]=digest(o);verify_fit(o);return o

def evaluate_empirical(fit,test):
    f,_=verified_fit(fit);spec=f["spec"]
    test=normalize_rows(test,spec);validate_disjoint(f["splits"]|{"test":test})
    test_kernels={n:sampling_job(count_rows(test,spec,e),spec) for n,e in f["encoders"].items()}
    o=dict(kind="empirical_decision",fit=fit,test=test,test_digest=digest(test),test_kernels=test_kernels,
           summary=test_summary(f,test,test_kernels));verify_empirical(o);return o

def empirical_decision(spec,splits):
    need(set(splits)==set(STAGES)|{"test"},"four splits required")
    return evaluate_empirical(fit_empirical(spec,{k:splits[k] for k in STAGES}),splits["test"])

def predict(fit,rows):
    """Frozen policy predictions on unlabeled observations. No scenario input required."""
    f,_=verified_fit(fit);spec=f["spec"];chosen=f["summary"]["selector"]["policy"];idx={c:j for j,c in enumerate(spec["contexts"])}
    clean=[];seen=set()
    for r in rows:
        strict(r,("id","x"),("context",))
        i=label(r["id"]);need(i not in seen,"duplicate inference ID");seen.add(i)
        context=label(r.get("context","all"));need(context in idx,"unknown deployment context")
        x=[q(v) for v in r["x"]];need(len(x)==len(spec["features"]),"feature dimension")
        clean.append(dict(id=i,x=x,context=context))
    need(0<len(clean)<=MAX_ROWS,"inference row limit")
    p=predictions(clean,spec,f["encoders"],f["kernels"],f["models"])
    return [dict(id=r["id"],model=chosen[idx[r["context"]]],prediction=p[r["id"]][chosen[idx[r["context"]]]]) for r in clean]
