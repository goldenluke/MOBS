"""Portable empirical contract: exact finite arithmetic, no fitting or solver dependencies."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import isqrt
from .protocol import canonical, need, number
from .common import key, subset_keys
from .verify import rational

SCHEMA = "mobs-empirical-1.7.8"
STAGES = ("train", "kernel", "validation")
MAX_ROWS = 30000
MAX_FEATURES = 256
MAX_POLICIES = 256

def q(x):
    if isinstance(x, Q):
        need(max(x.numerator.bit_length(), x.denominator.bit_length()) <= 512, "rational input limit")
        return x
    need(type(x) in (str, int, float), "numeric field required")
    return number(str(x))

def strict(obj, required, optional=()):
    need(isinstance(obj, dict) and set(required) <= set(obj) <= set(required) | set(optional), "unexpected or missing fields")

def array(x):
    need(isinstance(x,list),"array required")
    return x

def label(x):
    need(isinstance(x,str) and 0<len(x)<=128 and x.strip()==x, "invalid identifier")
    return x

def integer(x, lo, hi):
    need(type(x) is int and lo<=x<=hi, "integer outside bounds")
    return x

def digest(value):
    return sha256(canonical(value).encode("utf-8")).hexdigest()

def same(x,y):
    return canonical(x)==canonical(y)

def normalize_spec(spec):
    strict(spec, ("features","scenarios","representations"),
           ("contexts","baselines","alpha","threshold","tol","mode","state_budget","lambda","objective","context_switch","seed"))
    features=[label(x) for x in array(spec["features"])]
    need(0<len(features)<=MAX_FEATURES and len(set(features))==len(features),"feature coverage")
    scenarios=[]
    for r in array(spec["scenarios"]):
        strict(r,("id","target"),("scale",))
        scale=q(r.get("scale",1));need(scale>0,"scale must be positive")
        scenarios.append(dict(id=label(r["id"]),target=q(r["target"]),scale=scale))
    need(2<=len(scenarios)<=50 and len({r["id"] for r in scenarios})==len(scenarios),"scenario coverage")
    mode=spec.get("mode","full")
    subset_keys(len(scenarios),mode)
    contexts=[label(x) for x in array(spec.get("contexts",["all"]))]
    need(1<=len(contexts)<=8 and len(set(contexts))==len(contexts),"context coverage")
    budget=integer(spec.get("state_budget",32),1,200)
    reps=[]
    for r in array(spec["representations"]):
        strict(r,("name","kind"),("features","max_states","bins","components","cost"))
        name=label(r["name"]);kind=r["kind"];need(kind in ("quantile","categorical","pca","autoencoder","kmeans","supervised_kmeans"),"representation kind")
        cols=[label(x) for x in array(r.get("features",features))]
        need(bool(cols) and len(cols)==len(set(cols)) and set(cols)<=set(features),"representation features")
        states=integer(r.get("max_states",budget),1,budget)
        bins=integer(r.get("bins",4),2,16)
        components=integer(r.get("components",min(2,len(cols))),1,len(cols))
        cost=q(r.get("cost",0));need(cost>=0,"negative cost")
        reps.append(dict(name=name,kind=kind,features=cols,max_states=states,bins=bins,components=components,cost=cost))
    need(1<=len(reps)<=16 and len({r["name"] for r in reps})==len(reps),"representation catalog")
    baselines=[]
    for r in array(spec.get("baselines",[{"name":"constant","kind":"constant"}])):
        strict(r,("name","kind"),("cost",))
        b=dict(name=label(r["name"]),kind=r["kind"],cost=q(r.get("cost",0)))
        need(b["kind"] in ("constant","ridge","tree","boost","mlp") and b["cost"]>=0,"baseline kind/cost")
        baselines.append(b)
    names=["mobs/"+r["name"] for r in reps]+["baseline/"+r["name"] for r in baselines]
    need(len(names)<=24 and len(names)==len(set(names)),"candidate names")
    alpha=q(spec.get("alpha","1/20"));threshold=q(spec.get("threshold",0));tol=q(spec.get("tol","1/100"));penalty=q(spec.get("lambda",0))
    need(0<alpha<1 and min(threshold,tol,penalty)>=0,"statistical/decision parameters")
    objective=spec.get("objective","risk");need(objective in ("risk","regret"),"selector objective")
    switch=spec.get("context_switch",False);need(type(switch) is bool,"context_switch")
    need(not switch or len(names)**len(contexts)<=MAX_POLICIES,"context policy catalog exceeds limit")
    return dict(features=features,scenarios=scenarios,contexts=contexts,representations=reps,baselines=baselines,
                alpha=alpha,threshold=threshold,tol=tol,mode=mode,state_budget=budget,objective=objective,
                context_switch=switch,seed=integer(spec.get("seed",178),0,2**32-1),**{"lambda":penalty})

def normalize_rows(rows,spec):
    need(isinstance(rows,list) and 0<len(rows)<=MAX_ROWS,"row limit")
    ids=set();out=[];sc={r["id"] for r in spec["scenarios"]}
    for row in rows:
        strict(row,("id","scenario","x"),("context","group"))
        i=label(row["id"]);need(i not in ids,"duplicate row ID");ids.add(i)
        scenario=label(row["scenario"]);need(scenario in sc,"unknown scenario")
        context=label(row.get("context","all"));need(context in spec["contexts"],"unknown context")
        x=[q(v) for v in array(row["x"])];need(len(x)==len(spec["features"]),"feature dimension")
        out.append(dict(id=i,scenario=scenario,context=context,group=label(row.get("group",i)),x=x))
    need({r["scenario"] for r in out}==sc,"each split must cover every scenario")
    return out

def validate_disjoint(splits):
    ids=set();groups=set()
    for name,rows in splits.items():
        cur={r["id"] for r in rows};g={r["group"] for r in rows}
        need(not ids&cur and not groups&g,"ID or group overlap between splits")
        ids|=cur;groups|=g

def select_x(row, spec, cols):
    return [row["x"][spec["features"].index(c)] for c in cols]

def projection(x,enc):
    if enc["kind"] not in ("pca","autoencoder"):return x
    y=[sum((a-b)*w for a,b,w in zip(x,enc["center"],v)) for v in enc["matrix"]]
    return [max(Q(0),v+b) for v,b in zip(y,enc["bias"])] if enc["kind"]=="autoencoder" else y

def token(x,enc):
    z=projection(x,enc)
    if enc["kind"]=="categorical":return tuple(z)
    return tuple(bisect_right(c,v) for c,v in zip(enc["cuts"],z))

def encode_row(row,spec,enc):
    x=select_x(row,spec,enc["features"])
    if enc["kind"] in ("kmeans","supervised_kmeans"):
        return min(range(len(enc["centers"])),key=lambda j:sum((v-w)**2 for v,w in zip(x,enc["centers"][j])))
    t=token(x,enc)
    return next((i for i,v in enumerate(enc["symbols"]) if tuple(v)==t),len(enc["symbols"]))

def quantile_cuts(X,bins):
    out=[]
    for column in zip(*X):
        values=sorted(column);n=len(values)
        out.append(sorted(set(values[(n*j)//bins] for j in range(1,bins) if values[0]<values[(n*j)//bins]<=values[-1])))
    return out

def vocab(X,enc,states):
    freq=Counter(token(x,enc) for x in X)
    return [list(t) for t in sorted(freq,key=lambda t:(-freq[t],t))[:states-1]]

def normalize_encoder(enc,r,spec,train):
    base=("kind","features","states");kind=r["kind"];d=len(r["features"])
    extra={"categorical":("symbols",),"quantile":("symbols","cuts"),"pca":("symbols","cuts","center","matrix"),"autoencoder":("symbols","cuts","center","matrix","bias"),"kmeans":("centers",),"supervised_kmeans":("centers",)}[kind]
    strict(enc,base+extra)
    need(enc["kind"]==kind and enc["features"]==r["features"],"encoder specification mismatch")
    o=dict(kind=kind,features=r["features"],states=integer(enc["states"],1,r["max_states"]))
    X=[select_x(row,spec,r["features"]) for row in train]
    if kind in ("kmeans","supervised_kmeans"):
        o["centers"]=[[q(v) for v in row] for row in enc["centers"]]
        need(len(o["centers"])==o["states"] and all(len(v)==d for v in o["centers"]),"centroid dimensions")
        need(o["states"]<=len(X),"too many centroids")
        return o
    if kind in ("pca","autoencoder"):
        o["center"]=[q(v) for v in enc["center"]];o["matrix"]=[[q(v) for v in row] for row in enc["matrix"]]
        need(len(o["center"])==d and len(o["matrix"])==r["components"] and all(len(v)==d for v in o["matrix"]),"projection dimensions")
    if kind=="autoencoder":
        o["bias"]=[q(v) for v in enc["bias"]];need(len(o["bias"])==r["components"],"autoencoder bias")
    pd=r["components"] if kind in ("pca","autoencoder") else d
    if kind!="categorical":
        o["cuts"]=[[q(v) for v in c] for c in enc["cuts"]]
        need(len(o["cuts"])==pd and same(o["cuts"],quantile_cuts([projection(x,o) for x in X],r["bins"])),"training quantile boundaries mismatch")
    o["symbols"]=[[q(v) if kind=="categorical" else integer(v,0,r["bins"]-1) for v in t] for t in enc["symbols"]]
    need(all(len(t)==pd for t in o["symbols"]) and o["states"]==len(o["symbols"])+1,"symbol dimensions")
    need(same(o["symbols"],vocab(X,o,r["max_states"])),"training vocabulary mismatch")
    return o

def count_rows(rows,spec,enc):
    idx={r["id"]:i for i,r in enumerate(spec["scenarios"])}
    C=[[0]*enc["states"] for _ in idx]
    for row in rows:C[idx[row["scenario"]]][encode_row(row,spec,enc)]+=1
    return C

def targets(spec):
    return [r["target"] for r in spec["scenarios"]],[r["scale"] for r in spec["scenarios"]]

def clip(x,lo,hi):
    return min(hi,max(lo,x))

def decoder(spec,enc,cal):
    # For absent training/estimation symbols use the deterministic midpoint.
    audit=cal["audit"];cert=audit["certs"][key(range(len(spec["scenarios"])))]
    g,_=targets(spec);counts=cal["counts"]
    return [rational(v) if sum(row[j] for row in counts) else (min(g)+max(g))/2 for j,v in enumerate(cert["a"])]

def bounded_radius(n,m,alpha,B):
    # 2 exp(-2 n r^2/B²) per one bounded statistic; union over m.
    need(n>0 and m>0 and 0<alpha<1 and B>=0,"radius parameters")
    b=0
    while Q(2)**b<Q(2*m)/alpha:b+=1
    den=10**9;num=b*den**2;div=2*n
    z=isqrt(num//div);z+=z*z*div<num
    return B*min(Q(1),Q(z,den))

def catalog_policies(spec,names):
    names=sorted(names);need(bool(names),"empty model catalog")
    if spec["context_switch"]:
        return [list(p) for p in product(names,repeat=len(spec["contexts"]))]
    return [[name]*len(spec["contexts"]) for name in names]

def normalize_tree(tree,d):
    strict(tree,("nodes",))
    nodes=tree["nodes"];need(1<=len(nodes)<=4095,"tree size")
    out=[];pending=[0];seen=set()
    for i,node in enumerate(nodes):
        if set(node)=={"value"}:out.append(dict(value=q(node["value"])))
        else:
            strict(node,("feature","threshold","left","right"))
            out.append(dict(feature=integer(node["feature"],0,d-1),threshold=q(node["threshold"]),
                       left=integer(node["left"],i+1,len(nodes)-1),right=integer(node["right"],i+1,len(nodes)-1)))
    while pending:
        j=pending.pop();need(j not in seen,"tree duplicate parent");seen.add(j)
        if "value" not in out[j]:pending.extend((out[j]["left"],out[j]["right"]))
    need(len(seen)==len(nodes),"unreachable tree node")
    return dict(nodes=out)

def normalize_model(model,kind,d):
    need(model.get("kind")==kind,"model kind mismatch")
    if kind=="constant":
        strict(model,("kind","value"));return dict(kind=kind,value=q(model["value"]))
    if kind=="ridge":
        strict(model,("kind","coef","intercept"));need(len(model["coef"])==d,"linear dimension")
        return dict(kind=kind,coef=[q(x) for x in model["coef"]],intercept=q(model["intercept"]))
    if kind=="tree":
        strict(model,("kind","tree"));return dict(kind=kind,tree=normalize_tree(model["tree"],d))
    if kind=="mlp":
        strict(model,("kind","layers"));need(1<=len(model["layers"])<=3,"network depth")
        layers=[];width=d
        for layer in model["layers"]:
            strict(layer,("weights","bias"));w=[[q(v) for v in row] for row in layer["weights"]];b=[q(v) for v in layer["bias"]]
            need(1<=len(b)<=64 and len(w)==len(b) and all(len(row)==width for row in w),"network dimensions")
            layers.append(dict(weights=w,bias=b));width=len(b)
        need(width==1,"scalar network output")
        return dict(kind=kind,layers=layers)
    strict(model,("kind","initial","rate","trees"));need(1<=len(model["trees"])<=200,"ensemble size")
    rate=q(model["rate"]);need(0<rate<=1,"boost learning rate")
    return dict(kind=kind,initial=q(model["initial"]),rate=rate,trees=[normalize_tree(v,d) for v in model["trees"]])

def tree_predict(tree,x):
    j=0
    while "value" not in tree["nodes"][j]:
        v=tree["nodes"][j];j=v["left"] if x[v["feature"]]<=v["threshold"] else v["right"]
    return tree["nodes"][j]["value"]

def baseline_predict(model,x):
    kind=model["kind"]
    if kind=="constant":return model["value"]
    if kind=="ridge":return model["intercept"]+sum(w*v for w,v in zip(model["coef"],x))
    if kind=="tree":return tree_predict(model["tree"],x)
    if kind=="mlp":
        z=x
        for j,layer in enumerate(model["layers"]):
            z=[b+sum(w*v for w,v in zip(row,z)) for row,b in zip(layer["weights"],layer["bias"])]
            if j+1<len(model["layers"]):z=[max(Q(0),v) for v in z]
        return z[0]
    return model["initial"]+model["rate"]*sum(tree_predict(t,x) for t in model["trees"])

def predictions(rows,spec,encoders,kernels,models):
    g,_=targets(spec);lo,hi=min(g),max(g)
    a={name:decoder(spec,enc,kernels[name]) for name,enc in encoders.items()}
    out={}
    for r in rows:
        values={"mobs/"+name:a[name][encode_row(r,spec,enc)] for name,enc in encoders.items()}
        values.update({"baseline/"+name:baseline_predict(m,r["x"]) for name,m in models.items()})
        out[r["id"]]={n:clip(v,lo,hi) for n,v in values.items()}
    return out

def candidate_costs(spec):
    return {"mobs/"+r["name"]:r["cost"] for r in spec["representations"]}|{"baseline/"+r["name"]:r["cost"] for r in spec["baselines"]}

def policy_statistics(rows,spec,pred):
    costs=candidate_costs(spec);policies=catalog_policies(spec,costs);n=len(spec["scenarios"]);alpha=spec["alpha"]/4
    sid={s["id"]:i for i,s in enumerate(spec["scenarios"])};ctx={c:i for i,c in enumerate(spec["contexts"])}
    g,s=targets(spec);span=max(g)-min(g);N=Counter(r["scenario"] for r in rows);stats=[]
    # Use sufficient statistics by scenario/context/model, not row x policy loops.
    sums={};counts=Counter()
    for r in rows:
        i=sid[r["scenario"]];j=ctx[r["context"]];counts[i,j]+=1
        for name,p in pred[r["id"]].items():
            k=(i,j,name);sums[k]=sums.get(k,Q(0))+abs(p-g[i])/s[i]
    family=2*n*len(policies)
    for policy in policies:
        raw=[];reg=[];cost_by_scenario=[];raw_intervals=[];intervals=[]
        maxcost=max(costs[name] for name in policy)
        for i,scenario in enumerate(spec["scenarios"]):
            count=N[scenario["id"]];x=sum(sums.get((i,j,name),Q(0)) for j,name in enumerate(policy))/count
            c=sum(counts[i,j]*costs[name] for j,name in enumerate(policy))/count
            v=x+spec["lambda"]*c;B=span/s[i];C=B+spec["lambda"]*maxcost
            rb=bounded_radius(count,family,alpha,B);rc=bounded_radius(count,family,alpha,C)
            raw.append(x);reg.append(v);cost_by_scenario.append(c)
            raw_intervals.append([max(Q(0),x-rb),min(B,x+rb)])
            intervals.append([max(Q(0),v-rc),min(C,v+rc)])
        stats.append(dict(policy=policy,scenario_losses=raw,scenario_costs=cost_by_scenario,scenario_objectives=reg,
             mean_loss=sum(N[z["id"]]*x for z,x in zip(spec["scenarios"],raw))/len(rows),
             raw_intervals=raw_intervals,raw_risk=[max(x[0] for x in raw_intervals),max(x[1] for x in raw_intervals)],
             intervals=intervals,risk=[max(x[0] for x in intervals),max(x[1] for x in intervals)]))
    bestlo=[min(r["intervals"][i][0] for r in stats) for i in range(n)]
    besthi=[min(r["intervals"][i][1] for r in stats) for i in range(n)]
    bestemp=[min(r["scenario_objectives"][i] for r in stats) for i in range(n)]
    for r in stats:
        r["regret"]=[max(Q(0),max(x[0]-y for x,y in zip(r["intervals"],besthi))),
                     max(Q(0),max(x[1]-y for x,y in zip(r["intervals"],bestlo)))]
        r["empirical_regret"]=max(x-y for x,y in zip(r["scenario_objectives"],bestemp))
    return stats

def select_policy(stats,spec):
    objective=spec["objective"]
    selected=min(stats,key=lambda r:(r[objective][1],r["policy"]))
    lower=min(r[objective][0] for r in stats);upper=selected[objective][1]
    return dict(policy=selected["policy"],objective=objective,catalog_optimum=[lower,upper],
                selected_interval=selected[objective],optimality_gap_upper=upper-lower,
                certified_optimal=selected[objective][1]<=min((r[objective][0] for r in stats if r is not selected),default=upper))

def profile_summary(sampling,spec):
    a=sampling["audit"];summary=a["summary"];eps=rational(a["epsilon"]);g,s=targets(spec);bound=max((max(g)-min(g))/v for v in s)
    robust=lambda interval:[max(Q(0),rational(interval[0])-eps),min(bound,rational(interval[1])+eps)]
    result=dict(empirical_risk=list(map(rational,summary["risk"])),population_risk=robust(summary["risk"]),optimization_gap=rational(summary["risk"][1])-rational(summary["risk"][0]))
    n=len(g)
    if "pair" in summary:
        pair=robust(summary["pair"]);risk=result["population_risk"]
        exc=[max(Q(0),risk[0]-pair[1]),max(Q(0),risk[1]-pair[0])] if n>2 else [Q(0),Q(0)]
        result.update(pair=summary["pair"],population_pair=pair,collective_excess=summary["excess"] if n>2 else [Q(0),Q(0)],
                      population_collective_excess=exc,discordance=summary["discordance"],
                      population_discordance="certified" if pair[1]<=spec["threshold"]<risk[0] else "excluded" if pair[0]>spec["threshold"] or risk[1]<=spec["threshold"] else "inconclusive")
        if n==2:result["population_discordance"]="excluded"
    if "profile" in summary:
        p=[robust(x) for x in summary["profile"]];p[0]=[Q(0),Q(0)]
        # Tighten monotone bounds, without assuming intervals close.
        for j in range(1,n):p[j][0]=max(p[j][0],p[j-1][0])
        for j in range(n-2,-1,-1):p[j][1]=min(p[j][1],p[j+1][1])
        risk=p[-1];tol=spec["tol"]
        lo=next(k for k,x in enumerate(p,1) if x[1]>=risk[0]-tol)
        hi=next((k for k,x in enumerate(p,1) if x[0]>=risk[1]-tol),n)
        result.update(profile=summary["profile"],population_profile=p,approximate_critical_order=[lo,hi],
                      empirical_critical_order=summary.get("kappa"))
        # List witnesses for each empirical lower envelope; no uniqueness or population minimality claim.
        witnesses=[]
        for k in range(1,n+1):
            candidates=[j for j in subset_keys(n,"full") if len(j)<=k]
            chosen=min(candidates,key=lambda j:(-rational(a["certs"][key(j)]["D"]),len(j),j))
            witnesses.append([spec["scenarios"][i]["id"] for i in chosen])
        result["lower_witnesses"]=witnesses
    return result

def representation_selection(spec,encoders,kernels):
    rows=[]
    for r in spec["representations"]:
        name=r["name"];p=profile_summary(kernels[name],spec);cost=r["cost"]
        interval=[v+spec["lambda"]*cost for v in p["population_risk"]]
        rows.append(dict(name=name,states=encoders[name]["states"],cost=cost,profile=p,objective=interval))
    winner=min(rows,key=lambda r:(r["objective"][1],r["states"],r["name"]))
    frontier=[]
    for r in rows:
        dominates=lambda t:t is not r and t["states"]<=r["states"] and t["cost"]<=r["cost"] and t["profile"]["population_risk"][1]<=r["profile"]["population_risk"][0] and (t["states"]<r["states"] or t["cost"]<r["cost"] or t["profile"]["population_risk"][1]<r["profile"]["population_risk"][0])
        if not any(dominates(t) for t in rows):frontier.append(r["name"])
    return dict(rows=rows,selected=winner["name"],catalog_optimum=[min(r["objective"][0] for r in rows),winner["objective"][1]],not_certifiably_dominated=frontier)

def fit_summary(spec,splits,encoders,kernels,models):
    pred=predictions(splits["validation"],spec,encoders,kernels,models)
    stats=policy_statistics(splits["validation"],spec,pred)
    return dict(representations=representation_selection(spec,encoders,kernels),
                validation=stats,selector=select_policy(stats,spec))

def test_summary(fit,test,test_kernels):
    spec=fit["spec"];enc=fit["encoders"];kern=fit["kernels"];models=fit["models"]
    stats=policy_statistics(test,spec,predictions(test,spec,enc,kern,models))
    selected=next(r for r in stats if r["policy"]==fit["summary"]["selector"]["policy"])
    chosen=fit["summary"]["representations"]["selected"]
    result=[]
    for name in enc:
        constant=next(r for r in stats if r["policy"]==["mobs/"+name]*len(spec["contexts"]))
        prof=profile_summary(test_kernels[name],spec);risk=constant["raw_risk"];opt=prof["population_risk"]
        result.append(dict(name=name,retrospective_profile=prof,frozen_decoder_risk=risk,
            frozen_decoder_empirical_risk=max(constant["scenario_losses"]),frozen_decoder_mean_loss=constant["mean_loss"],
            population_algorithmic_gap=[max(Q(0),risk[0]-opt[1]),max(Q(0),risk[1]-opt[0])]))
    return dict(frozen_policy=selected,selected_representation=chosen,representations=result,
                retrospective_policies=stats,retrospective_catalog_best=min(r[spec["objective"]][1] for r in stats))
