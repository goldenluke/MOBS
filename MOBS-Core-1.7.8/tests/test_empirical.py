import copy
import json
import unittest
from fractions import Fraction as Q
from mobs.empirical import fit_empirical,evaluate_empirical,empirical_decision,predict
from mobs.empirical_contract import (normalize_spec,normalize_rows,policy_statistics,select_policy,
    bounded_radius,digest,profile_summary,canonical,predictions)
from mobs.empirical_verify import verify_fit,verify_empirical
from mobs.empirical_counts import compress_counts,empirical_count_job,verify_count_job
from mobs.verify import verify_job
from mobs.engine import audit

def star(n=24):
    spec=dict(features=["symbol","noise"],scenarios=[dict(id="C",target=0),dict(id="L",target=1),dict(id="R",target=1)],
         representations=[dict(name="symbol",kind="categorical",features=["symbol"],max_states=3)],
         baselines=[dict(name="mid",kind="constant")],threshold="2/5",tol="0")
    splits={}
    for stage in ["train","kernel","validation","test"]:
        splits[stage]=[dict(id=f"{stage}-{sc}-{j}",scenario=sc,x=[j%2 if sc=="C" else int(sc=="R"),j%3]) for sc in ["C","L","R"] for j in range(n)]
    return spec,splits

class Empirical(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.spec,cls.splits=star()
        cls.job=empirical_decision(cls.spec,cls.splits)
        cls.wire=json.loads(canonical(cls.job))

    def test_full_star(self):
        r=verify_job(self.wire)
        a=r["fit_summary"]["representations"]["rows"][0]["profile"]
        self.assertEqual(a["empirical_risk"],[Q(1,2)]*2)
        self.assertEqual(list(map(Q,a["collective_excess"])),[Q(1,6)]*2)
        self.assertEqual(a["empirical_critical_order"],3)
        self.assertEqual(a["discordance"],"certified")
        self.assertEqual(a["population_discordance"],"inconclusive")
        self.assertEqual(r["certificates"],14)
        self.assertEqual(r["exact"],14)

    def test_frozen_fit(self):
        fit=self.job["fit"];test=copy.deepcopy(self.splits["test"]);test[0]["x"]=[999,999]
        second=evaluate_empirical(fit,test)
        self.assertEqual(second["fit"]["commitment"],fit["commitment"])
        self.assertEqual(second["fit"]["summary"]["selector"],fit["summary"]["selector"])
        self.assertNotEqual(second["test_digest"],self.job["test_digest"])

    def test_fit_reject_test(self):
        with self.assertRaises(ValueError):fit_empirical(self.spec,self.splits)

    def test_duplicate_id(self):
        s=copy.deepcopy(self.splits);s["validation"][0]["id"]=s["train"][0]["id"]
        with self.assertRaises(ValueError):empirical_decision(self.spec,s)

    def test_group_overlap(self):
        s=copy.deepcopy(self.splits);s["train"][0]["group"]="patient";s["test"][0]["group"]="patient"
        with self.assertRaises(ValueError):empirical_decision(self.spec,s)

    def test_missing_scenario(self):
        s=copy.deepcopy(self.splits);s["test"]=[r for r in s["test"] if r["scenario"]!="L"]
        with self.assertRaises(ValueError):empirical_decision(self.spec,s)

    def test_bad_numeric(self):
        s=copy.deepcopy(self.splits);s["train"][0]["x"][0]=float("nan")
        with self.assertRaises(ValueError):empirical_decision(self.spec,s)

    def test_unknown_context(self):
        s=copy.deepcopy(self.splits);s["validation"][0]["context"]="future"
        with self.assertRaises(ValueError):empirical_decision(self.spec,s)

    def test_tamper_counts(self):
        o=copy.deepcopy(self.wire);o["fit"]["kernels"]["symbol"]["counts"][0][0]+=1
        with self.assertRaises(ValueError):verify_empirical(o)

    def test_tamper_test_profile(self):
        o=copy.deepcopy(self.wire);o["summary"]["representations"][0]["retrospective_profile"]["population_collective_excess"]=["1","1"]
        with self.assertRaises(ValueError):verify_empirical(o)

    def test_tamper_fit_selector(self):
        o=copy.deepcopy(self.wire);current=o["fit"]["summary"]["selector"]["policy"];o["fit"]["summary"]["selector"]["policy"]=["mobs/symbol"] if current==["baseline/mid"] else ["baseline/mid"]
        o["fit"]["commitment"]=digest({k:v for k,v in o["fit"].items() if k!="commitment"})
        with self.assertRaises(ValueError):verify_empirical(o)

    def test_tamper_vocabulary(self):
        o=copy.deepcopy(self.wire);o["fit"]["encoders"]["symbol"]["symbols"][0]=["55"]
        o["fit"]["commitment"]=digest({k:v for k,v in o["fit"].items() if k!="commitment"})
        with self.assertRaises(ValueError):verify_empirical(o)

    def test_tamper_dual(self):
        o=copy.deepcopy(self.wire);o["fit"]["kernels"]["symbol"]["audit"]["certs"]["0,1,2"]["p"]=["0","0","0"]
        with self.assertRaises(ValueError):verify_empirical(o)

    def test_tamper_test_data(self):
        o=copy.deepcopy(self.wire);o["test"][0]["x"][0]="100"
        with self.assertRaises(ValueError):verify_empirical(o)

    def test_fit_commitment(self):
        o=copy.deepcopy(self.wire["fit"]);o["commitment"]="0"*64
        with self.assertRaises(ValueError):verify_fit(o)

    def test_predict_unlabeled(self):
        fit=self.wire["fit"];p=predict(fit,[dict(id="new",x=[999,0])])
        self.assertEqual(p[0]["prediction"],Q(1,2))
        self.assertIn(p[0]["model"],["mobs/symbol","baseline/mid"])
        with self.assertRaises(ValueError):predict(fit,[dict(id="x",x=[0,0],scenario="L")])

    def test_binary_excess(self):
        spec,splits=star();spec["scenarios"]=spec["scenarios"][:2];spec["mode"]="pairs"
        splits={k:[r for r in v if r["scenario"]!="R"] for k,v in splits.items()}
        p=empirical_decision(spec,splits)["fit"]["summary"]["representations"]["rows"][0]["profile"]
        self.assertEqual(p["population_collective_excess"],[0,0])
        self.assertEqual(p["population_discordance"],"excluded")

    def test_radius(self):
        a=bounded_radius(100,20,Q(1,20),Q(1))
        b=bounded_radius(1000,20,Q(1,20),Q(1))
        self.assertTrue(0<b<a<=1)
        self.assertTrue(bounded_radius(1,100,Q(1,20),Q(1))==1)

    def test_context_selector_and_regret(self):
        spec,_=star();spec["scenarios"]=spec["scenarios"][:2];spec["contexts"]=["left","right"];spec["context_switch"]=True
        spec["objective"]="regret";spec=normalize_spec(spec)
        rows=[];pred={}
        for i,sc in enumerate(spec["scenarios"]):
            for c in spec["contexts"]:
                for j in range(600):
                    id=f"{i}-{c}-{j}";rows.append(dict(id=id,scenario=sc["id"],context=c,x=[0,0]))
                    pred[id]={"mobs/symbol":sc["target"] if c=="left" else 1-sc["target"],"baseline/mid":sc["target"] if c=="right" else 1-sc["target"]}
        rows=normalize_rows(rows,spec);stats=policy_statistics(rows,spec,pred)
        sel=select_policy(stats,spec)
        self.assertEqual(sel["policy"],["mobs/symbol","baseline/mid"])
        self.assertEqual(next(r["empirical_regret"] for r in stats if r["policy"]==sel["policy"]),0)

    def test_policy_catalog_limit(self):
        spec,_=star();spec["contexts"]=[str(i) for i in range(8)];spec["context_switch"]=True
        spec["baselines"].append(dict(name="ridge",kind="ridge"))
        with self.assertRaises(ValueError):normalize_spec(spec)

    def test_compression_lift(self):
        C=[[1,2,0,0],[2,4,3,0],[0,0,5,0]]
        c,m=compress_counts(C);self.assertEqual(c,[[3,0],[6,3],[0,5]]);self.assertEqual(m,[0,0,1,-1])
        job=empirical_count_job(C,[0,1,2],mode="full");report=verify_count_job(json.loads(canonical(job)))
        self.assertEqual(report["compressed_states"],2)
        original=audit([[Q(v,sum(r)) for v in r] for r in C],[0,1,2],mode="full")
        self.assertEqual(original["summary"]["profile"],job["audit"]["summary"]["profile"])

    def test_compression_limits(self):
        C=[[1]*3000,[2]*3000]
        job=empirical_count_job(C,[0,1]);r=verify_count_job(job)
        self.assertEqual(r["compressed_states"],1);self.assertEqual(r["summary"]["risk"],[Q(1,2)]*2)

    def test_compression_tamper(self):
        job=empirical_count_job([[1,2],[2,4]],[0,1]);job["compressed"][0][0]+=1
        with self.assertRaises(ValueError):verify_count_job(job)

    def test_catalog_models_and_pca(self):
        try:import sklearn
        except ImportError:self.skipTest("empirical extra not installed")
        spec,splits=star()
        spec["representations"]+=[dict(name="quant",kind="quantile",max_states=4),dict(name="pca",kind="pca",max_states=4),dict(name="kmeans",kind="kmeans",max_states=3),dict(name="auto",kind="autoencoder",max_states=4,components=2),dict(name="super",kind="supervised_kmeans",max_states=3)]
        spec["baselines"]+=[dict(name="ridge",kind="ridge"),dict(name="tree",kind="tree"),dict(name="boost",kind="boost"),dict(name="mlp",kind="mlp")]
        job=empirical_decision(spec,splits);report=verify_empirical(json.loads(canonical(job)))
        self.assertEqual(report["certificates"],84)
        self.assertEqual(len(job["fit"]["summary"]["validation"]),11)
        self.assertEqual({x["kind"] for x in job["fit"]["models"].values()},{"constant","ridge","tree","boost","mlp"})

if __name__=="__main__":unittest.main()
