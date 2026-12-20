"""Replays existing measured matrices; no fresh timing or independent external validation."""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as Q
import json
from mobs.protocol import canonical
from mobs.contextual_cad_models import fit,select,loss,distribution,reward
from mobs.contextual_cad_contract import context_for
from mobs.contextual_cad_evaluation import regret,evaluate
from mobs.learned_cad_contract import fit as baseline_fit,rank
from mobs.adaptive_cad_contract import initial_order,features,ROUTES
from tools.learned_cad_experiment import historical,new_cases,CAP,OPTS
from mobs.cad_contract import raw_eliminate
ROOT=Path(__file__).resolve().parents[1]

def run(rows,problems,training=None,online=False,seed=0):
    by=defaultdict(dict)
    for r in rows:by[r['instance']][r['route']]=r
    result={}; matrix=[];actions=defaultdict(list);policy_rows=defaultdict(list); current={}
    for name in sorted(by):
        raw,sense=problems[name];observed=by[name];group=next(iter(observed.values()))['group'];h=initial_order(features(raw,OPTS['ordering']),OPTS);ctx=context_for(raw,OPTS,sense)
        train=[r for r in rows if r['group']!=group] if training is None else training
        assert not any(r['instance']==name for r in train)
        b=baseline_fit(train);base=rank(raw,OPTS,b,sense)
        a0=fit(baseline=b,seed=seed);ls={a:loss(r,a0) for a,r in observed.items()};matrix.append(ls)
        single=min(ROUTES,key=lambda a:(sum(loss(r,a0) for r in train if r['route']==a),a))
        decisions={'heuristic':h[0],'supervised':base['order'][0],'fixed_training':single}
        for alg in ('epsilon_greedy','linucb'):
            a=current.get(alg) if online else None
            if a is None:a=fit(baseline=b,algorithm=alg,seed=seed,epsilon='1/5')
            d=select(a,ctx,h,h,name);decisions[alg]=d['action'];policy_rows[alg].append(dict(instance=name,decision=d,observed_reward=str(reward(observed[d['action']],a))))
            if online:
                old=a['baseline']; current[alg]=dict(a,baseline=baseline_fit(old['rows']+[observed[d['action']]],**{k:v for k,v in old.items() if k not in ('schema','rows')}))
        for k,a in decisions.items():actions[k].append(a)
    for k,aa in actions.items():
        result[k]=regret(matrix,aa)|dict(first_solved=sum(by[n][a]['solved'] for n,a in zip(sorted(by),aa)),mean_first_loss=Q(sum(m[a] for m,a in zip(matrix,aa)),len(aa)),actions=aa)
    return dict(instances=len(by),policies=result,decisions=dict(policy_rows),order=sorted(by),online=online,seed=seed)

def main():
    t=json.loads((ROOT/'release/artifacts/reports/learned_cad_telemetry.json').read_text());train=t['training'];test=t['prospective'];_,probs=historical();new={n:(raw_eliminate(**s,limits=CAP),None) for n,s in new_cases().items()}
    report=dict(scope='Recorded full route matrix; clipped first-attempt loss, not real online runtime or portfolio speedup. Prequential order alphabetical, one selected feedback per instance. Holdout already used in 1.6.59; not independent new data.',training_records=len(train),holdout_records=len(test),grouped_cv=run(train,probs),frozen_holdout=run(test,new,train),prequential_holdout=[run(test,new,train,True,seed) for seed in range(10)])
    (ROOT/'release/artifacts/reports/contextual_cad_validation.json').write_text(canonical(report)+'\n');(ROOT/'release/artifacts/reports/contextual_cad_model.json').write_text(canonical(fit(train))+'\n')
    print(canonical({k:{p:{'mean_first_loss':v['mean_first_loss'],'first_solved':v['first_solved']} for p,v in report[k]['policies'].items()} for k in ('grouped_cv','frozen_holdout')}))
if __name__=='__main__':main()
