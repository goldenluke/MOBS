"""Retrospective grouped CV on 1.6.58 measurements + prospective synthetic controls.
Recorded times are telemetry, not proofs, and are never regenerated during verification.
"""
from pathlib import Path
from time import perf_counter_ns
from collections import Counter
from fractions import Fraction as Q
import json
from mobs.adaptive_cad_benchmark import cases
from mobs.cad_contract import raw_eliminate,optimize_model
from mobs.adaptive_cad_contract import ROUTES,settings,execute,finish_endpoint
from mobs.learned_cad_contract import fit,rank,telemetry,fingerprint
from mobs.protocol import canonical
from mobs.exact_real_contract import var,atom,plus,times,const,conj,disj,ser
from tools.adaptive_cad_validation import agree
from mobs.learned_cad import learned_cad_eliminate
from mobs.verify import verify_job

ROOT=Path(__file__).resolve().parents[1]
FAMILIES={
 'roots':['square-root-qe','quadratic-parameters','nullification','degree-drop','common-root','conjugate-filter','irrational-tower','reordered-free','irrational-optimum','open-irrational'],
 'quantifiers':['forall-exists-false','three-blocks','quantified-optimum'],
 'trivial':['constant-true','unbounded','empty'],
 'optimization':['circle-maximum','infinity-path','collective'],
 'decomposition':['shared-parameter-five','guarded-connected','strict-guard','lazy-seven'],
 'inequality':['inequalities']}
GROUP={n:g for g,ns in FAMILIES.items() for n in ns}
CAP=dict(max_cells=300,max_projection=80,max_work=100000)
OPTS=settings(budget_divisors=[1])

def raw_case(spec):
    s=dict(spec);kind=s.pop('kind');lim=CAP|s.pop('limits',{})
    if kind.endswith('_optimize') and not kind.endswith('_quantified_optimum'):
        sense=s.get('sense','min');return optimize_model(**dict(s,sense=sense,limits=lim)),sense
    if kind.endswith('_quantified_optimum'):
        sense=s.pop('sense','min');free=[s.pop('value_variable',0)];return raw_eliminate(**s,free_variables=free,limits=lim),sense
    return raw_eliminate(**s,limits=lim),None


def historical():
    old=json.loads((ROOT/'release/artifacts/reports/adaptive_cad_validation.json').read_text());out=[];problems={}
    for r in old['rows']:
        n=r['name'];raw,sense=raw_case(cases()[n]);problems[n]=(raw,sense)
        for route,v in r['routes'].items():
            out.append(telemetry(raw,OPTS,route,v['status']!='unknown',max(1,round(v['seconds']*1000000)),n,GROUP[n],origin='1.6.58_paired_measurements',sense=sense))
    return out,problems


def evaluate(rows,problems,training=None):
    records=[];allgroups=sorted(set(r['group'] for r in rows))
    for n,(raw,sense) in sorted(problems.items()):
        observed={r['route']:r for r in rows if r['instance']==n};group=next(iter(observed.values()))['group']
        train=[r for r in rows if r['group']!=group] if training is None else training
        model=fit(train);pr=rank(raw,OPTS,model,sense);pen=model['penalty'];loss=lambda r:r['cost']+(0 if r['solved'] else pen)
        single=sorted(ROUTES,key=lambda a:(sum(loss(r) for r in train if r['route']==a),a))[0]
        # All historical routes have equal counts; prospective uses same training set.
        orders={'learned':pr['order'],'heuristic':pr['heuristic'],'single_best_training':[single]+[a for a in ROUTES if a!=single],'oracle':sorted(ROUTES,key=lambda a:(loss(observed[a]),a))}
        row=dict(instance=n,group=group,training_instances=len(set(r['instance'] for r in train)),learning_used=pr['learned'],policies={})
        assert not any(r['instance']==n for r in train)
        if training is None:assert all(r['group']!=group for r in train)
        for k,order in orders.items():
            a=observed[order[0]];spent=0;solved=False;attempts=0
            for route in order:
                r=observed[route];spent+=r['cost'];attempts+=1
                if r['solved']:solved=True;break
            row['policies'][k]=dict(first=order[0],first_solved=a['solved'],first_penalized_cost=loss(a),simulated_portfolio_cost=spent+(0 if solved else pen),simulated_portfolio_solved=solved,attempts=attempts)
        records.append(row)
    return dict(instances=len(records),groups=allgroups,learning_used=sum(r['learning_used'] for r in records),policies={k:dict(first_solved=sum(r['policies'][k]['first_solved'] for r in records),mean_first_penalized_cost=Q(sum(r['policies'][k]['first_penalized_cost'] for r in records),len(records)),mean_simulated_portfolio_cost=Q(sum(r['policies'][k]['simulated_portfolio_cost'] for r in records),len(records)),portfolio_solved=sum(r['policies'][k]['simulated_portfolio_solved'] for r in records)) for k in records[0]['policies']},rows=records)


def new_cases():
    x,y,z=var(3,0),var(3,1),var(3,2)
    a,b=var(2,0),var(2,1);u=var(1,0)
    return {
      'new-cubic-fiber':dict(dimension=2,formula=atom(plus(times(times(b,b),b),a,-1)),free_variables=[0]),
      'new-mixed-disjunction':dict(dimension=3,formula=disj(conj(atom(x,'gt'),atom(plus(y,x,-1))),conj(atom(x,'le'),atom(plus(z,x,-1)))),free_variables=[0]),
      'new-contradictory-square':dict(dimension=2,formula=conj(atom(plus(times(a,a),times(b,b))),atom(a,'gt'))),
      'new-vacuous-quantifier':dict(dimension=3,formula=atom(plus(x,const(3,1))),quantifiers=[dict(kind='forall',variables=[1]),dict(kind='exists',variables=[0,2])]),
      'new-bilinear-fiber':dict(dimension=2,formula=atom(plus(times(a,b),const(2,-1))),free_variables=[0]),
      'new-interval':dict(dimension=1,formula=conj(atom(u,'gt'),atom(plus(u,const(1,-2)),'lt'))),
      'new-quantified-bound':dict(dimension=2,formula=dict(op='implies',args=[conj(atom(b,'ge'),atom(plus(const(2,1),b,-1),'ge')),atom(plus(a,times(b,b),-1),'ge')]),free_variables=[0],quantifiers=[dict(kind='forall',variables=[1])]),
      'new-separated-factors':dict(dimension=3,formula=conj(atom(plus(times(y,y),const(3,-3))),atom(plus(times(z,z),const(3,-5)))),free_variables=[0])}


def prospective(training):
    rows=[];problems={};checks=[]
    for name,spec in new_cases().items():
        raw=raw_eliminate(**spec,limits=CAP);problems[name]=(raw,None);answers={}
        for route in ROUTES:
            t=perf_counter_ns();r,c,C=execute(route,raw,OPTS);dt=max(1,(perf_counter_ns()-t)//1000)
            rows.append(telemetry(raw,OPTS,route,r['status']=='eliminated',dt,name,'prospective/'+name,origin='1.6.59_measured'))
            answers[route]=r
        model=fit(training);j=learned_cad_eliminate(**spec,limits=CAP,budget_divisors=[1],performance_model=model);r=verify_job(j)
        eq={route:agree(r,a,len(raw['free_variables'])) for route,a in answers.items()}
        assert all(v is not False for v in eq.values());checks.append(dict(instance=name,selected=r['selected_route'],status=r['status'],agreements=eq))
        print(name,eq,flush=True)
    return rows,problems,checks


def main():
    train,problems=historical();model=fit(train);(ROOT/'release/artifacts/reports/learned_cad_model.json').write_text(canonical(model)+'\n')
    cv=evaluate(train,problems);new,probs,checks=prospective(train);test=evaluate(new,probs,train)
    result=dict(training_records=len(train),training_instances=len(problems),test_records=len(new),model_sha256=fingerprint(model),metric='microseconds',penalty=model['penalty'],grouped_cv=cv,prospective=test,prospective_agreements=checks,scope='Historical single-run measurements, structural caps not timeouts; additive failure penalty, not PAR10. Portfolio costs simulated from isolated measurements, no runtime speedup claim. Prospective labels excluded from fit; small synthetic dataset, no external generalization.')
    for filename,data in [('release/artifacts/reports/learned_cad_validation.json',result),('release/artifacts/reports/learned_cad_telemetry.json',dict(training=train,prospective=new))]: (ROOT/filename).write_text(canonical(data)+'\n')
    print(canonical({k:v for k,v in result.items() if k not in ('grouped_cv','prospective','prospective_agreements')}))
    print(canonical(cv['policies']));print(canonical(test['policies']))
if __name__=='__main__':main()
