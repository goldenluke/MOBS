from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from mobs import cad_hierarchical as H,cad_checkpoint as J
from mobs.cli import publish
from mobs.protocol import canonical
from fractions import Fraction as Q
p=Path(__file__).parent
routes=['integral','partial','equational','local']
def models(rel='eq',deg=2,offset=-2,rs=routes):
 f=dict(op='atom',relation=rel,poly=[dict(powers=[deg],coefficient='1'),dict(powers=[0],coefficient=str(offset))])
 return [J.checkpoint_model(1,f,route=r) for r in rs]
small=[H.option(['integral','partial']),H.option(['partial','integral'])]
opts=[H.option(routes),H.option(['partial','integral','equational','local']),H.option(['equational','partial','integral','local']),H.option(['local','partial','integral','equational'])]
slices=[1,4,16,64]
# Finite family of actual CAD instances, not a probability sample.
instances=[models(r,d,o) for r,d,o in [('eq',2,-2),('gt',2,-2),('lt',2,-2),('eq',1,-2),('eq',2,1),('gt',2,1)]]
base=H.costs(1,'1/1000',1000)
jobs={}
jobs['cad-schedule/checkpoint-raw']=H.schedule_minimax([models(rs=routes[:2])],small,[1,10],100)
jobs['cad-schedule/checkpoint-cost']=H.schedule_minimax([models(rs=routes[:2])],small,[1,10],100,cost=base)
jobs['cad-schedule/four-routes']=H.schedule_minimax(instances,opts,slices,150,max_actions=24,cost=base)
jobs['cad-schedule/regret']=H.schedule_minimax(instances,opts,slices,150,max_actions=24,cost=base,regret=True)
jobs['cad-schedule/budget-failure']=H.schedule_minimax([models(rs=routes[:2])],small,[1,10],3,cost=base)
train=[models(r,1,o) for r in ('eq','gt','lt') for o in (-3,-1,1)]
test=[models(r,2,o) for r in ('eq','gt','lt') for o in (-2,1)]
jobs['cad-schedule/hierarchical-learning']=H.learning(train+test,opts,[1,4,16],150,max_actions=24,cost=base,epsilon='1/3',seed=42,train_count=len(train))
result=publish(p/'controls.json',jobs,{'version':'1.7.7','scope':'finite catalogue; learning replay not an optimality certificate'})
comparison={k: {'summary':v['summary'],'game':v.get('game'),'rows':v.get('rows')} for k,v in jobs.items() if 'game' in v}
l=jobs['cad-schedule/hierarchical-learning'];rs=l['records'];comparison['learning']={'summary':l['summary'],'train_costs':[r['cost'] for r in rs if r['training']],'test_costs':[r['cost'] for r in rs if not r['training']],'test_option_indices':[r['option_index'] for r in rs if not r['training']],'model_contexts':{k:len(v) for k,v in l['model'].items()},'test_frozen':len({r['model_digest'] for r in rs[8:]})==1}
# Evaluate fixed baselines on same held-out family, same objective and limits.
for label,opt,sl in [('partial_16',opts[1],16),('adaptive_4',opts[0],4)]:
 rows=H._matrix(test,[opt],[sl],150,24,base);comparison['learning'][label]=[r[0] for r in rows]
(p/'comparison.json').write_text(canonical(comparison)+'\n')
print(canonical({k:v['summary'] for k,v in jobs.items()}))
